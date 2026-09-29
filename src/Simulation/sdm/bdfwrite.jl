function spw_formats(scn::Scenario)
    ap = auto_products(scn.corrtypes)
    [SPWFormat(s.nchan, 1, "NOSB"; crossPol=collect(scn.corrtypes), dishPol=ap,
               scale=1.0, id=i, baseband=s.baseband)
     for (i, s) in enumerate(scn.spws)]
end

function cross_bytes!(buf::Vector{UInt8}, vis::AbstractArray{ComplexF32,5}, t::Integer)
    src = reinterpret(UInt8, vec(vis[:, :, :, :, t]))
    length(src) == length(buf) ||
        error("cross blob is $(length(src)) bytes, header declares $(length(buf))")
    copyto!(buf, src)
end

function auto_bytes!(buf::Vector{UInt8}, scn::Scenario, level::Real, rng::AbstractRNG)
    ap = auto_products(scn.corrtypes)
    vals = reinterpret(Float32, buf)
    k = 0
    for _ in 1:n_antenna(scn), s in scn.spws, _ in 1:s.nchan
        for p in ap
            if p[1] == p[2]
                vals[k += 1] = Float32(level * (1 + 0.01 * randn(rng)))
            else
                vals[k += 1] = Float32(0.01 * level * randn(rng))
                vals[k += 1] = Float32(0.01 * level * randn(rng))
            end
        end
    end
    k == length(vals) ||
        error("auto blob filled $k of $(length(vals)) floats; sdPolProducts layout is wrong")
    buf
end

function build_bdf(sim::SimulationResult, u::UIDMinter, iscan::Integer, sd::ScanData)
    scn = sim.scenario
    ntime = length(sd.times)
    xbytes = cross_byte_count(scn)
    abytes = auto_byte_count(scn)

    types = Dict{Symbol,BinaryType}(
        :crossData => BinaryType(:crossData, cross_float_count(scn), 4, xbytes),
        :autoData => BinaryType(:autoData, auto_float_count(scn), 4, abytes))

    fmts = spw_formats(scn)
    crossOffsets = Integer[]; acc = 0
    for f in fmts
        push!(crossOffsets, acc)
        acc += f.bins * f.channels * length(f.crossPol) * 2
    end
    crossPerBL = acc
    autoOffsets = Integer[]; acc = 0
    for f in fmts
        push!(autoOffsets, acc)
        acc += f.bins * f.channels * sum(p -> p[1] == p[2] ? 1 : 2, f.dishPol)
    end
    autoPerBL = acc

    header = BDFHeader(
        byte_order_name(), ArrayTime(utc_to_tai_ns(scn.scans[iscan].start)),
        n_antenna(scn), n_baseline(scn), 1,
        "CROSS_AND_AUTO", "FULL_RESOLUTION", "CORRELATOR", "AP_UNCORRECTED",
        fmts, types, crossPerBL, crossOffsets, autoPerBL, autoOffsets,
        0, Integer[], bdf_header_xml(scn, u, iscan, ntime))

    dt = round(Int64, scn.integration_time * 1e9)
    subsets = BDFSubset[]
    for (k, tns) in enumerate(sd.times)
        path = subset_path(iscan, k)
        push!(subsets, BDFSubset(
            ArrayTime(tns), Interval(dt),
            Dict{Symbol,Integer}(:crossData => 1, :autoData => 1),
            Dict{Symbol,Integer}(:crossData => xbytes, :autoData => abytes),
            Dict{Symbol,String}(:crossData => "FLOAT32_TYPE",
                                :autoData => "FLOAT32_TYPE"),
            Dict{Symbol,String}(:desc => "$path/desc.xml",
                                :crossData => "$path/crossData.bin",
                                :autoData => "$path/autoData.bin"),
            bdf_subset_xml(iscan, k, tns, dt)))
    end

    BDFFile("", header, subsets, UInt8[])
end

function write_scan_bdf(path::AbstractString, sim::SimulationResult, u::UIDMinter,
                        iscan::Integer, sd::ScanData)
    scn = sim.scenario
    bdf = build_bdf(sim, u, iscan, sd)
    xbuf = Vector{UInt8}(undef, cross_byte_count(scn))
    abuf = Vector{UInt8}(undef, auto_byte_count(scn))
    rng = scan_rng(sim, iscan, :autocorr)

    nz = corruption(sim, RealizedNoise)
    sefd = nz === nothing ? band(scn.band).sefd : nz.sefd
    level = sefd + sum(stokes(c, reference_frequency(scn))[1]
                       for c in sky_for_scan(sim, iscan).components; init=0.0)

    vis = sd.vis
    block = function (_, i, label)
        label === :crossData && return cross_bytes!(xbuf, vis, i)
        label === :autoData && return auto_bytes!(abuf, scn, level, rng)
        nothing
    end
    writebdf(path, bdf; block)
end
