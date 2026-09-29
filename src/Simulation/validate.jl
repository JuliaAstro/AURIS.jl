struct GainScore
    kind              :: Symbol
    amp_scatter       :: Float64
    phase_scatter_deg :: Float64
    gauge_amp         :: Float64
    n_solution        :: Int
    ok_fraction       :: Float64
end

function Base.show(io::IO, s::GainScore)
    @printf(io, "GainScore(%s: amp scatter %.3f, phase scatter %.2f°, gauge %.4f, %d solutions, %.1f%% ok)",
            s.kind, s.amp_scatter, s.phase_scatter_deg, s.gauge_amp,
            s.n_solution, 100 * s.ok_fraction)
end

function score_gains(table, sim::SimulationResult; antenna_map=nothing)
    scn = sim.scenario
    g = corruption(sim, RealizedGains)
    b = corruption(sim, RealizedBandpass)
    kind = table.kind

    amps = Float64[]
    phases = Float64[]
    gauges = Float64[]
    nrec, nchan, nspw, nant, ntime = size(table.gains)
    aidx(a) = antenna_map === nothing ? table.antennas[a] : antenna_map(table.antennas[a])

    for t in 1:ntime, s in 1:nspw, c in 1:nchan, r in 1:nrec
        ratios = ComplexF64[]
        for a in 1:nant
            table.ok[r, c, s, a, t] || continue
            ant = aidx(a)
            (1 <= ant <= n_antenna(scn)) || continue
            spw = table.spw_index[s]
            truth = if kind === :B
                b === nothing ? one(ComplexF64) :
                    bandpass(b, ant, r, spw, nchan == 1 ? 0.5 : (c - 1) / (nchan - 1))
            else
                g === nothing ? one(ComplexF64) : gain(g, ant, r, table.time_ns[t])
            end
            abs(truth) > 0 || continue
            push!(ratios, table.gains[r, c, s, a, t] / truth)
        end
        length(ratios) >= 3 || continue
        m = mean(abs.(ratios))
        m > 0 || continue
        push!(gauges, m)
        push!(amps, std(abs.(ratios)) / m)
        z = mean(ratios ./ abs.(ratios))
        push!(phases, rad2deg(sqrt(max(0.0, -2 * log(clamp(abs(z), 1e-12, 1.0))))))
    end

    GainScore(kind,
              isempty(amps) ? NaN : mean(amps),
              isempty(phases) ? NaN : mean(phases),
              isempty(gauges) ? NaN : mean(gauges),
              length(amps),
              count(table.ok) / length(table.ok))
end

struct FlagScore
    recall              :: Float64
    precision           :: Float64
    false_positive_rate :: Float64
    n_true_rfi          :: Int
    n_flagged           :: Int
end

function Base.show(io::IO, s::FlagScore)
    @printf(io, "FlagScore(recall %.1f%%, precision %.1f%%, false positives %.1f%%, %d true RFI samples)",
            100 * s.recall, 100 * s.precision, 100 * s.false_positive_rate, s.n_true_rfi)
end

struct LeakageScore
    rms_error    :: Float64
    rms_residual :: Float64
    gauge        :: Vector{ComplexF64}
    n            :: Int
end

function Base.show(io::IO, s::LeakageScore)
    @printf(io, "LeakageScore(rms error %.4f, residual %.4f after gauge |%.4f|, %d terms)",
            s.rms_error, s.rms_residual, maximum(abs, s.gauge; init=0.0), s.n)
end

function score_leakage(d::AbstractMatrix{<:Complex}, sim::SimulationResult;
                       freq::Real=reference_frequency(sim.scenario),
                       antenna_map::Union{Nothing,AbstractVector{<:Integer}}=nothing)
    l = corruption(sim, RealizedLeakage)
    l === nothing && error("this simulation has no Leakage corruption to score against")
    nrec, nant = size(d)
    err = [ComplexF64[] for _ in 1:nrec]
    for a in 1:nant, r in 1:nrec
        ant = antenna_map === nothing ? a : antenna_map[a]
        isfinite(real(d[r, a])) && isfinite(imag(d[r, a])) || continue
        push!(err[r], ComplexF64(d[r, a]) - leakage(l, ant, r, freq))
    end
    n = sum(length, err)
    n == 0 && return LeakageScore(NaN, NaN, fill(NaN + NaN * im, nrec), 0)
    gauge = [isempty(e) ? zero(ComplexF64) : mean(e) for e in err]
    rms(v) = sqrt(sum(abs2, v) / max(length(v), 1))
    LeakageScore(rms(reduce(vcat, err)),
                 rms(reduce(vcat, [e .- g for (e, g) in zip(err, gauge)])),
                 gauge, n)
end

function score_flagging(flags::AbstractArray{Bool,5}, truth::AbstractArray{Bool,4})
    nchan, nspw, nbl, ntime = size(truth)
    size(flags)[2:5] == size(truth) ||
        throw(DimensionMismatch("flags $(size(flags)[2:5]) vs truth $(size(truth))"))
    tp = fn = fp = tn = 0
    @inbounds for t in 1:ntime, bl in 1:nbl, s in 1:nspw, c in 1:nchan
        f = any(@view flags[:, c, s, bl, t])
        r = truth[c, s, bl, t]
        r && f && (tp += 1)
        r && !f && (fn += 1)
        !r && f && (fp += 1)
        !r && !f && (tn += 1)
    end
    FlagScore(tp + fn == 0 ? NaN : tp / (tp + fn),
              tp + fp == 0 ? NaN : tp / (tp + fp),
              fp + tn == 0 ? NaN : fp / (fp + tn),
              tp + fn, tp + fp)
end

struct ImageScore
    peak_jy         :: Float64
    true_peak_jy    :: Float64
    flux_ratio      :: Float64
    offset_pixels   :: Float64
    offset_beams    :: Float64
    residual_rms_jy :: Float64
    grids_match     :: Bool
end

function Base.show(io::IO, s::ImageScore)
    @printf(io, "ImageScore(peak %.4f vs %.4f Jy/beam, ratio %.3f, offset %.2f px (%.3f beams), residual rms %.4f Jy%s)",
            s.peak_jy, s.true_peak_jy, s.flux_ratio, s.offset_pixels, s.offset_beams,
            s.residual_rms_jy, s.grids_match ? "" : ", GRIDS DIFFER")
end

function read_fits_image(path::AbstractString; stokes::Integer=1)
    hdu = first(fits(path))
    raw = hdu.data
    plane = ndims(raw) >= 4 ? raw[:, :, 1, stokes] :
            ndims(raw) == 3 ? raw[:, :, 1] : raw
    (reverse(Float64.(plane); dims=1), hdu.cards)
end

function read_fits_cube(path::AbstractString)
    hdu = first(fits(path))
    raw = hdu.data
    ns = ndims(raw) >= 4 ? size(raw, 4) : 1
    cube = Array{Float64,3}(undef, size(raw, 1), size(raw, 2), ns)
    for s in 1:ns
        plane = ndims(raw) >= 4 ? raw[:, :, 1, s] :
                ndims(raw) == 3 ? raw[:, :, 1] : raw
        cube[:, :, s] = reverse(Float64.(plane); dims=1)
    end
    (cube, hdu.cards)
end

_wcs_key(h, k) = haskey(h, k) ? h[k] : nothing

function score_image(restored_path::AbstractString, truth_path::AbstractString;
                     beam=nothing, cell=nothing)
    img, ih = read_fits_image(restored_path)
    tru, th = read_fits_image(truth_path)

    grids_match = size(img) == size(tru) &&
        all(k -> _wcs_key(ih, k) !== nothing && _wcs_key(th, k) !== nothing &&
                 isapprox(Float64(ih[k]), Float64(th[k]); rtol=1e-9, atol=1e-12),
            ("CDELT1", "CDELT2", "CRVAL1", "CRVAL2", "CRPIX1", "CRPIX2"))

    cellr = cell === nothing ? abs(deg2rad(Float64(ih["CDELT2"]))) : Float64(cell)
    bm = beam !== nothing ? beam :
         (haskey(ih, "BMAJ") ?
          (deg2rad(Float64(ih["BMAJ"])), deg2rad(Float64(ih["BMIN"])),
           deg2rad(Float64(ih["BPA"]))) : nothing)
    bm === nothing && error(
        "$restored_path carries no BMAJ/BMIN/BPA and no beam was supplied; " *
        "the truth cannot be convolved to the same resolution")

    conv = convolve_beam(tru, cellr, bm)
    pi_ = argmax(img)
    pt = argmax(conv)
    beam_px = bm[2] / cellr
    off = hypot(pi_[1] - pt[1], pi_[2] - pt[2])
    resid = img .- conv

    ImageScore(img[pi_], conv[pt],
               conv[pt] == 0 ? NaN : img[pi_] / conv[pt],
               off, beam_px == 0 ? NaN : off / beam_px,
               sqrt(mean(abs2, resid)), grids_match)
end

function truth_on_grid(restored_path::AbstractString, sim::SimulationResult,
                       field::Integer; apparent::Bool=true, cube::Bool=false)
    _, hdr = read_fits_image(restored_path)
    npix = Int(hdr["NAXIS1"])
    cell = abs(deg2rad(Float64(hdr["CDELT2"])))
    fld = sim.scenario.fields[field]
    ν = reference_frequency(sim.scenario)
    pb = apparent ? corruption(sim, RealizedPrimaryBeam) : nothing
    pbm = pb === nothing ? nothing : pb.model
    img = cube ?
        render_stokes_cube(sky_for(sim, field), fld.ra, fld.dec, npix, cell, ν; beam=pbm) :
        render_sky(sky_for(sim, field), fld.ra, fld.dec, npix, cell, ν; beam=pbm)
    beam = haskey(hdr, "BMAJ") ?
        (deg2rad(Float64(hdr["BMAJ"])), deg2rad(Float64(hdr["BMIN"])),
         deg2rad(Float64(hdr["BPA"]))) : nothing
    (img, cell, beam, hdr)
end

function score_image(restored_path::AbstractString, sim::SimulationResult, field::Integer;
                     write_matched=nothing)
    img, hdr = read_fits_image(restored_path)
    tru, cell, beam, _ = truth_on_grid(restored_path, sim, field; cube=true)
    beam === nothing && error("$restored_path carries no BMAJ/BMIN/BPA")
    convcube = convolve_beam(tru, cell, beam)
    conv = convcube[:, :, 1]

    if write_matched !== nothing
        fld = sim.scenario.fields[field]
        write_sky_fits(write_matched, convcube; ra=fld.ra, dec=fld.dec, cell=cell,
                       freq=reference_frequency(sim.scenario), beam=beam,
                       bunit="JY/BEAM", object=fld.name,
                       telescope=sim.scenario.telescope,
                       comment="true sky convolved to the restoring beam")
    end

    pi_ = argmax(img)
    pt = argmax(conv)
    beam_px = beam[2] / cell
    off = hypot(pi_[1] - pt[1], pi_[2] - pt[2])
    ImageScore(img[pi_], conv[pt], conv[pt] == 0 ? NaN : img[pi_] / conv[pt],
               off, beam_px == 0 ? NaN : off / beam_px,
               sqrt(mean(abs2, img .- conv)), true)
end

struct ValidationReport
    bandpass :: Union{Nothing,GainScore}
    gains    :: Union{Nothing,GainScore}
    leakage  :: Union{Nothing,LeakageScore}
    flux     :: Vector{Pair{String,NTuple{3,Float64}}}   
    images   :: Vector{Pair{String,ImageScore}}
end

function Base.show(io::IO, r::ValidationReport)
    println(io, "ValidationReport")
    r.bandpass === nothing || println(io, "  bandpass: ", r.bandpass)
    r.gains === nothing || println(io, "  gains:    ", r.gains)
    r.leakage === nothing || println(io, "  leakage:  ", r.leakage)
    for (f, (rec, sc, tru)) in r.flux
        @printf(io, "  flux %-14s recovered %.4f ± %.4f Jy, true %.4f Jy (%.2f σ)\n",
                f, rec, sc, tru, sc > 0 ? abs(rec - tru) / sc : NaN)
    end
    for (f, s) in r.images
        println(io, "  image ", f, ": ", s)
    end
end

function validate(result, sim::SimulationResult; outdir=nothing, truthdir=nothing)
    scn = sim.scenario
    bp = try score_gains(result.bandpass, sim) catch; nothing end
    gn = try score_gains(result.gains_flux, sim) catch; nothing end
    lk = try score_leakage(getfield(result, :leakage), sim) catch; nothing end

    flux = Pair{String,NTuple{3,Float64}}[]
    ν = reference_frequency(scn)
    for (name, (val, scatter)) in result.flux
        fi = findfirst(f -> f.name == name, scn.fields)
        fi === nothing && continue
        truth = sum(stokes(c, ν)[1] for c in sky_for(sim, fi).components; init=0.0)
        push!(flux, name => (Float64(val), Float64(scatter), truth))
    end

    images = Pair{String,ImageScore}[]
    if outdir !== nothing
        for t in result.targets
            base = replace(t.field_name, r"[^A-Za-z0-9+\-.]+" => "_")
            rp = joinpath(outdir, "$base.image.fits")
            isfile(rp) || continue
            fi = findfirst(f -> f.name == t.field_name, scn.fields)
            fi === nothing && continue
            matched = truthdir === nothing ? nothing :
                      joinpath(truthdir, "$base.sky.matched.fits")
            try
                push!(images, t.field_name =>
                      score_image(rp, sim, fi; write_matched=matched))
            catch e
                @warn "could not score image" field=t.field_name exception=e
            end
        end
    end
    ValidationReport(bp, gn, lk, flux, images)
end
