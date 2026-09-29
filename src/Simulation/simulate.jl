struct SimulationResult
    scenario    :: Scenario
    skies       :: Vector{SkyModel}          # one per field
    corruptions :: Vector{RealizedCorruption}
    seed        :: UInt64
end

sky_for(sim::SimulationResult, field::Integer) = sim.skies[field]

sky_for_scan(sim::SimulationResult, iscan::Integer) =
    sim.skies[sim.scenario.scans[iscan].field]

_normalise_skies(scn::Scenario, sky::SkyModel) = [sky for _ in scn.fields]
function _normalise_skies(scn::Scenario, skies::AbstractVector)
    length(skies) == length(scn.fields) || error(
        "got $(length(skies)) sky models for $(length(scn.fields)) fields")
    collect(SkyModel, skies)
end
function _normalise_skies(scn::Scenario, skies::AbstractDict)
    out = [SkyModel(SkyComponent[]; name="empty") for _ in scn.fields]
    for (k, v) in skies
        idx = k isa Integer ? Int(k) : findfirst(f -> f.name == String(k), scn.fields)
        idx === nothing && error("no field named \"$k\" in scenario $(scn.name)")
        out[idx] = v
    end
    out
end

default_corruptions() = Corruption[ThermalNoise(), Gains(), Bandpass(), Atmosphere(),
                                   Pointing(), PrimaryBeam(), RFI(),
                                   FeedRotation(), Leakage()]

function simulate(scn::Scenario, sky;
                  corruptions::AbstractVector{<:Corruption}=default_corruptions(),
                  seed::Integer=0)
    rng = Xoshiro(seed)
    SimulationResult(scn, _normalise_skies(scn, sky),
               RealizedCorruption[realize(c, scn, rng) for c in corruptions],
               UInt64(seed))
end

function corruption(sim::SimulationResult, ::Type{T}) where {T<:RealizedCorruption}
    for c in sim.corruptions
        c isa T && return c
    end
    nothing
end

function Base.show(io::IO, s::SimulationResult)
    names = isempty(s.corruptions) ? "none" :
            join(sort!([string(nameof(typeof(c)))[9:end] for c in s.corruptions]), ", ")
    print(io, "SimulationResult(", s.scenario.name, ", ",
          sum(length, s.skies; init=0), " components over ", length(s.skies),
          " fields, seed ", Int(s.seed), "; corruptions: ", names, ")")
end

function beam_factors(sim::SimulationResult, iscan::Integer)
    pb = corruption(sim, RealizedPrimaryBeam)
    pb === nothing && return nothing

    scn = sim.scenario
    sc = scn.scans[iscan]
    fld = scn.fields[sc.field]
    pt = corruption(sim, RealizedPointing)

    sky = sky_for_scan(sim, iscan)
    times = integration_times(scn, sc)
    pairs = baseline_pairs(scn.array)
    ncomp, nbl, ntime = length(sky), length(pairs), length(times)
    ncomp == 0 && return nothing

    lm = [direction_cosines(c, fld.ra, fld.dec) for c in sky.components]
    νref = mean(centre_frequency(s) for s in scn.spws)

    fac = Array{Float64,3}(undef, ncomp, nbl, ntime)
    P = Matrix{Float64}(undef, ncomp, n_antenna(scn))
    for (t, tns) in enumerate(times)
        for a in 1:n_antenna(scn)
            l0, m0 = pt === nothing ? (0.0, 0.0) : pointing_offset(pt, a, tns)
            for k in 1:ncomp
                P[k, a] = beam_response(pb.model, lm[k][1], lm[k][2], νref; l0, m0)
            end
        end
        for (bl, (i, j)) in enumerate(pairs), k in 1:ncomp
            fac[k, bl, t] = sqrt(P[k, i] * P[k, j])
        end
    end
    fac
end

scan_rng(sim::SimulationResult, iscan::Integer, tag::Symbol) =
    Xoshiro(hash((sim.seed, iscan, tag)))

function apply_gains!(vis::AbstractArray{<:Complex,5}, sim::SimulationResult, iscan::Integer)
    g = corruption(sim, RealizedGains)
    b = corruption(sim, RealizedBandpass)
    a = corruption(sim, RealizedAtmosphere)
    d = corruption(sim, RealizedLeakage)
    f = corruption(sim, RealizedFeedRotation)
    all(x -> x === nothing, (g, b, a, d, f)) && return vis

    scn = sim.scenario
    sc = scn.scans[iscan]
    fld = scn.fields[sc.field]
    times = integration_times(scn, sc)
    pairs = baseline_pairs(scn.array)
    npol, nchan, nspw, nbl, ntime = size(vis)
    nant, nrec = n_antenna(scn), n_receptor(scn)
    recs = [receptor_indices(ct) for ct in scn.corrtypes]
    freqs = [frequencies(s) for s in scn.spws]

    full = d !== nothing || (f !== nothing && f.basis !== :circular)
    pidx = full ? polarisation_index(scn) : zeros(Int, 2, 2)

    Jd = Array{ComplexF64,4}(undef, nrec, nant, nchan, nspw)
    Jm = Array{SMatrix{2,2,ComplexF64,4}}(undef, full ? nant : 0,
                                          full ? nchan : 0, full ? nspw : 0)
    χ = zeros(Float64, nant)

    for (t, tns) in enumerate(times)
        if f !== nothing
            for ant in 1:nant
                χ[ant] = feed_angle(f, ant, tns, fld.ra, fld.dec)
            end
        end
        for s in 1:nspw, c in 1:nchan
            x = nchan == 1 ? 0.5 : (c - 1) / (nchan - 1)
            ν = freqs[s][c]
            for ant in 1:nant, r in 1:nrec
                j = one(ComplexF64)
                g === nothing || (j *= gain(g, ant, r, tns))
                b === nothing || (j *= bandpass(b, ant, r, s, x))
                a === nothing || (j *= cis(atmospheric_phase(a, ant, tns, ν)))
                Jd[r, ant, c, s] = j
            end
            if full
                for ant in 1:nant
                    G = SMatrix{2,2,ComplexF64}(Jd[1, ant, c, s], 0, 0, Jd[2, ant, c, s])
                    P = f === nothing ? SMatrix{2,2,ComplexF64}(1, 0, 0, 1) :
                        feed_rotation_matrix(f.basis, χ[ant])
                    Jm[ant, c, s] = G * leakage_matrix(d, ant, ν) * P
                end
            elseif f !== nothing
                for ant in 1:nant, r in 1:nrec
                    Jd[r, ant, c, s] *= cis(r == 1 ? -χ[ant] : χ[ant])
                end
            end
        end

        if full
            @inbounds for bl in 1:nbl
                i, jj = pairs[bl]
                for s in 1:nspw, c in 1:nchan
                    Ji, Jj = Jm[i, c, s], Jm[jj, c, s]
                    V = SMatrix{2,2,ComplexF64}(
                        vis[pidx[1, 1], c, s, bl, t], vis[pidx[2, 1], c, s, bl, t],
                        vis[pidx[1, 2], c, s, bl, t], vis[pidx[2, 2], c, s, bl, t])
                    W = Ji * V * Jj'
                    for q in 1:2, r in 1:2
                        vis[pidx[r, q], c, s, bl, t] = W[r, q]
                    end
                end
            end
        else
            @inbounds for bl in 1:nbl
                i, jj = pairs[bl]
                for s in 1:nspw, c in 1:nchan, p in 1:npol
                    rp, rq = recs[p]
                    vis[p, c, s, bl, t] *= Jd[rp, i, c, s] * conj(Jd[rq, jj, c, s])
                end
            end
        end
    end
    vis
end

function scan_parallactic(sim::SimulationResult, iscan::Integer)
    scn = sim.scenario
    sc = scn.scans[iscan]
    fld = scn.fields[sc.field]
    times = integration_times(scn, sc)
    out = zeros(Float64, n_antenna(scn), length(times))
    f = corruption(sim, RealizedFeedRotation)
    f === nothing && return out
    for (t, tns) in enumerate(times), ant in axes(out, 1)
        out[ant, t] = feed_angle(f, ant, tns, fld.ra, fld.dec)
    end
    out
end

function add_rfi!(vis::AbstractArray{<:Complex,5}, sim::SimulationResult, iscan::Integer)
    r = corruption(sim, RealizedRFI)
    npol, nchan, nspw, nbl, ntime = size(vis)
    r === nothing && return falses(nchan, nspw, nbl, ntime)

    scn = sim.scenario
    times = integration_times(scn, scn.scans[iscan])
    B = baseline_vectors(scn.array)
    blen = [hypot(B[1, k], B[2, k], B[3, k]) for k in axes(B, 2)]
    decorr = [exp(-L / r.decorr_length) for L in blen]

    rng = scan_rng(sim, iscan, :rfi)
    phases = 2π .* rand(rng, nbl)
    mask = falses(nchan, nspw, nbl, ntime)
    par = [p for p in 1:npol if receptor_indices(scn.corrtypes[p])[1] ==
                                receptor_indices(scn.corrtypes[p])[2]]

    nz = corruption(sim, RealizedNoise)
    floor_amp(c, s) = r.detect_threshold *
        (nz === nothing ? 1e-6 : nz.sigma[c, s])

    @inbounds for (t, tns) in enumerate(times), s in 1:nspw, c in 1:nchan
        amp0 = rfi_amplitude(r, s, c, tns)
        amp0 == 0 && continue
        thresh = floor_amp(c, s)
        for bl in 1:nbl
            a = amp0 * decorr[bl]
            a < 1e-9 && continue
            z = a * cis(phases[bl])
            for p in par
                vis[p, c, s, bl, t] += z
            end
            a >= thresh && (mask[c, s, bl, t] = true)
        end
    end
    mask
end

function add_noise!(vis::AbstractArray{Complex{T},5}, sim::SimulationResult,
                    iscan::Integer) where {T}
    nz = corruption(sim, RealizedNoise)
    nz === nothing && return vis
    rng = scan_rng(sim, iscan, :noise)
    npol, nchan, nspw, nbl, ntime = size(vis)
    @inbounds for t in 1:ntime, bl in 1:nbl, s in 1:nspw, c in 1:nchan
        σ = nz.sigma[c, s] / sqrt(2)
        for p in 1:npol
            vis[p, c, s, bl, t] += Complex{T}(σ * randn(rng), σ * randn(rng))
        end
    end
    vis
end

struct ScanData{T<:Complex}
    iscan    :: Int
    times    :: Vector{Int64}       
    uvw      :: Array{Float64,3}    
    vis      :: Array{T,5}          
    rfi_mask :: BitArray{4}         
end

function scan_visibilities(sim::SimulationResult, iscan::Integer;
                           T::Type{<:Complex}=ComplexF32, model_only::Bool=false)
    scn = sim.scenario
    U = scan_uvw(scn, iscan)
    fac = model_only ? nothing : beam_factors(sim, iscan)
    vis = predict_scan(scn, sky_for_scan(sim, iscan), iscan; T, uvw=U, compfac=fac)

    nchan, nspw, nbl, ntime = n_chan(scn), n_spw(scn), size(U, 2), size(U, 3)
    mask = falses(nchan, nspw, nbl, ntime)
    if !model_only
        apply_gains!(vis, sim, iscan)
        mask = add_rfi!(vis, sim, iscan)
        add_noise!(vis, sim, iscan)
    end
    ScanData(Int(iscan), integration_times(scn, scn.scans[iscan]), U, vis, mask)
end
