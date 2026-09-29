# AURIS → Comrade: calibrated VLA visibilities as a Comrade observation table.
module AURISComradeExt

using AURIS
import AURIS: comrade_table, time_blocks, comrade_grid
using AURIS.Data: VisibilityDataset, n_time, n_baseline, n_spw, n_chan, n_pol
using AURIS.Imaging: chan_groups
import AURIS.Imaging: nyquist_cell
using Comrade
using Comrade: EHTArrayConfiguration, EHTArrayBaselineDatum, EHTObservationTable,
               EHTVisibilityDatum, PolarizedTypes
using Comrade.PolarizedTypes: CirBasis, LinBasis
using StructArrays: StructArray, StructVector
using Statistics: mean

const C_LIGHT = 299_792_458.0

function time_blocks(v::VisibilityDataset, timeavg::Integer)
    nt = n_time(v)
    blocks = UnitRange{Int}[]
    i = 1
    while i <= nt
        j = i
        while j < nt && j - i + 1 < timeavg && v.scan[j+1] == v.scan[i] &&
              v.time_ns[j+1] - v.time_ns[j] <= 1.5e9 * v.interval[j]
            j += 1
        end
        push!(blocks, i:j)
        i = j + 1
    end
    blocks
end

function comrade_table(v::VisibilityDataset; names=nothing, chanavg::Integer=1,
                       timeavg::Integer=1, freq_label::Symbol=:sample,
                       convention::Symbol=:radio, source=v.field_name)
    freq_label in (:sample, :spw) || throw(ArgumentError("freq_label must be :sample or :spw"))
    convention in (:radio, :aips) || throw(ArgumentError("convention must be :radio or :aips"))
    uvsign = convention === :radio ? -1.0 : 1.0
    npol = n_pol(v)
    rr, ll = 1, npol
    circular = !any(c -> c in (:XX, :XY, :YX, :YY), v.corr_type)
    names === nothing && (names = ["A$i" for i in 1:maximum(v.antenna_ids)])
    site(i) = Symbol(names[i])
    groups = chan_groups(n_chan(v), chanavg)
    blocks = time_blocks(v, timeavg)
    νspw = [mean(view(v.freqs, :, s)) for s in 1:n_spw(v)]

    jd0 = floor(minimum(v.jd_utc) - 0.5) + 0.5            
    hours(jd) = 24 * (jd - jd0)

    U = Float64[]; V = Float64[]; Ti = Float64[]; Fr = Float64[]
    sites = Tuple{Symbol,Symbol}[]
    vis = ComplexF64[]; σ = Float64[]; jds = Float64[]
    for blk in blocks, bl in 1:n_baseline(v), s in 1:n_spw(v), g in groups
        W = 0.0; z = zero(ComplexF64); wν = 0.0; wu = 0.0; wv = 0.0; wjd = 0.0
        for t in blk
            w = 2 * Float64(v.weights[s, bl, t])   
            w > 0 || continue
            for c in g
                (v.flags[rr, c, s, bl, t] || v.flags[ll, c, s, bl, t]) && continue
                y = 0.5 * (ComplexF64(v.vis[rr, c, s, bl, t]) + ComplexF64(v.vis[ll, c, s, bl, t]))
                isfinite(real(y)) && isfinite(imag(y)) || continue
                ν = v.freqs[c, s]
                z += w * y; W += w; wν += w * ν; wjd += w * v.jd_utc[t]
                wu += w * v.uvw[1, bl, t] * ν / C_LIGHT
                wv += w * v.uvw[2, bl, t] * ν / C_LIGHT
            end
        end
        W > 0 || continue
        push!(vis, z / W); push!(σ, sqrt(1 / (2W)))
        push!(U, uvsign * wu / W); push!(V, uvsign * wv / W)
        push!(Fr, freq_label === :spw ? νspw[s] : wν / W)
        push!(jds, wjd / W); push!(Ti, hours(wjd / W))
        push!(sites, (site(v.antenna1[bl]), site(v.antenna2[bl])))
    end
    isempty(vis) && error("every sample of $(v.field_name) is flagged")

    ra_deg, dec_deg = rad2deg(v.ra), rad2deg(v.dec)
    xyz = Dict(site(a) => Tuple(v.antenna_pos[:, k]) for (k, a) in enumerate(v.antenna_ids))
    geo = Dict{Tuple{Symbol,Float64},NTuple{2,Float64}}()
    angles(s, jd) = get!(() -> Comrade.elevation_parallactic(xyz[s], ra_deg, dec_deg, jd), geo, (s, jd))
    n = length(vis)
    elevation = StructVector{Tuple{Float64,Float64}}(undef, n)
    parallactic = StructVector{Tuple{Float64,Float64}}(undef, n)
    for i in 1:n
        (e1, p1), (e2, p2) = angles(sites[i][1], jds[i]), angles(sites[i][2], jds[i])
        elevation[i] = (e1, e2); parallactic[i] = (p1, p2)
    end

    pb = circular ? (CirBasis(), CirBasis()) : (LinBasis(), LinBasis())
    polbasis = fill(pb, n)
    data = StructArray{EHTArrayBaselineDatum{Float64,typeof(pb),Float64}}(
        (; U, V, Ti, Fr, sites, polbasis, elevation, parallactic))

    altaz = v.mount === :altaz
    ants = [site(a) for a in v.antenna_ids]
    tarr = StructArray((; sites = ants,
                        X = v.antenna_pos[1, :], Y = v.antenna_pos[2, :], Z = v.antenna_pos[3, :],
                        SEFD1 = zeros(length(ants)), SEFD2 = zeros(length(ants)),
                        fr_parallactic = fill(altaz ? 1.0 : 0.0, length(ants)),
                        fr_elevation = zeros(length(ants)),
                        fr_offset = Float64[v.receptor_angle[1, k] for k in eachindex(ants)]))

    scan_ids = unique(v.scan)
    start = [hours(minimum(v.jd_utc[v.scan .== k])) - maximum(v.interval) / 7200 for k in scan_ids]
    stop = [hours(maximum(v.jd_utc[v.scan .== k])) + maximum(v.interval) / 7200 for k in scan_ids]
    scans = StructArray((; start, stop))

    bandwidth = v.chan_width[1] * length(groups[1])
    mjd = round(Int, jd0 - 2400000.5)
    config = EHTArrayConfiguration(bandwidth, tarr, scans, mjd, ra_deg / 15, dec_deg,
                                   Symbol(source), :UTC, data)
    T = EHTVisibilityDatum{:I,Float64,typeof(config[1])}
    EHTObservationTable{T}(vis, σ, config)
end

function nyquist_cell(obs::Comrade.EHTObservationTable)
    c = Comrade.datatable(Comrade.arrayconfig(obs))
    inv(2 * maximum(hypot.(c.U, c.V)))
end

function comrade_grid(npix::Integer, cell::Real; obs=nothing)
    if obs !== nothing
        nq = nyquist_cell(obs)
        cell < nq || throw(ArgumentError(
            "cell $(round(rad2deg(cell) * 3600; digits=2))″ is coarser than the $(
            round(rad2deg(nq) * 3600; digits=2))″ Nyquist cell of these visibilities; " *
            "NFFT needs cell < 1/(2 max|u,v|)"))
    end
    imagepixels(npix * cell, npix * cell, npix, npix, cell / 2, cell / 2)
end

end
