const CALIBRATOR_POL = Dict{String,Matrix{Float64}}(
    "3C286" => [ 1.05  8.6  33.0
                 1.45  9.5  33.0
                 1.64  9.9  33.0
                 1.95 10.1  33.0
                 2.45 10.5  33.0
                 2.95 10.8  33.0
                 3.25 10.9  33.0
                 3.75 11.1  33.0
                 4.50 11.3  33.0
                 5.00 11.4  33.0
                 6.50 11.6  33.0
                 7.25 11.7  33.0
                 8.10 11.9  34.0
                 8.80 11.9  34.0
                12.80 11.9  34.0
                13.70 11.9  34.0
                14.60 12.1  34.0
                15.50 12.2  34.0
                18.10 12.5  34.0
                19.00 12.5  35.0
                22.40 12.6  35.0
                23.30 12.6  35.0
                36.50 13.1  36.0
                43.50 13.2  36.0],
    "3C138" => [ 1.05  5.6 -14.0
                 1.45  7.5 -11.0
                 1.64  8.4 -10.0
                 1.95  9.0 -10.0
                 2.45 10.4  -9.0
                 2.95 10.7 -10.0
                 3.25 10.0 -10.0
                 4.50 10.0 -11.0
                 5.00 10.4 -11.0
                 6.50  9.8 -12.0
                 7.25 10.0 -12.0
                 8.10 10.4 -10.0
                 8.80 10.1  -8.0
                12.80  8.4  -7.0
                13.70  7.9  -7.0
                14.60  7.7  -8.0
                15.50  7.4  -9.0
                18.10  6.7 -12.0
                19.00  6.5 -13.0
                22.40  6.7 -16.0
                23.30  6.6 -17.0
                36.50  6.6 -24.0
                43.50  6.5 -27.0],
)

function setjy_polarisation(name::AbstractString, freq_ghz::Real)
    up = uppercase(String(name))
    for (cal, tbl) in CALIBRATOR_POL
        occursin(cal, up) || continue
        x  = log10(freq_ghz)
        xs = log10.(@view tbl[:, 1])
        x <= xs[1]   && return (tbl[1, 2] / 100, deg2rad(tbl[1, 3]))
        x >= xs[end] && return (tbl[end, 2] / 100, deg2rad(tbl[end, 3]))
        k = searchsortedlast(xs, x)
        w = (x - xs[k]) / (xs[k+1] - xs[k])
        return ((tbl[k, 2] + w * (tbl[k+1, 2] - tbl[k, 2])) / 100,
                deg2rad(tbl[k, 3] + w * (tbl[k+1, 3] - tbl[k, 3])))
    end
    (NaN, NaN)
end

function solve_crosshand_phase(v::VisibilityDataset; evpa::Union{Nothing,Real}=nothing,
                               per_channel::Bool=false)
    Data.n_pol(v) == 4 || error(
        "solve_crosshand_phase needs all four correlation products; this dataset has " *
        "$(Data.n_pol(v)).")

    χ0 = if evpa === nothing
        ν = mean(v.freqs) / 1e9
        _, a = setjy_polarisation(v.field_name, ν)
        isnan(a) && error(
            "field $(v.field_name) has no tabulated polarisation angle, so it cannot " *
            "fix the absolute EVPA. Use one of $(sort(collect(keys(CALIBRATOR_POL)))), " *
            "or pass evpa = <radians> explicitly.")
        a
    else
        Float64(evpa)
    end

    ants = sort(unique(vcat(v.antenna1, v.antenna2)))
    nchan, nspw = Data.n_chan(v), Data.n_spw(v)
    nc = per_channel ? nchan : 1

    zsum = zeros(ComplexF64, nc, nspw)     
    isum = zeros(Float64, nc, nspw)        
    wsum = zeros(Float64, nc, nspw)        
    for t in 1:Data.n_time(v), bl in 1:Data.n_baseline(v), s in 1:nspw
        w = Float64(v.weights[s, bl, t])
        w > 0 || continue
        for c in 1:nchan
            any(v.flags[p, c, s, bl, t] for p in 1:4) && continue
            RR = ComplexF64(v.vis[1, c, s, bl, t]); RL = ComplexF64(v.vis[2, c, s, bl, t])
            LR = ComplexF64(v.vis[3, c, s, bl, t]); LL = ComplexF64(v.vis[4, c, s, bl, t])
            I = 0.5 * (RR + LL)
            all(isfinite, (real(I), imag(I), real(RL), imag(RL))) || continue
            k = per_channel ? c : 1
            zsum[k, s] += w * 0.5 * (RL + conj(LR))
            isum[k, s] += w * real(I)
            wsum[k, s] += w
        end
    end

    ψ  = fill(NaN, nc, nspw)
    σψ = fill(NaN, nc, nspw)
    fp = fill(NaN, nc, nspw)
    gains = fill(complex(NaN, NaN), 2, nc, nspw, length(ants), 1)
    ok    = fill(false, 2, nc, nspw, length(ants), 1)
    for s in 1:nspw, k in 1:nc
        isum[k, s] > 0 && abs(zsum[k, s]) > 0 || continue
        ψ[k, s]  = rem(2 * χ0 - angle(zsum[k, s]), 2π, RoundNearest)
        σψ[k, s] = 0.5 * sqrt(wsum[k, s]) / abs(zsum[k, s])
        fp[k, s] = abs(zsum[k, s]) / isum[k, s]
        for a in eachindex(ants)
            gains[1, k, s, a, 1] = cis(-ψ[k, s] / 2)
            gains[2, k, s, a, 1] = cis(ψ[k, s] / 2)
            ok[1, k, s, a, 1] = ok[2, k, s, a, 1] = true
        end
    end

    lo, hi = extrema(v.time_ns)
    (table = GainTable(:X, ants, copy(v.spw_index), [lo + (hi - lo) ÷ 2], gains, ok),
     angle = ψ, sigma = σψ, fracpol = fp, evpa = χ0)
end

function _fit_phase(ν::Vector{Float64}, p::Vector{Float64}, w::Vector{Float64};
                    oversample::Int=8, delay::Bool=true,
                    tau0::Union{Nothing,Float64}=nothing)
    n = length(ν)
    n == 0 && return (psi0 = NaN, tau = NaN, ref_freq = NaN, resid = NaN, chi2 = NaN,
                      n = 0, npar = 0)
    W  = sum(w)
    ν0 = W > 0 ? sum(w .* ν) / W : mean(ν)
    dν = ν .- ν0
    fitτ = delay && tau0 === nothing && n >= 3
    τ̂ = tau0 === nothing ? 0.0 : tau0
    if fitτ
        u  = sort(unique(ν))
        Δν = length(u) > 1 ? minimum(diff(u)) : 0.0
        span = maximum(ν) - minimum(ν)
        if Δν > 0 && span > 0
            τmax = 1 / (2Δν)
            nτ   = max(64, ceil(Int, oversample * 2 * τmax * span) + 1)
            best = -1.0
            for k in 0:nτ-1
                τ = -τmax + 2 * τmax * k / (nτ - 1)
                a = abs(sum(w[j] * cis(p[j] - 2π * τ * dν[j]) for j in eachindex(p)))
                a > best && ((best, τ̂) = (a, τ))
            end
        else
            fitτ = false
        end
    end

    q  = [p[j] - 2π * τ̂ * dν[j] for j in eachindex(p)]
    ψc = angle(sum(w[j] * cis(q[j]) for j in eachindex(q)))
    r  = [rem(q[j] - ψc, 2π, RoundNearest) for j in eachindex(q)]
    Sx = sum(w .* dν .^ 2)
    b  = (fitτ && Sx > 0) ? sum(w .* r .* dν) / Sx : 0.0
    ψ0 = ψc + (W > 0 ? sum(w .* r) / W : mean(r))
    τ  = τ̂ + b / (2π)
    res = [rem(p[j] - ψ0 - 2π * τ * dν[j], 2π, RoundNearest) for j in eachindex(p)]
    (psi0 = ψ0, tau = τ, ref_freq = ν0, resid = sqrt(mean(abs2, res)),
     chi2 = sum(w .* res .^ 2), n = n, npar = fitτ ? 2 : 1)
end

function _fit_shared(νs::Vector{Vector{Float64}}, ps::Vector{Vector{Float64}},
                     ws::Vector{Vector{Float64}}; oversample::Int=8)
    nw = length(νs)
    ν0 = [sum(ws[m] .* νs[m]) / sum(ws[m]) for m in 1:nw]
    dν = [νs[m] .- ν0[m] for m in 1:nw]
    offsets(τ) = [angle(sum(ws[m][j] * cis(ps[m][j] - 2π * τ * dν[m][j])
                            for j in eachindex(ps[m]))) for m in 1:nw]
    allν = reduce(vcat, νs)
    u    = sort(unique(allν))
    Δν   = length(u) > 1 ? minimum(diff(u)) : 0.0
    span = isempty(allν) ? 0.0 : maximum(allν) - minimum(allν)
    τ̂ = 0.0
    if Δν > 0 && span > 0
        τmax = 1 / (2Δν)
        nτ   = max(64, ceil(Int, oversample * 2 * τmax * span) + 1)
        best = -1.0
        for k in 0:nτ-1
            τ = -τmax + 2 * τmax * k / (nτ - 1)
            a = sum(abs(sum(ws[m][j] * cis(ps[m][j] - 2π * τ * dν[m][j])
                            for j in eachindex(ps[m]))) for m in 1:nw)
            a > best && ((best, τ̂) = (a, τ))
        end
    end
    ψ = offsets(τ̂)
    num, den = 0.0, 0.0
    for m in 1:nw, j in eachindex(ps[m])
        r = rem(ps[m][j] - 2π * τ̂ * dν[m][j] - ψ[m], 2π, RoundNearest)
        num += ws[m][j] * r * dν[m][j]
        den += ws[m][j] * dν[m][j]^2
    end
    τ = τ̂ + (den > 0 ? num / den : 0.0) / (2π)
    (tau = τ, psi0 = offsets(τ), ref_freq = ν0)
end

function crosshand_delay(x, freqs::AbstractMatrix{<:Real}; scope::Symbol=:auto,
                         oversample::Int=8, maxchi::Real=9.0, min_chan::Int=4)
    scope in (:auto, :global, :offset, :window, :none) || throw(ArgumentError(
        "scope must be :auto, :global, :offset, :window or :none, got :$scope"))
    ψ = x.angle
    size(ψ) == size(freqs) || throw(DimensionMismatch(
        "crosshand_delay needs a per-channel solve: ψ is $(size(ψ)) and freqs " *
        "$(size(freqs)). Call solve_crosshand_phase with per_channel = true."))
    nchan, nspw = size(ψ)
    σψ = hasproperty(x, :sigma) ? x.sigma : fill(NaN, nchan, nspw)

    perspw = [[c for c in 1:nchan if isfinite(ψ[c, s])] for s in 1:nspw]
    nused  = sum(length, perspw)
    nan(v) = fill(NaN, v)
    if nused < 4
        return (table = x.table, scope = :none, psi0 = NaN, tau = NaN, resid = NaN,
                chi2red = NaN, ref_freq = NaN, n = nused, sigma = NaN,
                spw_psi0 = nan(nspw), spw_tau = nan(nspw), spw_ref_freq = nan(nspw),
                spw_resid = nan(nspw), spw_n = zeros(Int, nspw),
                fits = Dict{Symbol,NamedTuple}())
    end

    ν = [Float64[freqs[c, s] for c in perspw[s]] for s in 1:nspw]
    p = [Float64[ψ[c, s] for c in perspw[s]] for s in 1:nspw]
    σ = [Float64[σψ[c, s] for c in perspw[s]] for s in 1:nspw]
    allσ  = reduce(vcat, σ)
    haveσ = !isempty(allσ) && all(e -> isfinite(e) && e > 0, allσ)
    w = [haveσ ? [1 / e^2 for e in σ[s]] : ones(length(perspw[s])) for s in 1:nspw]
    σmed = haveσ ? median(allσ) : NaN

    νall, pall, wall = reduce(vcat, ν), reduce(vcat, p), reduce(vcat, w)
    g = _fit_phase(νall, pall, wall; oversample)

    function score(s, ψ0, τ, ν0)
        r = [rem(p[s][j] - ψ0 - 2π * τ * (ν[s][j] - ν0), 2π, RoundNearest)
             for j in eachindex(perspw[s])]
        (resid = sqrt(mean(abs2, r)), chi2 = sum(w[s] .* r .^ 2))
    end

    live = [s for s in 1:nspw if !isempty(perspw[s])]
    function assemble(par, npar::Int)
        ψ0 = nan(nspw); τ = nan(nspw); ν0 = nan(nspw); rs = nan(nspw)
        χ2 = 0.0
        for s in live
            ψ0[s], τ[s], ν0[s] = par(s)
            sc = score(s, ψ0[s], τ[s], ν0[s])
            rs[s] = sc.resid
            χ2 += sc.chi2
        end
        for s in 1:nspw
            s in live || ((ψ0[s], τ[s], ν0[s]) = (g.psi0, g.tau, g.ref_freq))
        end
        (psi0 = ψ0, tau = τ, ref_freq = ν0, resid = rs, npar = npar,
         chi2red = haveσ ? χ2 / max(nused - npar, 1) : NaN,
         total = sqrt(sum(length(perspw[s]) * rs[s]^2 for s in live) / nused))
    end

    sh  = _fit_shared([ν[s] for s in live], [p[s] for s in live], [w[s] for s in live];
                      oversample)
    at  = Dict(s => k for (k, s) in enumerate(live))
    win = Dict(s => _fit_phase(ν[s], p[s], w[s]; oversample,
                               delay = length(perspw[s]) >= min_chan) for s in live)
    models = Dict{Symbol,NamedTuple}(
        :global => assemble(s -> (g.psi0, g.tau, g.ref_freq), 2),
        :offset => assemble(s -> (sh.psi0[at[s]], sh.tau, sh.ref_freq[at[s]]),
                            1 + length(live)),
        :window => assemble(s -> (win[s].psi0, win[s].tau, win[s].ref_freq),
                            sum(win[s].npar for s in live)))

    span  = maximum(νall) - minimum(νall)
    swing = abs(2π * g.tau * span)
    chosen = if scope !== :auto
        scope
    elseif haveσ
        k = findfirst(s -> isfinite(models[s].chi2red) && models[s].chi2red <= maxchi,
                      [:global, :offset, :window])
        k === nothing ? :none : (:global, :offset, :window)[k]
    else
        (isfinite(g.resid) && isfinite(swing) && swing > 3 * g.resid) ? :global : :none
    end

    fits = Dict(k => (resid = m.total, chi2red = m.chi2red, npar = m.npar)
                for (k, m) in models)
    common = (scope = chosen, psi0 = g.psi0, tau = g.tau, resid = g.resid,
              chi2red = haveσ ? g.chi2 / max(nused - 2, 1) : NaN,
              ref_freq = g.ref_freq, n = nused, sigma = σmed, fits = fits)
    if chosen === :none
        return (; table = x.table, common...,
                spw_psi0 = nan(nspw), spw_tau = nan(nspw), spw_ref_freq = nan(nspw),
                spw_resid = models[:window].resid, spw_n = length.(perspw))
    end

    m = models[chosen]
    X = x.table
    nrec, _, _, nant, _ = size(X.gains)
    gains = fill(complex(NaN, NaN), nrec, nchan, nspw, nant, 1)
    ok    = falses(nrec, nchan, nspw, nant, 1)
    for s in 1:nspw, c in 1:nchan
        ψf = m.psi0[s] + 2π * m.tau[s] * (Float64(freqs[c, s]) - m.ref_freq[s])
        isfinite(ψf) || continue
        for a in 1:nant
            gains[1, c, s, a, 1] = cis(-ψf / 2)
            gains[2, c, s, a, 1] = cis(ψf / 2)
            ok[1, c, s, a, 1] = ok[2, c, s, a, 1] = true
        end
    end
    (; table = GainTable(:X, copy(X.antennas), copy(X.spw_index), copy(X.time_ns),
                         gains, ok, copy(X.tally)), common...,
     spw_psi0 = m.psi0, spw_tau = m.tau, spw_ref_freq = m.ref_freq,
     spw_resid = m.resid, spw_n = length.(perspw))
end
