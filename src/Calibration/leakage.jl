@inline function exact_crosshands(aᵢ, cᵢ, aⱼ, cⱼ, p)
    p̄ = conj(p)
    ε = (aᵢ * p̄ + (p + aᵢ) * conj(aⱼ) + (cᵢ + p̄) * conj(cⱼ) + cᵢ * p) / 2
    den = 1 + ε
    rl  = ((1 + aᵢ * p̄) * conj(cⱼ) + p + aᵢ) / den
    lr  = ((cᵢ + p̄) + (cᵢ * p + 1) * conj(aⱼ)) / den
    (rl, conj(lr))
end

function solve_leakage(v::VisibilityDataset; source_pol::Bool=false, refine::Int=1,
                       min_antennas::Int=3, dut1::Real=0.0, eop=nothing)
    Data.n_pol(v) == 4 || error(
        "solve_leakage needs all four correlation products; this dataset has " *
        "$(Data.n_pol(v)). Leakage is not recoverable from parallel hands alone.")

    ants, i1, i2 = solve_antennas(v)
    nant  = length(ants)
    nchan, nspw, nbl, nt = Data.n_chan(v), Data.n_spw(v), Data.n_baseline(v),
                           Data.n_time(v)

    θ     = feed_angles(v; dut1, eop)
    aslot = Dict(a => k for (k, a) in enumerate(v.antenna_ids))
    arow  = [get(aslot, a, 0) for a in ants]
    all(>(0), arow) ||
        error("solve_leakage: the dataset has no feed geometry for some antennas")
    ph = [cis(2 * v.receptor_angle[1, arow[a]]) for a in eachindex(ants)]

    gains = fill(complex(NaN, NaN), 2, nchan, nspw, nant, 1)
    ok    = fill(false, 2, nchan, nspw, nant, 1)
    pol   = zeros(ComplexF64, nchan, nspw)
    resid = fill(NaN, nchan, nspw)
    cond  = fill(NaN, nchan, nspw)
    coher = fill(NaN, nchan, nspw)

    jobs = [(s, c) for s in 1:nspw for c in 1:nchan]
    Threads.@threads for k in eachindex(jobs)
        s, c = jobs[k]
        rows = Tuple{Int,Int,ComplexF64,ComplexF64,ComplexF64,Float64,Bool}[]
        used = falses(nant)
        esum, wsum0 = zero(ComplexF64), 0.0
        for t in 1:nt, bl in 1:nbl
            w0 = Float64(v.weights[s, bl, t])
            w0 > 0 || continue
            any(v.flags[p, c, s, bl, t] for p in 1:4) && continue
            i, j = i1[bl], i2[bl]
            ei, ej = cis(2 * θ[arow[i], t]), cis(2 * θ[arow[j], t])
            RR = ComplexF64(v.vis[1, c, s, bl, t]); RL = ComplexF64(v.vis[2, c, s, bl, t])
            LR = ComplexF64(v.vis[3, c, s, bl, t]); LL = ComplexF64(v.vis[4, c, s, bl, t])
            I = 0.5 * (RR + LL)
            abs(I) > 0 && all(isfinite, (real(I), imag(I))) || continue
            w = w0 * abs2(I)
            push!(rows, (i, j, ei, ej, RL / I, w, true))
            push!(rows, (i, j, ei, ej, conj(LR / I), w, false))
            esum += w * (ei + ej); wsum0 += 2w
            used[i] = used[j] = true
        end

        nu = count(used)
        nu >= min_antennas || continue

        sub = cumsum(used)
        nx  = 2 * nu + (source_pol ? 1 : 0)
        cols(i, j, ei, ej, isRL) = isRL ?
            (sub[i], ei, nu + sub[j], ej) : (sub[j], ej, nu + sub[i], ei)

        N = zeros(ComplexF64, nx, nx)
        for (i, j, ei, ej, _, w, isRL) in rows
            up, cp, uq, cq = cols(i, j, ei, ej, isRL)
            idx = source_pol ? (up, uq, nx) : (up, uq)
            cf  = source_pol ? (cp, cq, one(ComplexF64)) : (cp, cq)
            for (u, cu) in zip(idx, cf), (vv, cv) in zip(idx, cf)
                N[u, vv] += w * conj(cu) * cv
            end
        end

        ĝ = zeros(ComplexF64, nx)
        for (k, a) in enumerate(findall(used))
            ĝ[k] = conj(ph[a]); ĝ[nu + k] = -conj(ph[a])
        end
        ĝ ./= norm(ĝ)
        Π = I - ĝ * ĝ'
        scale = maximum(real(N[k, k]) for k in 1:nx)
        M = Π * N * Π + scale * (ĝ * ĝ')

        dR = zeros(ComplexF64, nu)
        dL = zeros(ComplexF64, nu)
        pfit = zero(ComplexF64)
        converged = false
        for pass in 0:max(refine, 0)
            b = zeros(ComplexF64, nx)
            for (i, j, ei, ej, m, w, isRL) in rows
                up, cp, uq, cq = cols(i, j, ei, ej, isRL)
                mm = m
                if pass > 0
                    aᵢ = ei * dR[sub[i]];  aⱼ = ej * dR[sub[j]]
                    cᵢ = conj(ei) * dL[sub[i]];  cⱼ = conj(ej) * dL[sub[j]]
                    ex = exact_crosshands(aᵢ, cᵢ, aⱼ, cⱼ, pfit)
                    lin = cp * (isRL ? dR[sub[i]] : dR[sub[j]]) +
                          cq * conj(isRL ? dL[sub[j]] : dL[sub[i]]) + pfit
                    mm = m - ((isRL ? ex[1] : ex[2]) - lin)
                end
                idx = source_pol ? (up, uq, nx) : (up, uq)
                cf  = source_pol ? (cp, cq, one(ComplexF64)) : (cp, cq)
                for (u, cu) in zip(idx, cf)
                    b[u] += w * conj(cu) * mm
                end
            end
            x, κ, ntrunc = try
                pinv_solve(M, Π * b)
            catch
                break
            end
            all(isfinite, real.(x)) && all(isfinite, imag.(x)) || break
            dR .= x[1:nu]
            dL .= conj.(x[nu+1:2*nu])
            pfit = source_pol ? x[nx] : zero(ComplexF64)
            cond[c, s] = κ
            converged = true
        end
        converged || continue

        r2, wsum = 0.0, 0.0
        for (i, j, ei, ej, m, w, isRL) in rows
            aᵢ = ei * dR[sub[i]];  aⱼ = ej * dR[sub[j]]
            cᵢ = conj(ei) * dL[sub[i]];  cⱼ = conj(ej) * dL[sub[j]]
            ex = exact_crosshands(aᵢ, cᵢ, aⱼ, cⱼ, pfit)
            r2 += w * abs2(m - (isRL ? ex[1] : ex[2])); wsum += w
        end


        for a in 1:nant
            used[a] || continue
            gains[1, c, s, a, 1] = dR[sub[a]]
            gains[2, c, s, a, 1] = dL[sub[a]]
            ok[1, c, s, a, 1] = ok[2, c, s, a, 1] = true
        end
        pol[c, s] = pfit
        resid[c, s] = wsum > 0 ? sqrt(r2 / wsum) : NaN
        coher[c, s] = wsum0 > 0 ? abs(esum) / wsum0 : NaN
    end


    lo, hi = extrema(v.time_ns)
    (table = GainTable(:D, ants, copy(v.spw_index), [lo + (hi - lo) ÷ 2], gains, ok),
     source_pol = pol, resid = resid, cond = cond, coherence = coher)
end

function pinv_solve(N::AbstractMatrix{ComplexF64}, b::AbstractVector{ComplexF64};
                    rtol::Real=1e-8)
    F = eigen(Hermitian(N))
    λmax = maximum(abs, F.values)
    λmax > 0 || return (fill(complex(NaN, NaN), length(b)), Inf, length(b))
    y = F.vectors' * b
    λmin, ntrunc = λmax, 0
    for k in eachindex(y)
        λ = abs(F.values[k])
        if λ > rtol * λmax
            y[k] /= F.values[k]
            λ < λmin && (λmin = λ)
        else
            y[k] = zero(ComplexF64)
            ntrunc += 1
        end
    end
    (F.vectors * y, λmax / λmin, ntrunc)
end

function dterms(g::GainTable; chan::Union{Symbol,Int}=:mean)
    g.kind === :D || throw(ArgumentError("dterms: expected a :D table, got :$(g.kind)"))
    nrec, nchan, nspw, nant, _ = size(g.gains)
    out = fill(complex(NaN, NaN), nrec, nant)
    for a in 1:nant, r in 1:nrec
        vals = ComplexF64[]
        cs = chan === :mean ? (1:nchan) : (chan:chan)
        for s in 1:nspw, c in cs
            g.ok[r, c, s, a, 1] && push!(vals, g.gains[r, c, s, a, 1])
        end
        isempty(vals) || (out[r, a] = mean(vals))
    end
    out
end

function smooth_dterms(D::GainTable, freqs::AbstractMatrix{<:Real};
                       order::Int=0, fill_gaps::Bool=true, min_valid::Int=4)
    D.kind === :D ||
        throw(ArgumentError("smooth_dterms: expected a :D table, got :$(D.kind)"))
    nrec, nchan, nspw, nant, nt = size(D.gains)
    nt == 1 || throw(ArgumentError(
        "smooth_dterms: a :D table has one time slot; this one has $nt"))
    size(freqs) == (nchan, nspw) || throw(DimensionMismatch(
        "freqs must be (chan, spw) = $((nchan, nspw)); got $(size(freqs))"))
    order >= 0 || throw(ArgumentError("order must be non-negative"))

    gains = fill(complex(NaN, NaN), size(D.gains))
    ok    = falses(size(D.ok))
    resid = fill(NaN, nrec, nant)
    d0    = fill(complex(NaN, NaN), nrec, nant)
    slope = fill(complex(NaN, NaN), nrec, nant)
    ν0all = mean(freqs)

    for a in 1:nant, r in 1:nrec
        idx = [(c, s) for s in 1:nspw for c in 1:nchan
               if D.ok[r, c, s, a, 1] && isfinite(abs(D.gains[r, c, s, a, 1]))]
        length(idx) >= max(min_valid, order + 1) || continue
        ν = [Float64(freqs[c, s]) for (c, s) in idx]
        y = [D.gains[r, c, s, a, 1] for (c, s) in idx]
        ν0 = mean(ν)
        ord = min(order, length(idx) - 1)
        V = reduce(hcat, [ComplexF64.((ν ./ ν0 .- 1) .^ k) for k in 0:ord])
        coef = V \ y
        resid[r, a] = sqrt(mean(abs2, y .- V * coef))
        d0[r, a] = coef[1]
        slope[r, a] = ord >= 1 && abs(coef[1]) > 0 ? coef[2] / coef[1] :
                      complex(NaN, NaN)

        νlo, νhi = extrema(ν)
        for s in 1:nspw, c in 1:nchan
            f = Float64(freqs[c, s])
            keep = D.ok[r, c, s, a, 1] || (fill_gaps && νlo <= f <= νhi)
            keep || continue
            x = f / ν0 - 1
            gains[r, c, s, a, 1] = sum(coef[k+1] * x^k for k in 0:ord)
            ok[r, c, s, a, 1] = true
        end
    end
    (table = GainTable(:D, copy(D.antennas), copy(D.spw_index), copy(D.time_ns),
                       gains, ok, copy(D.tally)),
     resid = resid, d0 = d0, slope = slope, ref_freq = ν0all)
end
