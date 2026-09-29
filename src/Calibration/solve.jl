parallel_products(npol::Int) = npol >= 2 ? [1, npol] : [1]

function solint_groups(v::VisibilityDataset, solint_ns::Integer)
    solint_ns <= 0 && return [[t] for t in 1:Data.n_time(v)]
    gs = Vector{Vector{Int}}()
    t0 = v.time_ns[1]
    for t in 1:Data.n_time(v)
        if isempty(gs) || v.time_ns[t] - t0 >= solint_ns
            push!(gs, Int[])
            t0 = v.time_ns[t]
        end
        push!(gs[end], t)
    end
    gs
end

function solve_antennas(v::VisibilityDataset)
    ants = sort(unique(vcat(v.antenna1, v.antenna2)))
    slot = Dict(a => k for (k, a) in enumerate(ants))
    i1   = [slot[a] for a in v.antenna1]
    i2   = [slot[a] for a in v.antenna2]
    ants, i1, i2
end

model_at(model::Number, c, s) = Float64(model)
model_at(model::AbstractMatrix, c, s) = Float64(model[c, s])

function gain_ok(g::Vector{ComplexF64}, snr::Vector{Float64},
                 frac::Vector{Float64};
                 minsnr::Real=3.0, amp_window::Real=10.0, minfrac::Real=0.3)
    why = fill(:absent, length(g))
    amps = [abs(x) for x in g if isfinite(abs(x)) && abs(x) > 0]
    isempty(amps) && return falses(length(g)), why
    med = median(amps)
    good = falses(length(g))
    for a in eachindex(g)
        m = abs(g[a])
        if !isfinite(m) || m == 0
            why[a] = :absent
        elseif frac[a] < minfrac
            why[a] = :low_frac
        elseif snr[a] < minsnr
            why[a] = :low_snr
        elseif !(med / amp_window < m < med * amp_window)
            why[a] = :amp_window
        else
            why[a] = :ok
            good[a] = true
        end
    end
    good, why
end


function amp_screen!(gains, ok, reason=nothing; amp_window::Real=10.0,
                     nsigma::Real=5.0, min_samples::Int=5)
    reject!(i) = begin
        ok[i] = false
        gains[i] = complex(NaN, NaN)
        reason === nothing || (reason[i] = :amp_window)
    end

    nrec, nchan, nspw, nant, ntime = size(gains)
    amps = Float64[]
    for s in 1:nspw, c in 1:nchan
        empty!(amps)
        for t in 1:ntime, a in 1:nant, r in 1:nrec
            ok[r, c, s, a, t] || continue
            x = abs(gains[r, c, s, a, t])
            isfinite(x) && push!(amps, x)
        end
        isempty(amps) && continue
        med = median(amps)
        σe  = length(amps) >= min_samples ?
              1.4826 * median(abs.(amps .- med)) : 0.0
        for t in 1:ntime, a in 1:nant, r in 1:nrec
            ok[r, c, s, a, t] || continue
            x = abs(gains[r, c, s, a, t])
            bad = !(isfinite(x) && med / amp_window < x < med * amp_window) ||
                  (σe > 0 && abs(x - med) > nsigma * σe)
            bad && reject!(CartesianIndex(r, c, s, a, t))
        end
    end

    (nchan == 1 && ntime >= min_samples) || return
    buf = Float64[]
    idx = Int[]
    for a in 1:nant, s in 1:nspw, r in 1:nrec
        empty!(buf); empty!(idx)
        for t in 1:ntime
            ok[r, 1, s, a, t] || continue
            x = abs(gains[r, 1, s, a, t])
            isfinite(x) || continue
            push!(buf, x); push!(idx, t)
        end
        length(buf) >= min_samples || continue
        m  = median(buf)
        σa = 1.4826 * median(abs.(buf .- m))
        σa > 0 || continue
        for (k, t) in enumerate(idx)
            abs(buf[k] - m) > nsigma * σa && reject!(CartesianIndex(r, 1, s, a, t))
        end
    end
end

function tally_reasons(reason::AbstractArray{Symbol})
    t = Dict{Symbol,Int}(:total => length(reason))
    for r in reason
        t[r] = get(t, r, 0) + 1
    end
    t
end

function accumulate_matrix(v::VisibilityDataset, i1, i2, nant::Int,
                           p::Int, s::Int, cr, tr, model)
    Vs = zeros(ComplexF64, nant, nant)
    Ws = zeros(Float64, nant, nant)
    nused = zeros(Int, nant)
    act = fill(false, length(cr))
    nactive = 0
    for t in tr
        fill!(act, false)
        for bl in 1:Data.n_baseline(v)
            i, j = i1[bl], i2[bl]
            w = Float64(v.weights[s, bl, t])
            w > 0 || continue
            for (ci, c) in enumerate(cr)
                v.flags[p, c, s, bl, t] && continue
                m = model_at(model, c, s)
                m > 0 || continue
                wm = w * m^2
                z  = ComplexF64(v.vis[p, c, s, bl, t]) / m
                Vs[i, j] += wm * z
                Ws[i, j] += wm
                nused[i] += 1
                nused[j] += 1
                act[ci] = true
            end
        end
        nactive += count(act)
    end
    for j in 1:nant, i in 1:j-1     
        if Ws[i, j] > 0
            Vs[i, j] /= Ws[i, j]
            Vs[j, i] = conj(Vs[i, j])
            Ws[j, i] = Ws[i, j]
        end
    end
    npossible = (nant - 1) * nactive
    Vs, Ws, nused ./ max(npossible, 1)
end

function solve_bandpass(v::VisibilityDataset; refant::Int=0,
                        model::Union{Real,AbstractMatrix}=1.0,
                        minsnr::Real=15.0, amp_window::Real=10.0,
                        minfrac::Real=0.3, maxiter::Int=100, tol::Real=1e-10)
    ants, i1, i2 = solve_antennas(v)
    nant  = length(ants)
    npol  = Data.n_pol(v)
    prods = parallel_products(npol)
    nrec  = length(prods)
    nchan, nspw = Data.n_chan(v), Data.n_spw(v)
    ref   = refant == 0 ? 1 : something(findfirst(==(refant), ants), 1)

    gains = fill(complex(NaN, NaN), nrec, nchan, nspw, nant, 1)
    ok   = fill(false, nrec, nchan, nspw, nant, 1)
    sigma = fill(NaN, nrec, nchan, nspw, nant, 1)
    reason = fill(:absent, nrec, nchan, nspw, nant, 1)
    jobs = [(s, r, p, c) for s in 1:nspw for (r, p) in enumerate(prods)
                         for c in 1:nchan]
    Threads.@threads for job in jobs
        s, r, p, c = job
        Vs, Ws, frac = accumulate_matrix(v, i1, i2, nant, p, s, c:c,
                                         1:Data.n_time(v), model)
        g, conv, snr = stefcal(Vs, Ws; refant=ref, maxiter, tol)
        if !conv
            reason[r, c, s, :, 1] .= all(iszero, frac) ? :absent : :no_converge
            continue
        end
        good, why = gain_ok(g, snr, frac; minsnr, minfrac)
        for a in 1:nant
            reason[r, c, s, a, 1] = why[a]
            sigma[r, c, s, a, 1] = solution_sigma(g[a], snr[a])
            if good[a]
                gains[r, c, s, a, 1] = g[a]
                ok[r, c, s, a, 1] = true
            end
        end
    end
    amp_screen!(gains, ok, reason; amp_window)
    lo, hi = extrema(v.time_ns)
    mid = lo + (hi - lo) ÷ 2
    GainTable(:B, ants, copy(v.spw_index), [mid], gains, ok, tally_reasons(reason),
              sigma)
end

function solve_gains(v::VisibilityDataset; solint_ns::Integer=0, refant::Int=0,
                     model::Union{Real,AbstractMatrix}=1.0, mode::Symbol=:amphase,
                     minsnr::Real=15.0, amp_window::Real=3.0, minfrac::Real=0.3,
                     maxiter::Int=100, tol::Real=1e-10)
    mode in (:amphase, :phase, :amp) ||
        throw(ArgumentError("mode must be :amphase, :phase or :amp, got :$mode"))
    ants, i1, i2 = solve_antennas(v)
    nant  = length(ants)
    npol  = Data.n_pol(v)
    prods = parallel_products(npol)
    nrec  = length(prods)
    nspw  = Data.n_spw(v)
    ref   = refant == 0 ? 1 : something(findfirst(==(refant), ants), 1)

    groups = solint_groups(v, solint_ns)
    nsol  = length(groups)
    gains = fill(complex(NaN, NaN), nrec, 1, nspw, nant, nsol)
    ok    = fill(false, nrec, 1, nspw, nant, nsol)
    sigma = fill(NaN, nrec, 1, nspw, nant, nsol)
    reason = fill(:absent, nrec, 1, nspw, nant, nsol)
    tmid  = Vector{Int64}(undef, nsol)
    for (k, tr) in enumerate(groups)
        tmid[k] = v.time_ns[tr[1]] + (v.time_ns[tr[end]] - v.time_ns[tr[1]]) ÷ 2  
    end
    jobs = [(k, s, r, p) for k in 1:nsol for s in 1:nspw
                         for (r, p) in enumerate(prods)]
    Threads.@threads for job in jobs
        k, s, r, p = job
        Vs, Ws, frac = accumulate_matrix(v, i1, i2, nant, p, s,
                                         1:Data.n_chan(v), groups[k], model)
        g, conv, snr = stefcal(Vs, Ws; refant=ref, maxiter, tol)
        if !conv
            reason[r, 1, s, :, k] .= all(iszero, frac) ? :absent : :no_converge
            continue
        end
        good, why = gain_ok(g, snr, frac; minsnr, minfrac)
        for a in 1:nant
            reason[r, 1, s, a, k] = why[a]
            sigma[r, 1, s, a, k] = solution_sigma(g[a], snr[a])
            if good[a]
                gains[r, 1, s, a, k] = g[a]
                ok[r, 1, s, a, k] = true
            end
        end
    end
    amp_screen!(gains, ok, reason; amp_window)
    restrict_mode!(gains, ok, mode, sigma)
    GainTable(:G, ants, copy(v.spw_index), tmid, gains, ok, tally_reasons(reason),
              sigma)
end

function solution_sigma(g::Complex, snr::Real)
    a = abs(g)
    (isfinite(a) && snr > 0) ? a / snr : NaN
end

function restrict_mode!(gains, ok, mode::Symbol, sigma = nothing)
    mode === :amphase && return
    for i in eachindex(ok)
        ok[i] || continue
        a = abs(gains[i])
        a > 0 && isfinite(a) || continue
        gains[i] = mode === :phase ? gains[i] / a : complex(a, 0.0)
        sigma === nothing && continue
        sigma[i] = mode === :phase ? sigma[i] / a : sigma[i] / sqrt(2)
    end
end

function compose_gains(a::GainTable, b::GainTable)
    (is_diagonal(a) && is_diagonal(b)) ||
        throw(ArgumentError("compose_gains: both tables must be diagonal"))
    a.antennas == b.antennas ||
        throw(ArgumentError("compose_gains: tables have different antenna axes"))
    a.spw_index == b.spw_index ||
        throw(ArgumentError("compose_gains: tables have different spectral windows"))
    size(a.gains, 1) == size(b.gains, 1) ||
        throw(ArgumentError("compose_gains: tables have different receptor counts"))
    nca, ncb = size(a.gains, 2), size(b.gains, 2)
    (nca == ncb || nca == 1 || ncb == 1) ||
        throw(DimensionMismatch("compose_gains: incompatible channel axes $nca and $ncb"))

    rb = length(b.time_ns) == 1 ? (gains = b.gains, ok = b.ok, sigma = b.sigma) :
         interpolate_gains(b, a.time_ns)
    nc = max(nca, ncb)
    nrec, _, nspw, nant, nt = size(a.gains)
    gains = fill(complex(NaN, NaN), nrec, nc, nspw, nant, nt)
    ok    = falses(nrec, nc, nspw, nant, nt)
    sigma = fill(NaN, nrec, nc, nspw, nant, nt)
    havesig = hasproperty(rb, :sigma)
    for t in 1:nt, n in 1:nant, s in 1:nspw, c in 1:nc, r in 1:nrec
        ca, cb = nca == 1 ? 1 : c, ncb == 1 ? 1 : c
        tb = length(b.time_ns) == 1 ? 1 : t
        (a.ok[r, ca, s, n, t] && rb.ok[r, cb, s, n, tb]) || continue
        ga, gb = a.gains[r, ca, s, n, t], rb.gains[r, cb, s, n, tb]
        gains[r, c, s, n, t] = ga * gb
        ok[r, c, s, n, t] = true
        havesig || continue
        fa = a.sigma[r, ca, s, n, t] / abs(ga)
        fb = rb.sigma[r, cb, s, n, tb] / abs(gb)
        (isfinite(fa) && isfinite(fb)) || continue
        sigma[r, c, s, n, t] = abs(ga * gb) * hypot(fa, fb)
    end
    GainTable(a.kind, copy(a.antennas), copy(a.spw_index), copy(a.time_ns), gains, ok,
              merge_tallies((a, b)), sigma)
end

function accumulate_selfcal!(Vs, Ws, v::VisibilityDataset, model_vis,
                             i1, i2, p::Int, ss, tr)
    nant = size(Vs, 1)
    nused = zeros(Int, nant)
    act = fill(false, Data.n_chan(v))
    nactive = 0
    for s in ss, t in tr
        fill!(act, false)
        for bl in 1:Data.n_baseline(v)
            i, j = i1[bl], i2[bl]
            w = Float64(v.weights[s, bl, t])
            w > 0 || continue
            for c in 1:Data.n_chan(v)
                v.flags[p, c, s, bl, t] && continue
                m = ComplexF64(model_vis[c, s, bl, t])
                am2 = abs2(m)
                am2 > 0 || continue
                wm = w * am2
                Vs[i, j] += wm * (ComplexF64(v.vis[p, c, s, bl, t]) / m)
                Ws[i, j] += wm
                nused[i] += 1
                nused[j] += 1
                act[c] = true
            end
        end
        nactive += count(act)
    end
    npossible = (nant - 1) * nactive
    nused ./ max(npossible, 1)
end

function solve_selfcal(v::VisibilityDataset, model_vis::AbstractArray{<:Complex,4};
                       mode::Symbol=:phase, solint_ns::Integer=0, refant::Int=0,
                       minsnr::Real=3.0, combine_spw::Bool=false,
                       amp_window::Real=3.0, minfrac::Real=0.3,
                       maxiter::Int=100, tol::Real=1e-10)
    mode in (:phase, :amphase) ||
        throw(ArgumentError("mode must be :phase or :amphase"))
    size(model_vis) == (Data.n_chan(v), Data.n_spw(v), Data.n_baseline(v),
                        Data.n_time(v)) ||
        throw(DimensionMismatch("model_vis must be (chan, spw, baseline, time)"))

    ants, i1, i2 = solve_antennas(v)
    nant  = length(ants)
    npol  = Data.n_pol(v)
    prods = parallel_products(npol)
    nrec  = length(prods)
    nspw  = Data.n_spw(v)
    ref   = refant == 0 ? 1 : something(findfirst(==(refant), ants), 1)

    groups  = solint_groups(v, solint_ns)
    spwsets = combine_spw ? [1:nspw] : [s:s for s in 1:nspw]
    nsol  = length(groups)
    gains = fill(complex(NaN, NaN), nrec, 1, nspw, nant, nsol)
    ok    = falses(nrec, 1, nspw, nant, nsol)
    sigma = fill(NaN, nrec, 1, nspw, nant, nsol)
    reason = fill(:absent, nrec, 1, nspw, nant, nsol)
    tmid  = Vector{Int64}(undef, nsol)
    Vs = Matrix{ComplexF64}(undef, nant, nant)
    Ws = Matrix{Float64}(undef, nant, nant)
    for (k, tr) in enumerate(groups)
        tmid[k] = v.time_ns[tr[1]] + (v.time_ns[tr[end]] - v.time_ns[tr[1]]) ÷ 2  
        for ss in spwsets, (r, p) in enumerate(prods)
            fill!(Vs, 0); fill!(Ws, 0)
            frac = accumulate_selfcal!(Vs, Ws, v, model_vis, i1, i2, p, ss, tr)
            for j in 1:nant, i in 1:j-1    
                if Ws[i, j] > 0
                    Vs[i, j] /= Ws[i, j]
                    Vs[j, i] = conj(Vs[i, j])
                    Ws[j, i] = Ws[i, j]
                end
            end
            g, conv, snr = stefcal(Vs, Ws; refant=ref, maxiter, tol)
            if !conv
                why0 = all(iszero, frac) ? :absent : :no_converge
                for s in ss
                    reason[r, 1, s, :, k] .= why0
                end
                continue
            end
            good, why = gain_ok(g, snr, frac; minsnr, minfrac)
            for a in 1:nant
                for s in ss
                    reason[r, 1, s, a, k] = why[a]
                    sigma[r, 1, s, a, k] = solution_sigma(g[a], snr[a])
                end
                good[a] || continue
                for s in ss
                    gains[r, 1, s, a, k] = g[a]
                    ok[r, 1, s, a, k] = true
                end
            end
        end
    end
    amp_screen!(gains, ok, reason; amp_window)
    restrict_mode!(gains, ok, mode, sigma)
    GainTable(:G, ants, copy(v.spw_index), tmid, gains, collect(ok),
              tally_reasons(reason), collect(sigma))
end