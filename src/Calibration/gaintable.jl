struct GainTable
    kind      :: Symbol # :B, :G, :P (feed rotation), :D (leakage), :X (cross-hand)
    antennas  :: Vector{Int}
    spw_index :: Vector{Int}
    time_ns   :: Vector{Int64}
    gains     :: Array{ComplexF64,5}
    ok        :: Array{Bool,5}
    tally     :: Dict{Symbol,Int}
    sigma     :: Array{Float64,5}
end

GainTable(kind, antennas, spw_index, time_ns, gains, ok, tally) =
    GainTable(kind, antennas, spw_index, time_ns, gains, ok, tally,
              fill(NaN, size(gains)))
GainTable(kind, antennas, spw_index, time_ns, gains, ok) =
    GainTable(kind, antennas, spw_index, time_ns, gains, ok, Dict{Symbol,Int}())

gain_snr(g::GainTable) = [g.ok[i] && isfinite(g.sigma[i]) && g.sigma[i] > 0 ?
                          abs(g.gains[i]) / g.sigma[i] : NaN for i in CartesianIndices(g.ok)]

function snr_summary(g::GainTable)
    x = filter(isfinite, vec(gain_snr(g)))
    isempty(x) && return "snr not recorded"
    q(p) = string(round(quantile(x, p); sigdigits = 2))
    "snr " * q(0.1) * " / " * q(0.5) * " / " * q(0.9)
end

function rejection_summary(g::GainTable)
    isempty(g.tally) && return "no tally"
    tot = get(g.tally, :total, 0)
    tot > 0 || return "no solutions"
    pct(k) = string(round(100 * get(g.tally, k, 0) / tot; digits = 1), " %")
    why = [k for k in (:low_snr, :low_frac, :amp_window, :no_converge, :absent)
           if get(g.tally, k, 0) > 0]
    "kept " * pct(:ok) *
    (isempty(why) ? "" : "; " * join([string(k, " ", pct(k)) for k in why], ", "))
end

function Base.show(io::IO, g::GainTable)
    nr, nc, ns, na, nt = size(g.gains)
    print(io, "GainTable(:", g.kind, ", ", nr, " rec × ", nc, " chan × ",
          ns, " spw × ", na, " ant × ", nt, " times, ",
          round(100 * count(g.ok) / length(g.ok); digits=1), "% ok)")
end

is_diagonal(g::GainTable) = g.kind !== :D && size(g.gains, 1) <= 2

function jones(g::GainTable, ci::Int, si::Int, a::Int, ti::Int)
    x = view(g.gains, :, ci, si, a, ti)
    g.kind === :D && return SMatrix{2,2,ComplexF64}(1, x[2], x[1], 1)  
    length(x) == 4 && return SMatrix{2,2,ComplexF64}(x[1], x[2], x[3], x[4])
    SMatrix{2,2,ComplexF64}(x[1], 0, 0, length(x) == 1 ? x[1] : x[2])
end

function product_receptors(npol::Int)
    npol == 4 && return [(1, 1), (1, 2), (2, 1), (2, 2)] # RR RL LR LL
    npol == 2 && return [(1, 1), (2, 2)] # RR LL
    npol == 1 && return [(1, 1)] # RR
    error("Unsupported polarization product count: $npol")
end

function nearest_ok(g::GainTable, r::Int, ci::Int, si::Int, a::Int, t_ns::Int64)
    best, bestd = 0, typemax(Int64)
    for ti in eachindex(g.time_ns)
        g.ok[r, ci, si, a, ti] || continue
        d = abs(g.time_ns[ti] - t_ns)
        d < bestd && ((best, bestd) = (ti, d))
    end
    best
end

function time_guess(g::GainTable, t_ns::Vector{Int64})
    nt = length(g.time_ns)
    (nt == 1 || !issorted(g.time_ns)) && return fill(nt == 1 ? 1 : 0, length(t_ns))
    map(t_ns) do tm
        k = searchsortedfirst(g.time_ns, tm)
        k > nt && return nt
        k == 1 && return 1
        abs(g.time_ns[k] - tm) <= abs(tm - g.time_ns[k - 1]) ? k : k - 1
    end
end

slot_ok(g::GainTable, r, ci, si, a, guess, t_ns) =
    (guess > 0 && g.ok[r, ci, si, a, guess]) ? guess :
    nearest_ok(g, r, ci, si, a, t_ns)

all_ok(g::GainTable, ci, si, a, ti) = all(@view g.ok[:, ci, si, a, ti])

function nearest_all_ok(g::GainTable, ci::Int, si::Int, a::Int, t_ns::Int64)
    best, bestd = 0, typemax(Int64)
    for ti in eachindex(g.time_ns)
        all_ok(g, ci, si, a, ti) || continue
        d = abs(g.time_ns[ti] - t_ns)
        d < bestd && ((best, bestd) = (ti, d))
    end
    best
end

function interpolate_gains(g::GainTable, t_ns::AbstractVector{Int64};
                           max_gap_ns::Integer=0)
    nrec, nc, nspw, nant, nsol = size(g.gains)
    nt = length(t_ns)
    out = fill(complex(NaN, NaN), nrec, nc, nspw, nant, nt)
    ok  = falses(nrec, nc, nspw, nant, nt)
    sig = fill(NaN, nrec, nc, nspw, nant, nt)
    maxgap, nblocked = Int64(0), 0
    idx = Int[]
    ts  = Int64[]
    for a in 1:nant, s in 1:nspw, c in 1:nc, r in 1:nrec
        empty!(idx); empty!(ts)
        for k in 1:nsol
            g.ok[r, c, s, a, k] || continue
            isfinite(abs(g.gains[r, c, s, a, k])) || continue
            push!(idx, k); push!(ts, g.time_ns[k])
        end
        isempty(idx) && continue
        if !issorted(ts)
            p = sortperm(ts); permute!(ts, p); permute!(idx, p)
        end
        for (ti, tm) in enumerate(t_ns)
            j = searchsortedfirst(ts, tm)
            local z::ComplexF64, gap::Int64, σ::Float64
            if j <= length(ts) && ts[j] == tm
                z = g.gains[r, c, s, a, idx[j]]; gap = Int64(0)
                σ = g.sigma[r, c, s, a, idx[j]]
            elseif j == 1
                z = g.gains[r, c, s, a, idx[1]]; gap = ts[1] - tm
                σ = g.sigma[r, c, s, a, idx[1]]
            elseif j > length(ts)
                z = g.gains[r, c, s, a, idx[end]]; gap = tm - ts[end]
                σ = g.sigma[r, c, s, a, idx[end]]
            else
                g0 = g.gains[r, c, s, a, idx[j-1]]
                g1 = g.gains[r, c, s, a, idx[j]]
                t0, t1 = ts[j-1], ts[j]
                w  = (tm - t0) / (t1 - t0)
                dφ = rem(angle(g1) - angle(g0), 2π, RoundNearest)
                z  = (abs(g0) + w * (abs(g1) - abs(g0))) * cis(angle(g0) + w * dφ)
                gap = min(tm - t0, t1 - tm)
                σ = hypot((1 - w) * g.sigma[r, c, s, a, idx[j-1]],
                          w * g.sigma[r, c, s, a, idx[j]])
            end
            if max_gap_ns > 0 && gap > max_gap_ns
                nblocked += 1
                continue
            end
            gap > maxgap && (maxgap = gap)
            out[r, c, s, a, ti] = z
            ok[r, c, s, a, ti]  = true
            sig[r, c, s, a, ti] = σ
        end
    end
    (gains = out, ok = ok, sigma = sig, max_gap = maxgap, n_blocked = nblocked)
end

interpolatable(g::GainTable) =
    size(g.gains, 5) > 1 && size(g.gains, 2) == 1 && g.kind !== :P

function applycal!(v::VisibilityDataset, tables::GainTable...;
                   interp::Symbol=:linear, max_gap_ns::Integer=0)
    interp in (:linear, :nearest) ||
        throw(ArgumentError("interp must be :linear or :nearest, got :$interp"))
    for g in tables
        if !is_diagonal(g)
            applycal_coupled!(v, g)
        elseif interp === :linear && interpolatable(g)
            r = interpolate_gains(g, v.time_ns; max_gap_ns)
            applycal_diagonal!(v, GainTable(g.kind, g.antennas, g.spw_index,
                                            collect(v.time_ns), r.gains, r.ok, g.tally,
                                            r.sigma);
                               aligned = true)
        else
            applycal_diagonal!(v, g)
        end
    end
    v
end

function applycal_diagonal!(v::VisibilityDataset, g::GainTable; aligned::Bool=false)
    recs     = product_receptors(Data.n_pol(v))
    nrec_v   = maximum(maximum.(recs))
    ant_slot = Dict(a => k for (k, a) in enumerate(g.antennas))
    spw_slot = Dict(s => k for (k, s) in enumerate(g.spw_index))
    nc_sol   = size(g.gains, 2)
    nt_sol   = length(g.time_ns)
    guess    = time_guess(g, v.time_ns)
    Threads.@threads for t in 1:Data.n_time(v)
        ti1 = Vector{Int}(undef, nrec_v)
        ti2 = Vector{Int}(undef, nrec_v)
        for bl in 1:Data.n_baseline(v)
            i = get(ant_slot, v.antenna1[bl], 0)
            j = get(ant_slot, v.antenna2[bl], 0)
            for (s, sidx) in enumerate(v.spw_index)
                si = get(spw_slot, sidx, 0)
                if i == 0 || j == 0 || si == 0
                    v.flags[:, :, s, bl, t] .= true
                    continue
                end
                for r in 1:nrec_v
                    if nt_sol == 1
                        ti1[r] = ti2[r] = 1
                    elseif aligned
                        ti1[r] = ti2[r] = t
                    else
                        ti1[r] = slot_ok(g, r, 1, si, i, guess[t], v.time_ns[t])
                        ti2[r] = slot_ok(g, r, 1, si, j, guess[t], v.time_ns[t])
                    end
                end
                wsum, wn = 0.0, 0
                for c in 1:Data.n_chan(v)
                    ci = nc_sol == 1 ? 1 : c
                    for (p, (ri, rj)) in enumerate(recs)
                        ta, tb = ti1[ri], ti2[rj]
                        if ta == 0 || tb == 0 ||
                           !(g.ok[ri, ci, si, i, ta] && g.ok[rj, ci, si, j, tb])
                            v.flags[p, c, s, bl, t] = true
                            continue
                        end
                        gg = g.gains[ri, ci, si, i, ta] *
                             conj(g.gains[rj, ci, si, j, tb])
                        z = ComplexF64(v.vis[p, c, s, bl, t]) / gg
                        zs = convert(eltype(v.vis), z)
                        if isfinite(real(zs)) && isfinite(imag(zs))
                            v.vis[p, c, s, bl, t] = zs
                        else
                            v.flags[p, c, s, bl, t] = true
                        end
                        if ri == rj
                            wsum += abs2(gg); wn += 1
                        end
                    end
                end
                wn > 0 && (v.weights[s, bl, t] *= Float32(wsum / wn))
            end
        end
    end
    v
end

function applycal_coupled!(v::VisibilityDataset, g::GainTable)
    Data.n_pol(v) == 4 || error(
        "applycal!: a :$(g.kind) table couples the polarisation hands, so it needs " *
        "all four correlation products; this dataset has $(Data.n_pol(v)). " *
        "Dual-polarisation data cannot be leakage-corrected at all — the information " *
        "is not there.")
    ant_slot = Dict(a => k for (k, a) in enumerate(g.antennas))
    spw_slot = Dict(s => k for (k, s) in enumerate(g.spw_index))
    nc_sol   = size(g.gains, 2)
    nt_sol   = length(g.time_ns)
    guess    = time_guess(g, v.time_ns)
    Threads.@threads for t in 1:Data.n_time(v)
        for bl in 1:Data.n_baseline(v)
            i = get(ant_slot, v.antenna1[bl], 0)
            j = get(ant_slot, v.antenna2[bl], 0)
            for (s, sidx) in enumerate(v.spw_index)
                si = get(spw_slot, sidx, 0)
                if i == 0 || j == 0 || si == 0
                    v.flags[:, :, s, bl, t] .= true
                    continue
                end
                ta = nt_sol == 1 ? 1 :
                     (guess[t] > 0 && all_ok(g, 1, si, i, guess[t])) ? guess[t] :
                     nearest_all_ok(g, 1, si, i, v.time_ns[t])
                tb = nt_sol == 1 ? 1 :
                     (guess[t] > 0 && all_ok(g, 1, si, j, guess[t])) ? guess[t] :
                     nearest_all_ok(g, 1, si, j, v.time_ns[t])
                if ta == 0 || tb == 0
                    v.flags[:, :, s, bl, t] .= true
                    continue
                end
                wsum, wn = 0.0, 0
                for c in 1:Data.n_chan(v)
                    ci = nc_sol == 1 ? 1 : c
                    if !(all_ok(g, ci, si, i, ta) && all_ok(g, ci, si, j, tb))
                        v.flags[:, c, s, bl, t] .= true
                        continue
                    end
                    Ji, Jj = jones(g, ci, si, i, ta), jones(g, ci, si, j, tb)
                    V = SMatrix{2,2,ComplexF64}(v.vis[1, c, s, bl, t],
                                                v.vis[3, c, s, bl, t],
                                                v.vis[2, c, s, bl, t],
                                                v.vis[4, c, s, bl, t])
                    W = (Ji \ V) / Jj'
                    if all(isfinite, real.(W)) && all(isfinite, imag.(W))
                        v.vis[1, c, s, bl, t] = convert(eltype(v.vis), W[1, 1])
                        v.vis[2, c, s, bl, t] = convert(eltype(v.vis), W[1, 2])
                        v.vis[3, c, s, bl, t] = convert(eltype(v.vis), W[2, 1])
                        v.vis[4, c, s, bl, t] = convert(eltype(v.vis), W[2, 2])
                    else
                        v.flags[:, c, s, bl, t] .= true
                    end
                    wsum += abs(det(Ji) * det(Jj)); wn += 1
                end
                wn > 0 && (v.weights[s, bl, t] *= Float32(wsum / wn))
            end
        end
    end
    v
end

function merge_tallies(tables)
    out = Dict{Symbol,Int}()
    for t in tables, (k, n) in t.tally
        out[k] = get(out, k, 0) + n
    end
    out
end

function merge_spw(tables::GainTable...)
    isempty(tables) && error("merge_spw: no tables")
    length(tables) == 1 && return tables[1]
    t1 = tables[1]
    all(t.kind == t1.kind for t in tables) ||
        error("merge_spw: tables have different kinds")
    all(t.antennas == t1.antennas for t in tables) ||
        error("merge_spw: tables have different antenna axes")
    nrec, nchan = size(t1.gains, 1), size(t1.gains, 2)
    all(size(t.gains)[1:2] == (nrec, nchan) for t in tables) ||
        error("merge_spw: tables have different receptor/channel axes")
    spw_index = reduce(vcat, [t.spw_index for t in tables])
    allunique(spw_index) || error("merge_spw: spw sets overlap")

    if t1.kind in (:B, :D)
        all(t -> length(t.time_ns) == 1, tables) ||
            error("merge_spw: :$(t1.kind) tables must have a single time slot")
        return GainTable(t1.kind, copy(t1.antennas), spw_index,
                         [round(Int64, mean(only(t.time_ns) for t in tables))],
                         cat((t.gains for t in tables)...; dims = 3),
                         cat((t.ok    for t in tables)...; dims = 3),
                         merge_tallies(tables),
                         cat((t.sigma for t in tables)...; dims = 3))
    end

    time_ns = sort!(unique!(reduce(vcat, [t.time_ns for t in tables])))
    tslot   = Dict(tm => k for (k, tm) in enumerate(time_ns))
    gains   = zeros(ComplexF64, nrec, nchan, length(spw_index),
                    length(t1.antennas), length(time_ns))
    ok      = fill(false, size(gains))
    sigma   = fill(NaN, size(gains))
    s0 = 0
    for t in tables
        ss = s0 .+ (1:length(t.spw_index))
        for (k, tm) in enumerate(t.time_ns)
            gains[:, :, ss, :, tslot[tm]] = t.gains[:, :, :, :, k]
            ok[:, :, ss, :, tslot[tm]]    = t.ok[:, :, :, :, k]
            sigma[:, :, ss, :, tslot[tm]] = t.sigma[:, :, :, :, k]
        end
        s0 += length(t.spw_index)
    end
    GainTable(t1.kind, copy(t1.antennas), spw_index, time_ns, gains, ok,
              merge_tallies(tables), sigma)
end