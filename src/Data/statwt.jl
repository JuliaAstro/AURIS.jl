function statwt_groups(v::VisibilityDataset, chunks)
    nt = n_time(v)
    nt == 0 && return UnitRange{Int}[]
    chunks === :all && return [1:nt]
    if chunks === :scan
        gs = UnitRange{Int}[]
        i = 1
        for t in 2:nt
            v.scan[t] == v.scan[t-1] || (push!(gs, i:t-1); i = t)
        end
        push!(gs, i:nt)
        return gs
    end
    chunks isa Integer && chunks > 0 ||
        throw(ArgumentError("chunks must be :scan, :all or a positive integer of ns"))
    gs = UnitRange{Int}[]
    i, t0 = 1, v.time_ns[1]
    for t in 2:nt
        if v.time_ns[t] - t0 >= chunks
            push!(gs, i:t-1); i = t; t0 = v.time_ns[t]
        end
    end
    push!(gs, i:nt)
    gs
end

sigma2_from(d2::AbstractVector{Float64}) = median(d2) / (2 * log(2))

function statwt!(v::VisibilityDataset; chunks=:scan,
                 max_gap_ns::Union{Nothing,Integer}=nothing,
                 minsamples::Int=30, fallback::Bool=true)
    npol  = n_pol(v)
    prods = npol >= 2 ? (1, npol) : (1,)
    nt, nchan = n_time(v), n_chan(v)
    gap = if max_gap_ns === nothing
        nt > 1 ? round(Int64, 3 * median(diff(v.time_ns))) : typemax(Int64)
    else
        max_gap_ns <= 0 ? typemax(Int64) : Int64(max_gap_ns)
    end
    groups = statwt_groups(v, chunks)
    isempty(groups) && return v

    d2   = Float64[]
    pool = Float64[]
    σ2   = Vector{Float64}(undef, length(groups))
    for s in 1:n_spw(v), bl in 1:n_baseline(v)
        empty!(pool)
        for (k, g) in enumerate(groups)
            empty!(d2)
            for t in (first(g) + 1):last(g)
                v.time_ns[t] - v.time_ns[t-1] <= gap || continue
                for p in prods, c in 1:nchan
                    (v.flags[p, c, s, bl, t] || v.flags[p, c, s, bl, t-1]) && continue
                    δ = ComplexF64(v.vis[p, c, s, bl, t]) -
                        ComplexF64(v.vis[p, c, s, bl, t-1])
                    push!(d2, abs2(δ))
                end
            end
            append!(pool, d2)
            σ2[k] = length(d2) >= minsamples ? sigma2_from(d2) : NaN
        end
        σpool = (fallback && length(pool) >= minsamples) ? sigma2_from(pool) : NaN
        for (k, g) in enumerate(groups)
            x = isnan(σ2[k]) ? σpool : σ2[k]
            w = (isfinite(x) && x > 0) ? Float32(1 / x) : 0.0f0
            v.weights[s, bl, g] .= w
        end
    end
    v
end
