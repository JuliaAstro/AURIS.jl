function chisq(v::VisibilityDataset, model; products::Symbol=:parallel, nparam::Int=0,
               maxsamples::Int=1_000_000)
    products in (:parallel, :all) ||
        throw(ArgumentError("products must be :parallel or :all, got :$products"))
    npol  = Data.n_pol(v)
    prods = products === :parallel ? parallel_products(npol) : collect(1:npol)
    par   = Set(parallel_products(npol))

    nchan, nspw = Data.n_chan(v), Data.n_spw(v)
    nbl, nt = Data.n_baseline(v), Data.n_time(v)
    isarr = model isa AbstractArray && ndims(model) == 4
    if isarr
        size(model) == (nchan, nspw, nbl, nt) || throw(DimensionMismatch(
            "model visibilities must be (chan, spw, baseline, time) = " *
            "$((nchan, nspw, nbl, nt)); got $(size(model))"))
    end

    nprod  = length(prods)
    stride = max(1, cld(nchan * nspw * nbl * nt * nprod, max(maxsamples, 1)))
    pool   = Float64[]
    sizehint!(pool, min(maxsamples, nchan * nspw * nbl * nt * nprod))

    chi2, n = 0.0, 0
    for t in 1:nt, bl in 1:nbl, s in 1:nspw
        w = Float64(v.weights[s, bl, t])
        w > 0 || continue
        for c in 1:nchan, p in prods
            v.flags[p, c, s, bl, t] && continue
            m = isarr ? ComplexF64(model[c, s, bl, t]) :
                p in par ? ComplexF64(model_at(model, c, s)) : zero(ComplexF64)
            r = ComplexF64(v.vis[p, c, s, bl, t]) - m
            isfinite(real(r)) && isfinite(imag(r)) || continue
            q = w * abs2(r)
            chi2 += q
            n += 1
            n % stride == 0 && push!(pool, q)
        end
    end
    ndof = max(2 * n - nparam, 1)
    (red = 2 * chi2 / ndof, robust = isempty(pool) ? NaN : median(pool) / log(2),
     chi2 = chi2, nsamp = n, ndof = ndof)
end

function baseline_lookup(v::VisibilityDataset)
    ants = sort(unique(vcat(v.antenna1, v.antenna2)))
    slot = Dict(a => k for (k, a) in enumerate(ants))
    idx  = Dict{Tuple{Int,Int},Int}()
    for bl in eachindex(v.antenna1)
        i, j = slot[v.antenna1[bl]], slot[v.antenna2[bl]]
        i == j && continue
        idx[i < j ? (i, j) : (j, i)] = i < j ? bl : -bl
    end
    ants, idx
end

@inline function signed_vis(v::VisibilityDataset, b::Int, p::Int, c::Int, s::Int, t::Int)
    b == 0 && return complex(NaN, NaN)
    bl = abs(b)
    (Float64(v.weights[s, bl, t]) > 0 && !v.flags[p, c, s, bl, t]) ||
        return complex(NaN, NaN)
    z = ComplexF64(v.vis[p, c, s, bl, t])
    b > 0 ? z : conj(z)
end

function triangles(v::VisibilityDataset; refant::Int=0, which::Symbol=:independent)
    which in (:independent, :all) ||
        throw(ArgumentError("which must be :independent or :all, got :$which"))
    ants, _ = baseline_lookup(v)
    n = length(ants)
    which === :all &&
        return [(i, j, k) for i in 1:n-2 for j in i+1:n-1 for k in j+1:n]
    r = refant == 0 ? 1 : something(findfirst(==(refant), ants), 1)
    out = NTuple{3,Int}[]
    for a in 1:n, b in a+1:n
        (a == r || b == r) && continue
        push!(out, Tuple(sort([r, a, b])))
    end
    out
end

function closure_phase(v::VisibilityDataset; product::Int=1, refant::Int=0,
                       which::Symbol=:independent,
                       tri::Union{Nothing,AbstractVector}=nothing)
    ants, idx = baseline_lookup(v)
    1 <= product <= Data.n_pol(v) ||
        throw(ArgumentError("product $product out of range for $(Data.n_pol(v)) products"))
    if !(product in parallel_products(Data.n_pol(v))) && any(<(0), values(idx))
        error("closure_phase: this dataset stores some baselines reversed, and " *
              "conjugating a cross hand also swaps RL and LR. Use a parallel hand.")
    end
    ts = tri === nothing ? triangles(v; refant, which) : collect(tri)
    bs = [(get(idx, (i, j), 0), get(idx, (j, k), 0), get(idx, (i, k), 0))
          for (i, j, k) in ts]
    nchan, nspw, nt = Data.n_chan(v), Data.n_spw(v), Data.n_time(v)
    Φ = fill(NaN, length(ts), nchan, nspw, nt)
    Threads.@threads for q in eachindex(ts)
        bij, bjk, bik = bs[q]
        (bij == 0 || bjk == 0 || bik == 0) && continue
        for t in 1:nt, s in 1:nspw, c in 1:nchan
            a = signed_vis(v, bij, product, c, s, t)
            b = signed_vis(v, bjk, product, c, s, t)
            d = signed_vis(v, bik, product, c, s, t)
            z = a * b * conj(d)
            isfinite(real(z)) && isfinite(imag(z)) && abs(z) > 0 || continue
            Φ[q, c, s, t] = angle(z)
        end
    end
    (tri = ts, phase = Φ)
end

function quadrilaterals(v::VisibilityDataset; refant::Int=0, which::Symbol=:refant)
    which in (:refant, :all) ||
        throw(ArgumentError("which must be :refant or :all, got :$which"))
    ants, _ = baseline_lookup(v)
    n = length(ants)
    all4 = [(i, j, k, l) for i in 1:n-3 for j in i+1:n-2
                         for k in j+1:n-1 for l in k+1:n]
    which === :all && return all4
    r = refant == 0 ? 1 : something(findfirst(==(refant), ants), 1)
    filter(q -> r in q, all4)
end

function closure_amplitude(v::VisibilityDataset; product::Int=1, refant::Int=0,
                           which::Symbol=:refant,
                           quad::Union{Nothing,AbstractVector}=nothing)
    _, idx = baseline_lookup(v)
    1 <= product <= Data.n_pol(v) ||
        throw(ArgumentError("product $product out of range for $(Data.n_pol(v)) products"))
    qs = quad === nothing ? quadrilaterals(v; refant, which) : collect(quad)
    bs = [(get(idx, (i, j), 0), get(idx, (k, l), 0),
           get(idx, (i, k), 0), get(idx, (j, l), 0)) for (i, j, k, l) in qs]
    nchan, nspw, nt = Data.n_chan(v), Data.n_spw(v), Data.n_time(v)
    A = fill(NaN, length(qs), nchan, nspw, nt)
    Threads.@threads for q in eachindex(qs)
        b1, b2, b3, b4 = bs[q]
        any(==(0), (b1, b2, b3, b4)) && continue
        for t in 1:nt, s in 1:nspw, c in 1:nchan
            n1 = abs(signed_vis(v, b1, product, c, s, t))
            n2 = abs(signed_vis(v, b2, product, c, s, t))
            d1 = abs(signed_vis(v, b3, product, c, s, t))
            d2 = abs(signed_vis(v, b4, product, c, s, t))
            all(isfinite, (n1, n2, d1, d2)) && n1 > 0 && n2 > 0 && d1 > 0 && d2 > 0 ||
                continue
            A[q, c, s, t] = log(n1) + log(n2) - log(d1) - log(d2)
        end
    end
    (quad = qs, logamp = A)
end

function gain_ratio_spread(g::GainTable, truth::AbstractArray{<:Complex,5};
                           ok::Union{Nothing,AbstractArray{Bool,5}}=nothing)
    size(truth) == size(g.gains) || throw(DimensionMismatch(
        "truth must match the table's $(size(g.gains)); got $(size(truth))"))
    nrec, nchan, nspw, nant, nt = size(g.gains)
    good = ok === nothing ? g.ok : (g.ok .& ok)
    gauge = fill(complex(NaN, NaN), nrec, nchan, nspw, nt)
    acc, n, nslot = 0.0, 0, 0
    r = Vector{ComplexF64}(undef, nant)
    for t in 1:nt, s in 1:nspw, c in 1:nchan, rr in 1:nrec
        m = 0
        for a in 1:nant
            good[rr, c, s, a, t] || continue
            z = truth[rr, c, s, a, t]
            abs(z) > 0 || continue
            q = g.gains[rr, c, s, a, t] / z
            isfinite(real(q)) && isfinite(imag(q)) || continue
            m += 1; r[m] = q
        end
        m >= 2 || continue
        nslot += 1
        μ = sum(view(r, 1:m)) / m
        gauge[rr, c, s, t] = μ
        abs(μ) > 0 || continue
        for k in 1:m
            acc += abs2(r[k] / μ - 1); n += 1
        end
    end
    (rms = n > 0 ? sqrt(acc / n) : NaN, gauge = gauge, nslot = nslot, nused = n)
end

gain_ratio_spread(g::GainTable, truth::GainTable) =
    gain_ratio_spread(g, truth.gains; ok = truth.ok)
