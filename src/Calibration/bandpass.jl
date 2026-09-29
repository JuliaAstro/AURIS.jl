function unwrap_phase(φ::AbstractVector{<:Real})
    out = collect(float.(φ))
    for k in 2:length(out)
        out[k] = out[k-1] + rem(out[k] - out[k-1], 2π, RoundNearest)
    end
    out
end

function running_median(y::AbstractVector{<:Real}, width::Int)
    n = length(y)
    (width <= 1 || n == 0) && return collect(float.(y))
    h = width ÷ 2
    [median(view(y, max(1, k - h):min(n, k + h))) for k in 1:n]
end

function poly_smooth(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, order::Int)
    n = length(x)
    ord = min(order, n - 1)
    ord < 1 && return collect(float.(y))
    lo, hi = extrema(x)
    t = hi > lo ? (2 .* (x .- lo) ./ (hi - lo) .- 1) : zeros(n)
    V = reduce(hcat, [t .^ k for k in 0:ord])
    V * (V \ collect(float.(y)))
end

function interp_channels(idx::Vector{Int}, y::Vector{Float64}, nchan::Int)
    out = Vector{Float64}(undef, nchan)
    for c in 1:nchan
        j = searchsortedfirst(idx, c)
        if j <= length(idx) && idx[j] == c
            out[c] = y[j]
        elseif j == 1
            out[c] = y[1]
        elseif j > length(idx)
            out[c] = y[end]
        else
            w = (c - idx[j-1]) / (idx[j] - idx[j-1])
            out[c] = y[j-1] + w * (y[j] - y[j-1])
        end
    end
    out
end

function predicted_error(idx::Vector{Int}, c::Int, d::Int, e1::Float64,
                         σ0::Float64, flat::Bool)
    lo, hi = findlast(<(c), idx), findfirst(>(c), idx)
    if lo === nothing || hi === nothing
        return flat ? σ0 : e1 * d^2
    end
    a, b = c - idx[lo], idx[hi] - c
    flat || return e1 * a * b
    w = a / (a + b)
    σ0 * sqrt((1 - w)^2 + w^2)
end

function smooth_bandpass(B::GainTable; method::Symbol=:none, width::Int=5,
                         order::Int=3, fill_gaps::Bool=true, max_gap::Int=4,
                         max_fill_err::Real=0.1, nsigma::Real=0.0,
                         extrapolate::Bool=false, min_valid::Int=6)
    B.kind === :B ||
        throw(ArgumentError("smooth_bandpass: expected a :B table, got :$(B.kind)"))
    method in (:median, :poly, :none) ||
        throw(ArgumentError("method must be :median, :poly or :none, got :$method"))
    nrec, nchan, nspw, nant, nt = size(B.gains)
    nt == 1 || throw(ArgumentError(
        "smooth_bandpass: a :B table has one time slot; this one has $nt"))

    gains = fill(complex(NaN, NaN), size(B.gains))
    ok    = falses(size(B.ok))
    resid = fill(NaN, nrec, nspw, nant)
    ferr  = fill(NaN, nrec, nspw, nant)
    fsig  = fill(NaN, size(B.gains))
    nfill, nrefused = 0, 0

    for a in 1:nant, s in 1:nspw, r in 1:nrec
        idx = [c for c in 1:nchan if B.ok[r, c, s, a, 1] &&
                                     isfinite(abs(B.gains[r, c, s, a, 1]))]
        length(idx) >= min_valid || continue
        amp = [abs(B.gains[r, c, s, a, 1]) for c in idx]
        pha = unwrap_phase([angle(B.gains[r, c, s, a, 1]) for c in idx])

        sa, sp = if method === :median
            running_median(amp, width), running_median(pha, width)
        elseif method === :poly
            poly_smooth(idx, amp, order), poly_smooth(idx, pha, order)
        else
            amp, pha
        end

        resid[r, s, a] = sqrt(mean(abs2, [sa[k] * cis(sp[k]) - amp[k] * cis(pha[k])
                                          for k in eachindex(idx)]))

        loo = Float64[]
        for k in 2:length(idx)-1
            ga, gb = idx[k] - idx[k-1], idx[k+1] - idx[k]
            f  = ga / (ga + gb)
            pa = amp[k-1] + f * (amp[k+1] - amp[k-1])
            pp = pha[k-1] + f * (pha[k+1] - pha[k-1])
            push!(loo, abs(pa * cis(pp) - amp[k] * cis(pha[k])) / (ga * gb))
        end
        scale = median(amp)
        e1 = isempty(loo) ? NaN : median(loo)
        measured = isfinite(e1) && scale > 0
        measured && (ferr[r, s, a] = e1 / scale)
        gated = measured && isfinite(max_fill_err)
        σs = [B.sigma[r, c, s, a, 1] for c in idx if isfinite(B.sigma[r, c, s, a, 1])]
        σ0 = isempty(σs) ? NaN : median(σs)
        flat = nsigma > 0 && isfinite(σ0) && σ0 > 0 && e1 <= nsigma * σ0

        A = interp_channels(idx, sa, nchan)
        Φ = interp_channels(idx, sp, nchan)
        for c in 1:nchan
            keep = if B.ok[r, c, s, a, 1]
                true
            elseif !fill_gaps
                false
            elseif !extrapolate && !(idx[1] <= c <= idx[end])
                false
            else
                d = minimum(abs(c - i) for i in idx)
                if d > max_gap
                    false
                elseif !gated
                    true
                else
                    pass = predicted_error(idx, c, d, e1, σ0, flat) <=
                           max_fill_err * scale
                    pass || (nrefused += 1)
                    pass
                end
            end
            keep || continue
            if B.ok[r, c, s, a, 1]
                fsig[r, c, s, a, 1] = B.sigma[r, c, s, a, 1]
            else
                nfill += 1
                measured && (fsig[r, c, s, a, 1] = predicted_error(
                    idx, c, minimum(abs(c - i) for i in idx), e1, σ0, flat))
            end
            gains[r, c, s, a, 1] = A[c] * cis(Φ[c])
            ok[r, c, s, a, 1] = true
        end
    end
    (table = GainTable(:B, copy(B.antennas), copy(B.spw_index), copy(B.time_ns),
                       gains, ok, copy(B.tally), fsig),
     resid = resid, fill_err = ferr, nfill = nfill, nrefused = nrefused)
end
