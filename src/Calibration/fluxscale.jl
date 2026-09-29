const PERLEY_BUTLER_2017 = Dict{String,Vector{Float64}}(
    "3C48"  => [1.3253, -0.7553, -0.1914, 0.0498],
    "3C123" => [1.8017, -0.7884, -0.1035, -0.0248, 0.0090],
    "3C138" => [1.0088, -0.4981, -0.1552, -0.0102, 0.0223],
    "3C147" => [1.4516, -0.6961, -0.2007, 0.0640, -0.0464, 0.0289],
    "3C196" => [1.2872, -0.8530, -0.1534, -0.0200, 0.0201],
    "3C286" => [1.2481, -0.4507, -0.1798, 0.0357],
    "3C295" => [1.4701, -0.7658, -0.2780, -0.0347, 0.0399],
)

function setjy_flux(name::AbstractString, freq_ghz::Real)
    for (cal, a) in PERLEY_BUTLER_2017
        occursin(cal, name) || continue
        lf = log10(freq_ghz)
        return exp10(sum(a[i] * lf^(i - 1) for i in eachindex(a)))
    end
    NaN
end

function setjy_model(v::VisibilityDataset)
    S = [setjy_flux(v.field_name, f / 1e9) for f in v.freqs]
    if any(isnan, S)
        @warn "Field $(v.field_name) is not a standard flux calibrator; using a unit model"
        return ones(size(v.freqs))
    end
    S
end

function median_se(x::AbstractVector{<:Real})
    n = length(x)
    n < 2 && return NaN
    m = median(x)
    1.2533 * 1.4826 * median(abs.(x .- m)) / sqrt(n)
end

function spectral_fit(ν::AbstractVector{<:Real}, S::AbstractVector{<:Real},
                      σ::AbstractVector{<:Real})
    good = [k for k in eachindex(S) if isfinite(S[k]) && S[k] > 0 && isfinite(ν[k]) &&
                                       ν[k] > 0]
    isempty(good) && return (S0 = NaN, alpha = NaN, S0_err = NaN, alpha_err = NaN,
                             ref_freq = NaN, chi2red = NaN, n = 0)
    x = log.(Float64.(ν[good]))
    y = log.(Float64.(S[good]))
    e = [isfinite(σ[k]) && σ[k] > 0 ? σ[k] / S[k] : NaN for k in good]
    all(isnan, e) && (e = ones(length(good)))
    w = [isfinite(v) && v > 0 ? 1 / v^2 : 0.0 for v in e]
    sum(w) > 0 || (w = ones(length(good)))

    x0 = sum(w .* x) / sum(w)                 
    ν0 = exp(x0)
    if length(good) < 2
        S0 = exp(sum(w .* y) / sum(w))
        return (S0 = S0, alpha = NaN, S0_err = S0 * (isnan(e[1]) ? NaN : e[1]),
                alpha_err = NaN, ref_freq = ν0, chi2red = NaN, n = length(good))
    end

    dx  = x .- x0
    Sw  = sum(w)
    Sxx = sum(w .* dx .^ 2)
    a   = sum(w .* y) / Sw                    
    b   = Sxx > 0 ? sum(w .* dx .* y) / Sxx : 0.0
    r   = y .- (a .+ b .* dx)
    dof = max(length(good) - 2, 1)
    χ2  = sum(w .* r .^ 2) / dof
    scale = length(good) > 2 ? sqrt(max(χ2, 1.0)) : 1.0
    S0  = exp(a)
    (S0 = S0, alpha = Sxx > 0 ? b : NaN,
     S0_err = S0 * scale / sqrt(Sw),
     alpha_err = Sxx > 0 ? scale / sqrt(Sxx) : NaN,
     ref_freq = ν0, chi2red = χ2, n = length(good))
end

function fluxscale(G_sec::GainTable, G_prim::GainTable;
                   freqs::Union{Nothing,AbstractVector{<:Real}}=nothing)
    nrec, _, nspw, nant, ntime = size(G_sec.gains)
    ant_p = Dict(a => k for (k, a) in enumerate(G_prim.antennas))
    spw_p = Dict(s => k for (k, s) in enumerate(G_prim.spw_index))

    flux = fill(NaN, nrec, nspw)
    err  = fill(NaN, nrec, nspw)
    for s in 1:nspw, r in 1:nrec
        sp = get(spw_p, G_sec.spw_index[s], 0)
        sp == 0 && continue
        ratios = Float64[]
        for a in 1:nant
            ap = get(ant_p, G_sec.antennas[a], 0)
            ap == 0 && continue
            gp = [abs(G_prim.gains[r, 1, sp, ap, t]) for t in 1:length(G_prim.time_ns)
                  if G_prim.ok[r, 1, sp, ap, t]]
            isempty(gp) && continue
            g0 = median(gp)
            g0 > 0 || continue
            for t in 1:ntime
                G_sec.ok[r, 1, s, a, t] || continue
                push!(ratios, abs2(G_sec.gains[r, 1, s, a, t]) / g0^2)
            end
        end
        isempty(ratios) && continue
        flux[r, s] = median(ratios)
        err[r, s]  = median_se(ratios)
    end

    gains = copy(G_sec.gains)
    ok    = copy(G_sec.ok)
    sigma = copy(G_sec.sigma)
    for s in 1:nspw, r in 1:nrec
        if isnan(flux[r, s]) || flux[r, s] <= 0
            ok[r, :, s, :, :] .= false
        else
            gains[r, :, s, :, :] ./= sqrt(flux[r, s])
            sigma[r, :, s, :, :] ./= sqrt(flux[r, s])
        end
    end

    Sspw = [mean(filter(isfinite, view(flux, :, s))) for s in 1:nspw]
    Espw = [(e = filter(isfinite, view(err, :, s));
             isempty(e) ? NaN : sqrt(sum(abs2, e)) / length(e)) for s in 1:nspw]
    fit = spectral_fit(freqs === nothing ? fill(NaN, nspw) : freqs, Sspw, Espw)

    (flux = flux, err = err, spw_flux = Sspw, spw_err = Espw,
     S0 = fit.S0, alpha = fit.alpha, S0_err = fit.S0_err, alpha_err = fit.alpha_err,
     ref_freq = fit.ref_freq, chi2red = fit.chi2red,
     table = GainTable(G_sec.kind, copy(G_sec.antennas), copy(G_sec.spw_index),
                       copy(G_sec.time_ns), gains, ok, copy(G_sec.tally), sigma))
end
