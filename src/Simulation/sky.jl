abstract type SkyComponent end

function _stokes_qu(I, Q, U, fracpol, polangle)
    fracpol === nothing && return (Float64(Q), Float64(U))
    (Q == 0 && U == 0) || error(
        "give either fracpol/polangle or Q/U for a component, not both")
    s, c = sincos(2 * polangle)
    (fracpol * I * c, fracpol * I * s)
end

struct PointSource <: SkyComponent
    ra             :: Float64
    dec            :: Float64
    I              :: Float64
    Q              :: Float64
    U              :: Float64
    V              :: Float64
    spectral_index :: Float64
    ref_freq       :: Float64
    rm             :: Float64
end

function PointSource(ra, dec; I, Q=0.0, U=0.0, V=0.0, fracpol=nothing, polangle=0.0,
                     rm=0.0, spectral_index=0.0, ref_freq=1.5e9)
    q, u = _stokes_qu(I, Q, U, fracpol, polangle)
    PointSource(ra, dec, I, q, u, V, spectral_index, ref_freq, rm)
end

struct GaussianSource <: SkyComponent
    ra             :: Float64
    dec            :: Float64
    I              :: Float64
    Q              :: Float64
    U              :: Float64
    V              :: Float64
    spectral_index :: Float64
    ref_freq       :: Float64
    rm             :: Float64
    major          :: Float64
    minor          :: Float64
    pa             :: Float64
end

function GaussianSource(ra, dec; I, major, minor, pa=0.0, Q=0.0, U=0.0, V=0.0,
                        fracpol=nothing, polangle=0.0, rm=0.0,
                        spectral_index=0.0, ref_freq=1.5e9)
    major >= minor || error("GaussianSource: major ($major) must be >= minor ($minor)")
    q, u = _stokes_qu(I, Q, U, fracpol, polangle)
    GaussianSource(ra, dec, I, q, u, V, spectral_index, ref_freq, rm, major, minor, pa)
end

struct SkyModel
    components::Vector{SkyComponent}
    name::String
end

SkyModel(c::AbstractVector{<:SkyComponent}; name::AbstractString="sky") =
    SkyModel(collect(SkyComponent, c), String(name))
SkyModel(c::SkyComponent...; name::AbstractString="sky") = SkyModel(collect(c); name)

Base.length(s::SkyModel) = length(s.components)
Base.iterate(s::SkyModel, st...) = iterate(s.components, st...)
Base.getindex(s::SkyModel, i) = s.components[i]

function stokes(c::SkyComponent, ν::Real)
    f = (ν / c.ref_freq)^c.spectral_index
    I, Q, U, V = c.I * f, c.Q * f, c.U * f, c.V * f
    if c.rm != 0
        δ = 2 * c.rm * ((C_LIGHT / ν)^2 - (C_LIGHT / c.ref_freq)^2)
        s, co = sincos(δ)
        Q, U = Q * co - U * s, Q * s + U * co
    end
    (I, Q, U, V)
end

function fractional_polarisation(c::SkyComponent, ν::Real)
    I, Q, U, _ = stokes(c, ν)
    I == 0 ? 0.0 : hypot(Q, U) / I
end

function polarisation_angle(c::SkyComponent, ν::Real)
    _, Q, U, _ = stokes(c, ν)
    0.5 * atan(U, Q)
end

function direction_cosines(c::SkyComponent, ra0::Real, dec0::Real)
    Δα = c.ra - ra0
    sΔ, cΔ = sincos(Δα)
    sd, cd = sincos(c.dec)
    sd0, cd0 = sincos(dec0)
    l = cd * sΔ
    m = sd * cd0 - cd * sd0 * cΔ
    n2 = 1 - l^2 - m^2
    n2 > 0 || error("component at ($(rad2deg(c.ra)), $(rad2deg(c.dec))) deg is more " *
                    "than 90° from the phase centre; SIN projection is undefined there")
    (l, m, sqrt(n2))
end

visibility_shape(::PointSource, ::Real, ::Real) = 1.0

const _GAUSS_FT = π^2 / (4 * log(2))

function visibility_shape(c::GaussianSource, u::Real, v::Real)
    sφ, cφ = sincos(c.pa)
    P = u * sφ + v * cφ
    Q = u * cφ - v * sφ
    exp(-_GAUSS_FT * (c.major^2 * P^2 + c.minor^2 * Q^2))
end

const PERLEY_BUTLER_FILE = datapath("calibrators", "perley_butler.json")
include_dependency(PERLEY_BUTLER_FILE)

_pb_flux_table() = Dict{String,Vector{Float64}}(
    String(k) => Float64.(v.coefficients)
    for (k, v) in read_data_json(PERLEY_BUTLER_FILE).flux_scale.sources)

_pb_pol_table() = Dict{String,NTuple{3,Vector{Float64}}}(
    String(k) => (Float64.(v.freq_ghz), Float64.(v.fracpol_percent),
                  Float64.(v.polangle_deg))
    for (k, v) in read_data_json(PERLEY_BUTLER_FILE).polarisation.sources)

const PERLEY_BUTLER_2017 = _pb_flux_table()

function perley_butler_flux(name::AbstractString, freq_ghz::Real)
    for (cal, coeffs) in PERLEY_BUTLER_2017
        if occursin(cal, uppercase(String(name)))
            x = log10(freq_ghz)
            logS = coeffs[1]
            xp = 1.0
            for k in 2:length(coeffs)
                xp *= x
                logS += coeffs[k] * xp
            end
            return 10.0^logS
        end
    end
    NaN
end

const PERLEY_BUTLER_2013_POL = _pb_pol_table()

function perley_butler_polarisation(name::AbstractString, freq_ghz::Real)
    for (cal, (νs, ps, χs)) in PERLEY_BUTLER_2013_POL
        occursin(cal, uppercase(String(name))) || continue
        x = log10(freq_ghz)
        xs = log10.(νs)
        x <= xs[1]   && return (ps[1] / 100, deg2rad(χs[1]))
        x >= xs[end] && return (ps[end] / 100, deg2rad(χs[end]))
        k = searchsortedlast(xs, x)
        w = (x - xs[k]) / (xs[k+1] - xs[k])
        return ((ps[k] + w * (ps[k+1] - ps[k])) / 100,
                deg2rad(χs[k] + w * (χs[k+1] - χs[k])))
    end
    (NaN, NaN)
end

function calibrator_component(name::AbstractString, ra::Real, dec::Real;
                              freq::Real=1.5e9, fracpol=nothing, polangle=nothing,
                              rm::Real=0.0)
    S = perley_butler_flux(name, freq / 1e9)
    isnan(S) && error("$name is not a Perley–Butler standard calibrator")
    h = 0.01
    α = (log10(perley_butler_flux(name, freq / 1e9 * 10^h)) -
         log10(perley_butler_flux(name, freq / 1e9 * 10^-h))) / (2h)

    cp, cχ = perley_butler_polarisation(name, freq / 1e9)
    p = fracpol === nothing ? (isnan(cp) ? 0.0 : cp) : Float64(fracpol)
    χ = polangle === nothing ? (isnan(cχ) ? 0.0 : cχ) : Float64(polangle)
    PointSource(ra, dec; I=S, fracpol=p, polangle=χ, rm=rm,
                spectral_index=α, ref_freq=freq)
end

function standard_skies(scn::Scenario, target_sky::SkyModel;
                        phasecal_flux=nothing, phasecal_index=nothing,
                        fracpol=nothing, polangle=nothing,
                        phasecal_fracpol::Real=0.02, phasecal_polangle::Real=deg2rad(70),
                        phasecal_rm::Real=0.0, leakagecal_flux=nothing)
    ν = mean(centre_frequency(s) for s in scn.spws)
    skies = SkyModel[]
    for (i, f) in enumerate(scn.fields)
        intents = field_intents(scn, i)
        if "CALIBRATE_POL_LEAKAGE" in intents
            S = leakagecal_flux === nothing ?
                (try catalogue_flux(f.name, scn.band) catch; NaN end) :
                Float64(leakagecal_flux)
            isnan(S) && (S = 1.0)
            push!(skies, SkyModel([PointSource(f.ra, f.dec; I=S,
                                               spectral_index=-0.5, ref_freq=ν)];
                                  name=f.name))
        elseif !isnan(perley_butler_flux(f.name, ν / 1e9))
            push!(skies, SkyModel([calibrator_component(f.name, f.ra, f.dec; freq=ν,
                                                        fracpol=fracpol,
                                                        polangle=polangle)];
                                  name=f.name))
        elseif f.code == "B" || "CALIBRATE_PHASE" in intents
            cs = try catalogue_spectrum(f.name, scn.band)
                 catch; (flux=NaN, alpha=NaN, ref_freq=ν) end
            fromlist = phasecal_flux === nothing && isfinite(cs.flux)
            S = phasecal_flux === nothing ? (isfinite(cs.flux) ? cs.flux : 1.0) :
                                            Float64(phasecal_flux)
            α = phasecal_index === nothing ? (isfinite(cs.alpha) ? cs.alpha : -0.7) :
                                             Float64(phasecal_index)
            push!(skies, SkyModel([PointSource(f.ra, f.dec; I=S,
                                               fracpol=phasecal_fracpol,
                                               polangle=phasecal_polangle,
                                               rm=phasecal_rm,
                                               spectral_index=α,
                                               ref_freq=fromlist ? cs.ref_freq : ν)];
                                  name=f.name))
        else
            push!(skies, target_sky)
        end
    end
    skies
end
