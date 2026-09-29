abstract type PrimaryBeamModel end

struct CosCubeBeam <: PrimaryBeamModel
    fwhm_1ghz::Float64
end

CosCubeBeam(; fwhm_1ghz::Real = deg2rad(45 / 60)) = CosCubeBeam(Float64(fwhm_1ghz))

# cos³(x) = ½  ⟹  x = acos(2^(-1/3))
const _COSCUBE_HALF = acos(2.0^(-1 / 3))

struct GaussianBeam <: PrimaryBeamModel
    fwhm_1ghz::Float64
end

GaussianBeam(; fwhm_1ghz::Real = deg2rad(45 / 60)) = GaussianBeam(Float64(fwhm_1ghz))

beam_fwhm(b::CosCubeBeam, ν::Real) = b.fwhm_1ghz / (ν / 1e9)
beam_fwhm(b::GaussianBeam, ν::Real) = b.fwhm_1ghz / (ν / 1e9)

function beam_power(b::CosCubeBeam, θ::Real, ν::Real)
    x = _COSCUBE_HALF * 2 * abs(θ) / beam_fwhm(b, ν)
    x >= π / 2 && return 0.0
    cos(x)^3
end

beam_power(b::GaussianBeam, θ::Real, ν::Real) =
    exp(-4 * log(2) * (abs(θ) / beam_fwhm(b, ν))^2)

beam_response(b::PrimaryBeamModel, l::Real, m::Real, ν::Real;
              l0::Real=0.0, m0::Real=0.0) =
    beam_power(b, hypot(l - l0, m - m0), ν)
