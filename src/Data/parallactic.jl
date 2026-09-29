const WGS84_A = 6_378_137.0             # semi-major axis, metres
const WGS84_F = 1 / 298.257223563       # flattening

function geodetic(xyz::AbstractVector{<:Real})
    x, y, z = xyz[1], xyz[2], xyz[3]
    b   = WGS84_A * (1 - WGS84_F)
    e2  = WGS84_F * (2 - WGS84_F)
    ep2 = (WGS84_A^2 - b^2) / b^2
    p   = hypot(x, y)
    θ   = atan(z * WGS84_A, p * b)
    lat = atan(z + ep2 * b * sin(θ)^3, p - e2 * WGS84_A * cos(θ)^3)
    lon = atan(y, x)
    N   = WGS84_A / sqrt(1 - e2 * sin(lat)^2)
    lat, lon, p / cos(lat) - N
end

function geodetic_up(xyz::AbstractVector{<:Real})
    φ, λ, _ = geodetic(xyz)
    sφ, cφ = sincos(φ)
    sλ, cλ = sincos(λ)
    SVector(cφ * cλ, cφ * sλ, sφ)
end

function parallactic_angle(jd_utc::Real, pos_itrf::AbstractVector{<:Real},
                           ra::Real, dec::Real; dut1::Real=0.0, eop=nothing)
    ŝ = uvw_basis(ra, dec)[3]
    ẑ = itrf_to_j2000(jd_utc; dut1, eop) * geodetic_up(pos_itrf)
    _chi(ŝ, _pole_perp(ŝ), ẑ)
end

parallactic_angle(lat::Real, ha::Real, dec::Real) =
    atan(sin(ha) * cos(lat), sin(lat) * cos(dec) - cos(lat) * sin(dec) * cos(ha))

function _pole_perp(ŝ::SVector{3,Float64})
    n̂ = SVector(0.0, 0.0, 1.0)
    normalize(n̂ - (n̂ ⋅ ŝ) * ŝ)
end

function _chi(ŝ::SVector{3,Float64}, p̂::SVector{3,Float64}, ẑ::SVector{3,Float64})
    q̂ = normalize(ẑ - (ẑ ⋅ ŝ) * ŝ)
    -atan((ŝ × p̂) ⋅ q̂, p̂ ⋅ q̂)
end

function parallactic_angles(v::VisibilityDataset; dut1::Real=0.0, eop=nothing)
    nant, nt = length(v.antenna_ids), n_time(v)
    χ  = Matrix{Float64}(undef, nant, nt)
    ŝ  = uvw_basis(v.ra, v.dec)[3]
    p̂  = _pole_perp(ŝ)
    up = [geodetic_up(view(v.antenna_pos, :, k)) for k in 1:nant]
    Threads.@threads for t in 1:nt
        R = itrf_to_j2000(v.jd_utc[t]; dut1, eop)
        for k in 1:nant
            χ[k, t] = _chi(ŝ, p̂, R * up[k])
        end
    end
    χ
end

function feed_angles(v::VisibilityDataset; dut1::Real=0.0, eop=nothing)
    χ = v.mount === :equatorial ?
        zeros(Float64, length(v.antenna_ids), n_time(v)) :
        parallactic_angles(v; dut1, eop)
    for k in axes(χ, 1)
        χ[k, :] .+= v.receptor_angle[1, k]
    end
    χ
end

function mount_kind(telescope)
    name = uppercase(string(telescope === nothing ? "" : telescope))
    for t in ("EVLA", "VLA", "ALMA", "ATCA", "MEERKAT", "ASKAP", "GMRT", "LOFAR",
              "VLBA", "NOEMA", "SMA")
        occursin(t, name) && return :altaz
    end
    occursin("WSRT", name) && return :equatorial
    isempty(name) || @warn "Unknown telescope $name; assuming an alt-az mount"
    :altaz
end

function parallactic_coverage(v::VisibilityDataset; dut1::Real=0.0, eop=nothing)
    χ = parallactic_angles(v; dut1, eop)
    nt = size(χ, 2)
    nt == 0 && return (NaN, NaN, NaN)
    m = [mean(view(χ, :, t)) for t in 1:nt]
    for t in 2:nt                    # unwrap: a track may run through ±π
        m[t] = m[t-1] + rem(m[t] - m[t-1], 2π, RoundNearest)
    end
    lo, hi = extrema(m)
    (lo, hi, hi - lo)
end
