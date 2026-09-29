const JD_MJD0        = 2400000.5              
const MJD0_DATETIME  = DateTime(1858, 11, 17) 
const C_LIGHT        = 299_792_458.0          

function tai_ns_to_jd_utc(t_ns::Integer)
    jd_tai = JD_MJD0 + t_ns / 86400e9
    jd_tai - get_Δat(jd_tai) / 86400
end

function utc_to_tai_ns(t::DateTime)
    ms = Dates.value(t) - Dates.value(MJD0_DATETIME)
    jd_utc = JD_MJD0 + ms / 86_400_000
    Int64(ms) * 1_000_000 + round(Int64, get_Δat(jd_utc) * 1e9)
end

function tai_ns_to_utc(t_ns::Integer)
    jd_utc = tai_ns_to_jd_utc(t_ns)
    MJD0_DATETIME + Millisecond(round(Int64, (jd_utc - JD_MJD0) * 86_400_000))
end

function uvw_basis(ra::Real, dec::Real)
    sra, cra = sincos(ra)
    sdec, cdec = sincos(dec)
    û = SVector(-sra, cra, 0.0)
    v̂ = SVector(-sdec * cra, -sdec * sra, cdec)
    ŵ = SVector(cdec * cra, cdec * sra, sdec)
    û, v̂, ŵ
end

function itrf_to_j2000(jd_utc::Real; dut1::Real=0.0, eop=nothing)
    R = eop === nothing ?
        r_ecef_to_eci(PEF(), J2000(), jd_utc + dut1 / 86400) :
        r_ecef_to_eci(ITRF(), GCRF(), jd_utc, eop)
    SMatrix{3,3,Float64}(R)
end

function uvw_matrix(jd_utc::Real, ra::Real, dec::Real; dut1::Real=0.0, eop=nothing)
    Rt = transpose(itrf_to_j2000(jd_utc; dut1, eop))
    û, v̂, ŵ = uvw_basis(ra, dec)
    u, v, w = Rt * û, Rt * v̂, Rt * ŵ
    @SMatrix [u[1] u[2] u[3]
              v[1] v[2] v[3]
              w[1] w[2] w[3]]
end

function uvw!(out::AbstractMatrix{<:AbstractFloat},
              baselines_itrf::AbstractMatrix{<:Real},
              jd_utc::Real, ra::Real, dec::Real; dut1::Real=0.0, eop=nothing)
    size(out) == size(baselines_itrf) ||
        throw(DimensionMismatch("out and baselines_itrf must both be 3×n"))
    M = uvw_matrix(jd_utc, ra, dec; dut1, eop)
    @inbounds for k in axes(baselines_itrf, 2)
        b = SVector{3,Float64}(baselines_itrf[1, k], baselines_itrf[2, k],
                               baselines_itrf[3, k])
        p = M * b
        out[1, k] = p[1]
        out[2, k] = p[2]
        out[3, k] = p[3]
    end
    out
end

const WGS84_A = 6378137.0
const WGS84_F = 1 / 298.257223563

function geodetic(xyz::AbstractVector{<:Real})
    x, y, z = xyz[1], xyz[2], xyz[3]
    b = WGS84_A * (1 - WGS84_F)
    e2 = WGS84_F * (2 - WGS84_F)
    ep2 = (WGS84_A^2 - b^2) / b^2
    p = hypot(x, y)
    θ = atan(z * WGS84_A, p * b)
    lat = atan(z + ep2 * b * sin(θ)^3, p - e2 * WGS84_A * cos(θ)^3)
    lon = atan(y, x)
    N = WGS84_A / sqrt(1 - e2 * sin(lat)^2)
    alt = p / cos(lat) - N
    lat, lon, alt
end

function local_sidereal_time(jd_utc::Real, lon::Real)
    T = (jd_utc - 2451545.0) / 36525
    gmst = 280.46061837 + 360.98564736629 * (jd_utc - 2451545.0) +
           0.000387933 * T^2 - T^3 / 38710000
    mod2pi(deg2rad(gmst) + lon)
end

function elevation(jd_utc::Real, lat::Real, lon::Real, ra::Real, dec::Real)
    ha = local_sidereal_time(jd_utc, lon) - ra
    asin(clamp(sin(lat) * sin(dec) + cos(lat) * cos(dec) * cos(ha), -1, 1))
end

parallactic_angle(lat::Real, ha::Real, dec::Real) =
    atan(sin(ha) * cos(lat), sin(lat) * cos(dec) - cos(lat) * sin(dec) * cos(ha))

parallactic_angle(jd_utc::Real, lat::Real, lon::Real, ra::Real, dec::Real) =
    parallactic_angle(lat, local_sidereal_time(jd_utc, lon) - ra, dec)

function geodetic_up(xyz::AbstractVector{<:Real})
    φ, λ, _ = geodetic(xyz)
    sφ, cφ = sincos(φ)
    sλ, cλ = sincos(λ)
    SVector(cφ * cλ, cφ * sλ, sφ)
end

function parallactic_angle(jd_utc::Real, pos_itrf::AbstractVector{<:Real},
                           ra::Real, dec::Real; dut1::Real=0.0, eop=nothing)
    ŝ = SVector(cos(dec) * cos(ra), cos(dec) * sin(ra), sin(dec))
    ẑ = itrf_to_j2000(jd_utc; dut1, eop) * geodetic_up(pos_itrf)
    n̂ = SVector(0.0, 0.0, 1.0)
    p̂ = normalize(n̂ - (n̂ ⋅ ŝ) * ŝ)          
    q̂ = normalize(ẑ - (ẑ ⋅ ŝ) * ŝ)          
    -atan((ŝ × p̂) ⋅ q̂, p̂ ⋅ q̂)               
end

const SIDEREAL_DAY_S = 86164.0905

function transit_time(lon::Real, ra::Real, date::Date)
    t = DateTime(date) + Hour(12)          
    for _ in 1:50
        Δ = rem2pi(ra - local_sidereal_time(tai_ns_to_jd_utc(utc_to_tai_ns(t)), lon),
                   RoundNearest)
        abs(Δ) < 1e-9 && break
        t += Millisecond(round(Int, Δ / (2π) * SIDEREAL_DAY_S * 1000))
    end
    t
end
