const CALIBRATOR_FILE = datapath("calibrators", "vla_calibrators.json")

struct CalibratorBand
    band    :: Symbol
    quality :: NTuple{4,Char}
    flux    :: Float64      
    uvmin   :: Float64      
    uvmax   :: Float64      
end

struct Calibrator
    name         :: String        
    j2000        :: String        
    alt          :: String        
    pos_accuracy :: Char
    ra           :: Float64       
    dec          :: Float64
    bands        :: Vector{CalibratorBand}
end

function Base.show(io::IO, c::Calibrator)
    print(io, "Calibrator(", c.name, " / ", c.j2000,
          isempty(c.alt) ? "" : " / " * c.alt, ": ",
          length(c.bands), " bands, pos ", c.pos_accuracy, ")")
end

function Base.show(io::IO, ::MIME"text/plain", c::Calibrator)
    println(io, c.name, "  ", c.j2000, isempty(c.alt) ? "" : "  " * c.alt)
    @printf(io, "  position    %.6f°, %+.6f°  (accuracy %s)\n",
            rad2deg(c.ra), rad2deg(c.dec), c.pos_accuracy)
    isempty(c.bands) && return
    println(io, "  band   ABCD    flux/Jy    uv range/kλ")
    for b in c.bands
        @printf(io, "  %-5s  %s   %7s    %s\n", b.band, String(collect(b.quality)),
                isnan(b.flux) ? "—" : @sprintf("%.2f", b.flux),
                b.uvmin == 0 && isinf(b.uvmax) ? "—" :
                @sprintf("%g–%s", b.uvmin, isinf(b.uvmax) ? "∞" : string(b.uvmax)))
    end
end

n_band(c::Calibrator) = length(c.bands)

calibrator_band(c::Calibrator, band::Symbol) =
    (i = findfirst(b -> b.band === band, c.bands); i === nothing ? nothing : c.bands[i])

const _CONFIG_SLOT = Dict(:A => 1, :B => 2, :C => 3, :D => 4)

function calibrator_quality(c::Calibrator, band::Symbol, config::Symbol)
    b = calibrator_band(c, band)
    b === nothing && return 'X'
    b.quality[_CONFIG_SLOT[config]]
end

const _CALIBRATORS = Ref{Union{Nothing,Vector{Calibrator}}}(nothing)

_jnum(x, default) = x === nothing ? default : Float64(x)

function _load_calibrators()
    j = read_data_json(CALIBRATOR_FILE)
    out = Calibrator[]
    for s in j.sources
        bands = [CalibratorBand(Symbol(b.band),
                                ntuple(i -> b.quality[i], 4),
                                _jnum(b.flux_jy, NaN),
                                _jnum(b.uvmin_kl, 0.0),
                                _jnum(b.uvmax_kl, Inf)) for b in s.bands]
        push!(out, Calibrator(String(s.name), String(s.j2000), String(s.alt),
                              only(s.pos_accuracy),
                              deg2rad(Float64(s.ra_deg)), deg2rad(Float64(s.dec_deg)),
                              bands))
    end
    out
end

function vla_calibrators()
    _CALIBRATORS[] === nothing && (_CALIBRATORS[] = _load_calibrators())
    _CALIBRATORS[]::Vector{Calibrator}
end

function calibrator(name::AbstractString)
    key = uppercase(replace(String(name), " " => ""))
    for c in vla_calibrators()
        (uppercase(c.name) == key || uppercase(c.j2000) == key) && return c
        isempty(c.alt) && continue
        any(a -> uppercase(replace(a, " " => "")) == key, split(c.alt, ',')) && return c
    end
    error("no VLA calibrator called \"$name\"; try the list name (\"1331+305\"), " *
          "the J2000 name (\"J1331+3030\") or the alternate name (\"3C286\")")
end

function angular_separation(ra1::Real, dec1::Real, ra2::Real, dec2::Real)
    sd, sr = sin((dec2 - dec1) / 2), sin((ra2 - ra1) / 2)
    2 * asin(min(1.0, sqrt(sd^2 + cos(dec1) * cos(dec2) * sr^2)))
end

angular_separation(c::Calibrator, ra::Real, dec::Real) =
    angular_separation(c.ra, c.dec, ra, dec)

function find_calibrators(ra::Real, dec::Real;
                          band::Symbol=:L, config::Symbol=:C,
                          maxsep::Real=deg2rad(10), minflux::Real=0.2,
                          quality::AbstractString="PS",
                          pos_accuracy::AbstractString="ABC",
                          limit::Integer=10)
    haskey(_CONFIG_SLOT, config) || error("VLA configuration must be :A, :B, :C or :D")
    slot = _CONFIG_SLOT[config]
    out = Tuple{Calibrator,Float64}[]
    for c in vla_calibrators()
        c.pos_accuracy in pos_accuracy || continue
        b = calibrator_band(c, band)
        b === nothing && continue
        b.quality[slot] in quality || continue
        (isnan(b.flux) || b.flux < minflux) && continue
        sep = angular_separation(c, ra, dec)
        sep <= maxsep && push!(out, (c, sep))
    end
    sort!(out; by=last)
    out[1:min(limit, end)]
end

function nearest_calibrator(ra::Real, dec::Real; kwargs...)
    hits = find_calibrators(ra, dec; limit=1, kwargs...)
    isempty(hits) && error(
        "no VLA calibrator matches within the search; loosen `maxsep`, `minflux` or " *
        "`quality` (adding 'W' allows phase-only calibrators)")
    first(first(hits))
end


calibrator_field(c::Calibrator; code::AbstractString="") =
    FieldSpec(isempty(c.alt) ? c.j2000 : first(split(c.alt, ',')), c.ra, c.dec,
              String(code))

const FLUX_CALIBRATORS = ["3C286", "3C48", "3C147", "3C138"]

const POLARISATION_ANGLE_CALIBRATORS = ["3C286", "3C138"]

const UNPOLARISED_CALIBRATORS = ["3C84", "OQ208", "J2355+4950"]

is_flux_calibrator(c::Calibrator) =
    !isnan(perley_butler_flux(isempty(c.alt) ? c.name : c.alt, 1.5))

is_flux_calibrator(name::AbstractString) = is_flux_calibrator(calibrator(name))
