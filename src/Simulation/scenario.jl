struct SpectralWindowSpec
    name       :: String
    nchan      :: Int
    freq_start :: Float64   
    chan_step  :: Float64   
    chan_width :: Float64   
    sideband   :: String
    baseband   :: String
end

frequencies(s::SpectralWindowSpec) = s.freq_start .+ (0:s.nchan-1) .* s.chan_step
total_bandwidth(s::SpectralWindowSpec) = abs(s.chan_step) * s.nchan
centre_frequency(s::SpectralWindowSpec) = s.freq_start + 0.5 * (s.nchan - 1) * s.chan_step

struct FieldSpec
    name :: String
    ra   :: Float64
    dec  :: Float64
    code :: String
end

FieldSpec(name, ra, dec) = FieldSpec(name, ra, dec, "")

struct ScanSpec
    field    :: Int          
    intent   :: String
    start    :: DateTime     
    duration :: Float64      
end

struct ImagingGrid
    npix     :: Int
    cell     :: Float64      
    cellfrac :: Float64
end

ImagingGrid(; npix::Integer=512, cell::Real=0.0, cellfrac::Real=4) =
    ImagingGrid(Int(npix), Float64(cell), Float64(cellfrac))

struct Scenario
    name             :: String
    array            :: AntennaArray
    band             :: Symbol
    spws             :: Vector{SpectralWindowSpec}
    corrtypes        :: Vector{String}
    integration_time :: Float64     # seconds
    fields           :: Vector{FieldSpec}
    scans            :: Vector{ScanSpec}
    grid             :: ImagingGrid
    telescope        :: String
    observer         :: String
    project          :: String
end

n_spw(s::Scenario) = length(s.spws)
n_pol(s::Scenario) = length(s.corrtypes)

feed_basis(s::Scenario) =
    isempty(s.corrtypes) ? :circular :
    first(first(s.corrtypes)) in ('X', 'Y') ? :linear : :circular
n_chan(s::Scenario) = first(s.spws).nchan
n_antenna(s::Scenario) = n_antenna(s.array)
n_baseline(s::Scenario) = n_baseline(s.array)

n_integration(scn::Scenario, sc::ScanSpec) =
    max(0, floor(Int, sc.duration / scn.integration_time))

n_integration(scn::Scenario, i::Integer) = n_integration(scn, scn.scans[i])

total_integrations(scn::Scenario) = sum(sc -> n_integration(scn, sc), scn.scans; init=0)

function integration_times(scn::Scenario, sc::ScanSpec)
    t0 = utc_to_tai_ns(sc.start)
    dt = round(Int64, scn.integration_time * 1e9)
    n = n_integration(scn, sc)
    [t0 + dt ÷ 2 + (k - 1) * dt for k in 1:n]
end

function scan_midpoint(scn::Scenario, sc::ScanSpec)
    t0 = utc_to_tai_ns(sc.start)
    dt = round(Int64, scn.integration_time * 1e9)
    n = n_integration(scn, sc)
    span = n * dt
    (t0 + span ÷ 2, span)
end

scan_end(scn::Scenario, sc::ScanSpec) =
    utc_to_tai_ns(sc.start) + n_integration(scn, sc) * round(Int64, scn.integration_time * 1e9)

function observation_span(scn::Scenario)
    isempty(scn.scans) && error("scenario $(scn.name) has no scans")
    lo = minimum(utc_to_tai_ns(sc.start) for sc in scn.scans)
    hi = maximum(scan_end(scn, sc) for sc in scn.scans)
    lo, hi
end

function Base.show(io::IO, s::Scenario)
    print(io, "Scenario(", s.name, ": ", s.array.name, ", ", s.band, "-band, ",
          n_spw(s), "×", n_chan(s), " chan, ", join(s.corrtypes, "/"), ", ",
          length(s.scans), " scans, ", total_integrations(s), " integrations, ",
          human_bytes(dataset_bytes(s)), " of visibilities)")
end

const CATALOGUE = Dict(
    "3C286"      => (202.784533, 30.509155),   # 13h31m08.288s +30d30m32.96s
    "3C48"       => ( 24.422081, 33.159759),   # 01h37m41.300s +33d09m35.13s
    "3C147"      => ( 85.650575, 49.852009),   # 05h42m36.138s +49d51m07.23s
    "3C138"      => ( 80.291192, 16.639459),   # 05h21m09.886s +16d38m22.05s
    "J1330+2509" => (202.657042, 25.153028),   # 13h30m37.69s  +25d09m10.9s
)

function build_spws(band::Symbol, setup, nspw, nchan, bandwidth_per_spw)
    b = Simulation.band(band)
    setup === nothing || begin
        bandwidth_per_spw === nothing || error(
            "bandwidth_per_spw is fixed by the correlator setup; drop it, or drop " *
            "`setup` to tile spectral windows by hand")
        cs = setup isa CorrelatorSetup ? setup : correlator_setup(band; sampler = setup)
        cs.band === band || error(
            "setup is for :$(cs.band) band but the scenario asks for :$band")
        return spectral_windows(cs; nspw, nchan)
    end
    ns = nspw === nothing ? 2 : Int(nspw)
    nc = nchan === nothing ? 64 : Int(nchan)
    bw = bandwidth_per_spw === nothing ? 128e6 : Float64(bandwidth_per_spw)
    f_lo = b.fdefault - ns * bw / 2
    chan_step = bw / nc
    [SpectralWindowSpec(
        "EVLA_$(b.name)#$(isodd(i) ? "A0C0" : "B0D0")#$(i-1)", nc,
        f_lo + (i - 1) * bw + chan_step / 2, chan_step, chan_step, "USB",
        isodd(i) ? "A0C0" : "B0D0") for i in 1:ns]
end

function field_intents(scn::Scenario, field::Integer)
    out = Set{String}()
    for sc in scn.scans
        sc.field == field || continue
        for i in split(sc.intent, ',')
            push!(out, strip(i))
        end
    end
    out
end

function parallactic_coverage(scn::Scenario, field::Integer)
    lat, lon, _ = site(scn.array)
    fld = scn.fields[field]
    χ = Float64[]
    for (i, sc) in enumerate(scn.scans)
        sc.field == field || continue
        for tns in integration_times(scn, sc)
            push!(χ, parallactic_angle(tai_ns_to_jd_utc(tns), lat, lon, fld.ra, fld.dec))
        end
    end
    isempty(χ) && return (NaN, NaN, 0.0)
    lo, hi = extrema(unwrap_angles(χ))
    (lo, hi, hi - lo)
end

function unwrap_angles(χ::AbstractVector{Float64})
    out = copy(χ)
    for k in 2:length(out)
        out[k] = out[k-1] + rem(out[k] - out[k-1], 2π, RoundNearest)
    end
    out
end

function catalogue_flux(name::AbstractString, band::Symbol)
    b = calibrator_band(calibrator(name), band)
    b === nothing ? NaN : b.flux
end

function catalogue_spectrum(name::AbstractString, bnd::Symbol)
    c  = calibrator(name)
    b  = calibrator_band(c, bnd)
    ν0 = band(bnd).fdefault
    S  = b === nothing ? NaN : b.flux
    pts = sort!([(BANDS[x.band].fdefault, x.flux) for x in c.bands
                 if haskey(BANDS, x.band) && isfinite(x.flux) && x.flux > 0])
    k = findfirst(p -> p[1] == ν0, pts)
    use = if k === nothing
        lo = findlast(p -> p[1] < ν0, pts)
        hi = findfirst(p -> p[1] > ν0, pts)
        filter(!isnothing, [lo, hi])
    else
        filter(i -> 1 <= i <= length(pts), [k - 1, k, k + 1])
    end
    length(use) < 2 && return (flux = S, alpha = NaN, ref_freq = ν0)
    lx = [log(pts[i][1] / ν0) for i in use]
    ly = [log(pts[i][2]) for i in use]
    x̄, ȳ = mean(lx), mean(ly)
    sxx = sum(abs2, lx .- x̄)
    α = sxx > 0 ? sum((lx .- x̄) .* (ly .- ȳ)) / sxx : NaN
    (flux = S, alpha = α, ref_freq = ν0)
end

function catalogue_position(name::AbstractString)
    haskey(CATALOGUE, name) && return CATALOGUE[name]
    c = calibrator(name)
    (rad2deg(c.ra), rad2deg(c.dec))
end

function vla_scenario(;
        config::Symbol = :C,
        band::Symbol = :L,
        setup::Union{Nothing,Symbol,CorrelatorSetup} = nothing,
        nspw::Union{Nothing,Integer} = nothing,
        nchan::Union{Nothing,Integer} = nothing,
        bandwidth_per_spw::Union{Nothing,Real} = nothing,
        integration_time::Real = 5.0,
        ncycle::Integer = 3,
        fluxcal::AbstractString = "3C286",
        phasecal::AbstractString = "J1330+2509",
        target::AbstractString = "SIM_TARGET",
        target_pos::Tuple{<:Real,<:Real} = (202.5, 25.0),
        fluxcal_duration::Real = 200.0,
        phasecal_duration::Real = 90.0,
        target_duration::Real = 300.0,
        nantenna::Union{Nothing,Integer} = nothing,
        start::DateTime = DateTime(2024, 6, 15, 8, 0, 0),
        npix::Integer = 512,
        cell::Real = 0.0,
        name::AbstractString = "")

    arr = vla_config(config)
    nantenna === nothing || (arr = balanced_subarray(arr, Int(nantenna)))
    b = Simulation.band(band)

    spws = build_spws(band, setup, nspw, nchan, bandwidth_per_spw)

    fc = catalogue_position(fluxcal)
    pc = haskey(CATALOGUE, phasecal) ? CATALOGUE[phasecal] :
         try
             catalogue_position(phasecal)
         catch
             (target_pos[1] + 0.5, target_pos[2] + 0.5)
         end
    fields = [FieldSpec(fluxcal,  deg2rad(fc[1]), deg2rad(fc[2]), "A"),
              FieldSpec(phasecal, deg2rad(pc[1]), deg2rad(pc[2]), "B"),
              FieldSpec(target,   deg2rad(target_pos[1]), deg2rad(target_pos[2]), "")]

    scans = ScanSpec[]
    t = start
    push!(scans, ScanSpec(1, "CALIBRATE_FLUX,CALIBRATE_BANDPASS", t, Float64(fluxcal_duration)))
    t += Second(round(Int, fluxcal_duration))
    for _ in 1:ncycle
        push!(scans, ScanSpec(2, "CALIBRATE_PHASE,CALIBRATE_AMPLI", t, Float64(phasecal_duration)))
        t += Second(round(Int, phasecal_duration))
        push!(scans, ScanSpec(3, "OBSERVE_TARGET", t, Float64(target_duration)))
        t += Second(round(Int, target_duration))
    end

    Scenario(
        isempty(name) ? "vla_$(lowercase(String(config)))_$(lowercase(b.name))band" : String(name),
        arr, band, spws, corrtypes_for(b), Float64(integration_time),
        fields, scans, ImagingGrid(; npix, cell),
        "EVLA", "AURIS.Simulation", "TSIM0001")
end

function polcal_scenario(;
        config::Symbol = :C,
        band::Symbol = :L,
        setup::Union{Nothing,Symbol,CorrelatorSetup} = nothing,
        nspw::Union{Nothing,Integer} = nothing,
        nchan::Union{Nothing,Integer} = nothing,
        bandwidth_per_spw::Union{Nothing,Real} = nothing,
        integration_time::Real = 10.0,
        fluxcal::AbstractString = "3C286",
        leakagecal::Union{Nothing,AbstractString} = nothing,
        phasecal::Union{Nothing,AbstractString} = nothing,
        target::AbstractString = "SIM_TARGET",
        target_pos::Tuple{<:Real,<:Real} = (202.5, 25.0),
        date::Date = Date(2024, 6, 15),
        ncycle::Integer = 4,
        nvisit::Integer = 2,
        anglecal_duration::Real = 300.0,
        leakagecal_duration::Real = 300.0,
        phasecal_duration::Real = 120.0,
        target_duration::Real = 480.0,
        nantenna::Union{Nothing,Integer} = nothing,
        npix::Integer = 512,
        cell::Real = 0.0,
        min_coverage::Real = deg2rad(45),
        name::AbstractString = "")

    arr = vla_config(config)
    nantenna === nothing || (arr = balanced_subarray(arr, Int(nantenna)))
    b = Simulation.band(band)
    spws = build_spws(band, setup, nspw, nchan, bandwidth_per_spw)

    tra, tdec = deg2rad(target_pos[1]), deg2rad(target_pos[2])

    isnan(perley_butler_flux(fluxcal, b.fdefault / 1e9)) &&
        error("$fluxcal has no Perley–Butler flux scale; it cannot set the flux scale")
    isnan(perley_butler_polarisation(fluxcal, b.fdefault / 1e9)[1]) &&
        error("$fluxcal has no tabulated polarisation angle; it cannot fix the " *
              "absolute EVPA. Use one of $(POLARISATION_ANGLE_CALIBRATORS).")

    lname = leakagecal === nothing ?
        argmin(n -> angular_separation(calibrator(n), tra, tdec),
               UNPOLARISED_CALIBRATORS) : String(leakagecal)
    pname = phasecal === nothing ?
        nearest_calibrator(tra, tdec; band, config).name : String(phasecal)

    fcal, lcal, pcal = calibrator(fluxcal), calibrator(lname), calibrator(pname)
    fields = [calibrator_field(fcal; code = "A"),
              calibrator_field(lcal; code = "D"),
              calibrator_field(pcal; code = "B"),
              FieldSpec(String(target), tra, tdec, "")]

    block = leakagecal_duration + nvisit * (phasecal_duration + target_duration)
    total = 2 * anglecal_duration + ncycle * block
    start = transit_time(arr, tra, date) - Millisecond(round(Int, total * 500))

    scans = ScanSpec[]
    t = start
    push!(scans, ScanSpec(1, "CALIBRATE_FLUX,CALIBRATE_BANDPASS,CALIBRATE_POL_ANGLE",
                          t, Float64(anglecal_duration)))
    t += Second(round(Int, anglecal_duration))
    for _ in 1:ncycle
        push!(scans, ScanSpec(2, "CALIBRATE_POL_LEAKAGE", t, Float64(leakagecal_duration)))
        t += Second(round(Int, leakagecal_duration))
        for _ in 1:nvisit
            push!(scans, ScanSpec(3, "CALIBRATE_PHASE,CALIBRATE_AMPLI", t,
                                  Float64(phasecal_duration)))
            t += Second(round(Int, phasecal_duration))
            push!(scans, ScanSpec(4, "OBSERVE_TARGET", t, Float64(target_duration)))
            t += Second(round(Int, target_duration))
        end
    end
    push!(scans, ScanSpec(1, "CALIBRATE_FLUX,CALIBRATE_BANDPASS,CALIBRATE_POL_ANGLE",
                          t, Float64(anglecal_duration)))

    scn = Scenario(
        isempty(name) ? "polcal_$(lowercase(String(config)))_$(lowercase(b.name))band" :
                        String(name),
        arr, band, spws, corrtypes_for(b), Float64(integration_time),
        fields, scans, ImagingGrid(; npix, cell), "EVLA", "AURIS.Simulation", "TPOL0001")

    span = parallactic_coverage(scn, 2)[3]
    span < min_coverage && @warn(
        "the leakage calibrator sweeps only $(round(rad2deg(span); digits=1))° of " *
        "parallactic angle; a D-term solve needs a polarised calibrator to move much " *
        "further than that. Lengthen the run, or move `date` so that $lname " *
        "(RA $(round(rad2deg(lcal.ra); digits=2))°) transits during it.",
        _module = nothing, _file = nothing)
    scn
end

smoke_scenario() = vla_scenario(
    config = :D, band = :L, nspw = 1, nchan = 8, bandwidth_per_spw = 16e6,
    integration_time = 10.0, ncycle = 1, nantenna = 5,
    fluxcal_duration = 60.0, phasecal_duration = 40.0, target_duration = 80.0,
    npix = 128, name = "smoke")

function human_bytes(n::Integer)
    n < 1024 && return string(n, " B")
    for (unit, scale) in (("KiB", 2^10), ("MiB", 2^20), ("GiB", 2^30))
        n < scale * 1024 && return string(round(n / scale; digits=1), " ", unit)
    end
    string(round(n / 2^40; digits=2), " TiB")
end
