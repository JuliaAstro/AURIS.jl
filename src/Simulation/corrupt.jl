abstract type Corruption end
abstract type RealizedCorruption end

struct SmoothProcess
    amp    :: Matrix{Float64}   
    period :: Matrix{Float64}   
    phase  :: Matrix{Float64}   
end

function SmoothProcess(rng::AbstractRNG, nseries::Integer, nmode::Integer,
                       timescale::Real)
    amp = randn(rng, nmode, nseries) ./ sqrt(nmode)
    base = timescale .* exp10.(range(-0.5, 0.5; length=nmode))
    period = base .* exp.(0.1 .* randn(rng, nmode, nseries))
    phase = 2π .* rand(rng, nmode, nseries)
    SmoothProcess(amp, period, phase)
end

function value(p::SmoothProcess, series::Integer, t::Real)
    s = 0.0
    @inbounds for k in axes(p.amp, 1)
        s += p.amp[k, series] * sin(2π * t / p.period[k, series] + p.phase[k, series])
    end
    sqrt(2) * s
end

function receptor_indices(ct::AbstractString)
    ct == "RR" ? (1, 1) : ct == "RL" ? (1, 2) :
    ct == "LR" ? (2, 1) : ct == "LL" ? (2, 2) :
    ct == "XX" ? (1, 1) : ct == "XY" ? (1, 2) :
    ct == "YX" ? (2, 1) : ct == "YY" ? (2, 2) :
    error("unsupported correlation product \"$ct\"")
end

n_receptor(scn::Scenario) = maximum(maximum(receptor_indices(c)) for c in scn.corrtypes)

function polarisation_index(scn::Scenario)
    idx = zeros(Int, 2, 2)
    for (p, ct) in enumerate(scn.corrtypes)
        r, c = receptor_indices(ct)
        idx[r, c] = p
    end
    all(>(0), idx) || error(
        "a 2×2 coherency needs all four correlation products; scenario $(scn.name) " *
        "has $(join(scn.corrtypes, ' '))")
    idx
end

struct ThermalNoise <: Corruption
    sefd::Float64
    efficiency::Float64
end

ThermalNoise(; sefd::Real=NaN, efficiency::Real=0.93) =
    ThermalNoise(Float64(sefd), Float64(efficiency))

struct RealizedNoise <: RealizedCorruption
    sigma::Matrix{Float64}    
    sefd::Float64
    efficiency::Float64
end

function realize(c::ThermalNoise, scn::Scenario, ::AbstractRNG)
    sefd = isnan(c.sefd) ? band(scn.band).sefd : c.sefd
    σ = Matrix{Float64}(undef, n_chan(scn), n_spw(scn))
    for (s, spw) in enumerate(scn.spws), ch in 1:spw.nchan
        σ[ch, s] = sefd / (c.efficiency *
                           sqrt(2 * abs(spw.chan_width) * scn.integration_time))
    end
    RealizedNoise(σ, sefd, c.efficiency)
end

struct Gains <: Corruption
    amp_rms   :: Float64
    phase_rms :: Float64          
    timescale :: Float64          
    drift     :: Float64          
    rl_phase  :: Float64          
    nmode     :: Int
end

Gains(; amp_rms::Real=0.05, phase_rms_deg::Real=15.0, timescale::Real=600.0,
      drift_deg_per_hour::Real=20.0, rl_phase_deg::Real=10.0, nmode::Integer=5) =
    Gains(Float64(amp_rms), deg2rad(phase_rms_deg), Float64(timescale),
          deg2rad(drift_deg_per_hour), deg2rad(rl_phase_deg), Int(nmode))

struct RealizedGains <: RealizedCorruption
    ampproc   :: SmoothProcess      
    phaseproc :: SmoothProcess      
    drift     :: Vector{Float64}    
    rl        :: Vector{Float64}    
    amp_rms   :: Float64
    phase_rms :: Float64
    t0        :: Int64              
    nrec      :: Int
end

function realize(c::Gains, scn::Scenario, rng::AbstractRNG)
    nant = n_antenna(scn)
    nrec = n_receptor(scn)
    RealizedGains(SmoothProcess(rng, nant * nrec, c.nmode, c.timescale),
                  SmoothProcess(rng, nant, c.nmode, c.timescale),
                  (c.drift / 3600) .* randn(rng, nant),
                  c.rl_phase .* randn(rng, nant),
                  c.amp_rms, c.phase_rms, observation_span(scn)[1], nrec)
end

series_index(g::RealizedGains, ant::Integer, rec::Integer) = (ant - 1) * g.nrec + rec

function gain(g::RealizedGains, ant::Integer, rec::Integer, t_ns::Integer)
    t = (t_ns - g.t0) * 1e-9
    a = 1 + g.amp_rms * value(g.ampproc, series_index(g, ant, rec), t)
    φ = g.phase_rms * value(g.phaseproc, ant, t) + g.drift[ant] * t +
        (rec == 1 ? 0.5 : -0.5) * g.rl[ant]
    a * cis(φ)
end

struct Bandpass <: Corruption
    ripple_amp     :: Float64
    ripple_periods :: Float64
    rolloff        :: Float64
    phase_slope    :: Float64     
end

Bandpass(; ripple_amp::Real=0.06, ripple_periods::Real=3.5, rolloff::Real=0.25,
         phase_slope_deg::Real=25.0) =
    Bandpass(Float64(ripple_amp), Float64(ripple_periods), Float64(rolloff),
             deg2rad(phase_slope_deg))

struct RealizedBandpass <: RealizedCorruption
    amp      :: Array{Float64,3}   
    ampphase :: Array{Float64,3}   
    rolloff  :: Array{Float64,3}
    slope    :: Array{Float64,3}
    periods  :: Float64
end

function realize(c::Bandpass, scn::Scenario, rng::AbstractRNG)
    nant, nrec, nspw = n_antenna(scn), n_receptor(scn), n_spw(scn)
    dims = (nrec, nant, nspw)
    RealizedBandpass(
        c.ripple_amp .* (0.5 .+ rand(rng, dims...)),
        2π .* rand(rng, dims...),
        c.rolloff .* (0.5 .+ rand(rng, dims...)),
        c.phase_slope .* randn(rng, dims...),
        c.ripple_periods)
end

function bandpass(b::RealizedBandpass, ant::Integer, rec::Integer, spw::Integer,
                  x::Real)
    ripple = 1 + b.amp[rec, ant, spw] * cos(2π * b.periods * x + b.ampphase[rec, ant, spw])
    edge = 1 - b.rolloff[rec, ant, spw] * (2x - 1)^4
    ripple * edge * cis(b.slope[rec, ant, spw] * (x - 0.5))
end

struct Atmosphere <: Corruption
    phase_rms :: Float64
    timescale :: Float64
    ref_freq  :: Float64
    nmode     :: Int
end

Atmosphere(; phase_rms_deg::Real=30.0, timescale::Real=300.0, ref_freq::Real=1.5e9,
           nmode::Integer=6) =
    Atmosphere(deg2rad(phase_rms_deg), Float64(timescale), Float64(ref_freq), Int(nmode))

struct RealizedAtmosphere <: RealizedCorruption
    proc      :: SmoothProcess
    phase_rms :: Float64
    ref_freq  :: Float64
    t0        :: Int64
end

realize(c::Atmosphere, scn::Scenario, rng::AbstractRNG) =
    RealizedAtmosphere(SmoothProcess(rng, n_antenna(scn), c.nmode, c.timescale),
                       c.phase_rms, c.ref_freq, observation_span(scn)[1])

atmospheric_phase(a::RealizedAtmosphere, ant::Integer, t_ns::Integer, ν::Real) =
    a.phase_rms * value(a.proc, ant, (t_ns - a.t0) * 1e-9) * (ν / a.ref_freq)

struct Pointing <: Corruption
    rms       :: Float64          
    timescale :: Float64
    nmode     :: Int
end

Pointing(; rms_arcsec::Real=15.0, timescale::Real=1800.0, nmode::Integer=3) =
    Pointing(deg2rad(rms_arcsec / 3600), Float64(timescale), Int(nmode))

struct RealizedPointing <: RealizedCorruption
    lproc :: SmoothProcess
    mproc :: SmoothProcess
    rms   :: Float64
    t0    :: Int64
end

realize(c::Pointing, scn::Scenario, rng::AbstractRNG) =
    RealizedPointing(SmoothProcess(rng, n_antenna(scn), c.nmode, c.timescale),
                     SmoothProcess(rng, n_antenna(scn), c.nmode, c.timescale),
                     c.rms, observation_span(scn)[1])

function pointing_offset(p::RealizedPointing, ant::Integer, t_ns::Integer)
    t = (t_ns - p.t0) * 1e-9
    (p.rms * value(p.lproc, ant, t), p.rms * value(p.mproc, ant, t))
end

struct PrimaryBeam <: Corruption
    model::PrimaryBeamModel
end

PrimaryBeam(; model::PrimaryBeamModel=CosCubeBeam()) = PrimaryBeam(model)

struct RealizedPrimaryBeam <: RealizedCorruption
    model::PrimaryBeamModel
end

realize(c::PrimaryBeam, ::Scenario, ::AbstractRNG) = RealizedPrimaryBeam(c.model)

struct RFILine
    spw       :: Int
    chan      :: Float64
    width     :: Float64
    amplitude :: Float64      
    period    :: Float64      
    duty      :: Float64
    phase     :: Float64
end

struct RFIBurst
    spw       :: Int
    chan_lo   :: Int
    chan_hi   :: Int
    t_start   :: Int64        
    t_end     :: Int64
    amplitude :: Float64
end

struct RFI <: Corruption
    nlines           :: Int
    line_amplitude   :: Float64
    nbursts          :: Int
    burst_amplitude  :: Float64
    burst_duration   :: Float64
    decorr_length    :: Float64
    detect_threshold :: Float64
end

RFI(; nlines::Integer=3, line_amplitude::Real=3.0, nbursts::Integer=3,
    burst_amplitude::Real=8.0, burst_duration::Real=30.0,
    decorr_length::Real=500.0, detect_threshold::Real=1.0) =
    RFI(Int(nlines), Float64(line_amplitude), Int(nbursts), Float64(burst_amplitude),
        Float64(burst_duration), Float64(decorr_length), Float64(detect_threshold))

struct RealizedRFI <: RealizedCorruption
    lines            :: Vector{RFILine}
    bursts           :: Vector{RFIBurst}
    decorr_length    :: Float64
    detect_threshold :: Float64
end

function realize(c::RFI, scn::Scenario, rng::AbstractRNG)
    nspw, nchan = n_spw(scn), n_chan(scn)
    nlines = clamp(c.nlines, 0, max(1, nchan ÷ 8))
    wscale = max(1.0, nchan / 64)
    lines = [RFILine(rand(rng, 1:nspw),
                     1 + (nchan - 1) * rand(rng),
                     wscale * (0.5 + 1.0 * rand(rng)),
                     c.line_amplitude * (0.4 + 1.2 * rand(rng)),
                     120 + 600 * rand(rng),
                     0.3 + 0.5 * rand(rng),
                     2π * rand(rng))
             for _ in 1:nlines]

    t0, t1 = observation_span(scn)
    bursts = RFIBurst[]
    for _ in 1:clamp(c.nbursts, 0, max(1, nchan ÷ 8))
        ts = t0 + round(Int64, rand(rng) * (t1 - t0))
        span = max(1, nchan ÷ 8)
        lo = rand(rng, 1:nchan)
        hi = min(nchan, lo + rand(rng, 1:span))
        push!(bursts, RFIBurst(rand(rng, 1:nspw), lo, hi, ts,
                               ts + round(Int64, c.burst_duration * 1e9),
                               c.burst_amplitude * (0.5 + rand(rng))))
    end
    RealizedRFI(lines, bursts, c.decorr_length, c.detect_threshold)
end

function rfi_amplitude(r::RealizedRFI, spw::Integer, chan::Integer, t_ns::Integer)
    a = 0.0
    for ln in r.lines
        ln.spw == spw || continue
        abs(chan - ln.chan) > 4 * ln.width && continue
        prof = exp(-0.5 * ((chan - ln.chan) / ln.width)^2)
        ph = mod(t_ns * 1e-9 / ln.period + ln.phase / 2π, 1.0)
        on = ph < ln.duty ? 1.0 : 0.0
        a += ln.amplitude * prof * on
    end
    for b in r.bursts
        b.spw == spw || continue
        (b.t_start <= t_ns <= b.t_end) || continue
        (b.chan_lo <= chan <= b.chan_hi) || continue
        a += b.amplitude
    end
    a
end

struct FeedRotation <: Corruption
    receptor_angle::Vector{Float64}
end

FeedRotation(; receptor_angle::Union{Real,AbstractVector{<:Real}}=0.0) =
    FeedRotation(receptor_angle isa Real ? [Float64(receptor_angle)] :
                 Vector{Float64}(receptor_angle))

struct RealizedFeedRotation <: RealizedCorruption
    basis          :: Symbol
    positions      :: Matrix{Float64}   
    lat            :: Vector{Float64}   
    lon            :: Vector{Float64}
    receptor_angle :: Vector{Float64}   
end

function realize(c::FeedRotation, scn::Scenario, ::AbstractRNG)
    n = n_antenna(scn)
    lat = Vector{Float64}(undef, n)
    lon = Vector{Float64}(undef, n)
    for i in 1:n
        φ, λ, _ = geodetic(@view scn.array.positions[:, i])
        lat[i], lon[i] = φ, λ
    end
    ra = length(c.receptor_angle) == 1 ? fill(c.receptor_angle[1], n) :
         copy(c.receptor_angle)
    length(ra) == n ||
        throw(ArgumentError("receptor_angle has $(length(ra)) entries for $n antennas"))
    RealizedFeedRotation(feed_basis(scn), Matrix{Float64}(scn.array.positions),
                         lat, lon, ra)
end

feed_angle(f::RealizedFeedRotation, ant::Integer, t_ns::Integer, ra::Real, dec::Real) =
    parallactic_angle(tai_ns_to_jd_utc(t_ns), view(f.positions, :, ant), ra, dec) +
    f.receptor_angle[ant]

function feed_rotation_matrix(basis::Symbol, χ::Real)
    if basis === :circular
        SMatrix{2,2,ComplexF64}(cis(-χ), 0, 0, cis(χ))
    else
        s, c = sincos(χ)
        SMatrix{2,2,ComplexF64}(c, -s, s, c)
    end
end

struct Leakage <: Corruption
    amp_rms::Float64
    freq_slope::Float64
end

Leakage(; amp_rms::Real=0.03, freq_slope::Real=0.15) =
    Leakage(Float64(amp_rms), Float64(freq_slope))

struct RealizedLeakage <: RealizedCorruption
    d0       :: Matrix{ComplexF64}   
    slope    :: Matrix{ComplexF64}   
    ref_freq :: Float64
    amp_rms  :: Float64
end

function realize(c::Leakage, scn::Scenario, rng::AbstractRNG)
    nant, nrec = n_antenna(scn), n_receptor(scn)
    σ = c.amp_rms / sqrt(2)
    d0 = complex.(σ .* randn(rng, nrec, nant), σ .* randn(rng, nrec, nant))
    slope = complex.(c.freq_slope .* randn(rng, nrec, nant),
                     c.freq_slope .* randn(rng, nrec, nant))
    RealizedLeakage(d0, slope, reference_frequency(scn), c.amp_rms)
end

leakage(l::RealizedLeakage, ant::Integer, rec::Integer, ν::Real) =
    l.d0[rec, ant] * (1 + l.slope[rec, ant] * (ν / l.ref_freq - 1))

leakage_matrix(::Nothing, ::Integer, ::Real) =
    SMatrix{2,2,ComplexF64}(1, 0, 0, 1)

leakage_matrix(l::RealizedLeakage, ant::Integer, ν::Real) =
    SMatrix{2,2,ComplexF64}(1, leakage(l, ant, 2, ν), leakage(l, ant, 1, ν), 1)