struct SamplerSet
    label               :: String
    basebands           :: Vector{String}
    baseband_bandwidth  :: Float64   
end

const SAMPLERS = Dict{Symbol,SamplerSet}(
    :bit8 => SamplerSet("8-bit", ["A0C0", "B0D0"], 1024e6),
    :bit3 => SamplerSet("3-bit", ["A1C1", "A2C2", "B1D1", "B2D2"], 2048e6),
)

function sampler(s::Symbol)
    t = replace(lowercase(String(s)), "-" => "", "_" => "", " " => "")
    t in ("bit8", "8bit", "eightbit", "8") && return :bit8
    t in ("bit3", "3bit", "threebit", "3") && return :bit3
    error("unknown sampler set :$s; use :bit8 or :bit3")
end

struct CorrelatorSetup
    band               :: Symbol
    sampler            :: Symbol     # :bit8 | :bit3
    nbaseband          :: Int
    nsub_per_baseband  :: Int
    sub_bandwidth      :: Float64    
    nchan              :: Int
    centre             :: Float64    
    note               :: String
end

function CorrelatorSetup(band::Symbol, smp::Symbol, nbb::Integer, nsub::Integer,
                         subbw::Real, nchan::Integer, centre::Real, note::AbstractString="")
    s = sampler(smp)
    set = SAMPLERS[s]
    nbb <= length(set.basebands) || error(
        "the $(set.label) set has $(length(set.basebands)) baseband pairs, not $nbb")
    nsub * subbw <= set.baseband_bandwidth * (1 + 1e-9) || error(
        "$nsub × $(subbw/1e6) MHz exceeds the $(set.label) baseband width of " *
        "$(set.baseband_bandwidth/1e6) MHz")
    CorrelatorSetup(band, s, Int(nbb), Int(nsub), Float64(subbw), Int(nchan),
                    Float64(centre), String(note))
end

n_spw(s::CorrelatorSetup) = s.nbaseband * s.nsub_per_baseband
n_chan(s::CorrelatorSetup) = s.nchan
total_bandwidth(s::CorrelatorSetup) = n_spw(s) * s.sub_bandwidth
channel_width(s::CorrelatorSetup) = s.sub_bandwidth / s.nchan
sampler_set(s::CorrelatorSetup) = SAMPLERS[s.sampler]
baseband_names(s::CorrelatorSetup) = sampler_set(s).basebands[1:s.nbaseband]

function frequency_range(s::CorrelatorSetup)
    half = total_bandwidth(s) / 2
    (s.centre - half, s.centre + half)
end

function tuning_span_ok(s::CorrelatorSetup)
    s.sampler == :bit3 || return true
    per_bb = s.nsub_per_baseband * s.sub_bandwidth
    for first in (1, 3)
        n = clamp(s.nbaseband - first + 1, 0, 2)
        n * per_bb <= 5000e6 || return false
    end
    true
end

function Base.show(io::IO, s::CorrelatorSetup)
    flo, fhi = frequency_range(s)
    print(io, "CorrelatorSetup(", s.band, "-band ", sampler_set(s).label, ": ",
          n_spw(s), "×", round(s.sub_bandwidth / 1e6; digits=3), " MHz × ", s.nchan,
          " chan, ", round(total_bandwidth(s) / 1e6; digits=1), " MHz over ",
          round(flo / 1e9; digits=3), "–", round(fhi / 1e9; digits=3), " GHz)")
end

function Base.show(io::IO, ::MIME"text/plain", s::CorrelatorSetup)
    flo, fhi = frequency_range(s)
    println(io, s.band, "-band ", sampler_set(s).label, " setup",
            isempty(s.note) ? "" : " — " * s.note)
    println(io, "  baseband pairs    ", join(baseband_names(s), ", "),
            " (", round(s.nsub_per_baseband * s.sub_bandwidth / 1e6; digits=1), " MHz each)")
    println(io, "  spectral windows  ", n_spw(s), " × ",
            round(s.sub_bandwidth / 1e6; digits=3), " MHz")
    println(io, "  channels          ", s.nchan, " per spw × ",
            round(channel_width(s) / 1e3; digits=3), " kHz = ", n_spw(s) * s.nchan, " total")
    println(io, "  total bandwidth   ", round(total_bandwidth(s) / 1e6; digits=1), " MHz")
    print(io,   "  sky coverage      ", round(flo / 1e9; digits=4), "–",
          round(fhi / 1e9; digits=4), " GHz")
end

const STANDARD_SETUPS = Dict{Tuple{Symbol,Symbol},CorrelatorSetup}(
    # band  sampler         band sampler nbb nsub  sub BW  nchan  centre     note
    (:P,  :bit8) => CorrelatorSetup(:P,  :bit8, 1, 16,  16e6, 128,  0.352e9,
        "256 MHz over 224–480 MHz, 125 kHz channels for RFI excision"),
    (:L,  :bit8) => CorrelatorSetup(:L,  :bit8, 2,  8,  64e6,  64,  1.5e9,
        "1 GHz continuum, two 512 MHz baseband pairs"),
    (:S,  :bit8) => CorrelatorSetup(:S,  :bit8, 2,  8, 128e6,  64,  3.0e9,
        "2 GHz continuum"),
    (:C,  :bit8) => CorrelatorSetup(:C,  :bit8, 2,  8, 128e6,  64,  5.5e9,
        "2 GHz continuum"),
    (:X,  :bit8) => CorrelatorSetup(:X,  :bit8, 2,  8, 128e6,  64,  9.0e9,
        "2 GHz continuum"),
    (:Ku, :bit8) => CorrelatorSetup(:Ku, :bit8, 2,  8, 128e6,  64, 14.0e9,
        "2 GHz continuum"),
    (:K,  :bit8) => CorrelatorSetup(:K,  :bit8, 2,  8, 128e6,  64, 21.2e9,
        "2 GHz continuum"),
    (:Ka, :bit8) => CorrelatorSetup(:Ka, :bit8, 2,  8, 128e6,  64, 32.0e9,
        "2 GHz continuum"),
    (:Q,  :bit8) => CorrelatorSetup(:Q,  :bit8, 2,  8, 128e6,  64, 41.0e9,
        "2 GHz continuum"),

    (:C,  :bit3) => CorrelatorSetup(:C,  :bit3, 2, 16, 128e6,  64,  6.0e9,
        "4 GHz continuum, the full receiver"),
    (:X,  :bit3) => CorrelatorSetup(:X,  :bit3, 2, 16, 128e6,  64, 10.0e9,
        "4 GHz continuum, the full receiver"),
    (:Ku, :bit3) => CorrelatorSetup(:Ku, :bit3, 3, 16, 128e6,  64, 15.0e9,
        "6 GHz continuum, the full receiver"),
    (:K,  :bit3) => CorrelatorSetup(:K,  :bit3, 4, 16, 128e6,  64, 22.0e9,
        "8 GHz continuum"),
    (:Ka, :bit3) => CorrelatorSetup(:Ka, :bit3, 4, 16, 128e6,  64, 33.0e9,
        "8 GHz continuum"),
    (:Q,  :bit3) => CorrelatorSetup(:Q,  :bit3, 4, 16, 128e6,  64, 45.0e9,
        "8 GHz continuum"),
)

const DEFAULT_SAMPLER = Dict{Symbol,Symbol}(
    :P => :bit8, :L => :bit8, :S => :bit8,
    :C => :bit3, :X => :bit3, :Ku => :bit3, :K => :bit3, :Ka => :bit3, :Q => :bit3,
)

function correlator_setup(bnd::Symbol; sampler::Symbol = :default,
                          nchan::Union{Nothing,Integer} = nothing)
    smp = sampler === :default ?
        get(DEFAULT_SAMPLER, bnd) do
            error("no standard setup for band :$bnd; known bands are " *
                  "$(sort(unique(first.(keys(STANDARD_SETUPS)))))")
        end : Simulation.sampler(sampler)
    s = get(STANDARD_SETUPS, (bnd, smp)) do
        avail = sort([String(k[2]) for k in keys(STANDARD_SETUPS) if k[1] == bnd])
        isempty(avail) && error("no standard setup for band :$bnd")
        error("no $(SAMPLERS[smp].label) setup for :$bnd band; available: $(join(avail, ", "))")
    end
    nchan === nothing && return s
    CorrelatorSetup(s.band, s.sampler, s.nbaseband, s.nsub_per_baseband,
                    s.sub_bandwidth, Int(nchan), s.centre, s.note)
end

function spectral_windows(s::CorrelatorSetup; nspw::Union{Nothing,Integer} = nothing,
                          nchan::Union{Nothing,Integer} = nothing)
    b = band(s.band)
    nc = nchan === nothing ? s.nchan : Int(nchan)
    nc >= 1 || error("nchan must be at least 1")
    step = s.sub_bandwidth / nc
    flo = s.centre - total_bandwidth(s) / 2
    bbs = baseband_names(s)

    total = n_spw(s)
    keep = if nspw === nothing
        1:total
    else
        k = Int(nspw)
        1 <= k <= total || error("nspw must be between 1 and $total for this setup")
        k == total ? (1:total) :
            unique(round.(Int, range(1, total; length = k)))
    end

    spws = SpectralWindowSpec[]
    for i in keep
        bb = bbs[(i - 1) ÷ s.nsub_per_baseband + 1]
        f0 = flo + (i - 1) * s.sub_bandwidth
        push!(spws, SpectralWindowSpec(
            "EVLA_$(b.name)#$(bb)#$(i - 1)", nc,
            f0 + step / 2, step, step, "USB", bb))
    end
    spws
end

list_setups(; kwargs...) = list_setups(stdout; kwargs...)

function list_setups(io::IO; band::Union{Nothing,Symbol} = nothing)
    keys_sorted = sort(collect(keys(STANDARD_SETUPS));
                       by = k -> (STANDARD_SETUPS[k].centre, k[2] == :bit3))
    band === nothing || (keys_sorted = filter(k -> k[1] === band, keys_sorted))
    nbl = 351   # the full VLA
    @printf(io, "%-5s %-6s %4s %11s %6s %10s %10s %16s %9s\n",
            "band", "sampl", "nspw", "sub BW", "nchan", "chan BW", "total BW",
            "coverage / GHz", "MB/dump")
    for k in keys_sorted
        s = STANDARD_SETUPS[k]
        flo, fhi = frequency_range(s)
        mb = nbl * n_spw(s) * s.nchan * 4 * 8 / 2^20
        dflt = get(DEFAULT_SAMPLER, s.band, nothing) === s.sampler ? "  ← default" : ""
        @printf(io, "%-5s %-6s %4d %7.1f MHz %6d %6.3f MHz %6.0f MHz %7.3f–%-8.3f %9.1f%s\n",
                s.band, sampler_set(s).label, n_spw(s), s.sub_bandwidth / 1e6, s.nchan,
                channel_width(s) / 1e6, total_bandwidth(s) / 1e6,
                flo / 1e9, fhi / 1e9, mb, dflt)
    end
    print(io, """

        Thin an expensive setup with `nspw` / `nchan`, e.g.
          vla_scenario(band = :K, setup = :bit3, nspw = 8, nchan = 16)
        keeps 8 of the 64 real subbands, evenly spaced across the 8 GHz tuning.

        Caveats: one SEFD per band, so noise is flat across a tuning that in reality is
        not, and the 3-bit set's ~15 % sensitivity penalty is not applied.
        """)
    return
end
