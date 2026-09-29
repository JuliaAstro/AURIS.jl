const ARRAY_FILE = datapath("arrays", "vla_arrays.json")

struct AntennaArray
    name      :: String            
    antennas  :: Vector{String}    
    pads      :: Vector{String}    
    positions :: Matrix{Float64}   
    diameters :: Vector{Float64}   
end

n_antenna(a::AntennaArray) = length(a.antennas)
n_baseline(a::AntennaArray) = n_antenna(a) * (n_antenna(a) - 1) ÷ 2

function Base.show(io::IO, a::AntennaArray)
    print(io, "AntennaArray(", a.name, ": ", n_antenna(a), " antennas, ",
          n_baseline(a), " baselines, B_max = ",
          round(max_baseline(a) / 1000; digits=2), " km)")
end

function read_casa_cfg(path::AbstractString; name::AbstractString=basename(path))
    coordsys = ""
    xs = Float64[]
    diam = Float64[]
    pads = String[]
    for line in eachline(path)
        s = strip(line)
        if startswith(s, "#")
            m = match(r"coordsys\s*=\s*(\w+)", s)
            m === nothing || (coordsys = uppercase(m.captures[1]))
            continue
        end
        isempty(s) && continue
        f = split(s)
        length(f) >= 4 || error("malformed antenna row in $path: $s")
        append!(xs, parse.(Float64, f[1:3]))
        push!(diam, parse(Float64, f[4]))
        push!(pads, length(f) >= 5 ? String(f[5]) : string("PAD", length(pads) + 1))
    end
    coordsys == "XYZ" || error(
        "$path declares coordsys=$coordsys; only XYZ (ITRF geocentric) is supported")
    n = length(diam)
    antennas = [@sprintf("ea%02d", i) for i in 1:n]
    AntennaArray(name, antennas, pads, reshape(xs, 3, n), diam)
end

const _ARRAYS = Ref{Union{Nothing,Dict{Symbol,AntennaArray}}}(nothing)

function _load_arrays()
    j = read_data_json(ARRAY_FILE)
    out = Dict{Symbol,AntennaArray}()
    for (cfg, a) in j.arrays
        ants = a.antennas
        n = length(ants)
        pos = Matrix{Float64}(undef, 3, n)
        for (k, ant) in enumerate(ants)
            length(ant.position_m) == 3 ||
                error("antenna $(ant.antenna) of $(a.name) has " *
                      "$(length(ant.position_m)) coordinates, not 3")
            pos[:, k] .= ant.position_m
        end
        out[Symbol(cfg)] = AntennaArray(String(a.name),
                                        [String(ant.antenna) for ant in ants],
                                        [String(ant.pad) for ant in ants],
                                        pos,
                                        [Float64(ant.diameter_m) for ant in ants])
    end
    out
end

function vla_arrays()
    _ARRAYS[] === nothing && (_ARRAYS[] = _load_arrays())
    _ARRAYS[]::Dict{Symbol,AntennaArray}
end

function vla_config(cfg::Symbol)
    a = get(vla_arrays(), Symbol(uppercase(String(cfg))), nothing)
    a === nothing &&
        error("VLA configuration must be :A, :B, :C or :D; got :$cfg")
    a
end

subarray(a::AntennaArray, idx::AbstractVector{<:Integer}) =
    AntennaArray(a.name * "-sub$(length(idx))", a.antennas[idx], a.pads[idx],
                 a.positions[:, idx], a.diameters[idx])

function balanced_subarray(a::AntennaArray, n::Integer)
    n >= n_antenna(a) && return a
    n >= 2 || error("a subarray needs at least 2 antennas")

    arms = Dict{Char,Vector{Int}}()
    for (i, pad) in enumerate(a.pads)
        push!(get!(arms, first(pad), Int[]), i)
    end
    armkeys = sort!(collect(keys(arms)))

    total = n_antenna(a)
    quota = Dict(k => max(1, round(Int, n * length(arms[k]) / total)) for k in armkeys)
    while sum(values(quota)) > n
        k = argmax(Dict(k => quota[k] for k in armkeys))
        quota[k] -= 1
    end
    while sum(values(quota)) < n
        k = argmin(Dict(k => quota[k] / length(arms[k]) for k in armkeys))
        quota[k] += 1
    end

    sel = Int[]
    for k in armkeys
        v = arms[k]
        q = min(quota[k], length(v))
        q == 0 && continue
        idx = q == 1 ? [(length(v) + 1) ÷ 2] :
              unique(round.(Int, range(1, length(v); length=q)))
        append!(sel, v[idx])
    end
    subarray(a, sort!(unique(sel)))
end

array_centre(a::AntennaArray) =
    SVector{3,Float64}(sum(a.positions; dims=2) ./ n_antenna(a))

site(a::AntennaArray) = geodetic(array_centre(a))

function baseline_pairs(n::Integer)
    pairs = Vector{Tuple{Int,Int}}(undef, n * (n - 1) ÷ 2)
    k = 1
    for j in 2:n, i in 1:j-1
        pairs[k] = (i, j)
        k += 1
    end
    pairs
end

baseline_pairs(a::AntennaArray) = baseline_pairs(n_antenna(a))

function baseline_vectors(a::AntennaArray)
    pairs = baseline_pairs(a)
    B = Matrix{Float64}(undef, 3, length(pairs))
    for (k, (i, j)) in enumerate(pairs)
        @views B[:, k] .= a.positions[:, j] .- a.positions[:, i]
    end
    B
end

function max_baseline(a::AntennaArray)
    B = baseline_vectors(a)
    m = 0.0
    for k in axes(B, 2)
        m = max(m, hypot(B[1, k], B[2, k], B[3, k]))
    end
    m
end

struct Band
    name     :: String
    fmin     :: Float64   
    fmax     :: Float64   
    fdefault :: Float64   
    sefd     :: Float64   
    feed     :: Symbol    
end

const BANDS = Dict{Symbol,Band}(
    :P  => Band("P",  0.20e9, 0.503e9, 0.35e9, 4200.0, :linear),
    :L  => Band("L",  1.0e9,  2.04e9,  1.5e9,   420.0, :circular),
    :S  => Band("S",  2.0e9,  4.0e9,   3.0e9,   370.0, :circular),
    :C  => Band("C",  4.0e9,  8.0e9,   6.0e9,   310.0, :circular),
    :X  => Band("X",  8.0e9, 12.0e9,  10.0e9,   250.0, :circular),
    :Ku => Band("Ku",12.0e9, 18.0e9,  15.0e9,   350.0, :circular),
    :K  => Band("K", 18.0e9, 26.5e9,  22.0e9,   560.0, :circular),
    :Ka => Band("Ka",26.5e9, 40.0e9,  33.0e9,   710.0, :circular),
    :Q  => Band("Q", 40.0e9, 50.0e9,  45.0e9,  1260.0, :circular),
)

band(sym::Symbol) = get(BANDS, sym) do
    error("unknown band :$sym; known bands are $(sort(collect(keys(BANDS))))")
end

transit_time(a::AntennaArray, ra::Real, date::Date) = transit_time(site(a)[2], ra, date)

feed_basis(sym::Symbol) =
    (sym === :circular || sym === :linear) ? sym : band(sym).feed
feed_basis(b::Band) = b.feed

receptor_names(basis::Symbol) =
    basis === :linear  ? ("X", "Y") :
    basis === :circular ? ("R", "L") :
    error("feed basis must be :circular or :linear; got :$basis")

function corrtypes_for(x::Symbol)
    p, q = receptor_names(feed_basis(x))
    [p * p, p * q, q * p, q * q]
end

corrtypes_for(b::Band) = corrtypes_for(b.feed)

function band_for(freq::Real)
    for (sym, b) in BANDS
        b.fmin <= freq <= b.fmax && return sym
    end
    error("no VLA band covers $(freq / 1e9) GHz")
end
