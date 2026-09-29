using Dates
using JSON3

const FLUX, UVMIN, UVMAX = 24:34, 35:45, 46:57
const WAVELENGTH = Dict("400cm" => "4", "90cm" => "P", "20cm" => "L", "13cm" => "S",
                        "6cm" => "C", "3.7cm" => "X", "2cm" => "Ku", "1.3cm" => "K",
                        "0.9cm" => "Ka", "0.7cm" => "Q")
const LETTER = Dict('4' => "4", 'P' => "P", 'L' => "L", 'S' => "S", 'C' => "C",
                    'X' => "X", 'U' => "Ku", 'K' => "K", 'A' => "Ka", 'Q' => "Q")

const HDR = r"^(\d{3,4}[+-]\d{3})\s+J2000\s+([A-T])\s+(\d+)h(\d+)m([\d.]+)s\s+([+-]?\d+)d(\d+)'([\d.]+)[\x22']*\s*(.*?)\s*$"
const BROW = r"^\s*([\d.]+cm)\s+(\w+)\s+([PSWCX?]) ([PSWCX?]) ([PSWCX?]) ([PSWCX?])"
const BANDHDR = r"^\s*BAND\s+A B C D"
const POSREF = r"^[A-Z][a-z]{2}\d\d$"

const ENTITIES = Dict("amp" => "&", "lt" => "<", "gt" => ">", "quot" => "\"",
                      "apos" => "'", "nbsp" => " ")

unescape(s::AbstractString) = replace(s, r"&(#\d+|#[xX][0-9a-fA-F]+|[a-zA-Z]+);" =>
    m -> begin
        body = m[2:end-1]
        if startswith(body, "#")
            c = startswith(body, "#x") || startswith(body, "#X") ?
                tryparse(UInt32, body[3:end]; base = 16) :
                tryparse(UInt32, body[2:end])
            c === nothing && return m
            ch = Char(c)
            return ch == '\ua0' ? " " : string(ch)
        end
        get(ENTITIES, lowercase(body), m)
    end)

column(chars::Vector{Char}, span::UnitRange{Int}) =
    String(chars[intersect(span, 1:length(chars))])

function number(chars::Vector{Char}, span::UnitRange{Int})
    s = strip(column(chars, span))
    occursin(r"^[\d.]+$", s) || return nothing
    tryparse(Float64, s)
end

function iau_name(ra_deg::Float64, dec_deg::Float64)
    rt = ra_deg / 15
    h = trunc(Int, rt)
    m = trunc(Int, (rt - h) * 60)
    d = trunc(Int, abs(dec_deg))
    dm = trunc(Int, (abs(dec_deg) - d) * 60)
    string("J", lpad(h, 2, '0'), lpad(m, 2, '0'), dec_deg >= 0 ? "+" : "-",
           lpad(d, 2, '0'), lpad(dm, 2, '0'))
end

function parse_callist(path::AbstractString)
    raw = String(read(path))
    isvalid(raw) || (raw = map(c -> isvalid(c) ? c : '�', raw))
    text = unescape(replace(raw, r"<[^>]+>" => ""))
    lines = split(replace(text, "\r\n" => "\n", "\r" => "\n"), '\n')

    sources = Vector{Any}()
    bands = Vector{Vector{Any}}()
    seen = Set{String}()
    cur = 0
    dups = 0

    for (n, line) in enumerate(lines)
        m = match(HDR, line)
        if m !== nothing
            cur = 0
            any(k -> occursin(BANDHDR, lines[k]), (n+1):min(n + 4, length(lines))) ||
                continue
            name = String(m[1])
            if name in seen                   
                dups += 1
                continue
            end
            push!(seen, name)
            ra = (parse(Int, m[3]) + parse(Int, m[4]) / 60 + parse(Float64, m[5]) / 3600) * 15
            dd = m[6]
            dec = (startswith(lstrip(dd), "-") ? -1 : 1) *
                  (abs(parse(Int, dd)) + parse(Int, m[7]) / 60 + parse(Float64, m[8]) / 3600)
            ra, dec = round(ra; digits = 9), round(dec; digits = 9)
            alt = join(filter(w -> !occursin(POSREF, w) && w != "visplot", split(m[9])), " ")
            push!(sources, (name = name, j2000 = iau_name(ra, dec), alt = alt,
                            pos_accuracy = String(m[2]), ra_deg = ra, dec_deg = dec))
            push!(bands, Any[])
            cur = length(sources)
            continue
        end

        b = match(BROW, line)
        if b !== nothing && cur != 0
            band = get(WAVELENGTH, String(b[1]), nothing)
            band === nothing && (band = get(LETTER, first(b[2]), nothing))
            band === nothing && continue
            chars = collect(line)
            push!(bands[cur],
                  (band = band, quality = string(b[3], b[4], b[5], b[6]),
                   flux_jy = number(chars, FLUX),
                   uvmin_kl = number(chars, UVMIN),
                   uvmax_kl = number(chars, UVMAX)))
        end
    end
    sources, bands, dups
end

function write_json(out, sources, bands; retrieved)
    open(out, "w") do io
        println(io, "{")
        println(io, "  \"format\": \"auris.calibrators/1\",")
        println(io, "  \"source\": \"NRAO VLA Calibrator List\",")
        println(io, "  \"url\": \"https://science.nrao.edu/facilities/vla/observing/callist\",")
        println(io, "  \"retrieved\": ", JSON3.write(retrieved), ",")
        println(io, "  \"generated_by\": \"data/calibrators/build_calibrators.jl\",")
        println(io, "  \"n_sources\": ", length(sources), ",")
        println(io, "  \"n_band_entries\": ", sum(length, bands; init = 0), ",")
        println(io, "  \"position_accuracy_codes\": {\"A\": \"< 0.002 arcsec\", \"B\": \"< 0.01 arcsec\", \"C\": \"< 0.15 arcsec\", \"T\": \"> 0.15 arcsec\"},")
        println(io, "  \"quality_codes\": {\"P\": \"excellent, < 3% closure errors\", \"S\": \"good, 3-10% closure errors\", \"W\": \"phase only, 10%+ errors\", \"C\": \"confused source\", \"X\": \"do not use\", \"?\": \"structure unknown\"},")
        println(io, "  \"note\": \"quality is the code in VLA configurations A, B, C, D in that order. flux_jy, uvmin_kl and uvmax_kl are null where the list gives no value; a null uv limit means unrestricted, not unmeasured.\",")
        println(io, "  \"sources\": [")
        for (i, s) in enumerate(sources)
            print(io, "    ", JSON3.write((; s..., bands = bands[i])))
            println(io, i == length(sources) ? "" : ",")
        end
        println(io, "  ]")
        println(io, "}")
    end
end

function main(args)
    isempty(args) && error("usage: build_calibrators.jl callist.html [out.json] [YYYY-MM-DD]")
    src = args[1]
    out = length(args) >= 2 ? args[2] : joinpath(@__DIR__, "vla_calibrators.json")
    retrieved = length(args) >= 3 ? args[3] : string(today())

    sources, bands, dups = parse_callist(src)
    write_json(out, sources, bands; retrieved)

    nb = sum(length, bands; init = 0)
    println("$(length(sources)) sources, $nb band entries, $dups duplicate names dropped")
    perband = Dict{String,Int}()
    for bs in bands, b in bs
        perband[b.band] = get(perband, b.band, 0) + 1
    end
    println("per band: ", sort(collect(perband); by = last, rev = true))
    acc = Dict{String,Int}()
    for s in sources
        acc[s.pos_accuracy] = get(acc, s.pos_accuracy, 0) + 1
    end
    println("position accuracy: ", sort(collect(acc)))
    println("wrote $out ($(filesize(out)) bytes)")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main(ARGS)
