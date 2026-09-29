const DATA_DIR = normpath(joinpath(@__DIR__, "..", "..", "data"))

datapath(parts::AbstractString...) = joinpath(DATA_DIR, parts...)

function read_data_json(path::AbstractString)
    isfile(path) || error(
        "missing bundled data file $path --- it is rebuilt by the build_*.jl script " *
        "in the same directory; see the PROVENANCE.md beside it")
    JSON3.read(read(path, String))
end