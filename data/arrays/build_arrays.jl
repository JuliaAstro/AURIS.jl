using JSON3
using Printf
using AURIS.Simulation: read_casa_cfg, n_antenna

const HERE = @__DIR__
const CONFIGS = ("A", "B", "C", "D")
const RETRIEVED = "2026-09-03"

j(x) = JSON3.write(x)

position(p) = string("[", join((@sprintf("%.6f", x) for x in p), ", "), "]")

arrays = [(c, read_casa_cfg(joinpath(HERE, "vla.$(lowercase(c)).cfg"); name = "VLA-$c"))
          for c in CONFIGS]

out = joinpath(HERE, "vla_arrays.json")
open(out, "w") do io
    println(io, "{")
    println(io, "  \"format\": \"auris.arrays/1\",")
    println(io, "  \"source\": \"NRAO CASA data repository, alma/simmos/\",")
    println(io, "  \"url\": \"https://open-bitbucket.nrao.edu/projects/CASA/repos/casa-data/raw/alma/simmos/\",")
    println(io, "  \"retrieved\": ", j(RETRIEVED), ",")
    println(io, "  \"generated_by\": \"data/arrays/build_arrays.jl\",")
    println(io, "  \"observatory\": \"VLA\",")
    println(io, "  \"frame\": \"ITRF geocentric metres (the upstream files' coordsys=XYZ)\",")
    println(io, "  \"note\": \"position_m is [x, y, z] in the frame above, which is what the SDM Station.position column expects, so nothing is converted on the way in. pad is the VLA station name: arm letter plus station number.\",")
    println(io, "  \"arrays\": {")
    for (i, (c, a)) in enumerate(arrays)
        println(io, "    ", j(c), ": {")
        println(io, "      \"name\": ", j(a.name), ",")
        println(io, "      \"antennas\": [")
        n = n_antenna(a)
        for k in 1:n
            print(io, "        {\"antenna\": ", j(a.antennas[k]),
                  ", \"pad\": ", j(a.pads[k]),
                  ", \"diameter_m\": ", j(a.diameters[k]),
                  ", \"position_m\": ", position(@view a.positions[:, k]), "}")
            println(io, k == n ? "" : ",")
        end
        println(io, "      ]")
        print(io, "    }")
        println(io, i == length(arrays) ? "" : ",")
    end
    println(io, "  }")
    println(io, "}")
end

println("wrote $out ($(filesize(out)) bytes): ",
        join(["$c $(n_antenna(a))" for (c, a) in arrays], ", "))
