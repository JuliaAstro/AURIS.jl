function write_sdm(dir::AbstractString, sim::SimulationResult;
                   truth::Bool=true, verbose::Bool=true)
    scn = sim.scenario
    u = UIDMinter(scn)
    core, extras, _ = build_tables(sim, u)

    ds = SDMDataSet(
        abspath(dir), asdm_entity(u),
        core["Main"], core["ConfigDescription"], core["DataDescription"],
        core["SpectralWindow"], core["Polarization"], core["Antenna"],
        core["Station"], core["Field"], core["State"], core["Scan"],
        core["Subscan"], core["Processor"], core["CorrelatorMode"], core["ExecBlock"],
        extras, Dict{String,BDFFile}(), String[])

    write(dir, ds)

    verbose && @info "writing SDM dataset" dir scans=length(scn.scans) size=human_bytes(dataset_bytes(scn))
    for i in eachindex(scn.scans)
        sd = scan_visibilities(sim, i; T=ComplexF32)
        path = joinpath(dir, "ASDMBinary", bdffilename(bdf_uid(u, i)))
        write_scan_bdf(path, sim, u, i, sd)
        verbose && @info "  scan $i/$(length(scn.scans))" field=scn.fields[scn.scans[i].field].name intent=scn.scans[i].intent integrations=length(sd.times) bytes=human_bytes(filesize(path))
    end

    if truth
        write_truth(string(dir, ".truth.json"), sim; imagedir=string(dir, ".truth"))
    end
    dir
end

function simulate_and_write(dir::AbstractString, scn::Scenario, sky::SkyModel;
                            corruptions::AbstractVector{<:Corruption}=default_corruptions(),
                            seed::Integer=0, kwargs...)
    sim = simulate(scn, sky; corruptions, seed)
    write_sdm(dir, sim; kwargs...)
    sim
end
