asdm_string_array(v) = string("1 ", length(v), " ", join(v, " "))
asdm_string_array(v::AbstractString) = asdm_string_array([v])

_tag(name::AbstractString, i::Integer) = Tag(name, i)
_atime(ns::Integer) = ArrayTime(Int64(ns))
_interval(ns::Integer) = Interval(Int64(ns))

function build_tables(sim::SimulationResult, u::UIDMinter)
    scn = sim.scenario
    arr = scn.array
    nant = n_antenna(scn)
    nspw = n_spw(scn)
    t0, t1 = observation_span(scn)
    lat, lon, alt = site(arr)

    execblock = _tag("ExecBlock", 0)
    procid = _tag("Processor", 0)
    modeid = _tag("CorrelatorMode", 0)
    polid = _tag("Polarization", 0)
    cfgid = _tag("ConfigDescription", 0)
    sbid = _tag("SBSummary", 0)
    stateid = _tag("State", 0)

    stations = [Station(_tag("Station", i - 1), arr.pads[i],
                        AbstractFloat[arr.positions[1, i], arr.positions[2, i],
                                      arr.positions[3, i]],
                        "ANTENNA_PAD", _atime(t0))
                for i in 1:nant]

    antennas = [Antenna(_tag("Antenna", i - 1), arr.antennas[i], "UNDEFINED",
                        "GROUND_BASED", arr.diameters[i],
                        AbstractFloat[0.0, 0.0, 0.0], AbstractFloat[0.0, 0.0, 0.0],
                        _atime(t0), _tag("Station", i - 1), nothing)
                for i in 1:nant]

    spws = [SpectralWindow(_tag("SpectralWindow", i - 1), s.baseband, s.sideband,
                           s.nchan, centre_frequency(s), "NONE",
                           total_bandwidth(s), "SQUARE",
                           (s.freq_start, s.chan_step, s.chan_width),
                           "BITS_8x8", abs(s.chan_width), s.name,
                           false, true, abs(s.chan_width),
                           nothing, nothing, nothing, nothing, nothing, nothing,
                           "TOPO", nothing)
            for (i, s) in enumerate(scn.spws)]

    ct = scn.corrtypes
    products = Matrix{String}(undef, 2, length(ct))
    for (k, c) in enumerate(ct)
        products[1, k] = string(c[1])
        products[2, k] = string(c[2])
    end
    polarizations = [Polarization(polid, collect(ct), products)]

    datadescs = [DataDesc(_tag("DataDescription", i - 1), polid,
                          _tag("SpectralWindow", i - 1), nothing) for i in 1:nspw]

    switchcycles = [SwitchCycle(_tag("SwitchCycle", 0), AbstractFloat[1.0],
                                AbstractFloat[0.0 0.0], AbstractFloat[0.0],
                                [_interval(0)], nothing, nothing)]

    configs = [ConfigDesc(cfgid, 1, "CROSS_AND_AUTO", ["AP_UNCORRECTED"],
                          "CORRELATOR", "FULL_RESOLUTION",
                          [_tag("Antenna", i - 1) for i in 1:nant],
                          [_tag("DataDescription", i - 1) for i in 1:nspw],
                          Integer[0 for _ in 1:nant], procid,
                          [_tag("SwitchCycle", 0) for _ in 1:nspw],
                          nothing, nothing, nothing)]

    processors = [Processor(procid, modeid, "CORRELATOR", "EVLA_WIDAR")]

    bbnames = unique(s.baseband for s in scn.spws)
    modes = [CorrelatorMode(modeid, bbnames, Integer[1 for _ in bbnames], "NORMAL", 1,
                            ["TIM", "BAL", "BAB", "SPP", "POL"],
                            ["UNDEFINED" for _ in bbnames], "EVLA_WIDAR")]

    states = [State(stateid, "NONE", true, false, true, 1.0)]

    fields = Field[]
    sources = Source[]
    for (i, f) in enumerate(scn.fields)
        dir = AbstractFloat[f.ra f.dec]          
        push!(fields, Field(_tag("Field", i - 1), f.name, 0, dir, dir, dir,
                            _atime(t0), f.code, i - 1))
        for s in 1:nspw
            push!(sources, Source(i - 1, (_atime(t0), _interval(t1 - t0)),
                                  _tag("SpectralWindow", s - 1), f.code,
                                  AbstractFloat[f.ra, f.dec],
                                  AbstractFloat[0.0, 0.0], f.name,
                                  "J2000", nothing, nothing, nothing, nothing,
                                  nothing, nothing, nothing, nothing, nothing,
                                  nothing, nothing, nothing, nothing, nothing,
                                  nothing, nothing, nothing, nothing, nothing,
                                  nothing, nothing, nothing, nothing, nothing,
                                  nothing))
        end
    end

    fr = corruption(sim, RealizedFeedRotation)
    recept(i) = fr === nothing ? 0.0 : fr.receptor_angle[i]
    bandname = "EVLA_" * band(scn.band).name
    feeds = Feed[]
    receivers = Receiver[]
    for s in 1:nspw
        push!(receivers, Receiver(s - 1, _tag("SpectralWindow", s - 1),
                                  (_atime(t0), _interval(t1 - t0)),
                                  bandname, bandname,
                                  AbstractFloat[centre_frequency(scn.spws[s])],
                                  "NOSB", ["NOSB"]))
        for i in 1:nant
            push!(feeds, Feed(_tag("Antenna", i - 1), _tag("SpectralWindow", s - 1),
                              (_atime(t0), _interval(t1 - t0)), 0,
                              AbstractFloat[0.0 0.0], AbstractFloat[0.0 0.0],
                              asdm_string_array(unique(string(c[1]) for c in ct)),
                              AbstractFloat[1.0, 0.0, 1.0, 0.0],
                              AbstractFloat[recept(i), recept(i)], Integer[s - 1],
                              nothing, nothing, nothing, nothing, nothing))
        end
    end

    scans = Scan[]
    subscans = Subscan[]
    mains = Data[]
    sizes = Int64[]
    for (i, sc) in enumerate(scn.scans)
        nint = n_integration(scn, sc)
        st = utc_to_tai_ns(sc.start)
        en = scan_end(scn, sc)
        mid, span = scan_midpoint(scn, sc)
        fname = scn.fields[sc.field].name
        intents = String.(split(sc.intent, ','))

        push!(scans, Scan(i, (_atime(st), _atime(en)), 1, intents,
                          ["NONE" for _ in intents], [false for _ in intents],
                          fname, execblock, nothing, nothing, nothing))
        push!(subscans, Subscan(i, 1, (_atime(st), _atime(en)), fname, intents[1],
                                Integer[nint], execblock, "STANDARD", nothing))

        nbytes = Int64(scan_bytes(scn, i))
        push!(sizes, nbytes)
        push!(mains, Data(_atime(mid), nant, "INTEGRATION", _interval(span), nint,
                          i, 1, nbytes,
                          entity_ref(bdf_uid(u, i), "ASDMBinaryTable"),
                          cfgid, execblock, _tag("Field", sc.field - 1), [stateid]))
    end

    blocks = [ExecBlock(execblock, (_atime(t0), _atime(t1)), 1,
                        entity_ref(execblock_uid(u), "ExecBlock"),
                        entity_ref(project_uid(u, scn.project), "ObsProject"),
                        arr.name, scn.telescope, scn.observer, "SIMULATED",
                        (alt, lon, lat),
                        [_tag("Antenna", i - 1) for i in 1:nant], sbid,
                        _atime(t1), nothing, nothing, nothing)]

    sbsummaries = [SBSummary(sbid,
                             entity_ref(sbsummary_uid(u), "SchedBlock"),
                             entity_ref(project_uid(u, scn.project), "ObsProject"),
                             entity_ref(obsunit_uid(u), "ObsUnitSet"),
                             reference_frequency(scn), bandname, "OBSERVATORY",
                             _interval(t1 - t0),
                             asdm_string_array("INTERFEROMETRY"),
                             ["Simulated dataset for pipeline validation"],
                             1, asdm_string_array("UNSPECIFIED"),
                             nothing, nothing, nothing)]

    core = Dict{String,Any}(
        "Main" => make_table(u, "Main", mains),
        "Antenna" => make_table(u, "Antenna", antennas),
        "ConfigDescription" => make_table(u, "ConfigDescription", configs),
        "CorrelatorMode" => make_table(u, "CorrelatorMode", modes),
        "DataDescription" => make_table(u, "DataDescription", datadescs),
        "ExecBlock" => make_table(u, "ExecBlock", blocks),
        "Field" => make_table(u, "Field", fields),
        "Polarization" => make_table(u, "Polarization", polarizations),
        "Processor" => make_table(u, "Processor", processors),
        "Scan" => make_table(u, "Scan", scans),
        "SpectralWindow" => make_table(u, "SpectralWindow", spws),
        "State" => make_table(u, "State", states),
        "Station" => make_table(u, "Station", stations),
        "Subscan" => make_table(u, "Subscan", subscans))

    extras = Dict{String,Any}(
        "Source" => make_table(u, "Source", sources),
        "Feed" => make_table(u, "Feed", feeds),
        "Receiver" => make_table(u, "Receiver", receivers),
        "SwitchCycle" => make_table(u, "SwitchCycle", switchcycles),
        "SBSummary" => make_table(u, "SBSummary", sbsummaries))

    core, extras, sizes
end
