_comp_dict(c::PointSource) = Dict{String,Any}(
    "type" => "point", "ra_deg" => rad2deg(c.ra), "dec_deg" => rad2deg(c.dec),
    "I" => c.I, "Q" => c.Q, "U" => c.U, "V" => c.V,
    "fracpol" => c.I == 0 ? 0.0 : hypot(c.Q, c.U) / c.I,
    "polangle_deg" => rad2deg(0.5 * atan(c.U, c.Q)),
    "rm_rad_m2" => c.rm,
    "spectral_index" => c.spectral_index, "ref_freq_hz" => c.ref_freq)

_comp_dict(c::GaussianSource) = merge(
    _comp_dict(PointSource(c.ra, c.dec, c.I, c.Q, c.U, c.V, c.spectral_index,
                           c.ref_freq, c.rm)),
    Dict{String,Any}("type" => "gaussian",
                     "major_arcsec" => rad2deg(c.major) * 3600,
                     "minor_arcsec" => rad2deg(c.minor) * 3600,
                     "pa_deg" => rad2deg(c.pa)))

_proc_dict(p::SmoothProcess) = Dict{String,Any}(
    "amp" => p.amp, "period_s" => p.period, "phase" => p.phase)

_corr_dict(c::RealizedNoise) = Dict{String,Any}(
    "kind" => "thermal_noise", "sefd_jy" => c.sefd, "efficiency" => c.efficiency,
    "sigma_jy" => c.sigma)

_corr_dict(c::RealizedGains) = Dict{String,Any}(
    "kind" => "gains", "amp_rms" => c.amp_rms, "phase_rms_rad" => c.phase_rms,
    "drift_rad_per_s" => c.drift, "t0_ns" => c.t0, "n_receptor" => c.nrec,
    "rl_phase_rad" => c.rl,
    "amp_process" => _proc_dict(c.ampproc), "phase_process" => _proc_dict(c.phaseproc),
    "note" => "the phase process is per antenna and shared by its receptors; the " *
              "R−L difference is the static rl_phase_rad")

_corr_dict(c::RealizedBandpass) = Dict{String,Any}(
    "kind" => "bandpass", "ripple_amp" => c.amp, "ripple_phase" => c.ampphase,
    "rolloff" => c.rolloff, "phase_slope_rad" => c.slope, "ripple_periods" => c.periods)

_corr_dict(c::RealizedAtmosphere) = Dict{String,Any}(
    "kind" => "atmosphere", "phase_rms_rad" => c.phase_rms,
    "ref_freq_hz" => c.ref_freq, "t0_ns" => c.t0, "process" => _proc_dict(c.proc))

_corr_dict(c::RealizedPointing) = Dict{String,Any}(
    "kind" => "pointing", "rms_rad" => c.rms, "t0_ns" => c.t0,
    "l_process" => _proc_dict(c.lproc), "m_process" => _proc_dict(c.mproc))

_corr_dict(c::RealizedPrimaryBeam) = Dict{String,Any}(
    "kind" => "primary_beam", "model" => string(nameof(typeof(c.model))),
    "fwhm_1ghz_deg" => rad2deg(c.model.fwhm_1ghz))

_corr_dict(c::RealizedFeedRotation) = Dict{String,Any}(
    "kind" => "feed_rotation", "basis" => String(c.basis),
    "latitude_deg" => rad2deg.(c.lat), "longitude_deg" => rad2deg.(c.lon),
    "receptor_angle_deg" => rad2deg.(c.receptor_angle),
    "position_itrf_m" => [collect(c.positions[:, i]) for i in axes(c.positions, 2)],
    "note" => "feed angle = parallactic_angle(jd, position_itrf, ra, dec) + " *
              "receptor_angle; the parallactic angle is measured to the J2000 pole")

_corr_dict(c::RealizedLeakage) = Dict{String,Any}(
    "kind" => "leakage", "amp_rms" => c.amp_rms, "ref_freq_hz" => c.ref_freq,
    "d_real" => real.(c.d0), "d_imag" => imag.(c.d0),
    "slope_real" => real.(c.slope), "slope_imag" => imag.(c.slope),
    "note" => "d(nu) = d0 * (1 + slope * (nu/ref_freq - 1)); " *
              "index order is [receptor, antenna]")

_corr_dict(c::RealizedRFI) = Dict{String,Any}(
    "kind" => "rfi", "decorr_length_m" => c.decorr_length,
    "detect_threshold_sigma" => c.detect_threshold,
    "lines" => [Dict("spw" => l.spw, "chan" => l.chan, "width_chan" => l.width,
                     "amplitude_jy" => l.amplitude, "period_s" => l.period,
                     "duty" => l.duty, "phase" => l.phase) for l in c.lines],
    "bursts" => [Dict("spw" => b.spw, "chan_lo" => b.chan_lo, "chan_hi" => b.chan_hi,
                      "t_start_ns" => b.t_start, "t_end_ns" => b.t_end,
                      "amplitude_jy" => b.amplitude) for b in c.bursts])

function truth_dict(sim::SimulationResult)
    scn = sim.scenario
    t0, t1 = observation_span(scn)
    Dict{String,Any}(
        "format" => "AURIS.Simulation ground truth v1",
        "seed" => Int(sim.seed),
        "scenario" => Dict{String,Any}(
            "name" => scn.name,
            "array" => scn.array.name,
            "band" => String(scn.band),
            "telescope" => scn.telescope,
            "project" => scn.project,
            "n_antenna" => n_antenna(scn),
            "n_baseline" => n_baseline(scn),
            "antennas" => scn.array.antennas,
            "pads" => scn.array.pads,
            "integration_time_s" => scn.integration_time,
            "corrtypes" => scn.corrtypes,
            "feed_basis" => String(feed_basis(scn)),
            "receptors" => collect(receptor_names(feed_basis(scn))),
            "start_ns" => t0, "end_ns" => t1,
            "start_utc" => string(tai_ns_to_utc(t0)),
            "spws" => [Dict("name" => s.name, "nchan" => s.nchan,
                            "freq_start_hz" => s.freq_start,
                            "chan_step_hz" => s.chan_step,
                            "chan_width_hz" => s.chan_width,
                            "baseband" => s.baseband) for s in scn.spws],
            "fields" => [Dict("name" => f.name, "ra_deg" => rad2deg(f.ra),
                              "dec_deg" => rad2deg(f.dec), "code" => f.code)
                         for f in scn.fields],
            "scans" => [Dict("scan" => i, "field" => sc.field,
                             "field_name" => scn.fields[sc.field].name,
                             "intent" => sc.intent, "start_utc" => string(sc.start),
                             "duration_s" => sc.duration,
                             "n_integration" => n_integration(scn, sc))
                        for (i, sc) in enumerate(scn.scans)]),
        "skies" => [Dict{String,Any}(
                        "field" => scn.fields[i].name, "field_index" => i,
                        "name" => sk.name,
                        "components" => [_comp_dict(c) for c in sk.components])
                    for (i, sk) in enumerate(sim.skies)],
        "corruptions" => [_corr_dict(c) for c in sim.corruptions])
end

function write_truth(path::AbstractString, sim::SimulationResult;
                     images::Bool=true, imagedir=nothing)
    d = truth_dict(sim)
    if images
        dir = imagedir === nothing ? string(path, ".images") : imagedir
        d["images"] = write_truth_images(dir, sim)
    end
    open(io -> JSON3.pretty(io, d), path, "w")
    path
end

function write_truth_images(dir::AbstractString, sim::SimulationResult)
    mkpath(dir)
    scn = sim.scenario
    pb = corruption(sim, RealizedPrimaryBeam)
    ν = reference_frequency(scn)
    bw = sum(total_bandwidth(s) for s in scn.spws)
    date_obs = string(tai_ns_to_utc(observation_span(scn)[1]))
    out = Dict{String,Any}[]

    for (fi, fld) in enumerate(scn.fields)
        any(sc -> sc.field == fi, scn.scans) || continue
        cell = imaging_cell(sim, fi)
        npix = scn.grid.npix
        base = replace(fld.name, r"[^A-Za-z0-9+\-.]+" => "_")

        sky = sky_for(sim, fi)
        intrinsic = render_stokes_cube(sky, fld.ra, fld.dec, npix, cell, ν)
        p1 = write_sky_fits(joinpath(dir, "$base.sky.fits"), intrinsic;
                            ra=fld.ra, dec=fld.dec, cell=cell, freq=ν, bandwidth=bw,
                            object=fld.name, telescope=scn.telescope, date_obs=date_obs,
                            comment="true sky before observation (intrinsic)")
        entry = Dict{String,Any}("field" => fld.name, "field_index" => fi,
                                 "npix" => npix, "cell_rad" => cell,
                                 "cell_arcsec" => rad2deg(cell) * 3600,
                                 "freq_hz" => ν, "intrinsic" => p1,
                                 "stokes" => ["I", "Q", "U", "V"],
                                 "total_flux_jy" => sum(@view intrinsic[:, :, 1]),
                                 "total_polarised_jy" =>
                                     sum(polarised_intensity(intrinsic)))
        if pb !== nothing
            app = render_stokes_cube(sky, fld.ra, fld.dec, npix, cell, ν; beam=pb.model)
            entry["apparent"] = write_sky_fits(
                joinpath(dir, "$base.sky.apparent.fits"), app;
                ra=fld.ra, dec=fld.dec, cell=cell, freq=ν, bandwidth=bw,
                object=fld.name, telescope=scn.telescope, date_obs=date_obs,
                comment="true sky x primary beam (apparent)")
            entry["apparent_flux_jy"] = sum(@view app[:, :, 1])
        end
        push!(out, entry)
    end
    out
end
