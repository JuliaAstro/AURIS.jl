struct StageLog
    name    :: String
    elapsed :: Float64
    info    :: Vector{Pair{String,String}}
end

struct TargetImage
    field_name :: String
    scans      :: Vector{Int}
    cell       :: Float64
    beam       :: NTuple{3,Float64}
    peak       :: Float64
    rms        :: Float64
    niter      :: Int
    model_flux :: Float64
    restored   :: Matrix{Float64}
    residual   :: Matrix{Float64}
    model      :: Matrix{Float64}
    stokes     :: Array{Float64,3}
    path       :: String
end

const FluxResult = NamedTuple{(:value, :scatter, :alpha, :alpha_err, :ref_freq),
                              NTuple{5,Float64}}

struct PipelineResult
    refant      :: Int
    refant_name :: String
    ranking     :: Vector{Int}
    bandpass    :: GainTable
    gains_flux  :: GainTable
    gains_phase :: Dict{String,GainTable}
    flux        :: Dict{String,FluxResult}
    leakage     :: Dict{String,GainTable}
    crosshand   :: Dict{String,GainTable}
    targets     :: Vector{TargetImage}
    stages      :: Vector{StageLog}
end

okfrac(g::GainTable) = count(g.ok) / max(length(g.ok), 1)
med_amp(g::GainTable) = (a = abs.(g.gains[g.ok]); isempty(a) ? NaN : median(a))
med_finite(x) = (f = filter(isfinite, x); isempty(f) ? NaN : median(f))
fmt(x; digits=2) = !isfinite(x) ? "n/a" :
    digits == 0 ? string(round(Int, x)) : string(round(x; digits))

sanitize(name::AbstractString) =
    strip(replace(name, r"[^A-Za-z0-9+\-.]+" => "_"), '_')

function band_label(ds::SDM.SDMDataset, cid)
    fallback = "config" * string(SDM.id_index(cid))
    ci = findfirst(c -> c.configDescriptionID == cid, ds.configDescriptions)
    ci === nothing && return fallback
    ddids = ds.configDescriptions[ci].dataDescriptionID
    isempty(ddids) && return fallback
    di = findfirst(d -> d.raw["dataDescriptionId"] == ddids[1], ds.datadescs)
    di === nothing && return fallback
    si = findfirst(s -> s.raw["spectralWindowId"] == ds.datadescs[di].spwID, ds.spws)
    si === nothing && return fallback
    m = match(r"^EVLA_([^#]+)#", string(ds.spws[si].name))
    m === nothing ? fallback : String(m.captures[1])
end

resid_rms(res) = 1.4826 * median(abs.(res))

function fit_quality(v::VisibilityDataset, model; refant::Int=0)
    all(v.flags) && return (chi2red = NaN, robust = NaN, nsamp = 0, sigma = NaN,
                            closure_deg = NaN)
    statwt!(v)
    χ = chisq(v, model)
    cl = closure_phase(v; refant).phase
    good = filter(isfinite, vec(cl))
    σ = [1 / sqrt(Float64(w)) for w in v.weights if w > 0]
    (chi2red = χ.red, robust = χ.robust, nsamp = χ.nsamp,
     sigma = isempty(σ) ? NaN : median(σ),
     closure_deg = isempty(good) ? NaN : rad2deg(sqrt(mean(abs2, good))))
end

function solve_gain_chain!(v::VisibilityDataset; solint_ns::Integer, refant::Int,
                           ampsolint_ns::Integer = 0, model = 1.0,
                           interp::Symbol = :linear, max_gap_ns::Integer = 0)
    if ampsolint_ns <= 0
        G = solve_gains(v; solint_ns, refant, model)
        applycal!(v, G; interp, max_gap_ns)
        return G
    end
    Gp = solve_gains(v; solint_ns, refant, model, mode = :phase)
    applycal!(v, Gp; interp, max_gap_ns)
    Ga = solve_gains(v; solint_ns = ampsolint_ns, refant, model, mode = :amp)
    applycal!(v, Ga; interp, max_gap_ns)
    compose_gains(Gp, Ga)
end

fit_info(q) = ["χ² (1 expected)" => fmt(q.chi2red; digits=3) * " mean, " *
                                   fmt(q.robust; digits=3) * " median, over " *
                                   string(q.nsamp) * " samples",
               "measured noise" => fmt(1e3 * q.sigma; digits=2) * " mJy per visibility",
               "closure phase rms" => fmt(q.closure_deg; digits=2) * "°"]

const C_LIGHT_PIPE = 299_792_458.0

function antenna_uv_extent(ds::SDM.SDMDataset, main)
    p = [a.position for a in ds.antennas]
    b = 0.0
    for i in eachindex(p), j in i+1:length(p)
        d = hypot(p[i][1] - p[j][1], p[i][2] - p[j][2], p[i][3] - p[j][3])
        d > b && (b = d)
    end
    νmax = maximum(maximum(s.chanFreq) for s in ds.spws)
    b * νmax / C_LIGHT_PIPE
end

function sample_pool(::Type{T}, dims::Tuple, scratch) where {T}
    scratch === nothing && return Array{T}(undef, dims)
    path, io = mktemp(scratch)
    a = Mmap.mmap(io, Array{T,length(dims)}, dims)
    close(io)
    rm(path; force = true)
    a
end

target_meta(v) = (ra = v.ra, dec = v.dec, name = v.field_name,
                  f0 = minimum(v.freqs), f1 = maximum(v.freqs),
                  dν = median(v.chan_width), jd = v.jd_utc[1])

function concat_samples!(parts::AbstractVector)
    M = sum(length(p[3]) for p in parts)
    nrow = parts[1][2] isa AbstractMatrix ? size(parts[1][2], 1) : 0
    uvw = Matrix{Float32}(undef, 3, M)
    vis = nrow == 0 ? Vector{ComplexF32}(undef, M) :
                      Matrix{ComplexF32}(undef, nrow, M)
    wt  = Vector{Float32}(undef, M)
    o = 0
    for i in eachindex(parts)
        u, z, w = parts[i]
        n = length(w)
        uvw[:, o+1:o+n] .= u
        nrow == 0 ? (vis[o+1:o+n] .= z) : (vis[:, o+1:o+n] .= z)
        wt[o+1:o+n] .= w
        o += n
        parts[i] = nothing      
    end
    empty!(parts)
    GC.gc(false)
    uvw, vis, wt
end

run_pipeline(sdm_path::AbstractString; kwargs...) =
    run_pipeline(SDM.open_sdm(sdm_path); kwargs...)

function run_pipeline(ds::SDM.SDMDataset;
                      target_scans = nothing,
                      refant::Int = 0,
                      solint_ns::Integer = 30_000_000_000,
                      interp::Symbol = :linear, max_gap_ns::Integer = 0,
                      bpfill::Bool = true, bpsmooth::Symbol = :none,
                      bpfillerr::Real = 0.1,
                      ampsolint_ns::Integer = 0, dtermfit::Int = 0,
                      dterm_refine::Int = 1, xhand::Symbol = :auto, nsigma::Real = 3.0,
                      npix::Int = 512,
                      cellfrac::Real = 4,
                      robust = nothing,
                      niter::Int = 3000,
                      nmajor::Int = 8,
                      major_frac::Real = 0.2,
                      do_statwt::Bool = true,
                      selfcal::Bool = false,
                      polcal::Bool = false,
                      chanavg::Int = 0,
                      chunk::Int = Imaging.DEFAULT_CHUNK,
                      scratch::Union{Nothing,AbstractString} = nothing,
                      T::Union{Nothing,Type{<:Complex}} = nothing,
                      combine_spw::Bool = true,
                      outdir = nothing,
                      verbose::Bool = true)
    vistype = T === nothing ? (polcal ? ComplexF32 : Complex{Float16}) : T
    stages = StageLog[]
    function stage!(name, t0, info::Vector{Pair{String,String}})
        push!(stages, StageLog(name, time() - t0, info))
        verbose && @info join(["pipeline: $name ($(round(time() - t0; digits=1)) s)";
                               ["  $k: $v" for (k, v) in info]], "\n")
    end
    outdir === nothing || mkpath(outdir)

    t0 = time()
    scanset(intent) = Set(s.scanNumber for s in scans_with_intent(ds, intent))
    flux_scans, phase_scans, tgt_scans =
        scanset("CALIBRATE_FLUX"), scanset("CALIBRATE_PHASE"), scanset("OBSERVE_TARGET")
    have_bdf(m) = isfile(SDM.bdf_path(ds, m))

    m_flux_all = [m for m in ds.mains if m.scanNumber in flux_scans]
    isempty(m_flux_all) && error("No scan has CALIBRATE_FLUX intent")
    if !any(have_bdf, m_flux_all)
        bdir = joinpath(ds.path, "ASDMBinary")
        error("No CALIBRATE_FLUX scan has BDF data: e.g. scan " *
              "$(m_flux_all[1].scanNumber) expects $(SDM.bdf_path(ds, m_flux_all[1]))" *
              (isdir(bdir) ? " ($(length(readdir(bdir))) entries in ASDMBinary)" :
                             " — $bdir does not exist"))
    end
    filter!(have_bdf, m_flux_all)

    cal_configs = sort!(unique([m.configDescriptionID for m in m_flux_all]);
                        by = SDM.id_index)
    calset    = Set(cal_configs)
    multiband = length(cal_configs) > 1
    band      = Dict(c => band_label(ds, c) for c in cal_configs)
    tag(name, cid) = multiband ? "$name ($(band[cid]))" : name

    function usable_integrations(m)
        w0, w1 = m.time - m.interval ÷ 2, m.time + m.interval ÷ 2
        lost = 0.0
        for f in ds.flags
            ov = min(w1, f.time + f.interval) - max(w0, f.time)
            ov > 0 && (lost += ov * length(Data.flag_antenna_numbers(f)))
        end
        span = Float64(m.interval) * length(ds.antennas)
        m.numIntegration * max(1.0 - lost / max(span, 1.0), 0.0)
    end

    m_flux = Dict(cid => (cands = [m for m in m_flux_all
                                   if m.configDescriptionID == cid];
                          cands[argmax(usable_integrations.(cands))])
                  for cid in cal_configs)

    wanted(m) = target_scans === nothing || m.scanNumber in target_scans
    m_phase = [m for m in ds.mains if m.scanNumber in phase_scans &&
               !(m.scanNumber in flux_scans) && have_bdf(m)]
    m_target = [m for m in ds.mains if m.scanNumber in tgt_scans &&
                have_bdf(m) && wanted(m)]
    n_uncal = count(m -> !(m.configDescriptionID in calset),
                    Iterators.flatten((m_phase, m_target)))
    n_uncal > 0 &&
        @warn "Dropping $n_uncal scans whose ConfigDescription has no flux calibrator"
    filter!(m -> m.configDescriptionID in calset, m_phase)
    filter!(m -> m.configDescriptionID in calset, m_target)

    pgroups = Dict{Tuple{String,String},Vector{CMain}}()   
    for m in m_phase
        push!(get!(pgroups, (m.fieldID, m.configDescriptionID), CMain[]), m)
    end
    tgroups = Dict{Tuple{String,String},Vector{CMain}}()
    for m in m_target
        push!(get!(tgroups, (m.fieldID, m.configDescriptionID), CMain[]), m)
    end
    isempty(tgroups) && error("No OBSERVE_TARGET scans selected")

    fname(fid) = field_by_id(ds, fid).name
    info = Pair{String,String}[
        "flux scan" => join(["$(m_flux[c].scanNumber) (" *
                             tag(fname(m_flux[c].fieldID), c) * ")"
                             for c in cal_configs], ", "),
        "phase calibrators" =>
            join(sort!(unique([tag(fname(f), c) for (f, c) in keys(pgroups)])), ", "),
        "target fields" =>
            join(sort!(unique([tag(fname(f), c) for (f, c) in keys(tgroups)])), ", "),
        "target scans" => join(sort!([m.scanNumber for m in m_target]), ", ")]
    multiband && pushfirst!(info,
        "bands" => join([band[c] for c in cal_configs], ", "))
    stage!("scan selection", t0, info)

    # Flux calibrator: flag, refant, bandpass, Jy-scale gains per config
    Bs  = Dict{String,GainTable}()
    Gfs = Dict{String,GainTable}()
    auto_ref = refant == 0
    refants  = Dict{String,Int}()
    rankings = Dict{String,Vector{Int}}()
    for cid in cal_configs
        t0 = time()
        vf = load_visibility_dataset(ds, [m_flux[cid]]; T = vistype)
        flag_edges!(vf)
        rfi_f = flag_rfi!(vf)
        rankings[cid] = auto_ref ? rank_refants(vf, ds) : Int[refant]
        ref = refants[cid] = rankings[cid][1]
        refinfo = auto_ref ?
            "$(ds.antennas[ref].name) (ranked: " *
            join([ds.antennas[a].name for a in rankings[cid][1:min(end, 5)]],
                 " > ") * " …)" :
            "$(ds.antennas[ref].name) (user-specified)"
        Sf = setjy_model(vf)
        polcal && applycal!(vf, parallactic_table(vf))
        Braw = solve_bandpass(vf; model = Sf, refant = ref)
        bp = smooth_bandpass(Braw; method = bpsmooth, fill_gaps = bpfill,
                             max_fill_err = bpfillerr)
        B  = bp.table
        applycal!(vf, B)
        Gf = solve_gain_chain!(vf; solint_ns, ampsolint_ns, refant = ref, model = Sf,
                               interp, max_gap_ns)
        Bs[cid], Gfs[cid] = B, Gf
        q = fit_quality(vf, Sf; refant = ref)
        stage!(tag("flux calibrator", cid), t0, vcat([
            "field" => vf.field_name,
            "RFI flagged" => fmt(100 * rfi_f) * " %",
            "refant" => refinfo,
            "model flux" => fmt(minimum(Sf)) * "–" * fmt(maximum(Sf)) * " Jy (Perley–Butler 2017)",
            "bandpass" => rejection_summary(Braw) * "; " * snr_summary(Braw),
            "bandpass channels" =>
                fmt(100 * okfrac(Braw); digits=1) * " % solved" *
                (bpfill ? " → " * fmt(100 * okfrac(B); digits=1) * " % after filling (" *
                          string(bp.nfill) * " filled, " * string(bp.nrefused) *
                          " refused; single-channel error " *
                          fmt(100 * med_finite(bp.fill_err); digits=1) *
                          " %)" : "") *
                (bpsmooth === :none ? "" :
                 ", $(bpsmooth)-smoothed (removed " *
                 fmt(med_finite(bp.resid); digits=4) * " rms)"),
            "gain" => rejection_summary(Gf) * "; " * snr_summary(Gf),
            "gain amp (≈1 expected)" => fmt(med_amp(Gf); digits=3)], fit_info(q)))
    end

    deadset = Set(cid for cid in cal_configs if count(Bs[cid].ok) == 0)
    for cid in deadset
        @warn "No valid bandpass solutions for band $(band[cid]); dropping its scans"
    end
    if !isempty(deadset)
        filter!(c -> !(c in deadset), cal_configs)
        isempty(cal_configs) && error("No band produced valid bandpass solutions")
        filter!(p -> !(p.first[2] in deadset), pgroups)
        filter!(p -> !(p.first[2] in deadset), tgroups)
        isempty(tgroups) &&
            error("No OBSERVE_TARGET scans left after dropping uncalibratable bands")
    end
    refant  = refants[cal_configs[1]]      
    ranking = rankings[cal_configs[1]]
    refname = ds.antennas[refant].name
    B  = merge_spw((Bs[c]  for c in cal_configs)...)
    Gf = merge_spw((Gfs[c] for c in cal_configs)...)

    # Polarisation angle and leakage.
    Xs = Dict{String,GainTable}()
    Ds = Dict{String,GainTable}()
    if polcal
        for cid in cal_configs
            t0 = time()
            info = Pair{String,String}[]
            angle_ms = [m for m in ds.mains if m.configDescriptionID == cid &&
                        have_bdf(m) && m.scanNumber in scanset("CALIBRATE_POL_ANGLE")]
            isempty(angle_ms) && !isnan(setjy_polarisation(
                    fname(m_flux[cid].fieldID), median(ds.spws[1].chanFreq) / 1e9)[1]) &&
                (angle_ms = [m_flux[cid]])
            leak_ms = [m for m in ds.mains if m.configDescriptionID == cid &&
                       have_bdf(m) && m.scanNumber in scanset("CALIBRATE_POL_LEAKAGE")]

            if isempty(angle_ms)
                @warn "No CALIBRATE_POL_ANGLE scan and no flux calibrator with a " *
                      "tabulated position angle: Q and U will be correct in magnitude " *
                      "and wrong in angle by an unmeasured constant."
            else
                va = load_visibility_dataset(ds, unique(angle_ms); T = vistype)
                flag_edges!(va)
                applycal!(va, parallactic_table(va))
                applycal!(va, Bs[cid])
                solve_gain_chain!(va; solint_ns, ampsolint_ns, refant = refants[cid],
                                  model = setjy_model(va), interp, max_gap_ns)
                all(va.flags) || statwt!(va)
                x  = solve_crosshand_phase(va; per_channel = true)
                want = xhand === :perchan ? :none : xhand === :delay ? :global : xhand
                xd = crosshand_delay(x, va.freqs; scope = want)
                Xs[cid] = xd.scope === :none ? x.table : xd.table
                span  = maximum(va.freqs) - minimum(va.freqs)
                swing = abs(2π * xd.tau * span)
                fpc = setjy_polarisation(va.field_name,
                                         median(va.freqs) / 1e9)[1]
                push!(info, "angle calibrator" =>
                      "$(va.field_name), EVPA $(fmt(rad2deg(x.evpa); digits=1))°, " *
                      "R−L phase " *
                      fmt(rad2deg(med_finite(x.angle)); digits=1) * "°")
                push!(info, "cross-hand delay" =>
                      fmt(1e9 * xd.tau; digits=2) * " ns (swing " *
                      fmt(rad2deg(swing); digits=1) * "°, scatter " *
                      fmt(rad2deg(xd.resid); digits=1) * "° vs " *
                      fmt(rad2deg(xd.sigma); digits=2) * "° thermal), using " *
                      (xd.scope === :none ? "the per-channel solve" :
                       "the :$(xd.scope) fit"))
                push!(info, "cross-hand models" =>
                      join([let f = xd.fits[k]
                                "$(k) χ² " * fmt(f.chi2red; digits=1) * " on " *
                                string(f.npar) * " par"
                            end for k in (:global, :offset, :window)
                            if haskey(xd.fits, k)], ", "))
                push!(info, "fractional polarisation" =>
                      fmt(100 * med_finite(x.fracpol); digits=2) *
                      " % measured vs " * fmt(100 * fpc; digits=2) * " % catalogue")
            end

            if isempty(leak_ms) && isempty(angle_ms)
                @warn "No polarisation calibrator of any kind; skipping the D-term solve"
            else
                unpol = !isempty(leak_ms)
                vd = load_visibility_dataset(ds, unpol ? leak_ms : unique(angle_ms); T = vistype)
                flag_edges!(vd)
                applycal!(vd, parallactic_table(vd))
                applycal!(vd, Bs[cid])
                solve_gain_chain!(vd; solint_ns, ampsolint_ns, refant = refants[cid],
                                  interp, max_gap_ns)
                haskey(Xs, cid) && applycal!(vd, Xs[cid])
                r = solve_leakage(vd; source_pol = !unpol, refine = dterm_refine)
                Dtab, dfit = r.table, nothing
                if dtermfit >= 0
                    dfit = smooth_dterms(Dtab, vd.freqs; order = dtermfit)
                    Dtab = dfit.table
                end
                Ds[cid] = Dtab
                dm = dterms(Dtab)
                good = filter(x -> isfinite(real(x)) && isfinite(imag(x)), vec(dm))
                span = parallactic_coverage(vd)[3]
                coh  = med_finite(r.coherence)
                push!(info, "leakage calibrator" =>
                      "$(vd.field_name)" * (unpol ? " (unpolarised)" :
                       " (polarised; solved with the source's own Q and U)"))
                push!(info, "D-terms" =>
                      "rms " * fmt(100 * sqrt(mean(abs2, good)); digits=2) * " %, " *
                      "residual " *
                      fmt(med_finite(r.resid); digits=4) * ", ok " *
                      fmt(100 * okfrac(r.table); digits=1) * " %")
                dfit === nothing || push!(info, "D-term spectrum" =>
                      "order $(dtermfit) fit, channels " *
                      fmt(100 * okfrac(r.table); digits=1) * " % → " *
                      fmt(100 * okfrac(Dtab); digits=1) * " %, removed " *
                      fmt(med_finite(dfit.resid); digits=4) * " rms")
                push!(info, "leakage conditioning" =>
                      "parallactic span " * fmt(rad2deg(span); digits=1) *
                      "°, feed coherence " * fmt(coh; digits=3) *
                      " (0 spread, 1 degenerate), κ " *
                      fmt(med_finite(r.cond); digits=1))
                if !unpol && (rad2deg(span) < 45 || coh > 0.9)
                    @warn "The leakage calibrator covers only " *
                          "$(round(rad2deg(span); digits=1))° of parallactic angle " *
                          "(feed coherence $(round(coh; digits=3))). Solving for the " *
                          "source's polarisation alongside the leakage needs a wide " *
                          "track; these D-terms will contain some of the calibrator's " *
                          "own Q and U."
                end
                unpol || push!(info, "calibrator polarisation" =>
                      fmt(100 * median(abs.(vec(r.source_pol))); digits=2) * " % fitted")
            end
            isempty(info) || stage!(tag("polarisation", cid), t0, info)
        end
    end

    # Phase calibrators: gains + fluxscale bootstrap per field × config
    phase_tables = Dict{Tuple{String,String},GainTable}()   
    gains_phase  = Dict{String,GainTable}()                 
    flux = Dict{String,FluxResult}()
    for ((fid, cid), ms) in sort!(collect(pgroups);
                                  by = p -> (SDM.id_index(p.first[2]),
                                             minimum(m.time for m in p.second)))
        t0 = time()
        vp = load_visibility_dataset(ds, ms; T = vistype)
        flag_edges!(vp)
        rfi_p = flag_rfi!(vp)
        polcal && applycal!(vp, parallactic_table(vp))
        applycal!(vp, Bs[cid])
        Gp = solve_gain_chain!(vp; solint_ns, ampsolint_ns, refant = refants[cid],
                               interp, max_gap_ns)
        νspw = [median(view(vp.freqs, :, k)) for k in 1:Data.n_spw(vp)]
        fs = fluxscale(Gp, Gfs[cid]; freqs = νspw)
        S, dS = fs.S0, fs.S0_err
        pname = tag(vp.field_name, cid)
        phase_tables[(fid, cid)] = fs.table
        gains_phase[pname] = fs.table
        flux[pname] = (value = S, scatter = dS, alpha = fs.alpha,
                       alpha_err = fs.alpha_err, ref_freq = fs.ref_freq)
        q = fit_quality(vp, 1.0; refant = refants[cid])
        stage!("phase calibrator $pname", t0, vcat([
            "scans" => join(sort!([m.scanNumber for m in ms]), ", "),
            "RFI flagged" => fmt(100 * rfi_p) * " %",
            "gain" => rejection_summary(fs.table) * "; " * snr_summary(fs.table),
            "bootstrapped flux" => fmt(S; digits=3) * " ± " * fmt(dS; digits=3) *
                                   " Jy at " * fmt(fs.ref_freq / 1e9; digits=3) * " GHz",
            "spectral index" => fmt(fs.alpha; digits=2) * " ± " *
                                fmt(fs.alpha_err; digits=2) *
                                " over " * string(count(isfinite, fs.spw_flux)) *
                                " spw (fit χ² " * fmt(fs.chi2red; digits=2) * ")"],
            fit_info(q)))
    end

    function table_for(ms)
        cid  = ms[1].configDescriptionID
        keys_c = [k for k in keys(phase_tables) if k[2] == cid]
        isempty(keys_c) && return Gfs[cid]
        tmid = median([m.time for m in ms])
        _, key = findmin(Dict(k => minimum(abs(m.time - tmid) for m in pgroups[k])
                              for k in keys_c))
        phase_tables[key]
    end

    # Targets: apply, flag, weight, CLEAN, optional self-cal, FITS
    targets = TargetImage[]
    for ((fid, cid), ms) in sort!(collect(tgroups);
                                  by = p -> minimum(m.time for m in p.second))
        t0 = time()
        vt = nothing                     
        rfi_t = 0.0; nsc = 0
        chi_lo, chi_hi = Inf, -Inf       
        pol_here = polcal && SDM.bdf_geometry(ds, ms[1])[4] == 4
        tname = ""
        function prepare!(v)
            lo, hi, _ = parallactic_coverage(v)
            chi_lo = min(chi_lo, lo); chi_hi = max(chi_hi, hi)
            flag_edges!(v)
            polcal && applycal!(v, parallactic_table(v))
            applycal!(v, Bs[cid], table_for(ms); interp, max_gap_ns)
            if polcal && Data.n_pol(v) == 4
                haskey(Xs, cid) && applycal!(v, Xs[cid])
                haskey(Ds, cid) && applycal!(v, Ds[cid])
            end
            rfi_t += flag_rfi!(v); nsc += 1
            do_statwt && !all(v.flags) && statwt!(v)
            v
        end

        na, nspwm, nchanm, npolm, _ = SDM.bdf_geometry(ds, ms[1])
        uvmax = antenna_uv_extent(ds, ms[1])
        cell0 = 1 / (2 * uvmax) / cellfrac
        wavg = chanavg == 0 ?
            smearing_chanavg(median(ds.spws[1].chanFreq), abs(ds.spws[1].chanWidth[1]),
                             uvmax; npix, cell = cell0, nchan = nchanm) :
            max(chanavg, 1)
        Mbound = sum(m.numIntegration for m in ms) *
                 (na * (na - 1) ÷ 2) * nspwm * cld(nchanm, wavg)
        pbytes = Mbound * (3 * 4 + (pol_here ? 4 : 1) * 8 + 4)
        pdir = scratch == "" ? nothing :
               scratch === nothing ? (pbytes > 2^30 ? tempdir() : nothing) : scratch
        pdir === nothing || (verbose && @info(
            "pipeline: sample pool of " * fmt(pbytes / 2^30; digits = 2) *
            " GiB memory-mapped under " * pdir))
        uvw3   = sample_pool(Float32, (3, Mbound), pdir)
        visall = pol_here ? sample_pool(ComplexF32, (4, Mbound), pdir) :
                            sample_pool(ComplexF32, (Mbound,), pdir)
        wtall  = sample_pool(Float32, (Mbound,), pdir)
        meta   = nothing
        nsamp  = 0

        if !selfcal
            for m in sort(ms; by = x -> x.time)
                v = prepare!(load_visibility_dataset(ds, [m]; T = vistype))
                if !all(v.flags)
                    isempty(tname) && (tname = tag(v.field_name, cid))
                    nsamp += pol_here ?
                        stokes_samples!(uvw3, visall, wtall, nsamp, v; chanavg = wavg) :
                        uvw_samples!(uvw3, visall, wtall, nsamp, v; chanavg = wavg)
                    meta === nothing && (meta = target_meta(v))
                end
                v = nothing
                GC.gc()          
            end
        else
            vt = prepare!(load_visibility_dataset(ds, ms; T = vistype))
            if !all(vt.flags)
                tname = tag(vt.field_name, cid)
                nsamp = pol_here ?
                    stokes_samples!(uvw3, visall, wtall, 0, vt; chanavg = wavg) :
                    uvw_samples!(uvw3, visall, wtall, 0, vt; chanavg = wavg)
                meta = target_meta(vt)
            end
        end
        if nsamp == 0
            @warn "All data flagged for target field $fid after calibration; skipping"
            continue
        end
        rfi_t /= max(nsc, 1)

        visall = pol_here ? view(visall, :, 1:nsamp) : view(visall, 1:nsamp)
        wtall  = view(wtall, 1:nsamp)
        uv     = view(uvw3, 1:2, 1:nsamp)

        function image()
            cell = 1 / (2 * uv_extent(uv)) / cellfrac
            wt = robust === nothing ? wtall :
                 briggs_weights(uv, wtall; npix, cell, robust)
            r = pol_here ?
                cs_clean_iquv(uv, visall, wt; npix, cell, gain = 0.1, niter, nsigma,
                              nmajor, major_frac, chunk) :
                cs_clean(uv, visall, wt; npix, cell, gain = 0.1, niter, nsigma,
                         nmajor, major_frac, chunk)
            r, cell
        end
        r, cell = image()
        plane(a) = ndims(a) == 3 ? a[:, :, 1] : a
        cube = pol_here ? r.restored : zeros(0, 0, 0)
        info = Pair{String,String}["scans" => join(sort!([m.scanNumber for m in ms]), ", "),
                                   "RFI flagged" => fmt(100 * rfi_t) * " %",
                                   "weighting" => (do_statwt ? "statwt" : "natural") *
                                                  (robust === nothing ? "" : ", Briggs robust=$(robust)"),
                                   "samples" => "$(nsamp) after averaging $(wavg) " *
                                                "channel" * (wavg == 1 ? "" : "s") *
                                                (selfcal ? "" : ", harvested scan by scan"),
                                   "parallactic coverage" =>
                                       fmt(rad2deg(chi_lo); digits=1) * "° to " *
                                       fmt(rad2deg(chi_hi); digits=1) * "° (span " *
                                       fmt(rad2deg(chi_hi - chi_lo); digits=1) * "°)"]
        if selfcal && !pol_here && vt !== nothing && sum(r.model) > 0
            mv = predict_dataset_vis(vt, r.model, cell)
            Gs = solve_selfcal(vt, mv; mode = :phase, solint_ns,
                               refant = refants[cid], combine_spw)
            if count(Gs.ok) > 0
                applycal!(vt, Gs; interp, max_gap_ns)
                dr0 = maximum(r.restored) / resid_rms(r.residual)
                r, cell = image()
                ph = median(abs.(rad2deg.(angle.(Gs.gains[Gs.ok]))))
                push!(info, "self-cal" => "phase-only, ok " *
                      fmt(100 * okfrac(Gs); digits=1) * " %, median |φ| " *
                      fmt(ph; digits=1) * "°, DR ×" *
                      fmt(maximum(r.restored) / resid_rms(r.residual) / dr0))
            else
                push!(info, "self-cal" => "no valid solutions; kept transferred calibration")
            end
        end

        peak = maximum(plane(r.restored))
        rms  = resid_rms(plane(r.residual))
        path = ""
        if outdir !== nothing
            path = joinpath(outdir, sanitize(tname) * ".image.fits")
            write_fits(path, pol_here ? cube : r.restored;
                       ra = meta.ra, dec = meta.dec, cell,
                       freq = (meta.f0 + meta.f1) / 2,
                       bandwidth = meta.f1 - meta.f0 + meta.dν,
                       beam = r.beam, object = meta.name,
                       date_obs = Dates.format(Dates.julian2datetime(meta.jd),
                                               dateformat"yyyy-mm-ddTHH:MM:SS.sss"))
        end
        if outdir !== nothing && pol_here
            for (k, name) in enumerate(("I", "Q", "U", "V"))
                write_fits(joinpath(outdir, sanitize(tname) * ".image.$name.fits"),
                           cube[:, :, k];
                           ra = meta.ra, dec = meta.dec, cell,
                           freq = (meta.f0 + meta.f1) / 2,
                           bandwidth = meta.f1 - meta.f0 + meta.dν,
                           beam = r.beam, object = meta.name)
            end
            push!(info, "Stokes" => "I Q U V, joint Q/U CLEAN, shared PSF")
        end
        casec = cell * 180 / π * 3600
        append!(info, ["CLEAN" => "$(pol_here ? r.iters[1] : r.iters) components, " *
                                  "model flux " *
                                  fmt(sum(plane(r.model)); digits=3) * " Jy",
                       "beam" => fmt(r.beam[1] * 206265; digits=1) * "″ × " *
                                 fmt(r.beam[2] * 206265; digits=1) * "″ (cell " *
                                 fmt(casec; digits=1) * "″)",
                       "peak / rms / DR" => fmt(1e3 * peak) * " mJy / " *
                                            fmt(1e3 * rms) * " mJy / " *
                                            fmt(peak / rms; digits=0)])
        isempty(path) || push!(info, "FITS" => path)
        stage!("target $tname", t0, info)
        push!(targets, TargetImage(tname,
                                   sort!([m.scanNumber for m in ms]), cell,
                                   r.beam, peak, rms,
                                   pol_here ? r.iters[1] : r.iters,
                                   sum(plane(r.model)),
                                   plane(r.restored), plane(r.residual),
                                   plane(r.model), cube, path))
    end

    result = PipelineResult(refant, refname, ranking, B, Gf, gains_phase, flux,
                            Ds, Xs, targets, stages)

    if outdir !== nothing
        anames = [a.name for a in ds.antennas]
        export_gains(joinpath(outdir, "bandpass.csv"), B; names = anames)
        export_gains(joinpath(outdir, "gains_flux.csv"), Gf; names = anames)
        for (name, g) in gains_phase
            export_gains(joinpath(outdir, "gains_" * sanitize(name) * ".csv"), g;
                         names = anames)
        end
        export_summary(joinpath(outdir, "summary.csv"), result)
        open(joinpath(outdir, "report.md"), "w") do io
            print(io, pipeline_report(result;
                dataset = get(ds.observation.raw, "execBlockUID", "")))
        end
        verbose && @info "pipeline: outputs written" outdir
    end
    result
end
