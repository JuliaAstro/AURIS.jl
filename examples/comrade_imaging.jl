using AURIS
using Comrade
using Optimization, OptimizationLBFGSB, Enzyme
using VLBIImagePriors, Distributions
using Printf, Random, Statistics

import AURIS.Simulation as Sim
import Accessors            

args = copy(ARGS)
i = findfirst(==("--outdir"), args)
outdir = if i === nothing
    mktempdir()
else
    i == length(args) && error("--outdir requires a directory")
    args[i+1]
end
mkpath(outdir)
sdm = joinpath(outdir, "target.sdm")

const NPIX = 64          
const CELLFRAC = 3       
const MAXITERS = 2000

scn = Sim.vla_scenario(config = :C, band = :L,
                       nspw = 2, nchan = 16, nantenna = 9,
                       integration_time = 60.0, ncycle = 2,
                       fluxcal_duration = 180.0, phasecal_duration = 120.0,
                       target_duration = 300.0,
                       npix = 256)
println(scn)

fld = scn.fields[3]
target = Sim.SkyModel([
    Sim.GaussianSource(fld.ra, fld.dec; I = 1.2, spectral_index = -0.7,
                       major = deg2rad(30 / 3600), minor = deg2rad(15 / 3600),
                       pa = deg2rad(40)),
    Sim.PointSource(fld.ra + deg2rad(40 / 3600) / cos(fld.dec), fld.dec;
                    I = 0.4, spectral_index = -0.5)]; name = "SIM_TARGET")

sim = Sim.simulate(scn, Sim.standard_skies(scn, target);
                   corruptions = Sim.Corruption[
                       Sim.ThermalNoise(),
                       Sim.Gains(amp_rms = 0.03, phase_rms_deg = 10.0,
                                 timescale = 3600.0, drift_deg_per_hour = 2.0),
                       Sim.Bandpass()],
                   seed = 7)
println(sim)
@printf("simulating and writing %s …\n", sdm)
t_sim = @elapsed Sim.write_sdm(sdm, sim; verbose = false)
@printf("  %.0f s\n\n", t_sim)

ν = Sim.reference_frequency(scn)
flux_true = sum(Sim.stokes(c, ν)[1] for c in target.components)

t_cal = @elapsed res = run_pipeline(sdm; npix = 256, cellfrac = CELLFRAC,
                                    niter = 2000, nmajor = 6, outdir, verbose = false)
println(pipeline_report(res))
@printf("pipeline: %.0f s\n\n", t_cal)
t = only(res.targets)
ds = AURIS.SDM.open_sdm(sdm)
names = [a.name for a in ds.antennas]
v = load_visibility_dataset(ds; intent = "OBSERVE_TARGET", T = ComplexF32)
flag_edges!(v)
applycal!(v, res.bandpass, only(values(res.gains_phase)))
statwt!(v)
println(v)

obs = comrade_table(v; names, chanavg = 1, timeavg = 1, freq_label = :spw)
dt = Comrade.datatable(Comrade.arrayconfig(obs))
beam = inv(maximum(hypot.(dt.U, dt.V)))
cell = nyquist_cell(obs) / CELLFRAC
@printf("\nComrade table: %d visibilities, %.1f″ diffraction beam, %.2f″ cell (%.2f× Nyquist)\n",
        length(obs), rad2deg(beam) * 3600, rad2deg(cell) * 3600, nyquist_cell(obs) / cell)


grid = comrade_grid(NPIX, cell; obs)

function binned(model, cellin, npix, cellout)
    a = zeros(npix, npix)
    nc = size(model, 1)
    cc, c0 = nc ÷ 2 + 1, npix ÷ 2 + 1
    for j in axes(model, 2), i in axes(model, 1)
        model[i, j] == 0 && continue
        ii = round(Int, (i - cc) * cellin / cellout) + c0
        jj = round(Int, (j - cc) * cellin / cellout) + c0
        (1 <= ii <= npix && 1 <= jj <= npix) && (a[ii, jj] += model[i, j])
    end
    a .= max.(a, 0)
    a .+= 1e-3 * sum(a) / length(a)      
    a ./ sum(a)
end
mimg = IntensityMap(binned(t.model, t.cell, NPIX, cell), grid)
cprior = corr_image_prior(grid, obs)

@sky function sky(grid; mimg, cprior)
    c ~ cprior
    σimg ~ truncated(Normal(0.0, 1.0); lower = 0.0)
    ftot ~ Uniform(0.1, 5.0)
    rast = apply_fluctuations(CenteredLR(), mimg, σimg .* c.params)
    pimg = parent(rast)
    @. pimg = ftot * pimg
    return ContinuousImage(rast, BSplinePulse{3}())
end

post = VLBIPosterior(sky(grid; mimg, cprior), obs)
@printf("posterior dimension %d (%d × %d pixels)\n", dimension(post), NPIX, NPIX)

rng = Xoshiro(5)
x0 = prior_sample(rng, post)
fill!(x0.sky.c.params, 0.0)
x0 = Accessors.@set x0.sky.σimg = 0.1
x0 = Accessors.@set x0.sky.ftot = clamp(t.model_flux, 0.2, 4.9)

t_opt = @elapsed xopt, sol = comrade_opt(post, LBFGSB(); initial_params = x0,
                                        maxiters = MAXITERS, g_tol = 1e-1)
img = parent(intensitymap(skymodel(post, xopt), grid))
chi2dof = Comrade.chi2(post, xopt)[1] / (2 * length(obs))
@printf("optimiser: %s after %.0f s\n", sol.retcode, t_opt)
string(sol.retcode) == "MaxIters" &&
    println("  note: LBFGSB stopped without meeting g_tol, so this is an approximate " *
            "mode; `comrade_sample` is what turns it into a posterior")

Sim.write_sky_fits(joinpath(outdir, "SIM_TARGET.comrade.fits"), img;
                   ra = fld.ra, dec = fld.dec, cell = cell, freq = ν,
                   object = "SIM_TARGET", origin = "Comrade",
                   comment = "Comrade MAP from AURIS-calibrated visibilities")

function stage_chi2(res, prefix)
    for st in res.stages, (k, val) in st.info
        startswith(st.name, prefix) && startswith(k, "χ²") && return val
    end
    "not reported"
end

println("\nStokes I of SIM_TARGET")
@printf("  true sky        %.4f Jy total, %d components\n", flux_true, length(target.components))
@printf("  CLEAN           %.4f Jy in the model, peak %.1f mJy/beam, rms %.2f mJy, beam %.0f″ × %.0f″\n",
        t.model_flux, 1e3 * t.peak, 1e3 * t.rms,
        rad2deg(t.beam[1]) * 3600, rad2deg(t.beam[2]) * 3600)
@printf("  Comrade MAP     %.4f Jy total, peak %.4f Jy/pixel, χ²/dof %.3f\n",
        sum(img), maximum(img), chi2dof)
@printf("  Comrade / true  %.3f in total flux\n", sum(img) / flux_true)
@printf("  χ²/dof          %.2f from Comrade; the pipeline measured %s on the phase calibrator\n",
        chi2dof, stage_chi2(res, "phase calibrator"))

println("\noutputs in $outdir")
println("  $(joinpath(outdir, "SIM_TARGET.image.fits"))     CLEAN, Jy/beam")
println("  $(joinpath(outdir, "SIM_TARGET.comrade.fits"))   Comrade MAP, Jy/pixel")