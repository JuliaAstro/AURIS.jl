using AURIS
using AURIS.Simulation
using Dates, Printf, Statistics

args = copy(ARGS)
i = findfirst(==("--outdir"), args)
outdir = if i === nothing
    mktempdir()
else
    i == length(args) && error("--outdir requires a directory")
    args[i+1]
end
mkpath(outdir)
sdm = joinpath(outdir, "polcal.sdm")

scn = polcal_scenario(config = :C, band = :L,
                      nspw = 2, nchan = 16, nantenna = 8,
                      integration_time = 120.0,
                      ncycle = 4, nvisit = 1,
                      anglecal_duration = 720.0,
                      leakagecal_duration = 900.0,
                      phasecal_duration = 240.0,
                      target_duration = 600.0,
                      npix = 256,
                      date = Date(2024, 6, 15))

println(scn)
for f in eachindex(scn.fields)
    _, _, span = parallactic_coverage(scn, f)
    @printf("  field %d  %-12s %-34s %5.1f° of parallactic angle\n", f,
            scn.fields[f].name, join(sort!(collect(field_intents(scn, f))), ","),
            rad2deg(span))
end

fld = scn.fields[4]
target = SkyModel([
    PointSource(fld.ra, fld.dec; I = 1.0, fracpol = 0.10, polangle = deg2rad(0),
                V = 0.03, spectral_index = -0.7),
    PointSource(fld.ra + deg2rad(0.06) / cos(fld.dec), fld.dec - deg2rad(0.04);
                I = 0.35, fracpol = 0.08, polangle = deg2rad(45), V = -0.01),
    GaussianSource(fld.ra - deg2rad(0.05) / cos(fld.dec), fld.dec + deg2rad(0.05);
                   I = 0.50, fracpol = 0.15, polangle = deg2rad(120),
                   major = deg2rad(40 / 3600), minor = deg2rad(20 / 3600),
                   pa = deg2rad(30))]; name = "SIM_TARGET")

sim = simulate(scn, standard_skies(scn, target);
               corruptions = Corruption[ThermalNoise(), Gains(), Bandpass(),
                                        FeedRotation(), Leakage(amp_rms = 0.03)],
               seed = 2026)
println(sim)

@printf("simulating and writing %s …\n", sdm)
t_sim = @elapsed write_sdm(sdm, sim; verbose = false)
@printf("  %.0f s\n\n", t_sim)

t_cal = @elapsed res = run_pipeline(sdm; polcal = true, npix = 256, cellfrac = 3,
                                    niter = 2000, nmajor = 6, outdir, verbose = false)
println(pipeline_report(res))
@printf("pipeline: %.0f s\n\n", t_cal)

ν = reference_frequency(scn)
D = res.leakage[only(keys(res.leakage))]
truth = corruption(sim, RealizedLeakage)
d_true = [leakage(truth, a, r, ν) for r in 1:2, a in 1:n_antenna(scn)]
ls = score_leakage(dterms(D), sim; freq = ν, antenna_map = D.antennas)
println("leakage")
@printf("  true |d|                 %.4f rms over %d antennas\n",
        sqrt(mean(abs2, d_true)), n_antenna(scn))
@printf("  recovered                %s\n", ls)
@printf("  residual / true          %.1f %%\n",
        100 * ls.rms_residual / sqrt(mean(abs2, d_true)))

t = only(res.targets)
pk = argmax(@view t.stokes[:, :, 1])
p_img = fractional_polarisation(t.stokes)[pk]
χ_img = polarisation_angle(t.stokes)[pk]
c = first(target.components)
p_true = fractional_polarisation(c, ν)
χ_true = polarisation_angle(c, ν)
Δχ = rad2deg(rem(χ_img - χ_true, π, RoundNearest))       
println("\ntarget, at the Stokes I peak")
@printf("  fractional polarisation  %.2f %%   (true %.2f %%)\n",
        100 * p_img, 100 * p_true)
@printf("  position angle           %+.1f°   (true %+.1f°, off by %+.1f°)\n",
        rad2deg(χ_img), rad2deg(χ_true), Δχ)

println()
println(validate(res, sim; outdir, truthdir = sdm * ".truth"))

println("outputs in $outdir")