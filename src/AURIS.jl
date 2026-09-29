module AURIS

include("Components.jl")
using .Components

include("Loader/Loader.jl")
using .Loader

include("Data/Data.jl")
using .Data

include("Flagging/Flagging.jl")
using .Flagging

include("Calibration/Calibration.jl")
using .Calibration

include("Imaging/Imaging.jl")
using .Imaging

include("Pipeline/Pipeline.jl")
using .Pipeline

include("Simulation/Simulation.jl")

export Components, Loader, SDM, Data, Flagging, Calibration, Imaging, Pipeline,
       Simulation
export VisibilityDataset, load_visibility_dataset, statwt!, tsys_weights!
export parallactic_angles, feed_angles, parallactic_coverage
export flag_rfi!, flag_edges!, sumthreshold!
export GainTable, stefcal, applycal!, merge_spw, jones, is_diagonal
export parallactic_table, solve_leakage, dterms, smooth_dterms
export solve_crosshand_phase, setjy_polarisation, crosshand_delay
export solve_bandpass, solve_gains, solve_selfcal, smooth_bandpass, compose_gains
export setjy_flux, setjy_model, fluxscale, spectral_fit
export chisq, closure_phase, closure_amplitude, triangles, quadrilaterals
export gain_ratio_spread, rejection_summary, interpolate_gains
export gain_snr, snr_summary
export uv_samples, uvw_samples, uvw_samples!, stokes_samples, stokes_samples!
export count_samples, dirty_image, dirty_image_dft
export nyquist_cell, briggs_weights, chan_groups, smearing_chanavg
export grid_adjoint!, grid_psf, grid_residual!, degrid_subtract!, uv_extent
export dirty_beam, hogbom_clean, hogbom_clean_qu, fit_beam, restore
export predict_vis, predict_dataset_vis, cs_clean, cs_clean_iquv, thermal_noise
export dirty_image_w, dirty_image_wdft, predict_vis_w, cs_clean_w
export write_fits
export rank_refants, run_pipeline, pipeline_report, export_gains, export_summary
export PipelineResult, TargetImage

function comrade_table end

function time_blocks end

function comrade_grid end

export comrade_table, time_blocks, comrade_grid

end