"""
    Calibration

  * `stefcal.jl`   – the core alternating least-squares solver.
  * `gaintable.jl` – `GainTable` solutions and `applycal!`.
  * `solve.jl`     – `solve_bandpass` (`:B`, per channel) and `solve_gains`
                     (`:G`, per solution interval), point-source model
                     (scalar or frequency-dependent).
  * `bandpass.jl`  – `smooth_bandpass`: smoothing along the channel axis and
                     filling the channels the per-channel solve could not reach,
                     gated on a leave-one-out estimate of the fill's own error.
  * `feedframe.jl` – the feed-rotation term `P` (`parallactic_table`) and the
                     receptor basis the data is in (`feed_basis`).
  * `leakage.jl`   – the D-term solve (`solve_leakage`), linear in the leakages
                     and, optionally, in the calibrator's own polarisation.
  * `crosshand.jl` – the absolute polarisation angle (`solve_crosshand_phase`)
                     against the Perley–Butler 2013 EVPA table, and the delay
                     and per-window phase models fitted to it
                     (`crosshand_delay`).
  * `fluxscale.jl` – Perley–Butler 2017 calibrator spectra (`setjy_flux`,
                     `setjy_model`) and secondary-calibrator flux
                     bootstrapping (`fluxscale`).
  * `diagnostics.jl` – whether a calibration actually fitted: `chisq`,
                     `closure_phase`, `closure_amplitude`, `gain_ratio_spread`.
"""
module Calibration

using LinearAlgebra
using StaticArrays
using Statistics

using ..Data
using ..Data: VisibilityDataset

include("stefcal.jl")
include("gaintable.jl")
include("solve.jl")
include("bandpass.jl")
include("feedframe.jl")
include("leakage.jl")
include("crosshand.jl")
include("fluxscale.jl")
include("diagnostics.jl")

export GainTable, stefcal, applycal!, merge_spw, jones, is_diagonal
export parallactic_table, feed_basis, solve_leakage, dterms, smooth_dterms
export solve_crosshand_phase, setjy_polarisation, crosshand_delay
export solve_bandpass, solve_gains, solve_selfcal, smooth_bandpass, compose_gains
export setjy_flux, setjy_model, fluxscale, spectral_fit
export chisq, closure_phase, closure_amplitude, triangles, quadrilaterals
export gain_ratio_spread, rejection_summary, interpolate_gains
export gain_snr, snr_summary

end 
