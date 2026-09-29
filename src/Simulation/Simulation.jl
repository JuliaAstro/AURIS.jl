"""
    Simulation
  * `data.jl`     – bundled JSON reference tables (`datapath`, `read_data_json`).
  * `geometry.jl` – TAI/UTC time scales, ITRF→J2000 (u,v,w), geodesy and the
                    parallactic angle, held independently of `Data/uvw.jl`
                    (`Data` rotates baselines, this rotates the basis) so that
                    the cross-check in the test suite is not a tautology.
  * `arrays.jl`   – `AntennaArray`, `vla_config`, receiver bands and SEFDs.
  * `setups.jl`   – WIDAR sampler sets and the standard EVLA correlator tunings.
  * `scenario.jl` – `Scenario`: array, spectral windows, fields, scans, timing
                    and imaging grid; `vla_scenario`, `polcal_scenario`.
  * `sky.jl`      – `PointSource`/`GaussianSource` with closed-form transforms,
                    and the Perley–Butler flux and polarisation scales.
  * `calibrators.jl` – the NRAO VLA Calibrator List and searches over it.
  * `predict.jl`  – exact analytic visibilities, component by component.
  * `beam.jl`     – primary beam models (`CosCubeBeam`, `GaussianBeam`).
  * `corrupt.jl`  – gains, bandpass, atmosphere, pointing, feed rotation,
                    leakage, RFI and thermal noise, each retaining its truth.
  * `simulate.jl` – `simulate`: corrupted visibilities plus the exact values
                    used to corrupt them.
  * `skyimage.jl` – render a `SkyModel` onto a pixel grid; FITS output.
  * `truth.jl`    – ground-truth JSON and truth images.
  * `validate.jl` – score a `PipelineResult` against the truth that made it.
  * `sdm/`        – the SDM writer: `entities.jl` (uid minting), `tables.jl`,
                    `bdfxml.jl` (BDF header/subset XML), `bdfwrite.jl` (BDF
                    binary) and `write.jl` (`write_sdm`).

Conventions, fixed by the SDM/BDF format and by the reader in `Loader/SDM`:

| Quantity | Convention |
|---|---|
| Antenna positions | ITRF geocentric metres |
| Baseline | `B = r(ant2) − r(ant1)`, `ant1 < ant2` |
| Baseline order | `(1,2), (1,3), (2,3), (1,4), …` |
| Visibility array | `(npol, nchan, nspw, nbaseline, ntime)` |
| Polarisation order | `RR, RL, LR, LL` (or `XX, XY, YX, YY`) |
| Time | `Int64` nanoseconds since MJD 0, TAI |
| Directions | radians, J2000 |
| Gain application | `V_obs = gᵢ(p) · conj(gⱼ(q)) · V_true` |
| Fourier kernel | `V = Σ S · exp(-2πi(ul + vm + w(n−1)))`, `n = √(1−l²−m²)` |
"""
module Simulation

using Dates
using LinearAlgebra
using Printf
using Random
using StaticArrays
using Statistics
import JSON3
import FITSFiles
using FITSFiles: Card, HDU, fits
using SatelliteToolboxTransformations: r_ecef_to_eci, PEF, J2000, ITRF, GCRF, get_Δat
using ScienceDataModel
using ScienceDataModel: writebdf, writetable, torow, bdffilename,
                        SPWFormat, BinaryType, BDFHeader, BDFSubset, BDFFile

import ..Data: parallactic_coverage

include("data.jl")
include("geometry.jl")
include("arrays.jl")
include("setups.jl")
include("scenario.jl")
include("sky.jl")
include("calibrators.jl")
include("predict.jl")
include("beam.jl")
include("corrupt.jl")
include("simulate.jl")
include("skyimage.jl")
include("truth.jl")
include("sdm/entities.jl")
include("sdm/tables.jl")
include("sdm/bdfxml.jl")
include("sdm/bdfwrite.jl")
include("sdm/write.jl")
include("validate.jl")

export AntennaArray, vla_config, vla_arrays, read_casa_cfg, subarray, balanced_subarray,
       n_antenna, n_baseline, baseline_pairs, baseline_vectors,
       array_centre, site, max_baseline, Band, band, band_for, BANDS,
       feed_basis, receptor_names, corrtypes_for
export SamplerSet, SAMPLERS, sampler_set, baseband_names,
       CorrelatorSetup, correlator_setup, spectral_windows, list_setups,
       STANDARD_SETUPS, DEFAULT_SAMPLER, channel_width, frequency_range, tuning_span_ok
export SpectralWindowSpec, FieldSpec, ScanSpec, ImagingGrid, Scenario,
       vla_scenario, polcal_scenario, smoke_scenario, frequencies, centre_frequency,
       total_bandwidth, n_spw, n_pol, n_chan, n_integration, total_integrations,
       integration_times, scan_midpoint, observation_span, dataset_bytes, scan_bytes,
       CATALOGUE, catalogue_position, catalogue_flux, catalogue_spectrum, build_spws,
       field_intents
export SkyComponent, PointSource, GaussianSource, SkyModel, stokes,
       direction_cosines, visibility_shape, perley_butler_flux, calibrator_component,
       PERLEY_BUTLER_2017, PERLEY_BUTLER_2013_POL, perley_butler_polarisation,
       fractional_polarisation, polarisation_angle
export Calibrator, CalibratorBand, vla_calibrators, calibrator, calibrator_band,
       calibrator_quality, calibrator_field, find_calibrators, nearest_calibrator,
       angular_separation, is_flux_calibrator, n_band,
       FLUX_CALIBRATORS, POLARISATION_ANGLE_CALIBRATORS, UNPOLARISED_CALIBRATORS
export predict_scan, predict_scan!, scan_uvw, corr_from_stokes
export PrimaryBeamModel, CosCubeBeam, GaussianBeam, beam_power, beam_response, beam_fwhm
export Corruption, RealizedCorruption, realize, SmoothProcess,
       ThermalNoise, RealizedNoise, Gains, RealizedGains, gain,
       Bandpass, RealizedBandpass, bandpass, Atmosphere, RealizedAtmosphere,
       atmospheric_phase, Pointing, RealizedPointing, pointing_offset,
       PrimaryBeam, RealizedPrimaryBeam, RFI, RealizedRFI, RFILine, RFIBurst,
       rfi_amplitude, receptor_indices, n_receptor, polarisation_index,
       FeedRotation, RealizedFeedRotation, feed_angle, feed_rotation_matrix,
       Leakage, RealizedLeakage, leakage, leakage_matrix
export UIDMinter, build_tables, bdf_header_xml, bdf_subset_xml, auto_products,
       cross_float_count, auto_float_count, cross_byte_count, auto_byte_count,
       build_bdf, write_scan_bdf, write_sdm, simulate_and_write, human_bytes
export GainScore, FlagScore, ImageScore, LeakageScore, ValidationReport,
       score_gains, score_flagging, score_image, score_leakage, validate,
       read_fits_image, read_fits_cube, truth_on_grid, convolve_beam
export truth_dict, write_truth, write_truth_images
export reference_frequency, imaging_cell, render_sky, render_stokes_cube,
       polarised_intensity, write_sky_fits
export SimulationResult, simulate, default_corruptions, corruption, ScanData,
       sky_for, sky_for_scan, standard_skies,
       scan_visibilities, beam_factors, apply_gains!, add_rfi!, add_noise!,
       scan_parallactic
export uvw!, uvw_matrix, uvw_basis, itrf_to_j2000, geodetic, geodetic_up,
       local_sidereal_time, elevation, parallactic_angle, transit_time,
       tai_ns_to_jd_utc, utc_to_tai_ns, tai_ns_to_utc

end
