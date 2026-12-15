# Changelog

## Unreleased

### Gaia reference without the Heidelberg service
* **`gaia-reference` no longer stops when the Gaia TAP service of ARI
  Heidelberg fails** (HTTP 500 from 2026-12-11). After four failed attempts,
  the DR4 sources of each field come from the Gaia DR4 bulk files of ESA
  (`gaiaref.cdn_cone`: the files of the level-12 HEALPix pixels of the cone,
  read by HTTP range requests, as the DR4 XP spectra already were), and the
  DR4 flags and DR3 XP spectra from the ESA archive. The ESA archive is not
  used for the cones: it cuts a synchronous result at 50,000 rows without an
  error, a field can have 600,000 sources, and an anonymous asynchronous job
  stops after 60 s.
* **A result that a TAP service can have cut raises an error** instead of
  being used.

### Public repository
* **The repository and the walkthrough are public.** The Pages workflow
  publishes `docs/showcase` as it is.
* **Removed:** the stellar-label test (`validation/measure_stellar_labels.py`)
  and its step in the walkthrough, and the spectrum browser (`site/`,
  `scripts/build_site_data.py`, `scripts/serve_site.py`). They are not part
  of the verification of the Level 1 spectra.
* **Credit:** `README.md` gives the 4MOST acknowledgment, the license of the
  Gaia values in the walkthrough, and the sources of the line lists.

### ESO data access policy: credit and download limit
* **Downloads:** all downloads of one process together use at most five
  connections to the ESO data portal (`ops.ingest.MAX_CONNECTIONS`), for any
  `--nproc` and `--connections`. The ESO data access policy asks for at most
  five concurrent downloads. The defaults were 4 files over 8 connections
  each.
* **Credit:** `README.md` and the footer of the walkthrough give the ESO
  acknowledgment with the programme IDs, the license of the raw frames
  (CC BY 4.0, © ESO) and the Gaia credit.

### A night starts at 17:00 UT
* **Night of a frame:** `ops.ingest.night_of` and `ops.archive.night_of_mjd`
  now take the date of the start time minus 17 hours (`NIGHT_START_UT`), not
  minus 12 hours: a night runs from solar noon to solar noon at Paranal
  (16:42 UT). On 2026-12-06 the day calibrations ended at 13:03 UT; the 36
  arcs and lamp flats after 12:00 UT went to night 2026-12-06, and night
  2026-12-05 was not reduced ("need lamp flats and an arc"). No other frame
  of the public archive (2026-11-26 to 2026-12-07) starts between 12:00 and
  22:00 UT, so no other night changes.
* **`specforge refile RAW_DIR LEDGER [--dry-run]`** (`ops.ingest.refile`):
  moves the stored frames and their ledger entries to the night of the
  present convention. No file is replaced.

### Gaia DR4 support and full four-night verification
* **Gaia DR4 XP flux calibration:** Added native Gaia DR4 continuous XP support
  in `ops.gaiaxp` and `ops.fluxcal` alongside DR3 (`51/55` BP/RP parameters,
  basis IDs `0/1`, `634-642 nm` merge window, official `C5PPV-204` input
  coefficient correction, Parquet and ECSV auto-detection, matching
  `gaiaxpy 3.0.0` to `< 1e-15` relative precision). Added a sparse-exposure
  fallback in `ops.fluxcal` that relaxes Gaia `non_single_star` and
  `phot_variable_flag` cuts only when an exposure has fewer than 9 strict
  calibrators.
* **Gaia DR4 reference builder & nightly CLI:** Added `--release {dr3,dr4}` to
  `specforge gaia-reference` (fetching DR4 `all_source_flags` and downloading
  continuous XP spectra directly from ESA's HEALPix-indexed VOParquet archive
  across all 12 base-4 faces `0-9, A, B`) and `--gaia-release` to
  `specforge nightly`. Updated `pyproject.toml` `fluxcal` extra to use
  `gaiaxpy>=3.0.0` on Python 3.11+ while preserving `gaiaxpy==2.1.4` on
  Python 3.10.
* **Validation against Gaia DR4:** Updated `validation/measure_velocities.py`
  to auto-skip the DR3-only Katz et al. (2023) `grvs_mag >= 11` correction on
  DR4 (`ref_epoch >= 2017.0`), updated `validation/check_photometry.py` for
  Parquet XP tables, and verified all Gaia-dependent targets across the full
  four-night dataset (`docs/validation_4most.md`, "Gaia DR4 verification").

## 0.2.0 (2026-12-05)

Full four-night 4MOST reduction (`2026-11-26` to `2026-11-29`; 90 science
exposures, 810 arm exposures, 270 L1 containers). Every performance target in
`README.md` is met (`docs/validation_4most.md`).

### Wavelengths, resolving power, and sky
* **Wavelength tilt and scale curve:** Added comb-slope-plus-offset tilt
  correction and an 8-knot block scale curve for LRS green and red arms
  (`fiber.pipeline.wavelength_tilts`, `scale_curve`), removing the LRS green
  arch and stabilizing sky-line uniformity across each arm.
* **Blue-arm fiber shifts:** Blue arms inherit per-fiber sky-line velocity
  shifts from their green partner arm (`FiberArm.sky_shift_from`,
  `partner_shifts`), reducing HRS blue Gaia RV scatter from 0.79 to 0.56 km/s.
* **Comb drift uncertainty:** Removed constant per-fiber comb offsets before
  measuring drift errors (`comb_drift_errors`) and added `SF DRIFT_PAIR_ERR_KMS`
  for repeat-exposure velocity comparisons. Exposures without simultaneous comb
  interpolate cleanly from the night's drift curve.
* **Field-edge sky model:** Added radial and slit sky-throughput profiles
  (`throughput_profile`, `slit_profile`), radially varying shrinkage scatter
  (`scatter_profile`), and an 8-bin wavelength sky-shape correction
  (`throughput_shape`) for edge fibers beyond 1.05 deg.
* **Resolving power:** Measured per-fiber LSF FWHM from comb lines with Voigt
  etalon deconvolution (`fiber.comb.lsf_fwhm`, `LSF_FWHM_PIX`), exported to L1
  `FIBINFO.RESOLUTION`.

### Halo, detector, and noise model
* **Two-pass isotropic fiber halo:** Separated first-pass (12-pitch) and
  second-pass (26-pitch) halo profiles, added isotropic along-dispersion
  smoothing (`fiber.extract.along_kernel`), fixed near-halo strength with
  asymmetric row-dependent terms (`halo_rows.json`, `scripts/build_halo_rows.py`),
  and kept fitted far-halo scaling (`applied_crosstalk`). All 810 arm exposures
  now pass sky residual `chi^2_nu` within `0.8-1.2` (max 1.11).
* **Detector charge traps:** Masked 10 charge-trap / dead rows across the
  detectors (`Detector.traps`, `scripts/measure_detector_traps.py`).
* **Noise floor:** Replaced per-block noise-floor fits with fixed
  spectrograph values (`NOISE_FLOOR`: 0.0020 HRS measured from 549 bright
  repeat pairs, 0.0014 LRS; `validation/measure_noise_floor.py`).

### Flux calibration, L1 products, and operations
* **Common flux scale:** Tied all three arms of each spectrograph to the red
  arm's sky throughput relative to its radial/slit profile (`flux_scale`),
  eliminating 6% inter-arm steps and moonlight flux trends.
* **Integrated Gaia XP flux calibration:** Moved Gaia DR3 reference download
  and sensitivity calibration into the package and unattended nightly cycle
  (`specforge gaia-reference`, `specforge flux-calibrate`, `ops.nightly.flux_step`),
  populating `SENSFUNC_<ARM>` in all 270 L1 containers.
* **Fast L1 comparison:** Added User-Manual L1 reader to `specforge compare`
  (`--reader-a/--reader-b l1`) with indexed matching and 1/40-pixel step.
* **Removed unused legacy paths:** Pruned unreachable non-4MOST detector,
  echelle, halo, photometry, and pre-0.2.0 branches with bit-identical product
  verification (`153/153` on reference night `2026-11-27`). Removed redundant
  `SF SKY_ZERO_APPLIED_KMS` header keys.

### Validation suite and web pages
* Added Payne Zero template library builder (`scripts/build_template_library.py`)
  and forward-model RV fit with hot-star noise-error floor and split-spectrum
  error check (`validation/check_velocity_errors.py`).
* Added external validation tools: SkyMapper DR4 3-way photometry
  (`check_photometry.py`), GALAH DR4 equivalent widths (`check_equivalent_widths.py`),
  public galaxy redshifts (`check_redshifts.py`), focal-plane ETC comparison
  (`measure_snr_etc.py --seeing focal`), and real-exposure regression check
  (`check_regression.py` against `validation/reference/20261127.json`).
* Added the interactive 12-step pipeline walkthrough and scorecard
  (`docs/showcase/`, `scripts/build_showcase.py`).

## 0.1.0 (2026-11-30)

Initial 4MOST verification release:

* `qmost` instrument definition (4-amplifier detectors, measured gains and read
  noise, 824-position slit layout, `FIBINFO`/`METROLOGY` quality bitmasks).
* Dense-slit fiber tracing, shared profile extraction with crosstalk/halo,
  joint 3-arm Fabry-Perot comb + seeded ThAr wavelength calibration with tilted
  HRS slitlets, comb-plus-sky drift model, and half-pixel spline sky subtraction
  with expected-flux variances and moonlight continuum gradient.
* ESO TAP archive ingest (`specforge ingest`, `reconcile`), unattended nightly
  pipeline (`specforge nightly`), User-Manual L1 container export
  (`specforge export-l1`), QC pages (`specforge qc-pages`), SQLite fiber
  database (`specforge archive`), and differential comparison (`specforge compare`).
* Core validation tools (`measure_targets.py`, `measure_velocities.py`,
  `measure_snr_etc.py`, `measure_telluric_zero.py`, `compare_products.py`).
