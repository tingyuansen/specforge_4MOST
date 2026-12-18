# Changelog

## Unreleased

### Gaia reference without the Heidelberg service
* **`gaia-reference` no longer stops when the Gaia TAP service of ARI
  Heidelberg fails** (HTTP 500 from 2026-12-11). After four failed attempts,
  the DR4 sources of each field come from the Gaia DR4 bulk files of ESA
  (`gaiaref.cdn_cone`). This function reads the files of the level-12 HEALPix
  pixels of the cone with HTTP range requests, as for the DR4 XP spectra. The
  DR4 flags and the DR3 XP spectra come from the ESA archive. The cones do not
  use the ESA archive. The archive cuts a synchronous result at 50,000 rows
  without an error. A field can have 600,000 sources. An anonymous
  asynchronous job stops after 60 s.
* **A TAP result that can be incomplete now raises an error.** Before this
  change, the code used the result.

### Documentation
* **The README and `CITATION.cff` cite the paper.** Ting & Saad (2026),
  arXiv:2612.23084, submitted to the Research Notes of the AAS.
* **`docs/algorithms.md` has two parts.** Part A gives the general steps and
  Part B the fiber steps, in the order of the reduction (B1 to B10). Old
  labels: C1, C2 and C3 are B1, B2 and B3. C10 is B4. C4, C5 and C6 are B5, B6
  and B7. C11, C12 and C13 are B8, B9 and B10.
* **`docs/validation_4most.md` gives the results of one reduction.** It names
  the Gaia release of each value and leads with Gaia DR4.
* **The documents use Simplified Technical English (ASD-STE100).**
* **`pyarrow` is in the `fluxcal` extra.** The Gaia DR4 bulk files need it.

### Public repository
* **The repository and the walkthrough are public.** The Pages workflow
  publishes `docs/showcase` as it is.
* **Removed:** the stellar-label test (`validation/measure_stellar_labels.py`)
  and its step in the walkthrough, and the spectrum browser (`site/`,
  `scripts/build_site_data.py`, `scripts/serve_site.py`). These parts do not
  verify the Level 1 spectra.
* **Credit:** `README.md` gives the 4MOST acknowledgment, the license of the
  Gaia values in the walkthrough, and the sources of the line lists.

### ESO data access policy: credit and download limit
* **Downloads:** All downloads of one process together use at most five
  connections to the ESO data portal (`ops.ingest.MAX_CONNECTIONS`). This
  limit applies for all values of `--nproc` and `--connections`. The ESO data
  access policy asks for at most five concurrent downloads. The previous
  defaults were 4 files with 8 connections each.
* **Credit:** `README.md` and the footer of the walkthrough give the ESO
  acknowledgment with the programme IDs. They also give the license of the raw
  frames (CC BY 4.0, © ESO) and the Gaia credit.

### A night starts at 17:00 UT
* **Night of a frame:** `ops.ingest.night_of` and `ops.archive.night_of_mjd`
  now take the date of the start time minus 17 hours (`NIGHT_START_UT`), not
  minus 12 hours. A night now runs from solar noon to solar noon at Paranal
  (16:42 UT). On 2026-12-06 the day calibrations ended at 13:03 UT. The 36
  arcs and lamp flats after 12:00 UT went to night 2026-12-06. The pipeline
  then did not reduce night 2026-12-05 ("need lamp flats and an arc"). No other
  night changes: no other frame of the public archive (2026-11-26 to
  2026-12-07) starts between 12:00 and 22:00 UT.
* **`specforge refile RAW_DIR LEDGER [--dry-run]`** (`ops.ingest.refile`):
  moves the stored frames and their ledger entries to the night of the
  present convention. The command replaces no file.

### Gaia DR4 support and full four-night verification
* **Gaia DR4 XP flux calibration:** Added the Gaia DR4 continuous XP spectra
  to `ops.gaiaxp` and `ops.fluxcal`, next to DR3. DR4 has `51/55` BP/RP
  parameters, basis IDs `0/1` and the merge window `634-642 nm`. The code
  applies the official input coefficient correction `C5PPV-204`. It detects
  Parquet and ECSV tables. It agrees with `gaiaxpy 3.0.0` to `< 1e-15`
  relative precision. Added a fallback for sparse exposures in `ops.fluxcal`.
  The fallback relaxes the Gaia cuts on `non_single_star` and
  `phot_variable_flag` only for an exposure with fewer than 9 strict
  calibrators.
* **Gaia DR4 reference builder & nightly CLI:** Added `--release {dr3,dr4}` to
  `specforge gaia-reference` and `--gaia-release` to `specforge nightly`. For
  DR4, `gaia-reference` gets `all_source_flags` and downloads the continuous
  XP spectra from the HEALPix-indexed VOParquet archive of ESA. The download
  covers all 12 base-4 faces `0-9, A, B`. Changed the `pyproject.toml`
  `fluxcal` extra to `gaiaxpy>=3.0.0` on Python 3.11+. Python 3.10 keeps
  `gaiaxpy==2.1.4`.
* **Validation against Gaia DR4:** `validation/measure_velocities.py` now
  skips the DR3-only Katz et al. (2023) `grvs_mag >= 11` correction on DR4
  (`ref_epoch >= 2017.0`). `validation/check_photometry.py` reads Parquet XP
  tables. Verified all Gaia-dependent targets on the full four-night dataset
  (`docs/validation_4most.md`, "Gaia DR4 verification").

## 0.2.0 (2026-12-05)

Full four-night 4MOST reduction: `2026-11-26` to `2026-11-29`, with 90 science
exposures, 810 arm exposures and 270 L1 containers. The reduction meets every
performance target in `README.md` (`docs/validation_4most.md`).

### Wavelengths, resolving power, and sky
* **Wavelength tilt and scale curve:** Added a tilt correction (comb slope
  plus offset) for the LRS green and red arms
  (`fiber.pipeline.wavelength_tilts`). Added an 8-knot block scale curve for
  these arms (`scale_curve`). The two corrections removed the LRS green arch
  and made the sky-line offsets uniform along each arm.
* **Blue-arm fiber shifts:** The blue arms use the sky-line velocity shifts
  of each fiber from their green partner arm (`FiberArm.sky_shift_from`,
  `partner_shifts`). The HRS blue Gaia RV scatter decreased from 0.79 to
  0.56 km/s.
* **Comb drift uncertainty:** The drift errors (`comb_drift_errors`) now
  exclude constant comb offsets of each fiber. Added `SF DRIFT_PAIR_ERR_KMS`
  for velocity comparisons of repeat exposures. Exposures without a
  simultaneous comb use the drift curve of the night.
* **Field-edge sky model:** For edge fibers beyond 1.05 deg, added radial and
  slit sky-throughput profiles (`throughput_profile`, `slit_profile`). Also
  added a radial shrinkage scatter (`scatter_profile`) and an 8-bin
  wavelength sky-shape correction (`throughput_shape`).
* **Resolving power:** The LSF FWHM of each fiber comes from the comb lines,
  with a Voigt etalon deconvolution (`fiber.comb.lsf_fwhm`, `LSF_FWHM_PIX`).
  The L1 containers give this value in `FIBINFO.RESOLUTION`.

### Halo, detector, and noise model
* **Two-pass isotropic fiber halo:** Separated the halo profiles of the first
  pass (12-pitch) and the second pass (26-pitch). Added isotropic smoothing
  along the dispersion (`fiber.extract.along_kernel`). The near-halo strength
  is now a constant, with asymmetric row-dependent terms (`halo_rows.json`,
  `scripts/build_halo_rows.py`). Kept the fitted far-halo scaling
  (`applied_crosstalk`). All 810 arm exposures now have a sky residual
  `chi^2_nu` within `0.8-1.2` (max 1.11).
* **Detector charge traps:** Masked 10 charge-trap or dead rows on the
  detectors (`Detector.traps`, `scripts/measure_detector_traps.py`).
* **Noise floor:** Fixed values for each spectrograph replaced the noise-floor
  fits per block (`NOISE_FLOOR`, `validation/measure_noise_floor.py`). The
  values are 0.0020 for HRS, measured from 549 bright repeat pairs, and 0.0014
  for LRS.

### Flux calibration, L1 products, and operations
* **Common flux scale:** All three arms of each spectrograph use the sky
  throughput of the red arm relative to its radial and slit profile
  (`flux_scale`). This removed 6% steps between the arms and the flux trends
  with moonlight.
* **Integrated Gaia XP flux calibration:** Moved the Gaia DR3 reference
  download and the sensitivity calibration into the package
  (`specforge gaia-reference`, `specforge flux-calibrate`). The unattended
  nightly cycle runs them (`ops.nightly.flux_step`). All 270 L1 containers
  have `SENSFUNC_<ARM>`.
* **Fast L1 comparison:** Added a User-Manual L1 reader to `specforge compare`
  (`--reader-a/--reader-b l1`), with indexed matching and a 1/40-pixel step.
* **Removed unused legacy paths:** Removed unreachable non-4MOST detector,
  echelle, halo, photometry and pre-0.2.0 branches. The products stayed
  bit-identical (`153/153` on reference night `2026-11-27`). Removed the
  redundant `SF SKY_ZERO_APPLIED_KMS` header keys.

### Validation suite and web pages
* Added the Payne Zero template library builder
  (`scripts/build_template_library.py`). Added a forward-model RV fit with a
  noise-error floor for hot stars and a split-spectrum error check
  (`validation/check_velocity_errors.py`).
* Added external validation tools: SkyMapper DR4 3-way photometry
  (`check_photometry.py`), GALAH DR4 equivalent widths
  (`check_equivalent_widths.py`), public galaxy redshifts
  (`check_redshifts.py`) and a focal-plane ETC comparison
  (`measure_snr_etc.py --seeing focal`). Added a regression check on real
  exposures (`check_regression.py` against
  `validation/reference/20261127.json`).
* Added the interactive 12-step pipeline walkthrough and scorecard
  (`docs/showcase/`, `scripts/build_showcase.py`).

## 0.1.0 (2026-11-30)

Initial 4MOST verification release:

* `qmost` instrument definition (4-amplifier detectors, measured gains and read
  noise, 824-position slit layout, `FIBINFO`/`METROLOGY` quality bitmasks).
* Dense-slit fiber tracing and shared profile extraction with crosstalk and
  halo. Joint 3-arm Fabry-Perot comb and seeded ThAr wavelength calibration,
  with tilted HRS slitlets. Comb-plus-sky drift model. Half-pixel spline sky
  subtraction with expected-flux variances and a moonlight continuum gradient.
* ESO TAP archive ingest (`specforge ingest`, `reconcile`) and unattended
  nightly pipeline (`specforge nightly`). User-Manual L1 container export
  (`specforge export-l1`) and QC pages (`specforge qc-pages`). SQLite fiber
  database (`specforge archive`) and differential comparison
  (`specforge compare`).
* Core validation tools (`measure_targets.py`, `measure_velocities.py`,
  `measure_snr_etc.py`, `measure_telluric_zero.py`, `compare_products.py`).
