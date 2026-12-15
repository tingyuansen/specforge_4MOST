# Operations

This guide gives the installation, the archive ingest, the unattended and
manual reductions and the formats of the products and L1 containers. It also
gives the validation and regression tools, the web page and the licenses of
third-party software. See `algorithms.md` for the methods and parameters, and
`validation_4most.md` for the measured results.

## Installation and tests

Python 3.10 or later:

```bash
pip install -e ".[ops,test]"
# Optional, for Gaia DR3/DR4 XP flux calibration (GaiaXPy 2.1 on Python 3.10; 3.0+ on Python 3.11+):
pip install -e ".[fluxcal]"

python -m pytest -q
ruff check src tests scripts validation
```

The unit tests use synthetic data. Two download tests need local loopback
ports. After a change of `fiber.pipeline.reduce_exposures`, run this 10-minute
check on four science frames before you reduce a full night.

```bash
python validation/check_block.py RAW/20261127 ROOT/reduced/20261127/calib LRA_RED
```

## Directory layout

```text
raw/<night>/<dp_id>.fits       raw frames (<night> is evening UT date: start time minus 17 h)
ledger.sqlite                  download and checksum state of every frame in the archive listing
reduced/<night>/calib/         arm calibrations (calib_<arm>.fits)
reduced/<night>/               native products (<arm>_<frame>_fibers.fits, <arm>_<field>_stack_fibers.fits)
gaia/<night>/                  Gaia DR4 source and XP reference tables (DR3 also supported)
sensitivity/<night>/           per-exposure sensitivity functions (sensitivity_<spec>_<frame>.npz)
l1/<night>/                    User-Manual Level 1 containers (<spec>_<frame>_L1.fits)
qc/<night>/                    auto-generated per-exposure QC HTML pages
spectra.sqlite                 searchable per-fiber metadata and QC database
```

One raw file has one exposure of one spectrograph (60 to 150 MB,
tile-compressed FITS). A night has 140 to 250 files (14 to 22 GB).

A night runs from 17:00 UT of its evening date to 17:00 UT of the next day.
These times are near solar noon at Paranal (16:42 UT). Thus the day
calibrations of a morning belong to the night before them, also when they end
late. On 2026-12-06 the arcs and lamp flats ran from 12:00 to 13:03 UT. With
the earlier night start at 12:00 UT, these frames went to the next night.
Night 2026-12-05 then had no arc and no lamp flat. After a change of this
convention (`specforge.ops.ingest.NIGHT_START_UT`), move the stored frames
once.

```bash
specforge refile raw ledger.sqlite --dry-run   # lists the frames that would move
specforge refile raw ledger.sqlite
```

## Unattended nightly cycle

`specforge nightly ROOT` does all steps for each closed and verified night,
with no manual step.

```bash
specforge nightly /data/4most --since 2026-11-26 --nproc 6 --cores 24   # first cycle
specforge nightly /data/4most --nproc 6 --cores 24                      # recurring cron / batch job
specforge nightly /data/4most --since 2026-11-26 --until 2026-11-28 --reprocess --no-download
```

* **Ingest and readiness:** The cycle downloads new raw frames into
  `ROOT/raw/` and records them in `ROOT/ledger.sqlite`. A night is ready 36
  hours after noon (UT) of its evening date, when all its frames have a
  verified checksum. An incomplete night waits. The report gives the names of
  its frames that are not verified. `--no-ingest` skips only the ESO ingest,
  for a schedule in which another job ingests.
* **Three-phase parallel reduction:** The cycle reduces the arms in three
  phases: red, then green, then blue. In each phase, `--nproc` arms run at the
  same time. The green and blue arms use the flux scale of the red arm. The
  blue arms also use the sky throughputs of the green and red arms and the
  fiber shifts of the green arm. `--cores` sets the total number of
  extraction processes that the active arms share. The products do not
  depend on `--nproc` and `--cores`. To test bit-identity, keep the thread
  counts of the numerical libraries equal.
* **Flux calibration, L1, QC, and database:** If `ROOT/gaia/<night>/` has no
  Gaia XP tables, the cycle downloads them. `--gaia-release dr3|dr4` selects
  the Gaia release. The default is `dr4` with GaiaXPy >= 3, and `dr3`
  otherwise. With `--no-download`, the cycle downloads nothing and uses the
  frames and Gaia tables that are already in `ROOT`. The cycle then fits the
  sensitivity function of each exposure, writes the L1 containers and the QC
  HTML pages, and updates `ROOT/spectra.sqlite`. Without Gaia tables or
  GaiaXPy, the cycle still reduces the nights, with `FLUXCAL = 'NONE'`.
* **Atomicity and reporting:** The new products of a night replace the
  previous products only when all steps of the night are complete. A failed
  night keeps its previous products, and the next cycle tries it again.
  `ROOT/last_cycle.json`, `ROOT/runs/<time>.json` and `ROOT/state.json`
  record the run status and the timings. The exit code is 1 if a night needs
  attention. A lock file prevents two cycles at the same time.

One arm needs ~40 min on 4 cores and up to 28 GB of RAM. On a 40-core node,
the largest night (28 exposures) needs ~3 h 03 min. Without `--cores`, each
arm uses `SPECFORGE_EXTRACT_WORKERS` extraction processes (default 1). The
default of `--cores` does not come from `OMP_NUM_THREADS`. In batch jobs, give
`--cores`.

## Manual pipeline steps

1. **Ingest and verify** raw frames from the ESO TAP archive. The download
   uses byte ranges over several connections. It continues a range that ends
   early and tries a failed request again. The ingest checks the FITS
   checksums of each file. `--min-free-gib` (default 10 GiB) keeps free disk
   space in reserve. The ESO data access policy asks for at most five
   concurrent downloads. Thus all files and ranges of one `specforge ingest`
   together use at most five connections to the data portal.

   ```bash
   specforge ingest QMOST raw ledger.sqlite --since 2026-11-26T12:00:00
   specforge reconcile QMOST ledger.sqlite --since 2026-11-26T12:00:00 --until 2026-11-30T12:00:00 --raw-dir raw
   ```

2. **Inspect frame types:**

   ```bash
   specforge scan raw/20261126
   ```

   Each file gives three arm frames (`LRA_BLUE/GREEN/RED`, `LRB_*`, `HR_*`).
   The frame types are `science`, `traceflat`, `arc` (all-fiber comb),
   `simarc`, `simcomb`, `twilight`, `bias` and `dark`.

3. **Reduce one spectrograph.** The command reduces the arms in the order red,
   green, blue. Set `SPECFORGE_EXTRACT_WORKERS` for parallel extraction.

   ```bash
   specforge reduce-fiber raw/20261126 reduced/20261126 --arms LRA_BLUE LRA_GREEN LRA_RED
   ```

4. **Flux calibration.** `gaia-reference` needs a network connection.
   `flux-calibrate` needs the extra `fluxcal`. The default release is Gaia
   DR4, with the XP spectra from the VOParquet archive of ESA. For DR3, give
   `--release dr3`.

   ```bash
   specforge gaia-reference reduced/20261126 --out gaia/20261126 --xp
   specforge flux-calibrate reduced/20261126 --gaia gaia/20261126 --out sensitivity/20261126
   ```

5. **L1 containers, QC pages, and SQLite archive:**

   ```bash
   specforge export-l1 reduced/20261126 l1/20261126 --raw raw/20261126 --sensitivity sensitivity/20261126
   specforge qc-pages reduced/20261126 qc/20261126
   specforge archive reduced/* --db spectra.sqlite
   ```

6. **Compare two reductions**, for a scientific comparison or for native
   products against L1 or DR0 products.

   ```bash
   specforge compare DIR_A DIR_B out.json
   specforge compare reduced/20261126 l1/20261126 out.json --reader-b l1
   python validation/compare_products.py DIR_A DIR_B --out report.json   # bit-identity check
   ```

   `specforge compare` matches the spectra by exposure and fiber. It reports
   wavelength offsets, flux scales, flux-ratio structure, S/N ratios, sky
   differences, valid-pixel agreement and outlier lists. `--reader-b l1` reads
   User-Manual L1 containers, also the official DR0 L1 products.

## Products

### Native working product (`<arm>_<frame>_fibers.fits`)

The product has one row per fiber. `<frame>` is the start time of the exposure
(`20261127T051215`).

| Extension | Content |
|---|---|
| `WAVE` | Vacuum wavelength (Angstrom) with applied zero point (topocentric; barycentric shift is in `ORDERS`) |
| `FLUX`, `ERR` | Sky-subtracted flux and expected-flux 1-sigma error (electrons per pixel, divided by fiber flat) |
| `SKY` | Subtracted sky model |
| `BLAZE` | Fiber flat times sky throughput |
| `FLATERR` | Component of `ERR` shared across exposures of a field |
| `ORDERS` | Fiber table: slit position, `TYPE` (`OBJECT`, `SKY`, `SIMCAL`, `UNUSED`), `ASSIGNED`, `QUALITY`, target name, RA/Dec, barycentric correction, raw and applied sky shift/scale/width, `sky_scale_profile`, `sky_scale_shape`, and `flux_scale` |

The primary header has the raw header and the QC values as
`HIERARCH SF <NAME>`. Examples are `SF DRIFT_APPLIED_KMS`,
`SF DRIFT_PAIR_ERR_KMS`, `SF DRIFT_SOURCE`, `SF SKY_SHIFT_PARTNER`,
`SF SKY_SCALE_PARTNERS` and `SF SETUP_STATUS`. The fiber validity counts are
`SF N_OBJECT`, `SF VALID_OBJECT` and `SF CLEAN_OBJECT`.

### Quality flags (`QUALITY`)

A fiber spectrum is valid if bits 1-16 are all zero. The value 0 is a valid
spectrum with no warning.

| Bit | Name | Meaning |
|---|---|---|
| 1 | `NO_SPECTRUM` | No pixel has finite flux and error |
| 2 | `FEW_PIXELS` | Fewer than 80% of pixels are valid |
| 4 | `NO_WAVELENGTH` | No wavelength solution |
| 8 | `OFF_TARGET` | Positioner did not move (`FIB_ITER = 0`) or fiber is unhealthy |
| 16 | `SATURATED` | Saturated detector row in fiber |
| 32 | `NOT_CONVERGED` | Warning only (`FIB_SUCCESS = 0`): valid spectrum, typically lower flux |

### Level 1 container (`<spectrograph>_<frame>_L1.fits`)

The container has the layout of Tables 2 and 3 of the 4MOST User Manual
(issue 2.00). Each arm has `SPECTRA_<ARM>`, `IVAR_<ARM>`, `SPECTRA_<ARM>_NOSS`,
`IVAR_<ARM>_NOSS` and `SENSFUNC_<ARM>`. The container also has `FIBINFO`.

* **Grid and units:** The wavelength grid is linear in vacuum wavelength
  (`CRVAL1`, `CDELT1`), in the barycentric frame (`HELIO_COR`). The flux is in
  DU: electrons divided by the mean gain of the arm. `IVAR = 0` marks invalid
  pixels. The resampling makes adjacent pixels correlated. The diagonal
  `IVAR` does not include this correlation.
* **Sensitivity (`SENSFUNC_<ARM>`):** The extension gives the relative flux
  density (`erg s^-1 cm^-2 A^-1`) per DU/s in one pixel. The calibrators are
  Gaia XP stars (`FLUXCAL = 'GAIAXP'`, `FLUXNSTR` stars). Thus
  `F_lambda = SPECTRA / EXPTIME * SENSFUNC`. An exposure with fewer than 9
  calibrators uses the function of the nearest exposure of the same
  spectrograph (`FLUXFRAM`). Without sensitivity inputs, `FLUXCAL = 'NONE'`.
* **`FIBINFO`:** The table has the User-Manual columns except `TARGET_BIT`,
  and also `TYPE` and the `QUALITY` of each arm. `RMS_ARC` and `RESOLUTION`
  (LSF FWHM at the arm center, Angstrom) come from `calib/calib_<arm>.fits`.
  The public raw headers do not give `TARGET_PRIORITY` or `OBJ_SRV`.
  `TARGET_PRIORITY` is NaN.

## Validation and regression tools

Run each tool from the repository root with `PYTHONPATH=src`. Write the
results outside the tracked tree. `docs/validation_4most.md` ("Reproduce")
gives the exact commands for the full four-night report.

### Real-exposure regression test

`validation/reference/20261127.json` stores the data digests and the summary
values of all 153 single-exposure products of the reference night
(`2026-11-27`).

```bash
specforge nightly ROOT --since 2026-11-27 --until 2026-11-27 --nproc 6 --cores 24
python validation/check_regression.py ROOT/reduced/20261127 --identical
```

Without `--identical`, `check_regression.py` compares the summary values with
its tolerances when the digests differ. Different builds of the numerical
libraries can change the last bit.

### Tool reference (`validation/` and `scripts/`)

| Tool | Purpose |
|---|---|
| `validation/measure_targets.py` | Sky `chi^2_nu`, zero points, valid-fiber fractions, and flux repeat error model |
| `validation/measure_velocities.py` | Stellar RVs (`measure`), repeatability, error model, and Gaia DR3/DR4 zero points/trends (`summarize`); uses Payne Zero library from `scripts/build_template_library.py` |
| `validation/measure_snr_etc.py` | Star-by-star S/N vs. `qmostetc` (`measure`, `predict --seeing focal|guide|monitor`, `summary`) |
| `validation/measure_telluric_zero.py` | Stellar wavelength zero points from atmospheric O2/H2O absorption bands (uses `validation/telluric.py`) |
| `validation/measure_noise_floor.py` | Fractional bright-star noise floor from consecutive single exposures |
| `validation/report_targets.py`, `report_calibration.py` | Print the target and calibration tables for `docs/validation_4most.md` |
| `validation/check_regression.py`, `compare_products.py`, `check_block.py` | Reference-night digest regression, array-by-array identity test, and 4-frame fast block check |
| `validation/check_velocity_errors.py`, `check_velocity_regions.py` | Split-spectrum double-difference RV error test (for pulsating hot stars) and per-template/region Gaia offsets |
| `validation/check_sky_line_regions.py`, `check_comb_scales.py`, `check_arm_overlap.py`, `check_line_widths.py` | Wavelength uniformity across sky windows, inter-spectrograph comb scale, arm overlap, and sky-line LSF check |
| `validation/check_sky_throughput.py`, `check_twilight_flat.py`, `check_box_extraction.py` | Inter-arm/radial/wavelength sky throughput, twilight-flat test, and raw box-sum extraction check |
| `validation/check_flux_trends.py`, `check_flux_repeats.py`, `check_photometry.py` | Flux residuals vs. observing conditions, repeat variance decomposition, and 3-way SkyMapper DR4 photometry check |
| `validation/check_halo_residuals.py` | Residual neighbor light in sky fibers (1-200 pitches, `--rows 64` input for `scripts/build_halo_rows.py`, and bright-star line test) |
| `validation/check_equivalent_widths.py`, `check_redshifts.py` | Repeat & GALAH DR4 stellar equivalent widths; extragalactic emission-line redshifts (DESI, SDSS, GAMA, 6dFGS, 2dFGS, OzDES) |
| `validation/audit_figures.py`, `plot_spectra.py` | Raw-frame audit figures and normalized bright-star spectrum panels (`specforge.ops.plotstyle`) |
| `scripts/measure_fiber_gain.py`, `measure_detector_traps.py`, `measure_halo_regression.py` | Amplifier gain/read-noise, charge-trap scan, and two-pass halo regression measurements |
| `scripts/build_arc_seed.py`, `build_halo_rows.py`, `build_*_linelist.py` | Builders for shipped calibration seeds, near-halo row tables, and public line lists |

**4MOST ETC (`qmostetc`) environment:** `qmostetc` needs NumPy 1. Install and
run it in a separate virtual environment.

```bash
python -m venv venv_etc
venv_etc/bin/pip install --extra-index-url https://gitlab.4most.eu/api/v4/projects/212/packages/pypi/simple qmostetc
python validation/measure_snr_etc.py measure reduced/2026* --gaia gaia/targets_gaia.csv --out snr.csv
venv_etc/bin/python validation/measure_snr_etc.py predict snr.csv --out snr_etc_focal.json --seeing focal
```

## Web page

### Interactive pipeline walkthrough (`docs/showcase/`)

A static page (13 JSON files and 17 PNG figures in Git) shows one exposure
through all 12 steps. It also shows the scorecard, made from `README.md`
("Targets") and the JSON files of the validation tools.

```bash
# View locally
python -m http.server 8770 --directory docs/showcase

# Rebuild data after a new reduction
PYTHONPATH=src python scripts/build_showcase.py RAW_DIR REDUCED_DIR --out docs/showcase \
    --status README.md --targets targets.json --velocities rv.json --rv-dir RV_DIR \
    --gaia gaia/targets_gaia.csv --snr snr_etc.json --snr-guide snr_etc_guide.json \
    --snr-focal snr_etc_focal.json --velocity-errors velocity_errors.json \
    --photometry photometry.json \
    --fluxcal FLUXCAL_DIR ... --telluric telluric_*.json
```

After a rebuild, verify the 8 internal consistency checks in
`docs/showcase/data/meta.json`. The Pages workflow
(`.github/workflows/pages.yml`) publishes `docs/showcase` at
https://tingyuansen.github.io/specforge_4MOST/ after each push to `main` that
changes the page.

## Third-party components

All software dependencies have open-source licenses that are compatible with
BSD 3-Clause. The package uses no code of the consortium pipeline.

| Component | Role | License |
|---|---|---|
| NumPy, SciPy, Astropy | Core numerical, statistical and FITS operations | BSD-3-Clause |
| Numba | Compiled inner loops (extraction and B-spline normal equations) | BSD-2-Clause |
| PyVO | ESO TAP archive queries (extra `ops`) | BSD-3-Clause |
| Matplotlib | QC pages and diagnostic figures (extra `ops`) | PSF / BSD-compatible |
| GaiaXPy, pandas, pyarrow | Gaia DR3/DR4 XP flux calibration and VOParquet reads (extra `fluxcal`) | BSD-3-Clause / Apache-2.0 |
| Astroquery | NIST Ar line-list builder (extra `linelists`) | BSD-3-Clause |
| pytest, Ruff | Automated tests and linter (extra `test`) | MIT |
| D3.js v7 | Browser figures in `docs/showcase/` | ISC |

The ThAr list in `src/specforge/data/linelists/` uses Lovis & Pepe (2007),
Redman, Nave & Sansonetti (2014) and the NIST Atomic Spectra Database. The
night-sky list uses Hanuschik (2003). The telluric lists use public HITRAN
line parameters. `README.md` ("Source data and credit") gives the full
credits.
