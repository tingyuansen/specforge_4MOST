# Operations

This guide covers installation, archive ingest, unattended and manual
reductions, product and L1 container layouts, the validation and regression
tools, the static web pages, and third-party open-source licenses. See
`algorithms.md` for methods and parameters, and `validation_4most.md` for
measured results.

## Installation and tests

Python 3.10 or later:

```bash
pip install -e ".[ops,test]"
# Optional, for Gaia DR3/DR4 XP flux calibration (GaiaXPy 2.1 on Python 3.10; 3.0+ on Python 3.11+):
pip install -e ".[fluxcal]"

python -m pytest -q
ruff check src tests scripts validation
```

The unit tests run on synthetic data and need local loopback ports for two
download tests. Before running a full night after changing
`fiber.pipeline.reduce_exposures`, run the 10-minute smoke test on four science
frames:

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

One raw file holds one exposure of one spectrograph (60 to 150 MB,
tile-compressed FITS). A night has 140 to 250 files (14 to 22 GB).

A night runs from 17:00 UT of its evening date to 17:00 UT of the next day:
from solar noon to solar noon at Paranal (16:42 UT). The day calibrations of a
morning therefore belong to the night before them, also when they end late. On
2026-12-06 the arcs and lamp flats ran from 12:00 to 13:03 UT; with a night
that started at 12:00 UT they went to the next night, and night 2026-12-05 had
no arc and no lamp flat. After a change of this convention
(`specforge.ops.ingest.NIGHT_START_UT`), move the stored frames once:

```bash
specforge refile raw ledger.sqlite --dry-run   # lists the frames that would move
specforge refile raw ledger.sqlite
```

## Unattended nightly cycle

`specforge nightly ROOT` runs the complete end-to-end chain for every closed,
verified night without manual steps:

```bash
specforge nightly /data/4most --since 2026-11-26 --nproc 6 --cores 24   # first cycle
specforge nightly /data/4most --nproc 6 --cores 24                      # recurring cron / batch job
specforge nightly /data/4most --since 2026-11-26 --until 2026-11-28 --reprocess --no-download
```

* **Ingest and readiness:** Pulls new raw frames into `ROOT/raw/` and
  `ROOT/ledger.sqlite`. A night becomes ready 36 hours after noon of its
  evening date once every frame is checksum-verified; incomplete nights wait
  and are reported by frame name.
* **Three-phase parallel reduction:** Runs `--nproc` arms concurrently in
  order red, then green, then blue (green and blue inherit the red flux scale;
  blue also uses green/red sky throughputs and green fiber shifts). `--cores`
  sets total extraction worker processes shared across active arms (products
  are independent of `--nproc` and `--cores`; keep numerical library thread
  counts equal when testing bit-identity).
* **Flux calibration, L1, QC, and database:** Downloads Gaia DR3 or DR4 XP
  tables into `ROOT/gaia/<night>/` (`--gaia-release dr3|dr4`, defaulting to
  `dr4` with GaiaXPy >= 3 and `dr3` otherwise; or reads pre-fetched tables with
  `--no-download`), fits exposure sensitivity functions, writes L1 containers
  and QC HTML pages, and updates `ROOT/spectra.sqlite`. Without Gaia tables or
  GaiaXPy, nights still reduce with `FLUXCAL = 'NONE'`.
* **Atomicity and reporting:** Outputs promote atomically only when a night
  completes; a failed night retains prior products and retries on the next
  cycle. `ROOT/last_cycle.json`, `ROOT/runs/<time>.json`, and `ROOT/state.json`
  record run status and timings (exit code 1 if any night needs attention). A
  lock file prevents concurrent runs.

One arm needs ~40 min on 4 cores and up to 28 GB RAM. On a 40-core node, a
full 28-exposure night completes in ~3 h 03 min. In batch jobs that set
`OMP_NUM_THREADS`, pass `--cores` explicitly.

## Manual pipeline steps

1. **Ingest and verify** raw frames from the ESO TAP archive (byte-range
   connections with resume, retries, full FITS checksum check, and 10 GiB
   `--min-free-gib` guard). The ESO data access policy asks for at most five
   concurrent downloads: all files and ranges of one `specforge ingest`
   together use at most five connections to the data portal:

   ```bash
   specforge ingest QMOST raw ledger.sqlite --since 2026-11-26T12:00:00
   specforge reconcile QMOST ledger.sqlite --since 2026-11-26T12:00:00 --until 2026-11-30T12:00:00 --raw-dir raw
   ```

2. **Inspect frame types:**

   ```bash
   specforge scan raw/20261126
   ```

   Each file expands to three arm frames (`LRA_BLUE/GREEN/RED`, `LRB_*`, `HR_*`)
   classified as `science`, `traceflat`, `arc` (all-fiber comb), `simarc`,
   `simcomb`, `twilight`, `bias`, or `dark`.

3. **Reduce one spectrograph** (red -> green -> blue order is automatic; set
   `SPECFORGE_EXTRACT_WORKERS` for parallel extraction):

   ```bash
   specforge reduce-fiber raw/20261126 reduced/20261126 --arms LRA_BLUE LRA_GREEN LRA_RED
   ```

4. **Flux calibration** (requires network for `gaia-reference`, and extra
   `fluxcal` for `flux-calibrate`; defaults to Gaia DR4 XP via ESA's VOParquet
   archive; pass `--release dr3` for DR3):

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

6. **Compare two reductions** (scientific comparison or native vs. L1 / DR0):

   ```bash
   specforge compare DIR_A DIR_B out.json
   specforge compare reduced/20261126 l1/20261126 out.json --reader-b l1
   python validation/compare_products.py DIR_A DIR_B --out report.json   # bit-identity check
   ```

   `specforge compare` matches spectra by exposure and fiber and reports
   wavelength offsets, flux scales, flux-ratio structure, S/N ratios, sky
   differences, valid-pixel agreement, and outlier lists. `--reader-b l1` reads
   User-Manual L1 containers (including official DR0 L1 products).

## Products

### Native working product (`<arm>_<frame>_fibers.fits`)

One row per fiber; `<frame>` is the exposure start time (`20261127T051215`).

| Extension | Content |
|---|---|
| `WAVE` | Vacuum wavelength (Angstrom) with applied zero point (topocentric; barycentric shift is in `ORDERS`) |
| `FLUX`, `ERR` | Sky-subtracted flux and expected-flux 1-sigma error (electrons per pixel, divided by fiber flat) |
| `SKY` | Subtracted sky model |
| `BLAZE` | Fiber flat times sky throughput |
| `FLATERR` | Component of `ERR` shared across exposures of a field |
| `ORDERS` | Fiber table: slit position, `TYPE` (`OBJECT`, `SKY`, `SIMCAL`, `UNUSED`), `ASSIGNED`, `QUALITY`, target name, RA/Dec, barycentric correction, raw and applied sky shift/scale/width, `sky_scale_profile`, `sky_scale_shape`, and `flux_scale` |

Primary header keywords carry the raw header plus `HIERARCH SF <NAME>` QC
values (`SF DRIFT_APPLIED_KMS`, `SF DRIFT_PAIR_ERR_KMS`, `SF DRIFT_SOURCE`,
`SF SKY_SHIFT_PARTNER`, `SF SKY_SCALE_PARTNERS`, `SF SETUP_STATUS`, and fiber
validity counts `SF N_OBJECT`, `SF VALID_OBJECT`, `SF CLEAN_OBJECT`).

### Quality flags (`QUALITY`)

A fiber spectrum is valid if bits 1-16 are all zero; 0 means valid with no
warning.

| Bit | Name | Meaning |
|---|---|---|
| 1 | `NO_SPECTRUM` | No pixel has finite flux and error |
| 2 | `FEW_PIXELS` | Fewer than 80% of pixels are valid |
| 4 | `NO_WAVELENGTH` | No wavelength solution |
| 8 | `OFF_TARGET` | Positioner did not move (`FIB_ITER = 0`) or fiber is unhealthy |
| 16 | `SATURATED` | Saturated detector row in fiber |
| 32 | `NOT_CONVERGED` | Warning only (`FIB_SUCCESS = 0`): valid spectrum, typically lower flux |

### Level 1 container (`<spectrograph>_<frame>_L1.fits`)

Implements Tables 2 and 3 of the 4MOST User Manual (issue 2.00):
`SPECTRA_<ARM>`, `IVAR_<ARM>`, `SPECTRA_<ARM>_NOSS`, `IVAR_<ARM>_NOSS`,
`SENSFUNC_<ARM>` for each arm, plus `FIBINFO`.

* **Grid and units:** Linear vacuum wavelength grid (`CRVAL1`, `CDELT1`) in the
  barycentric frame (`HELIO_COR`). Flux is in DU (electrons divided by mean arm
  gain); `IVAR = 0` marks invalid pixels (resampling introduces adjacent-pixel
  correlation not encoded in diagonal `IVAR`).
* **Sensitivity (`SENSFUNC_<ARM>`):** Relative flux density per DU/s per pixel
  (`erg s^-1 cm^-2 A^-1`) from Gaia XP calibrators (`FLUXCAL = 'GAIAXP'`,
  `FLUXNSTR` stars), so `F_lambda = SPECTRA / EXPTIME * SENSFUNC`. Exposures
  with fewer than 9 calibrators inherit the nearest exposure of the same
  spectrograph (`FLUXFRAM`); without sensitivity inputs, `FLUXCAL = 'NONE'`.
* **`FIBINFO`:** User-Manual columns plus `TYPE` and per-arm `QUALITY`.
  `RMS_ARC` and `RESOLUTION` (LSF FWHM at arm center, Angstrom) come from
  `calib/calib_<arm>.fits`. `TARGET_PRIORITY` and `OBJ_SRV` are absent from
  public raw headers and left empty.

## Validation and regression tools

Run any tool from the repository root with `PYTHONPATH=src` (results are
written outside the tracked tree). Exact commands for the full four-night
report are in `docs/validation_4most.md` ("Reproduce").

### Real-exposure regression test

`validation/reference/20261127.json` stores data digests and summary tolerances
for all 153 single-exposure products of the reference night (`2026-11-27`):

```bash
specforge nightly ROOT --since 2026-11-27 --until 2026-11-27 --nproc 6 --cores 24
python validation/check_regression.py ROOT/reduced/20261127 --identical
```

Without `--identical`, `check_regression.py` falls back to summary tolerances
when numerical library builds differ in the last bit.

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

**4MOST ETC (`qmostetc`) environment:** `qmostetc` requires NumPy 1 and runs in
a separate virtual environment:

```bash
python -m venv venv_etc
venv_etc/bin/pip install --extra-index-url https://gitlab.4most.eu/api/v4/projects/212/packages/pypi/simple qmostetc
python validation/measure_snr_etc.py measure reduced/2026* --gaia gaia/targets_gaia.csv --out snr.csv
venv_etc/bin/python validation/measure_snr_etc.py predict snr.csv --out snr_etc_focal.json --seeing focal
```

## Web page

### Interactive pipeline walkthrough (`docs/showcase/`)

Self-contained static page (13 JSON files and 17 PNG figures tracked in Git)
illustrating one exposure through all 12 steps and the scorecard derived from
`README.md` ("Targets") and the validation JSONs:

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

Verify the 8 internal consistency checks in `docs/showcase/data/meta.json`
after rebuilding. The Pages workflow (`.github/workflows/pages.yml`) publishes
`docs/showcase` at https://tingyuansen.github.io/specforge_4MOST/ after each
push that changes it.

## Third-party components

All software dependencies use open-source licenses compatible with
BSD 3-Clause. No consortium pipeline code is used.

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

Shipped public line lists in `src/specforge/data/linelists/` use Lovis &
Pepe (2007) and the NIST Atomic Spectra Database (ThAr), Hanuschik (2003)
(night-sky emission), and public HITRAN line parameters (telluric bands).
