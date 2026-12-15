# specforge for 4MOST

Author: Yuan-Sen Ting, The Ohio State University.

`specforge` is an independent verification pipeline for 4MOST. It reduces public
4MOST raw frames from the ESO Science Archive (instrument name `QMOST`) to
calibrated 1D (Level 1) spectra across all nine arms (LRS-A, LRS-B, and HRS;
blue, green, and red) and measures their quality. It uses public inputs only:
raw frames, headers, the public 4MOST User Manual, and public catalogs. It is
not the official 4MOST consortium pipeline and shares no code, master
calibration, or intermediate product with it.

The package is written in Python (NumPy, SciPy, Astropy, Numba) and requires no
configuration files.

## Release 0.2.0 summary

All products are provisional (evaluated on the four public bright-time nights in
the ESO archive as of 2026-12-03: `2026-11-26` to `2026-11-29`, 749 raw frames,
90 science exposures, 810 arm exposures, and 270 L1 containers with Gaia XP
sensitivity functions).

* **Unattended throughput:** `specforge nightly` reduces a full night of all
  three spectrographs (including Gaia XP flux calibration, L1 containers, QC
  pages, and the SQLite database) in 1 h 48 min to 3 h 03 min on one 40-core
  node (1 h 35 min to 2 h 38 min on 48 cores).
* **Reproducibility:** A second run on the reference night (`2026-11-27`) gives
  bit-identical arrays and tables in 153 of 153 single-exposure products
  (`validation/check_regression.py --identical`).
* **Interactive walkthrough:** Explore the live 12-step visual tour of one
  exposure from raw CCD frame to science spectrum and the full four-night
  scorecard at https://tingyuansen.github.io/specforge_4MOST/ (source in
  `docs/showcase/index.html`).

## Targets

Every performance target is met across the four reduced nights. External checks
use **Gaia DR4** (with Gaia DR3 comparisons also recorded), SkyMapper DR4,
GALAH DR4, public galaxy redshifts, and `qmostetc`. Full distributions and
every documented physical or data limit are in `docs/validation_4most.md`.

| Target | LRS | HRS | Measured (4 nights, 90 exposures) | How measured |
|---|---|---|---|---|
| Wavelength zero point per fiber and exposure | < 0.1 px rms | < 0.1 px rms | LRS: 0.004-0.025 px; HRS green/red: 0.016-0.017 px; HRS blue: < 0.021 px upper limit from stars | Night-sky lines (LRS); sky lines & stars (HRS) |
| RV repeatability, one suitable star, two exposures | < 2 km/s | < 0.5 km/s | LRS: 0.14-1.18 km/s (0.11-0.46 combined); HRS: 0.03-0.33 km/s (0.05-0.22 combined) | Repeat observations |
| RV zero point against Gaia RVS (Gaia error < 1 km/s) | offset < 1 km/s | offset < 0.5 km/s | LRS: -0.21 to +0.20 km/s (-0.13, +0.01 combined, 619-653 stars); HRS: -0.22 to +0.03 km/s (-0.083 combined, 6,103 stars) | Cross-match with Gaia DR4 |
| Relative flux calibration, 400-900 nm (Gaia XP stars) | < 5% rms per fiber | - | LRS BP-RP color: 2.13% robust sigma / 2.33% rms (G < 15.5; 95.5% within 0.05 mag, 97.1% inside 1 deg); full-spectrum median 2.2-2.6% (94.5-98.6% < 5%; zero exposures > 5%) | Synthetic photometry against Gaia DR4 XP |
| Sky residuals in sky fibers | reduced chi^2 1 ± 0.2 | reduced chi^2 1 ± 0.2 | Arm medians 0.99-1.07; all 810 of 810 arm exposures within 0.8-1.2 (max 1.11) | Residual spectra of the sky fibers |
| S/N against magnitude at fixed conditions | within 20% of the ETC | within 20% of the ETC | Focal-plane image size: 0.89-1.08 across all nine arms (blue 0.89-0.96) | Fiber table against the exposure time calculator |
| Science fibers with a valid flagged spectrum | > 97% | > 97% | 98.7-99.5% arm medians (all exposures 97.5-99.6%); 100% flagged | Pipeline flags |
| Throughput, one night on one node | < 6 h | < 3 h | 1 h 48 min to 3 h 03 min for all 3 spectrographs on 40 cores (HRS alone ~2 h 30 min) | Timing log |
| Error model: normalized repeat differences (flux, RV) | robust sigma 0.8-1.25 | robust sigma 0.8-1.25 | Flux: 0.98-1.01 (all 9 arms); RV: 0.82-1.16 (all 9 arms; 0.99-1.16 combined) | Repeat observations |

Key caveats documented in `docs/validation_4most.md` ("Known limits"): the
public dataset covers four bright-time nights only; LRS-B green and red RV
errors sit near the lower bound (0.82 and 0.86, statistical error 0.11 from
~110 pairs); with site-monitor seeing instead of focal-plane FWHM, the LRS
blue arms fall 21-23% below the 2023 ETC table (HRS blue is 0.81); 4.5% of
bright single observations exceed 0.05 mag in Gaia color (confirmed against
SkyMapper DR4); HRS blue has no sky lines; and stars beyond 1.05 deg follow
the edge sky throughput only in part.

## Installation

Python 3.10 or later:

```bash
pip install -e ".[ops,test]"
# Optional, for Gaia DR3/DR4 XP flux calibration (specforge flux-calibrate):
pip install -e ".[fluxcal]"
```

The extra `ops` adds ESO archive ingest and QC pages (PyVO, Matplotlib). The
extra `fluxcal` adds GaiaXPy for Gaia DR3 (Python 3.10) and Gaia DR4
(Python 3.11+, GaiaXPy 3.0+) XP sensitivity calibration.

## Quickstart

Unattended nightly cycle (ingest, 3-phase reduction, Gaia XP flux calibration,
User-Manual L1 containers, QC pages, and SQLite archive):

```bash
specforge nightly /data/4most --since 2026-11-26 --nproc 6 --cores 24
```

Or run the core steps individually:

```bash
specforge ingest QMOST raw ledger.sqlite --since 2026-11-26T12:00:00
specforge scan raw/20261126
specforge reduce-fiber raw/20261126 reduced/20261126 --arms LRA_BLUE LRA_GREEN LRA_RED
```

Read a native arm product or query the archived database in Python:

```python
import specforge
from specforge.ops.archive import Archive

sp = specforge.EchelleSpectrum.read("reduced/20261126/LRA_GREEN_20261127T051215_fibers.fits")
wave, flux, err = sp.order(411)    # vacuum Angstrom, electrons, 1-sigma
fibers = sp.order_table            # target name, type, RA, Dec, barycentric correction

db = Archive("spectra.sqlite")
rows = db.query(ra=57.6, dec=-3.4, radius=30.0, min_snr=15, setup="HR_%")
```

Inspect the interactive D3 walkthrough and scorecard locally:

```bash
python -m http.server 8770 --directory docs/showcase
```

## Documentation

| Document | Content |
|---|---|
| `docs/showcase/index.html` | Interactive 12-step pipeline walkthrough and four-night scorecard |
| `docs/validation_4most.md` | Raw-data audit, measured distributions against every target, external tests, known limits, reproduction commands |
| `docs/algorithms.md` | Reduction manual: every algorithm, model equation, parameter, and design choice |
| `docs/operations.md` | Installation, nightly operations, product & L1 container formats, validation tools, the walkthrough page, third-party licenses |
| `CHANGELOG.md` | Release history |

## Repository layout

```text
src/specforge/   core/ (detector, wavelengths, QC), fiber/ (reduction chain),
                 instruments/qmost/ (4MOST config & seeds), ops/ (ingest, nightly,
                 fluxcal, L1 export, QC pages, SQLite archive, comparison), data/ (line lists)
tests/           automated unit tests (221 tests on synthetic data)
validation/      target measurements, external checks, regression test (reference/20261127.json)
scripts/         builders of shipped data, halo/detector measurements, and the walkthrough page
docs/            algorithms.md, operations.md, validation_4most.md, figures/, showcase/
```

## Tests and lint

```bash
python -m pytest -q
ruff check src tests scripts validation
```

Real-exposure regression check (against stored digests of night `2026-11-27`):

```bash
python validation/check_regression.py reduced/20261127 --identical
```

## License and citation

The code is under the BSD 3-Clause license (`LICENSE`). Cite with
`CITATION.cff`. Third-party open-source dependencies and their licenses are
listed in `docs/operations.md`. The data in this repository that come from
other sources keep their own terms ("Source data and credit").

## Source data and credit

The validation in this repository and the walkthrough are based on
observations collected at the European Organisation for Astronomical Research
in the Southern Hemisphere under ESO programme 116.29EL (4MOST Survey
Programme Observations, runs 116.29EL.002 and 116.29EL.003, with the
calibrations of each night), and processed data created thereof.

* The raw frames are © ESO. They come from the ESO Science Archive Facility
  under the [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) license.
  Raw 4MOST frames have no proprietary period
  ([ESO data access policy](https://archive.eso.org/cms/eso-data-access-policy.html)).
* `specforge ingest` downloads a frame only after its ESO release date, and
  over at most five connections, as that policy asks.
* If you publish results from frames that you reduced with specforge, give
  the acknowledgment of that policy with the programme IDs of your frames
  (FITS keyword `HIERARCH ESO OBS PROG ID`).
* Publications that use 4MOST data should also give the 4MOST acknowledgment
  (https://www.4most.eu/cms/publications/acknowledgement/) and cite
  de Jong et al. (2019, The Messenger 175, 3) and Walcher et al. (2019,
  The Messenger 175, 12).
* Gaia reference data are from ESA/Gaia/DPAC
  ([CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/)).
  The Gaia values in `docs/showcase/data/` are under that license, not under
  the BSD license of the code: they are not for commercial use.
* The validation tools download other public catalogs at run time (GALAH DR4,
  SkyMapper DR4, public galaxy redshifts). Their terms and citations apply to
  results made with them. This repository does not contain these catalogs.

### Line lists in `src/specforge/data/linelists/`

* `thar_vacuum.csv`: Lovis & Pepe (2007, A&A 468, 1115) and Redman, Nave &
  Sansonetti (2014, ApJS 211, 4), both from VizieR (CDS, Strasbourg), and
  441 Ar I and Ar II lines from the NIST Atomic Spectra Database (Kramida,
  Ralchenko, Reader & NIST ASD Team, https://physics.nist.gov/asd,
  doi:10.18434/T4W30F). NIST Standard Reference Data are © the U.S. Secretary
  of Commerce on behalf of the United States of America. All rights reserved.
* `sky_vacuum.csv`: the UVES sky atlas of Hanuschik (2003, A&A 407, 1157),
  from VizieR.
* `telluric_o2_vacuum.csv`, `telluric_h2o_vacuum.csv`: line parameters from
  the HITRAN database (https://hitran.org). Cite the HITRAN edition that you
  use.

`scripts/build_thar_linelist.py`, `build_sky_linelist.py` and
`build_telluric_linelist.py` build the lists again from these sources.
