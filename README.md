# specforge for 4MOST

Author: Yuan-Sen Ting, The Ohio State University.

`specforge` is an independent verification pipeline for 4MOST. It reduces public
4MOST raw frames from the ESO Science Archive (instrument name `QMOST`) to
calibrated 1D (Level 1) spectra. It reduces all nine arms (blue, green and red
of LRS-A, LRS-B and HRS) and measures the quality of the spectra. It uses only
public inputs: raw frames, headers, the public 4MOST User Manual and public
catalogs. It is not the official 4MOST consortium pipeline. It shares no code,
master calibration or intermediate product with that pipeline.

The package is in Python (NumPy, SciPy, Astropy, Numba). It needs no
configuration files.

The paper is Ting & Saad (2026),
[arXiv:2612.23084](https://arxiv.org/abs/2612.23084), submitted to the
Research Notes of the AAS. It describes the pipeline and the checks of the
first public nights.

## Release 0.2.0 summary

All products are provisional. The evaluation uses the four public bright-time
nights in the ESO archive on 2026-12-03: `2026-11-26` to `2026-11-29`. These
nights have 749 raw frames, 90 science exposures, 810 arm exposures and 270 L1
containers with Gaia XP sensitivity functions.

* **Unattended throughput:** `specforge nightly` reduces a full night of all
  three spectrographs in 1 h 48 min to 3 h 03 min on one 40-core node. On 48
  cores, a night needs 1 h 35 min to 2 h 38 min. These times include the Gaia
  XP flux calibration, the L1 containers, the QC pages and the SQLite database.
* **Reproducibility:** A second run on the reference night (`2026-11-27`) gives
  bit-identical arrays and tables in 153 of 153 single-exposure products
  (`validation/check_regression.py --identical`).
* **Interactive walkthrough:** The page at
  https://tingyuansen.github.io/specforge_4MOST/ shows one exposure in 12 steps,
  from the raw CCD frame to the science spectrum. It also shows the scorecard of
  the four nights. The source is `docs/showcase/index.html`.

## Targets

The four reduced nights meet every performance target. The external checks use
**Gaia DR4**, SkyMapper DR4, GALAH DR4, public galaxy redshifts and `qmostetc`.
`docs/validation_4most.md` gives the full distributions, the comparisons with
Gaia DR3 and every documented physical or data limit.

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

`docs/validation_4most.md` ("Known limits") gives these main caveats:

* The public dataset has four bright-time nights only.
* The normalized RV errors of LRS-B green and red are near the lower bound:
  0.82 and 0.86. The statistical error is 0.11, from ~110 pairs.
* With the seeing of the site monitor in place of the focal-plane FWHM, the
  LRS blue arms are 21-23% below the 2023 ETC table. HRS blue is at 0.81.
* In 4.5% of the bright single observations, the Gaia color differs by more
  than 0.05 mag. SkyMapper DR4 confirms these differences.
* HRS blue has no sky lines.
* Stars beyond 1.05 deg follow the sky throughput of the field edge only in
  part.

## Installation

Python 3.10 or later:

```bash
pip install -e ".[ops,test]"
# Optional, for Gaia DR3/DR4 XP flux calibration (specforge flux-calibrate):
pip install -e ".[fluxcal]"
```

The extra `ops` adds the ESO archive ingest and the QC pages (PyVO,
Matplotlib). The extra `fluxcal` adds GaiaXPy for the Gaia XP sensitivity
calibration. Gaia DR3 needs Python 3.10 or later. Gaia DR4 needs Python 3.11+
and GaiaXPy 3.0+.

## Quickstart

Run the unattended nightly cycle. The cycle does the ingest, the 3-phase
reduction, the Gaia XP flux calibration, the User-Manual L1 containers, the QC
pages and the SQLite archive.

```bash
specforge nightly /data/4most --since 2026-11-26 --nproc 6 --cores 24
```

Or run the main steps one at a time.

```bash
specforge ingest QMOST raw ledger.sqlite --since 2026-11-26T12:00:00
specforge scan raw/20261126
specforge reduce-fiber raw/20261126 reduced/20261126 --arms LRA_BLUE LRA_GREEN LRA_RED
```

In Python, read a native arm product or query the database.

```python
import specforge
from specforge.ops.archive import Archive

sp = specforge.EchelleSpectrum.read("reduced/20261126/LRA_GREEN_20261127T051215_fibers.fits")
wave, flux, err = sp.order(411)    # vacuum Angstrom, electrons, 1-sigma
fibers = sp.order_table            # target name, type, RA, Dec, barycentric correction

db = Archive("spectra.sqlite")
rows = db.query(ra=57.6, dec=-3.4, radius=30.0, min_snr=15, setup="HR_%")
```

Show the interactive D3 walkthrough and the scorecard on your computer.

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
tests/           automated unit tests (228 tests on synthetic data)
validation/      target measurements, external checks, regression test (reference/20261127.json)
scripts/         builders of shipped data, halo/detector measurements, and the walkthrough page
docs/            algorithms.md, operations.md, validation_4most.md, figures/, showcase/
```

## Tests and lint

```bash
python -m pytest -q
ruff check src tests scripts validation
```

Run the regression check on real exposures against the stored digests of night
`2026-11-27`.

```bash
python validation/check_regression.py reduced/20261127 --identical
```

## License and citation

The code is under the BSD 3-Clause license (`LICENSE`). If you use
specforge, please cite Ting & Saad (2026). `CITATION.cff` has the same
information.

```bibtex
@ARTICLE{2026arXiv261223084T,
       author = {{Ting}, Yuan-Sen and {Saad}, Serat M.},
        title = "{Independent Verification of Public 4MOST Data and of the 4MOST Level 1 Products}",
      journal = {arXiv e-prints},
     keywords = {Instrumentation and Methods for Astrophysics, Astrophysics of Galaxies, Solar and Stellar Astrophysics},
         year = 2026,
        month = dec,
          eid = {arXiv:2612.23084},
        pages = {arXiv:2612.23084},
          doi = {10.48550/arXiv.2612.23084},
archivePrefix = {arXiv},
       eprint = {2612.23084},
 primaryClass = {astro-ph.IM},
       adsurl = {https://scixplorer.org/abs/2026arXiv261223084T},
      adsnote = {Provided by the SAO/NASA Astrophysics Data System}
}
```

`docs/operations.md` lists the third-party open-source
dependencies and their licenses. The data in this repository that come from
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
