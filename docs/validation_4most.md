# 4MOST: raw-data audit and validation

Release `v0.2.0` (2026-12-05). This report covers the public 4MOST raw frames
in the ESO Science Archive: what they contain (the raw-data audit), how
`specforge` reduces them, and the measured performance against every target in
`README.md`.

Unless noted otherwise, all values are from the `v0.2.0` four-night reduction
(`2026-11-26` to `2026-11-29`; 90 science exposures, 810 arm exposures, 270 L1
containers). Where a table or sensitivity check compares against an earlier
development build (such as `v0.1.0` of 2026-11-30 or a prior four-night pass
before a single model refinement), the text labels that comparison explicitly.
All 4MOST products are PROVISIONAL (header `SF SETUP_STATUS`): the public
sample covers four nights in bright time only. Every result comes from public
inputs alone; no consortium code, calibration, or product was used.

## Summary

* Public 4MOST survey data are in the ESO archive since 2026-11-26
  (instrument name `QMOST`). On 2026-11-30 the archive has 749 raw frames
  of four nights, and no official Level 1 product.
* `specforge` reduces all 90 science exposures of the four nights in the
  nine arms (LRS-A, LRS-B and HRS; 810 arm exposures) to sky-subtracted
  spectra with errors and quality flags, and to 270 L1 containers with the
  sensitivity function of each arm, without manual steps. One node with
  40 cores reduces the night with the most exposures (28 exposures, nine
  arms, with the flux calibration, the L1 containers, the QC pages and the
  database) in 3 h 03 min; on a node with 48 cores the same night took
  2 h 38 min in the previous reduction. A second run gives identical
  products (153 of 153 on the reference night).
* **Targets that are met:** the zero point of the single fibers in the
  arms with sky lines (0.004 to 0.025 pixel after the correction of each
  fiber); the repeatability of the velocities (HRS 0.03 to 0.33 km/s, LRS
  below 1.2 km/s); the velocity zero point against Gaia DR4 in all nine arms
  (within 0.22 km/s across all nine arms; HRS `-0.083 ± 0.008` km/s, 6,103
  stars, with zero Katz+23 polynomial); the sky residuals with the errors of
  the products (all 810 arm exposures in the range; the largest value is
  1.11); the S/N against the exposure time calculator with the image size at
  the focal plane (0.89 to 1.08 in the nine arms); the relative flux
  calibration as an rms over the observations (2.13% robust sigma / 2.33% rms
  in the synthetic color BP - RP against Gaia DR4 XP for bright stars; along
  the spectrum the median star has 2.2 to 2.6% per night, 94.5 to 98.6% below
  5%, and zero exposures above 5%); the valid target fibers (98.7 to 99.5%);
  the wall time; the error model of the flux (0.98 to 1.01); and the error
  model of the velocities in all nine arms (0.82 to 1.16 for stars with a
  template of 4000 to 6500 K).
* **Notes on targets that are met, and targets that are not met for each
  fiber,** each with its cause in "Known limits":
  * The velocity errors of the green and red arms of LRS-B are near the
    lower limit: 0.822 ± 0.113 and 0.856 ± 0.108 (about 110 pairs each).
    The test of the errors alone gives 0.99 ± 0.13 and 1.28 ± 0.17. No
    defect was found.
  * Bright HRS stars (S/N 30 and more) have 1.32 times their errors in
    single arms (previous reduction). The test of the errors alone gives
    1.28 ± 0.09 in the HRS blue arm (1.12 ± 0.09 in the previous
    reduction; the difference is 1.3 times its error).
  * The S/N target is judged with the image size at the focal plane. With
    the seeing of the site monitor, the S/N of the LRS blue arms is 22 to
    24% below the calculator, and the HRS blue arm is at the limit (20%
    low). With the image size of the guide star, which counts the
    telescope twice, all arms are within 15%. The counts of a blue arm
    against its green arm are 0.73 to 0.84 of the calculator with each
    input; the calculator is a prediction of 2023.
  * The flux target is for each fiber: 4.6% of the single observations of
    bright stars are beyond 0.05 mag in the synthetic color BP - RP, and 7
    to 19% of the bright stars of a night are above 5% in the stricter
    test along the spectrum (2 to 9% after the noise of the two spectra).
    One of the 134 exposures has a median of 5.01% in that test.
    Photometry of a third instrument shows that this residual is an error
    of the calibrated spectra and not of the XP spectra.
  * The stars with a hot template (1% of the pairs) have 1.39 ± 0.33 and
    1.62 ± 0.38 in the repeat test of the HRS blue and red arms. Many of
    them are pulsating stars. Without the stars that Gaia marks as
    variable they have 1.10 ± 0.26 and 1.38 ± 0.46, and the test of the
    errors alone gives 1.00 ± 0.19 and 1.45 ± 0.45.
  * The HRS blue arm has no sky lines: the zero point of its single
    fibers has no direct measurement. It takes the shifts of the green
    arm, and the stars give an upper limit of 0.021 pixel.
* **The field edge.** Beyond 1.05 degrees from the field center (18% of
  the fibers) the lamp flat does not describe the sky. The pipeline now
  measures the sky throughput against the field radius and the shape of
  the sky inside each arm from the sky fibers of the night. The light of
  the stars follows the sky there only in part: the stars beyond 1.15
  degrees are 7% faint, and their flux has slopes of 2 to 3% inside an
  arm ("Sky at the field edge"). In the outermost part of the HRS field
  (1.26 to 1.30 degrees) the pipeline still takes 7 to 8% of the targets
  for failed measurements.
* **Gaia DR4 verification.** All Gaia-dependent targets (RV zero point,
  hot-star variability error split, relative flux calibration against Gaia XP
  and SkyMapper DR4 3-way photometry, and S/N vs. the 4MOST ETC) were
  re-evaluated on the same four-night reduction using **Gaia DR4** (50,560
  matched targets, 50,468 continuous XP spectra, 6,103 HRS RV stars). Every
  target holds with tighter residuals: HRS RV zero point `-0.083 ± 0.008` km/s
  (common-star scatter `0.378` vs. `0.524` km/s on DR3, flat to `+0.032 ± 0.027`
  km/s across G = 5 to 15.3 with no Katz+23 polynomial), LRS full-spectrum
  flux rms `2.2 to 2.6%` (`94.5 to 98.6%` below 5%; zero exposures above 5%),
  BP - RP color `2.13%` robust sigma (`97.1%` within 0.05 mag inside 1 deg),
  SkyMapper DR4 `g - r` `xp_share` `0.0 ± 1.0%`, and focal-plane S/N `0.89 to
  1.08` of the ETC ("Gaia DR4 verification").
* **Key validation-driven fixes incorporated in `v0.2.0`.** Independent checks
  caught and closed six major systematics before this release (before/after
  numbers appear in each section below): (1) wavelength-based fiber-flat
  normalization, common red-arm flux scaling across all three arms, and
  radial/slit sky-throughput profiles with radially growing scatter for edge
  fibers beyond 1.05 deg; (2) LRS green/red wavelength-tilt and scale-curve
  corrections plus green-to-blue per-fiber velocity shifts; (3) removal of
  constant per-fiber comb offsets from comb-drift error estimates; (4) a
  two-pass isotropic fiber-halo model (26-pitch second pass, along-dispersion
  kernel, fixed near-halo row terms) eliminating inverted bright-star lines in
  neighbor fibers; (5) masking of 10 detector charge-trap rows and fixed
  spectrograph noise floors; and (6) Payne Zero forward-fit RV templates with
  noise-based error floors for hot stars and independent SkyMapper DR4 flux
  verification.

## Data and coverage

The listing is from the ESO TAP service (`dbo.raw`, 2026-11-30 19:08 UT). No
other instrument name, program or collection has 4MOST data, and the VISTA
telescope has no other raw frame after 2025-01-01.

| Type (`DPR TYPE`) | Frames | Program | Per day and spectrograph |
|---|---|---|---|
| `OBJECT` | 270 | 116.29EL.002 (48), 116.29EL.003 (222) | 28, 17, 23 and 22 exposures in the four nights, 120 to 1629 s |
| `BIAS` | 150 | ESO.QM0S.001 | 10; 20 on 2026-11-29 |
| `FLAT,DAY` | 60 | ESO.QM0S.001 | 5 of 240 s |
| `WAVE,DAY` | 60 | ESO.QM0S.001 | 5 of 300 s |
| `WAVE,DAY,SIMUARC` | 59 | ESO.QM0S.001 | 5 of 40 s; 4 in one spectrograph on 2026-11-29 |
| `WAVE,DAY,SIMUFPE` | 60 | ESO.QM0S.001 | 5 of 14 s |
| `FLAT,SKY` | 60 | 60.A-9821(A) | 10 of 3.5 to 8.2 s, on 2026-11-26 and 2026-11-29 |
| `FLAT,LED` | 30 | ESO.QM0S.001 | 10, on 2026-11-29 only; the pipeline does not use them |

Each frame is public at once (the release date is the observation date). One
file holds one exposure of one spectrograph, so an exposure gives three
files. The files are tile-compressed FITS (60 to 150 MB); the 749 frames of
the four nights are 62 GB. There are no dark frames. The day calibrations
follow each night at 08:40 to 10:35 UT.

The values of this report are from the four nights (749 frames: 204, 141,
159 and 245). They have 28, 17, 23 and 22 science exposures of each
spectrograph: 90 exposures and 810 arm exposures. The tilt, the flux scale
and the velocity templates were designed on the first three nights; the
night 2026-11-29 is a test of them on a night that no change was designed
on. The shape of the wavelength scale of the green arms was tested on that
night ("Wavelength scale along an arm"). The terms of the near halo along
the rows were measured on the first three nights and tested on the night
2026-11-29; the kernel of the halo along the dispersion has no free
parameter ("Halo of the fibers"). The corrections at the field edge, the
shifts of the fibers in the blue arms, the mask of the bad detector rows
and the noise floor of HRS were designed or measured on the four nights:
they have no test on another night yet.

## Raw frames

| Item | Finding |
|---|---|
| Extensions | Primary header (936 cards); `RED_DATA`, `GREEN_DATA`, `BLUE_DATA` (6272 x 6288, 16 bit); `FIBINFO` (2448 rows, 30 columns); `METROLOGY` (2448 rows, 20 columns) |
| Spectrograph | Header `INS PATH`: `CCDLRA`, `CCDLRB`, `CCDHR` |
| Detector | 6144 x 6160 active pixels, four amplifiers (one per quadrant), each with 32 prescan and 32 overscan pixels on both axes |
| Readout | One mode in all frames: `Science Mode`, binning 1 x 1 |
| Bias | 988 to 997 DU in the 12 quadrants of LRS-A; no structure above 1 DU along rows or columns |
| Header gain, noise | 0.95 e-/DU and 2.5 e- for every amplifier; the measured values differ ("Detector") |
| Orientation | Dispersion along x, slit along y |
| Wavelength direction | Increases with x in the blue and red arms of LRS-A, decreases in the green arm |

### Detector

`scripts/measure_fiber_gain.py` measured the gain and the read noise of the
36 amplifiers (9 arms, 4 quadrants) from the five lamp flats of 2026-11-27
(10 pairs, the pixels at the fiber centers).

| Value | Measured | Header |
|---|---|---|
| Gain (e-/DU), median over the level bins above 2500 DU | 1.04 to 1.17 (median 1.10) | 0.95 |
| Read noise (DU) | 2.4 to 3.3 | - |
| Read noise (e-) | 2.5 to 3.7 | 2.5 |

The header gain is 10 to 20% too low. `instruments/qmost` has the measured
value of each amplifier. The level bins of one amplifier agree to a few
percent. The faintest bin differs by up to 30% in some quadrants, so the
extrapolation to zero level is not stable and is not used; the cause is not
known.

Two checks on the bias frames of 2026-11-27 (ten per spectrograph):

* **Read noise.** The scatter of the difference of two bias frames in the
  image area, over sqrt(2), is 0.88 to 1.00 times the adopted read noise
  in the 36 amplifiers (median 0.97). The adopted values come from the
  overscan regions of flats.
* **Bias level of a row** (HRS, 12 amplifiers). The pipeline takes the bias
  level of each row from its 32 overscan pixels (a running median over 51
  rows). After this subtraction, the mean of the ten frames has a pattern
  along the slit of 0.02 to 0.04 DU, which is its noise, and a level of
  0.03 to 0.08 DU. One frame differs from
  that mean by 0.07 to 0.08 DU on the scale of one fiber (6 rows): the
  noise of the bias level. In an extracted spectrum this is an offset of
  0.37 e- per pixel, constant along half of the detector and common to
  about 8 fibers. The level of a row does change within a frame (0.1 to
  0.2 DU between blocks of 51 rows, the same in prescan and overscan), so
  a longer smoothing is not safe. The prescan pixels follow the same level
  and would lower the noise to 0.26 e-; the pipeline does not use them yet.

**Bad rows.** `scripts/measure_detector_traps.py` finds 10 bad rows in 5
arms, and the pipeline masks them (`Detector.traps`, `TRAPS` of the QMOST
module):

| Kind | Rows | Evidence |
|---|---|---|
| Dead run | HRS green 143; LRS-B blue 1835 and 1836; LRS-B green 5299 | The lamp flat falls from 570 to 2000 e- to about 0. These rows had no value before the mask too, through the flat response |
| Charge trap | LRS-A blue 4192 and 4786; LRS-B blue 291, 1525 and 1526; HRS blue 5787 | The rows show only in the science frames |

A charge trap takes a part of the charge of the pixels of one row over a
run of columns. The flat field does not remove this loss, because it is
not in proportion to the light. The trap of LRS-A blue row 4192 took 20 to
60 e- per fiber pixel in fibers 0 to 205 (the run covers 100 to 210 fibers
from the slit end, another number in each exposure). In the spectrum of a
faint star this was a false absorption line of 0.1 to 0.3 times the
continuum.

A scan of the products looks for the rows in which most bright target
fibers fall below 0.6 of a running median. On the products of the
previous reduction it found LRS-A blue row 4192 (in 8 of the scanned
exposures; median ratio 0.12 to 0.29) and LRS-B blue row 291 (in 6
exposures; 0.01 to 0.31). On the final products it finds no such row in
the blue and green arms. In the red arms it finds only the rows of the
water band near 9300 A, a real absorption of the atmosphere. In the final
products row 4192 of LRS-A blue has no value in fibers 0 to 205, and the
fibers beyond have no deficit at that row (at most 0.5 sigma).

### Fibers

`FIBINFO` has one row per fiber of the instrument: 812 for each spectrograph
(`FIB_ROOT` 1 HRS, 2 LRS-A, 3 LRS-B) and 12 guide fibers.

* The slit has 824 positions. Positions 7 to 818 are the science fibers
  (`SLIT_POS`), in 28 slitlets of 29 fibers. Positions 1 to 6 and 819 to 824
  are the simultaneous-calibration fibers; they are not in `FIBINFO`.
* The fiber pitch is 6.5 pixels and a slitlet gap is 23 to 30 pixels. The
  Gaussian width of a fiber is 1.23 to 1.32 pixels (LRS-A, detector center):
  the pitch is 5 sigma.
* The slit position increases with y. Test: with this direction, the flux of
  296 targets of one exposure follows their catalog magnitude (rank
  correlation -0.96); with the other direction it does not (-0.03).
* Calibration fiber 823 of LRS-A is dark in all three arms.
* The slitlets have offsets of 1 to 2 pixels along the dispersion.

### Answers to the open questions about the raw frames

| Question | Answer |
|---|---|
| Target identity per fiber | Yes: `FIBINFO` has a unique object ID, two names, the magnitudes for the three arms and the survey bits |
| Commanded sky position | Yes: `FIBINFO` has RA, Dec, proper motion, parallax, epoch and offsets; the header has the pointing |
| Epoch metrology | Yes: `METROLOGY` has the measured position of each fiber at the start of the exposure, its accuracy, the number of positioning steps and a success flag. A fiber without success has the light of its target in most cases ("Fibers whose positioner did not converge") |
| Fiber-to-slit mapping | In the headers (`SLIT_POS`). The direction on the detector and the slitlet layout come from the frames |

### Annotated frames

![Raw frame of LRS-A green with cut-outs](figures/audit_frames_LRA.png)

Panel A is one science frame of the green arm of LRS-A. Panel B has the six
calibration fibers of one slit end with their comb lines, and the first
science slitlet. Panel C has a slitlet gap with the traces of the
calibration. Panel D has the brightest target and its neighbors. Panel E is
the comb frame at the same slitlet gap: the lines of the two slitlets are
offset along the dispersion. Panel F is the arc-lamp frame: only the
calibration fibers have ThAr lines.

![Lamp flat and sky of the three arms](figures/audit_arms_LRA.png)

The lamp flat of the three arms against wavelength, with the comb lines that
have a wavelength (ticks), and the sky fibers of one science frame. The arms
overlap at the dichroic edges. The lamp flat and the comb are faint at the
blue end.

![Raw frame of LRS-B green with cut-outs](figures/audit_frames_LRB.png)

![Lamp flat and sky of the three arms of LRS-B](figures/audit_arms_LRB.png)

LRS-B has the same layout. Slit positions 6, 407, 408 and 732 have no light
in the lamp flat.

![Raw frame of HRS green with cut-outs](figures/audit_frames_HR.png)

![Lamp flat and sky of the three arms of HRS](figures/audit_arms_HR.png)

HRS: panel E shows the offset of the comb lines between two slitlets (the
slitlets are tilted). The three arms do not overlap (3918 to 4361, 5152 to
5736 and 6095 to 6790 A). The sky of the blue arm has no emission line: its
sky fibers have 2 to 3 e- per pixel in a dark exposure of 1253 s. The green
arm has the line at 5577 A and the red arm the lines at 6300 and 6364 A and
OH lines.

### Calibration scheme

The lamp state in the headers and the frames agree:

* `FLAT,DAY`: continuum lamp in all fibers.
* `WAVE,DAY`: a Fabry-Perot comb in all fibers (775 to 777, 448 and 335
  fitted lines in the LRS blue, green and red arms; 263, 190 and 157 in
  HRS). There is no arc lamp in the science fibers.
* `WAVE,DAY,SIMUARC`: ThAr in the calibration fibers only.
* `WAVE,DAY,SIMUFPE`: the comb in the calibration fibers only.
* `OBJECT` and `FLAT,SKY`: the comb in the calibration fibers.

Thus the arc lamp gives the wavelengths of the calibration fibers, the comb
in these fibers gives the wavelengths of the comb lines, and the comb gives
the wavelengths of all fibers (`algorithms.md`, C3). The joint three-arm
comb fit gives an etalon gap of 0.407 mm (0.3994 to 0.4013 mm in earlier
single-arm fits).

**Audit conclusion.** All information needed for an independent L1
reduction (per-fiber target identity, coordinates, metrology, slit
positions, flats, ThAr arcs, and Fabry-Perot combs) is present in the
public raw frames. The reduction proceeds with the stated instrument
limitations: blue-end drop-off below 3950 A, absence of sky lines in the
HRS blue arm, and absence of the O2 A/B and H2O telluric bands in HRS (red
arm ends at 6790 A).

## Results

### Calibration

Four nights, nine arms (`validation/report_calibration.py`). Every arm of
every night has a wavelength solution for all its lit fibers. A range is
over the nights and the arms.

| Value | LRS-A | LRS-B | HRS |
|---|---|---|---|
| Lit fibers with a trace and a wavelength solution | 823 of 823 | 820 of 820 | 823 of 823 |
| Slit positions without a trace | 823 | 6, 407, 408, 732 | 715 |
| Calibration fibers with an arc solution (all from the seed) | 11 of 11 | 11 of 11 | 12 of 12 |
| Rms of their arc lines (pixels) | 0.064 to 0.089 | 0.050 to 0.071 | 0.067 to 0.134 |
| Comb lines (blue, green, red) | 775 to 777, 448, 335 | 776 to 777, 448, 335 | 263, 190, 157 |
| Rms of the comb lines against the fit of their wavelengths, three arms together (pixels) | 0.010 to 0.011 | 0.012 to 0.013 | 0.025 to 0.035 |
| Rms of a comb line in one fiber, median (pixels; km/s): blue | 0.017; 0.34 | 0.018 to 0.019; 0.35 to 0.37 | 0.040 to 0.041; 0.20 to 0.21 |
| green | 0.015 to 0.016; 0.24 to 0.26 | 0.015 to 0.016; 0.24 to 0.25 | 0.036 to 0.038; 0.19 to 0.20 |
| red | 0.019 to 0.020; 0.30 to 0.32 | 0.018 to 0.021; 0.28 to 0.33 | 0.025 to 0.026; 0.13 |
| Agreement of the two passes along the slit (pixels) | 0.000 | 0.000 | 0.000 |
| Arrival of a pass at the arc solutions of its far end (pixels) | 0.13 to 0.43 | 0.20 to 0.58 | 0.18 to 0.54 |
| Fibers whose first comb line is offset by more than half a line spacing | 0 | 0 | 36 to 44 |

In the previous reduction a pass of the blue arm of LRS-A on 2026-11-27
arrived at 1.21 pixels (the other pass of that arm: 0.25 pixel; the comb
spacing is 8 pixels). The final reduction masks the bad rows of that arm
("Detector"), and its two passes arrive at 0.22 and 0.18 pixel. The
calibration of that arm also changed on the other nights (the arrival by
up to 0.10 pixel), and with it the comb wavelengths of the three arms of
LRS-A, which are fitted together ("Comb wavelengths of the three
spectrographs"). Two findings changed the method before the reduction of
2026-11-30:

* **Arc solution of the calibration fibers.** Each day has five frames with
  the arc lamp (40 s) and five with the comb (14 s) in the calibration
  fibers. The arc solution without a seed is not safe on these 11 or 12
  fibers. With one arc-lamp frame, the red arm of LRS-B was weak on two of
  the three nights: 7 or 8 of 11 calibration fibers, with an rms of 0.13 to
  0.50 pixel. With the mean of the five frames, that arm gave 11 of 11
  fibers on 2026-11-26, but on 2026-11-27 the green arm of LRS-A and the
  red arm of LRS-B failed (the first unattended run gave no products for
  them). The pipeline now uses the mean of each sequence
  (`fiber.pipeline.sequence_frames`) and starts each calibration fiber from
  its solution on a checked night (`arc_seed_<arm>.npz`, from the solutions
  of 2026-11-27 with one frame, which passed all checks in all nine arms).
* **Slitlet offsets of the HRS slit.** The slitlets of the HRS slit are
  tilted by up to 1.3 pixels per fiber, and the wavelength solution jumps by
  up to 38 pixels at a slitlet end: more than the comb spacing of the blue
  arm (24 pixels). The first method stopped there. The identification now
  measures the offset of each fiber in wavelength from all its comb lines
  (`algorithms.md`, C10). At the accepted offsets at least 99% of the lines
  match, and no other offset reaches a quarter of that. A check that does
  not use the comb: in a twilight frame, the solar spectrum of all science
  fibers agrees with their median within 2 km/s in each arm, and one comb
  line is 140 to 270 km/s.

### Wavelength scales of two arms on the same comb lines

Two arms of a spectrograph overlap in wavelength, and both see the same comb
lines there in the same fibers. `validation/check_arm_overlap.py` compares the
wavelengths that the two arms give to these lines (42 fibers of LRS-A, night
2026-11-26). The check found an error of the first method and confirms the
correction.

| Overlap | Each arm with its own comb fit | Comb lines of the three arms fitted together |
|---|---|---|
| Blue and green, 5231 to 5390 A | -0.2 to -0.5 pixel | 0.00 to -0.02 pixel |
| Blue and green, 5390 to 5510 A | -0.8 to -4.8 pixel | +0.16 to +0.22 pixel |
| Blue and green, 5510 to 5550 A | more than 4 pixels | +0.41 pixel |
| Green and red, 6900 to 7230 A | -0.14 to +0.11 pixel | -0.04 to +0.06 pixel |

The arc lines of the blue arm end at 5345 A. With its own comb fit, the blue
arm had no valid wavelengths beyond that line. With the joint fit the two
arms use the same comb wavelengths, so this comparison is then a test of the
fiber solutions, not of the comb wavelengths. The comb wavelengths between
5345 and 5550 A come from the arc lines of the green arm. The rest at the
red end of the blue arm (0.2 to 0.4 pixel) is in the range where the blue
arm has little light.

### Comb wavelengths of the three spectrographs

The three spectrographs see the same etalon, so a comb line has one
wavelength. Each spectrograph gives the line a wavelength of its own, from
the arc lines in its calibration fibers. `validation/check_comb_scales.py`
compares the comb line lists of two spectrographs. The test needs no sky
line, no star and no reduced spectrum. First minus second (km/s); the four
values of a slope are the four nights.

| Arms | Range (A) | Lines | Difference in the windows, all nights | Slope (km/s per 1000 A) | Rms about the line |
|---|---|---|---|---|---|
| HRS blue, LRS-A blue | 3950 to 4370 | 224 to 263 | +3.0 to +8.7 | - | - |
| HRS blue, LRS-B blue | 3950 to 4370 | 263 | +4.9 to +6.7 | - | - |
| HRS green, LRS-A green | 5220 to 5740 | 165 | +3.6 to +5.0 | -1.06, -1.39, -1.04, -0.34 | 0.05 to 0.51 |
| HRS green, LRS-B green | 5220 to 5740 | 165 | +4.8 to +6.6 | -0.13, +0.41, -0.11, -0.60 | 0.25 to 0.55 |
| HRS red, LRS-A green | 6100 to 6770 | 157 | +3.5 to +4.4 | -0.15, +0.39, -0.04, -0.25 | 0.12 to 0.21 |
| HRS red, LRS-B green | 6100 to 6770 | 157 | +4.4 to +5.7 | -0.13, -1.08, -0.72, -1.01 | 0.01 to 0.20 |
| LRS-A blue, LRS-B blue | 3950 to 5400 | 679 to 776 | -0.4 to +2.3 | - | - |
| LRS-A green, LRS-B green | 5300 to 7050 | 447 to 448 | +0.5 to +1.7 | -0.35, -0.58, -0.45, -0.33 | 0.23 to 0.45 |
| LRS-A red, LRS-B red | 7020 to 9280 | 334 | +0.0 to +2.6 | +0.79, +0.97, +0.62, +0.78 | 0.20 to 0.46 |

The column of the windows leaves out the first window of a blue pair,
which has its center below 3950 A. On 2026-11-27 HRS blue and LRS-A blue
share 224 of the 263 lines; their first window has its center at 3970 A,
is in the column and has +8.7 km/s.

The comb lists of LRS-A are not the same as in the previous reduction.
The only change that acts on the calibration of LRS-A is the mask of the
bad rows ("Detector"): it removes two rows of the arc and comb frames of
LRS-A blue in the calibration fibers at one slit end. The slopes of
HRS green against LRS-A green changed from -1.02, -0.92, -1.04 and -2.04
to the values of the table, and the blue windows against HRS blue from
+2.3 to +5.3 to +3.0 to +8.7 km/s. Small changes of the arc lines of the
calibration fibers thus change the comb lists by up to 1.7 km/s per
1000 A. The products take the level and the slope of their wavelength
scale from the sky lines (LRS green and red arms) and the zero point of
the blue arms from the comb drift and their green arm: the velocities of
the stars against Gaia DR3 changed by at most 0.01 km/s in the LRS-A arms
("Velocities").

* **A constant difference is a zero point.** HRS gives the comb lines
  wavelengths that are 3.5 to 6.7 km/s redder than LRS (3.0 to 8.7 km/s
  against LRS-A blue, with the largest values at the blue end), and LRS-A
  0.0 to 2.6 km/s redder than LRS-B (-0.4 km/s in one window of the blue
  arms at 3986 A). The zero point of an exposure removes a constant. The
  offsets "sky zero point minus comb drift" of the arms ("Test of the zero
  point model on held-out sky zero points") differ in the same direction:
  +2.7 km/s (HRS minus LRS-A, green arms), +4.3 km/s (HRS minus LRS-B) and
  +1.6 to +1.9 km/s (LRS-A minus LRS-B).
* **A slope is a tilt of one scale against the other.** In the red arms,
  LRS-A minus LRS-B has a slope of +0.6 to +1.0 km/s per 1000 A. The sky
  lines give the same value: the sky slopes of the two red arms before
  the correction ("Wavelength scale along an arm") differ by +0.46, +0.93,
  +0.50 and +0.50 km/s per 1000 A on the four nights. The tilt between
  these two arms is in the comb wavelengths (the transfer of the arc
  wavelengths to the comb), not in the wavelength solutions of the fibers.
  In the green arms the comb lists differ by -0.3 to -0.6 and the sky
  slopes by -0.4 to -1.0 km/s per 1000 A: the same sign.
* **Below 3950 A** the lists of the blue arms differ by up to 22 km/s,
  with a sign that changes from night to night ("Limits of the data", blue
  end). The slopes of the blue arms have no value in the table for that
  reason.

### Resolving power

The comb lines are not unresolved: the etalon gives each line a width of
its own. The arc lines of the calibration fibers give the line spread
function there. The comb lines give its change along the slit, after the
width of the etalon lines is removed as the Lorentzian part of a Voigt
profile (`fiber.comb.lsf_fwhm`; `algorithms.md`, C10). The calibration
file has the FWHM of each fiber (`LSF_FWHM_PIX`), and the L1 containers
have it in Angstrom (`RESOLUTION`). `validation/check_line_widths.py`
compares it with the widths of the isolated sky lines in the sky fibers of
the science exposures, which the calibration does not use. A range is over
the four nights; the resolving power is the median over the fibers at the
center of the arm.

| Arm | FWHM of the line spread function (pixels; A) | Resolving power | Arc lines in the calibration fibers (pixels) | Etalon lines (pixels) | Sky lines | Sky lines over calibration | Scatter over the fibers | Correlation |
|---|---|---|---|---|---|---|---|---|
| HRS blue | 2.39 to 2.64; 0.171 to 0.190 | 21 900 to 24 200 | 2.27 to 2.57 | 2.89 to 3.18 | none | - | - | - |
| HRS green | 2.52 to 2.62; 0.237 to 0.247 | 22 100 to 23 000 | 2.60 to 2.65 | 3.34 to 3.45 | 16 | 1.04 to 1.09 | 0.022 to 0.025 | +0.64 to +0.70 |
| HRS red | 2.33 to 2.41; 0.263 to 0.271 | 23 800 to 24 600 | 2.52 to 2.59 | 2.83 to 2.91 | 13 | 1.02 to 1.06 | 0.024 to 0.028 | +0.68 to +0.74 |
| LRS-A blue | 2.69 to 2.72; 0.827 to 0.837 | 5540 to 5610 | 2.98 to 2.99 | 0.50 to 0.55 | none isolated | - | - | - |
| LRS-A green | 2.64 to 2.67; 0.868 to 0.879 | 7120 to 7210 | 2.85 to 2.87 | 0.79 to 0.83 | 8 | 0.97 to 0.99 | 0.014 to 0.017 | +0.87 to +0.91 |
| LRS-A red | 2.60 to 2.64; 1.124 to 1.140 | 7240 to 7340 | 2.70 to 2.71 | 1.45 to 1.51 | 17 | 1.01 to 1.02 | 0.013 | +0.78 to +0.80 |
| LRS-B blue | 2.60 to 2.62; 0.801 to 0.808 | 5750 to 5800 | 2.71 to 2.73 | 0.68 to 0.71 | none isolated | - | - | - |
| LRS-B green | 2.59 to 2.60; 0.853 to 0.856 | 7310 to 7340 | 2.57 to 2.59 | 0.83 to 0.84 | 8 | 0.96 to 0.98 | 0.014 to 0.018 | +0.54 to +0.72 |
| LRS-B red | 2.51 to 2.55; 1.086 to 1.102 | 7480 to 7590 | 2.60 to 2.61 | 1.51 to 1.56 | 17 | 1.04 to 1.06 | 0.015 to 0.016 | +0.83 to +0.87 |

The line spread function of the calibration agrees with the sky lines
within 6% in the four LRS arms with sky lines on all nights (0.96 to
1.06), and within 9% in HRS (1.02 to 1.09; the largest value is the green
arm on 2026-11-26). The fibers of an arm differ by 2 to 5% in their
resolving power (16th to 84th percentile), and the calibration follows
the sky lines from fiber to fiber (correlation +0.5 to +0.9). The etalon
lines are 0.5 to 0.8 pixel wide in the blue and green arms of LRS, 1.5
pixels in the red arms and 2.8 to 3.5 pixels in HRS, where they are wider
than the line spread function. The blue arms have no isolated sky line:
their values have no test.

### Fiber flat on the twilight frames

The night 2026-11-26 has ten twilight frames per spectrograph; five of them
(3.5 to 5.0 s) have less than 5% of their pixels without a value (the
others are saturated). All fibers see the same twilight spectrum, so the
frames test the fiber flat without science frames, sky lines or catalogs
(`validation/check_twilight_flat.py`). The measure is the scatter over the
science fibers of the flux at one wavelength (samples of 40 A), after one
gray value per fiber. The values are for LRS-A and LRS-B.

| Wavelength | Flat normalized at each detector row | Flat normalized at each wavelength |
|---|---|---|
| Blue arm, 3960 A | 5.0 to 5.9% | 1.4 to 1.5% |
| Blue arm, 4080 to 4240 A | 1.8 to 3.0% | 0.9 to 1.7% |
| Blue arm, 4600 to 5280 A | 0.1 to 0.5% | 0.1 to 0.4% |
| Blue arm, 5400 to 5440 A | 1.6 to 8.5% | 0.5 to 1.0% |
| Green arm, 5720 to 6840 A | 0.1 to 0.6% | 0.1 to 0.6% |
| Green arm, 6960 to 7160 A | 1.3 to 11% | 0.5 to 1.1% |
| Red arm, 6920 to 6960 A | 5 to 14% | 1.5 to 1.7% |
| Red arm, 7200 to 8800 A | 0.1 to 1.1% | 0.1 to 1.0% |
| Red arm, 9080 to 9360 A | 1.1 to 3.3% | 0.9 to 1.4% |

The first method divided the lamp flat of a fiber by the median of all
fibers at the same detector row. A fiber is offset from other fibers by up
to 38 rows at a fixed wavelength, and the lamp spectrum times the efficiency
of the arm is steep at the dichroic edges and at the blue end. The flat now
divides by the lamp spectrum at the wavelength of each pixel
(`fiber.pipeline.flat_response`). The reductions since 2026-11-30 use it.

The same frames give the throughput of each fiber for the sky against its
lamp flat (the gray value): it scatters by 5.6% over the fibers (robust
rms; 12% standard deviation, which includes the gradient of the twilight
sky). For one fiber it is the same in the blue and green arms within 0.5 to
0.7%, and in the red and green arms within 1.4 to 1.6%. The lamp flats of
two days agree much better: 0.15 to 0.4% in the gray value of a fiber and
0.12 to 0.15% in its color term over 4000 to 9000 A.

**The twilight frames as a correction (test).** The curve of each fiber on
the twilight frames against the lamp flat was subtracted from the flux
residual of the stars on that fiber ("Relative flux calibration against
Gaia XP"; bright stars of the three-night reduction of 2026-12-01). It gives
no gain. The residual curve of a star has a correlation of +0.2 with the
twilight curve of its fiber on the night of the twilight frames and +0.1
on the other nights. The median rms of the stars changes from 2.46 to
2.43% (LRS-A) and from 2.36 to 2.33% (LRS-B) on the night of the twilight
frames, where the correction makes 50% of the stars better. On the other
nights it becomes larger: 2.88 to 2.96% and 2.76 to 2.79% (2026-11-27),
2.67 to 2.76% and 2.59 to 2.68% (2026-11-28). The pipeline does not use
the twilight frames.

### Sky throughput of the fibers

The sky lines of a fiber measure its throughput for the sky against its lamp
flat in every science exposure. Over the 90 exposures:

| Value | LRS-A | LRS-B | HRS |
|---|---|---|---|
| Scatter of the throughput over the fibers of the green arm, each night (it includes the rise at the field edge) | 7.2 to 7.9% | 7.6 to 8.4% | 8.5 to 8.9% |
| Intrinsic scatter about the profile against the field radius (green, red arm; median of the exposures) | 5.0%, 4.2% | 4.8%, 4.2% | 6.0%, 6.0% |
| Red arm against green arm, same fiber and exposure: scatter of the ratio (formal error) | 2.7% (0.7%) | 2.9% (0.7%) | 3.0% (2.1%) |
| Correlation of the two arms | +0.98 | +0.98 | +0.95 |
| Blue arm against green arm (the blue arm has few sky lines) | 4.0% (2.7%), +0.65 | 3.9% (2.5%), +0.70 | no sky lines |
| One exposure against the mean of the night, same fiber (three-night reduction of 2026-12-01) | 2.9 to 3.3% | - | 4.3 to 4.5% |

The throughput is a property of the fiber and of its position in the field:
it is the same in the arms, and it changes from field to field. A blue arm
cannot measure it for a bright star (none of 618 bright stars had a value
with an error below 4% in the blue arm) and the HRS blue arm cannot measure
it at all. In the first reduction of all nights the blue spectrum of a star
thus kept the lamp-flat throughput, and its green and red spectra had the
sky throughput. The color term of the flux calibration test showed this:
for 618 bright spectra it followed the throughput of the fiber in the green
and red arms with a correlation of -0.71 and a slope of -0.98 (a blue arm
without any correction gives -1.15). The sky continuum of the HRS blue arm
had a model error of 9% for the same reason. A blue arm now uses the
throughputs of the green and red arms of the same exposure (`algorithms.md`,
C4, "Partner arms"; `validation/check_sky_throughput.py`).

The ratio of the throughputs of the red and green arms of a fiber scatters
by 2.7 to 3.0%, more than its formal error. The stars do not follow this
ratio: with each arm's own value, the spectrum of a star had steps between
its arms at all magnitudes. The spectra of the three arms now have one flux
scale, from the throughput of the red arm, and each arm uses its own value
for the sky subtraction only ("Relative flux calibration against Gaia XP").
In this reduction the color term of 3248 bright spectra does not follow the
throughput of their fibers (correlation +0.01, slope +0.01; the color term
scatters by 4.91%, and by 4.92% after the removal of the slope).

### Sky at the field edge

The lamp flat does not light the field as the sky does. The sky lines of a
fiber are brighter against its lamp flat at the edge of the field, and the
rise is steep. Medians of the sky fibers in parts of the distance from the
field center (`validation/check_sky_throughput.py --radius`; the range is
over the four nights, and over the two spectrographs for LRS):

| Distance from the field center (degrees) | Sky fibers (LRS, HRS) | LRS green | LRS red | HRS green | HRS red |
|---|---|---|---|---|---|
| 0.00 to 0.50 | 2912, 4588 | 0.961 to 0.966 | 0.967 to 0.976 | 0.963 to 0.969 | 0.960 to 0.966 |
| 0.50 to 0.80 | 4906, 7150 | 0.971 to 0.979 | 0.982 to 0.985 | 0.974 to 0.980 | 0.975 to 0.981 |
| 0.80 to 0.95 | 3266, 4731 | 0.997 to 1.014 | 0.996 to 1.009 | 0.998 to 1.004 | 0.998 to 1.001 |
| 0.95 to 1.05 | 2898, 3696 | 1.051 to 1.076 | 1.027 to 1.047 | 1.072 to 1.077 | 1.059 to 1.067 |
| 1.05 to 1.10 | 1248, 2021 | 1.138 to 1.169 | 1.083 to 1.114 | 1.144 to 1.160 | 1.124 to 1.149 |
| 1.10 to 1.15 | 912, 1290 | 1.169 to 1.274 | 1.114 to 1.185 | 1.211 to 1.244 | 1.187 to 1.209 |
| 1.15 to 1.20 | 498, 663 | 1.319 to 1.441 | 1.216 to 1.340 | 1.309 to 1.337 | 1.278 to 1.329 |
| 1.20 to 1.50 | 169, 424 | 1.357 to 1.626 | 1.244 to 1.527 | 1.451 to 1.525 | 1.418 to 1.493 |

The sky of a fiber beyond 1.2 degrees is 30 to 70% brighter against its lamp
flat than the sky of a fiber inside 0.5 degree. 18% of the sky and target
fibers are beyond 1.05 degrees, and 10.5% beyond 1.10 degrees. The rise is
not the same in the arms: at 1.10 to 1.15 degrees the green arm of LRS is 3
to 8% above the red arm.

**The error of the three-night reduction.** The throughput of a fiber is a
weighted mean of its sky-line values, shrunk toward the mean of the field.
The shrinkage took a sky fiber at the edge for a failed measurement (more
than 4 sigma from the mean) and gave it the mean. On 2026-11-27 the sky of
the fibers beyond 1.2 degrees was under-subtracted by 30 to 48% of the sky.
The flux scale of a star came from the same values: the gray value of the
bright stars was +21.5% beyond 1.15 degrees and +4.7% at 1.10 to 1.15
degrees, and the median color term was -3.0, -7.1 and -10.2% at 1.0 to 1.1,
1.1 to 1.15 and beyond 1.15 degrees. No test of that report was against
the field radius, and the repeat test of the flux gave this error to the
stars ("Relative flux calibration against Gaia XP").

**The profile.** The block now measures one profile of the throughput
against the distance from the field center, from the sky fibers of all its
exposures, and one factor along the slit (`fiber.pipeline.throughput_profile`,
`slit_profile`; `algorithms.md`, C4, step 4). The shrinkage works on the
ratio of a fiber to the profile. The flux scale of a fiber is the ratio of
its red-arm value to the profile of the red arm, times the profile of its
own arm. The sky that stays in the sky fibers after the subtraction in
this reduction, with the profile and with the shape of the sky of a fiber
(below), is the sum of the spectrum over the sum of the subtracted sky
(percent). LRS, the range over the four nights and the two spectrographs:

| Distance (degrees) | LRS blue | LRS green | LRS red |
|---|---|---|---|
| 0.00 to 0.50 | -0.1 to +0.2 | -0.0 to +0.1 | -0.1 to +0.1 |
| 0.50 to 0.80 | -0.1 to +0.3 | -0.1 to +0.1 | -0.0 to +0.0 |
| 0.80 to 0.95 | -0.1 to +0.2 | -0.1 to +0.1 | -0.1 to +0.1 |
| 0.95 to 1.05 | -0.1 to +0.5 | -0.2 to +0.0 | -0.1 to +0.0 |
| 1.05 to 1.10 | -0.2 to +0.5 | -0.4 to +0.3 | -0.1 to +0.1 |
| 1.10 to 1.15 | -0.2 to +0.6 | -0.1 to +0.2 | -0.1 to +0.1 |
| 1.15 to 1.20 | -0.5 to +1.2 | -0.4 to +0.3 | -0.1 to +0.2 |
| 1.20 to 1.50 | -0.8 to +0.6 | -0.4 to +0.6 | -0.7 to +0.1 |

The sky of the three LRS arms is within 0.5% up to 1.10 degrees, within
1.2% up to 1.2 degrees and within 0.8% beyond 1.2 degrees (a spectrograph
has 7 to 33 sky fibers there in a night). In the previous reduction the
red arm of LRS-B on 2026-11-27 had +18.2% beyond 1.2 degrees, from 11 sky
fibers; in the final reduction it has -0.1% ("The scatter about the
profile" below). In the three-night reduction the sky beyond 1.2 degrees
was under-subtracted by 30 to 48% (night 2026-11-27). The blue arms have
no sky lines for a profile of their own and use the mean of the profiles
of their partner arms.

HRS, night by night (the range over the three arms):

| Distance (degrees) | 2026-11-26 | 2026-11-27 | 2026-11-28 | 2026-11-29 |
|---|---|---|---|---|
| 0.00 to 0.50 | -0.1 to +0.5 | +0.1 | +0.2 to +1.4 | +2.2 to +3.5 |
| 0.50 to 0.80 | +0.1 to +0.3 | +0.0 to +0.3 | +0.1 to +1.6 | +0.1 to +2.5 |
| 0.80 to 0.95 | -0.0 to +0.4 | -0.1 to +0.2 | +0.6 to +0.7 | -0.4 to +2.4 |
| 0.95 to 1.05 | +0.1 to +0.3 | +0.1 to +0.2 | +0.1 to +0.8 | -1.0 to +1.7 |
| 1.05 to 1.10 | -0.2 to +0.4 | +0.1 to +0.3 | -0.7 to +0.2 | -0.9 to +1.4 |
| 1.10 to 1.15 | -0.1 to +0.5 | +0.0 to +0.6 | -0.2 to +0.7 | +0.5 to +2.7 |
| 1.15 to 1.20 | +0.5 to +0.9 | +0.1 to +0.7 | +1.1 to +1.8 | +0.8 to +4.8 |
| 1.20 to 1.50 | +0.9 to +2.0 | -0.3 to +0.8 | +1.2 to +6.4 | +3.3 to +7.8 |

In HRS the sky that stays is not the same on the four nights. Inside 1.2
degrees it is -0.2 to +0.9% on 2026-11-26 and 2026-11-27, -0.7 to +1.8%
on 2026-11-28 and -1.0 to +4.8% on 2026-11-29. In the four-night
reduction of 2026-12-01 it was -0.2 to +0.7%, -0.6 to +3.4% and +2.1 to
+5.5% on these nights, in all three arms and at all distances from the
field center. That excess was on the nights whose fields have the
brightest stars, and it had the cause of the three HRS exposures outside
the range of the sky residuals in that reduction ("Sky subtraction"):
light of bright neighbor fibers that stayed after the halo correction.
The halo model of this reduction removed most of it on 2026-11-28 and a
part of it on 2026-11-29. On 2026-11-29 the sky fibers inside 0.5 degree
keep +2.2 to +3.5% in the three arms, and the red arm keeps +2.4 to +2.5%
inside 0.95 degree. The sky continuum of HRS is a few electrons per
pixel. A sum is not robust against a few fibers with such light, and a
median is too low for a faint sky (the median of Poisson noise is below
its mean). Beyond 1.20 degrees the value is +0.9 to +7.8% on three nights
and -0.3 to +0.8% on 2026-11-27 (+3.0 to +7.8% and +0.1 to +0.8% in the
previous reduction).

The stars with the profile (night 2026-11-27, 405 bright stars of LRS;
measured before the shape of the sky was added, which does not change
the spectra of the stars): the gray value is -6.8% beyond 1.15 degrees and +0.1% at 1.10 to 1.15
degrees, and the median color term is -0.2, -2.4 and -4.1% in the three
parts from 1.0 degree. The median rms against Gaia XP is 3.0, 2.9 and 3.0%
in three parts inside 1.0 degree, and 4.1, 4.4 and 5.2% at 1.0 to 1.1, 1.1
to 1.15 and beyond 1.15 degrees.

**The scatter about the profile.** The measured throughput of a fiber over
the profile scatters by 3 to 5% inside 1.1 degrees. Beyond 1.2 degrees its
16th to 84th percentile range is about 0.85 to 1.3. The shrinkage takes a
value more than 4 sigma from the profile for a failed measurement and gives
it the profile. With one scatter for the whole field (the previous
reduction), it took precise values at the edge (errors of 0.2 to 1.5%) for
failed measurements: beyond 1.18 degrees 2 to 13% of the targets in the
LRS arms, and up to 36% of the sky fibers in one bin of LRS-B red. The
sky lines of such a target kept 20 to 30% of their flux. The final
reduction uses the scatter against the field radius as the lower limit
of the scatter of each fiber (`fiber.pipeline.scatter_profile`). The
fraction of the targets that the shrinkage gives the profile is then 0.0
to 0.7% in all LRS bins beyond 1.15 degrees. In the outermost bin of HRS
(1.26 to 1.30 degrees; 44 to 49 targets) it is still 6.8% in the red arm
and 8.2% in the green arm (13.3% and 11.8% before): a known limit. A test
on four exposures of LRS-A red on 2026-11-29: the targets beyond 1.15
degrees with more than 5% of the flux of their sky lines left went from 3
to 6 per exposure to 0 to 1, and the sky fibers and the reduced chi^2 of
the sky model did not change.

**Against wavelength.** One throughput per fiber leaves a slope inside an
arm in the fibers at the field edge. The table has the sum of the spectrum
over the sum of the subtracted sky of the sky fibers in eight parts of the
arm, in a reduction of the four nights with one throughput per fiber and
without the shape of the next paragraph (`validation/check_sky_throughput.py
--wavelength`; percent of the sky; medians of the fibers of a group; the
range over the four nights and the two LRS spectrographs; 9789, 2898, 2160
and 667 sky fibers in the four groups of LRS; the edges of the parts change
by a few Angstrom with the night and the spectrograph):

| Arm, part (A) | Inside 0.9 degree | 0.95 to 1.05 | 1.05 to 1.15 | Beyond 1.15 |
|---|---|---|---|---|
| LRS blue, 3676 to 3912 | +2.3 to +6.4 | -2.8 to +1.4 | -6.8 to -0.9 | -11.3 to -0.4 |
| 3912 to 4146 | +0.6 to +1.1 | -1.8 to -0.6 | -2.4 to -1.1 | -1.7 to -0.8 |
| 4146 to 4382 | -0.5 to +0.1 | -0.9 to -0.2 | -0.5 to +1.1 | +0.9 to +2.3 |
| 4382 to 4616 | -0.7 to -0.4 | +0.0 to +0.5 | +0.9 to +2.3 | +2.4 to +4.0 |
| 4616 to 4852 | -0.9 to -0.6 | +0.4 to +0.9 | +1.6 to +3.2 | +2.8 to +4.4 |
| 4852 to 5086 | -1.0 to -0.5 | +0.9 to +1.7 | +2.3 to +3.5 | +2.8 to +5.2 |
| 5086 to 5322 | -1.0 to -0.3 | +0.9 to +1.8 | +2.0 to +4.1 | +3.5 to +5.8 |
| 5322 to 5556 | -1.6 to +0.7 | -0.9 to +2.2 | +2.9 to +5.6 | +3.6 to +11.4 |
| LRS green, 5226 to 5478 | -0.4 to -0.1 | -0.1 to +0.4 | +0.5 to +1.5 | -0.7 to +3.3 |
| 5478 to 5729 | -0.4 to -0.1 | -0.2 to +0.2 | +0.4 to +0.8 | +0.3 to +1.4 |
| 5729 to 5980 | -0.3 to -0.1 | -0.3 to +0.2 | +0.0 to +0.3 | -0.8 to +1.1 |
| 5980 to 6231 | -0.2 to +0.0 | -0.4 to +0.1 | -0.2 to +0.2 | -1.1 to +0.6 |
| 6231 to 6482 | +0.0 to +0.2 | -0.3 to -0.0 | -0.6 to +0.0 | -0.9 to +0.3 |
| 6482 to 6733 | +0.1 to +0.3 | -0.6 to -0.0 | -0.9 to -0.1 | -1.0 to +0.4 |
| 6733 to 6984 | +0.4 to +0.6 | -0.7 to -0.2 | -1.7 to -0.5 | -1.5 to -0.4 |
| 6984 to 7236 | +0.3 to +1.4 | -1.6 to +0.4 | -1.4 to +1.2 | -3.0 to +3.2 |
| LRS red, 6889 to 7220 | -1.0 to -0.7 | +0.8 to +1.1 | +1.8 to +3.2 | +2.8 to +5.4 |
| 7220 to 7550 | -0.9 to -0.7 | +0.6 to +0.9 | +1.8 to +2.4 | +3.0 to +4.0 |
| 7550 to 7880 | -0.6 to -0.4 | +0.1 to +0.6 | +0.7 to +1.7 | +2.2 to +2.8 |
| 7880 to 8210 | -0.3 to -0.2 | +0.0 to +0.4 | +0.0 to +1.4 | +1.9 to +2.5 |
| 8210 to 8540 | -0.2 to -0.0 | -0.2 to +0.2 | -0.1 to +0.7 | +0.7 to +1.4 |
| 8540 to 8870 | +0.0 to +0.1 | -0.3 to -0.0 | -0.7 to -0.2 | -0.9 to +0.1 |
| 8870 to 9201 | +0.1 to +0.2 | -0.5 to -0.2 | -1.5 to -0.6 | -1.7 to -0.6 |
| 9201 to 9531 | +0.1 to +0.4 | -0.8 to -0.1 | -2.2 to -0.2 | -2.5 to -1.0 |
| HRS blue, 3919 to 3974 | +1.9 to +3.7 | -3.0 to +0.6 | -4.6 to +1.1 | -3.7 to +3.4 |
| 4139 to 4195 | +1.0 to +1.2 | -1.1 to -0.5 | -2.6 to -0.9 | -0.9 to +1.4 |
| 4305 to 4360 | +0.7 to +1.7 | -0.6 to -0.3 | -1.0 to +0.7 | +1.3 to +4.5 |
| HRS green, 5153 to 5226 | -0.8 to -0.2 | -0.5 to +0.2 | -0.5 to -0.0 | +0.4 to +2.6 |
| 5371 to 5444 | +0.1 to +1.7 | +0.0 to +0.7 | -0.4 to +0.2 | +0.7 to +4.2 |
| 5663 to 5736 | -0.0 to +0.6 | -0.5 to +1.4 | +0.4 to +2.3 | +1.1 to +6.9 |
| HRS red, 6095 to 6182 | -0.6 to -0.3 | -1.4 to -0.2 | -0.8 to +0.4 | +0.3 to +3.2 |
| 6356 to 6442 | -0.3 to +0.2 | -1.2 to -0.3 | -1.4 to -0.6 | +0.2 to +3.0 |
| 6703 to 6789 | +1.1 to +2.8 | +0.4 to +4.0 | +1.3 to +3.3 | +3.7 to +11.4 |

Beyond 1.05 degrees the sky of a fiber rises against the sky model along
the blue arm of LRS (from -1 to -2% at 4000 A to +3 to +6% at 5400 A) and
falls along the red arm (from +2 to +5% at 7000 A to -1 to -2% at 9400 A).
The green arm falls by 2 to 3%. The values are the same on the four
nights within about 1%, and the sky lines and the sky continuum of the red
arm agree (night 2026-11-27: +2.0 to +3.0% in the lines and +1.8 to +3.5%
in the continuum at 6750 to 7000 A beyond 1.05 degrees). The fibers inside
0.9 degree have the opposite slope at 1%, because the sky model is the
mean of all sky fibers. The first part of the blue arms (below 3910 A) has
little sky and no reliable flat. In HRS the fibers at 1.05 to 1.15 degrees
agree with the inner field within 1 to 3%; beyond 1.15 degrees the red end
of the green and red arms has +1 to +11%.

**The shape of the sky of a fiber.** The block measures these values and
applies them (`fiber.pipeline.throughput_shape`; `algorithms.md`, C4, step
10): each part of the arm gets a profile against the field radius from the
sky fibers of all exposures, and the subtracted sky of a fiber is the sky
model times its throughput times the shape at its radius and wavelength.
The same table for this reduction (LRS; the range over the four nights and
the two spectrographs):

| Arm, part (A) | Inside 0.9 degree | 0.95 to 1.05 | 1.05 to 1.15 | Beyond 1.15 |
|---|---|---|---|---|
| LRS blue, 3676 to 3912 | +0.3 to +5.6 | -1.4 to +3.1 | -5.4 to +3.0 | -9.8 to +3.5 |
| 3912 to 4146 | 0.0 to +0.3 | -0.3 to +0.3 | -0.6 to +0.5 | -0.7 to +1.4 |
| 4146 to 4382 | -0.1 to +0.1 | -0.2 to +0.2 | 0.0 to +0.5 | -0.2 to +0.7 |
| 4382 to 4616 | -0.1 to 0.0 | -0.1 to +0.2 | -0.1 to +0.4 | -0.3 to +0.3 |
| 4616 to 4852 | -0.1 to +0.1 | -0.3 to +0.2 | -0.1 to +0.3 | -0.3 to +0.4 |
| 4852 to 5086 | -0.1 to 0.0 | -0.2 to +0.2 | -0.1 to +0.3 | -0.3 to +0.1 |
| 5086 to 5322 | -0.1 to +0.1 | -0.3 to +0.4 | -0.3 to +0.6 | -0.3 to +0.9 |
| 5322 to 5556 | -0.9 to +1.1 | -1.5 to +0.9 | -0.9 to +4.6 | -2.2 to +11.1 |
| LRS green, 5226 to 5478 | -0.2 to +0.3 | -0.1 to +0.2 | -0.2 to +0.7 | -0.6 to +0.9 |
| 5478 to 5729 | 0.0 | -0.2 to +0.1 | 0.0 to +0.1 | -0.3 to +0.2 |
| 5729 to 5980 | 0.0 | -0.1 to +0.1 | -0.1 to +0.1 | -0.1 to +0.1 |
| 5980 to 6231 | -0.1 to 0.0 | -0.1 to 0.0 | -0.1 to +0.3 | 0.0 to +0.3 |
| 6231 to 6482 | 0.0 | -0.1 to +0.1 | -0.1 to +0.1 | -0.1 to +0.2 |
| 6482 to 6733 | -0.1 to +0.1 | -0.1 to +0.1 | -0.1 to +0.1 | -0.2 to +0.3 |
| 6733 to 6984 | 0.0 to +0.1 | -0.1 to +0.1 | -0.3 to 0.0 | -0.2 to +0.3 |
| 6984 to 7236 | 0.0 to +1.1 | -0.9 to +1.3 | -0.1 to +3.1 | -0.6 to +4.5 |
| LRS red, 6889 to 7220 | -0.1 to 0.0 | 0.0 to +0.1 | -0.1 to +0.2 | -0.3 to +0.5 |
| 7220 to 7550 | -0.1 to 0.0 | -0.1 to +0.1 | 0.0 to +0.1 | -0.1 to +0.1 |
| 7550 to 7880 | 0.0 | -0.1 to 0.0 | 0.0 to +0.1 | -0.1 to +0.1 |
| 7880 to 8210 | 0.0 | -0.2 to 0.0 | -0.1 to +0.1 | -0.1 to +0.4 |
| 8210 to 8540 | 0.0 | -0.1 to 0.0 | -0.1 to +0.1 | 0.0 to +0.1 |
| 8540 to 8870 | 0.0 | -0.1 to +0.1 | -0.1 to +0.1 | -0.1 to +0.1 |
| 8870 to 9201 | 0.0 to +0.1 | 0.0 to +0.1 | -0.2 to 0.0 | -0.3 to +0.1 |
| 9201 to 9531 | 0.0 to +0.1 | -0.1 to +0.1 | -0.1 to +0.2 | -0.2 to +0.1 |

In the six inner parts of each LRS arm the sky that stays is within 0.4%
inside 1.05 degrees, within 0.6% at 1.05 to 1.15 degrees and within 1.4%
beyond 1.15 degrees (the slopes of 2 to 6% of the table before are gone).
The first part of the blue arm (little sky and no reliable flat) and the
last part of the blue and green arms (the end of the arm) keep up to 11%. A
test on the products of 2026-11-27 before the reduction of the four nights
gave, for the sky continuum alone of the red arm beyond 9000 A, -1.4 to
-3.9% beyond 1.05 degrees (the sky lines there are within 0.5%: an additive
term where the continuum is faint). The table of this reduction has the
lines and the continuum together and does not show this term. In the same
test the stars did not change (median rms of the bright stars 3.11% before
and after; 4.35 and 4.23% at 1.10 to 1.15 degrees, 5.19 and 5.16% beyond
1.15 degrees). This table is a check that the step works. It is not an
independent test: the step measures the shape on the same sky fibers.

In HRS on 2026-11-26 and 2026-11-27 the sky that stays inside 1.15
degrees is within 0.6% in all parts, but for the first part of the blue
arm (-0.9 to +2.0%) and the last part of the red arm at 1.05 to 1.15
degrees on 2026-11-26 (+1.1%). On 2026-11-28 it is -2.6 to +2.2% inside
1.15 degrees and -0.1 to +5.2% beyond. On 2026-11-29 the green arm keeps
+2.0 to +4.5% inside 1.15 degrees in its first four parts, and up to
+12.2% beyond 1.15 degrees. In the part of the green arm with the bright
line at 5577 A (5517 to 5590 A) the values of these two nights are -0.1
to +0.3%. The excess of these nights is thus an additive term and not a
factor of the sky: it is the light of bright neighbor fibers of the table
against the distance above, and not an error of the shape. In the
four-night reduction of 2026-12-01 it was +1 to +10% in most parts at all
radii on both nights.

**The light of the target does not get the shape.** Two models that give
the spectrum of a star the wavelength dependence of the sky were tested on
the products of 2026-11-27 against Gaia XP, and both failed:

* *A straight line in wavelength through the profiles of the green and
  red arms.* It made the green arm of the stars at the edge flat within
  0.5% (a slope of 4.3% before) and the blue end of the red arm right
  (+2% before). But it over-subtracted the sky of the blue arms by 4 to 7%
  between 1.05 and 1.2 degrees (LRS-A blue -4.7 and -4.9%, HRS blue -4.0
  to -6.8%), the blue end of the blue arm of the edge stars was 4 to 7%
  low, and the red end of the red arm 2 to 4% high. For the whole night
  the median rms of the bright stars went from 3.11 to 3.23% and the
  scatter of the color term from 5.0 to 6.3%. With the line limited to the
  range between the two arms, the median went to 3.06%, and the sky of
  the red arms at 1.05 to 1.15 degrees went from 0.0 to +0.5% to -0.9 to
  -1.4%.
* *The shape of the sky as a throughput of the whole fiber* (spectrum and
  sky divided by it). The sky that stays was within 0.3% everywhere. The
  median rms of the bright stars went from 3.11 to 3.00%, and the stars
  above 5% from 19.3 to 18.0%. But the gain was in the green arm only.
  The shape of the stars inside an arm (the mean of the arm removed; the
  first and the last bin of 250 A; percent):

  | Arm | 1.05 to 1.15 degrees: before, after | Beyond 1.15 degrees: before, after |
  |---|---|---|
  | Blue | -1.1 to +0.4, +1.8 to -0.9 | +0.1 to -0.9, +2.6 to -3.4 |
  | Green | +1.7 to -1.2, +0.5 to +0.1 | +2.8 to -2.4, +1.3 to -0.6 |
  | Red | +0.8 to -0.8, -0.4 to +0.8 | +1.1 to -0.7, -0.9 to +2.1 |

  The stars have the shape of the sky in the green arm and about half of
  it in the blue and red arms: there the slope of the stars changed its
  sign.

A part of the sky of a fiber at the field edge is thus not on the light
path of its target. The gray values say the same: with the throughput
profile from the sky, the stars beyond 1.15 degrees are 7 to 8% faint. The
cause is not known (light that does not come from the field of the fiber
is one candidate; the public frames do not show it).

**What stays.** The flux of the stars beyond 1.05 degrees has slopes
inside the arms against Gaia XP. Four nights, stars brighter than G = 16,
1220 spectra at 1.05 to 1.15 degrees and 497 beyond 1.15 degrees (the mean
of the arm removed; first to last bin; with one throughput per fiber, which
is also the state of the stars in this reduction): blue -2.5 to +0.8% and
-1.7 to 0.0%; green +1.0 to -1.0% and +1.6 to -1.5%; red +0.8 to -0.9% and
+1.1 to -1.6%. The sky does not give a correction for them. The blue arms
have no profile of their own.

### Sky-line shift of the fibers

The sky lines also give a wavelength shift for each fiber. In the 28
exposures of 2026-11-26:

| Value | LRS-A green | LRS-A red | HRS green | HRS red |
|---|---|---|---|---|
| Scatter of the mean shift of a fiber over the fibers (pixels) | 0.024 | 0.033 | 0.072 | 0.060 |
| One exposure against the mean of the fiber (pixels) | 0.012 | 0.005 | 0.031 | 0.021 |
| Formal error of one exposure (pixels) | 0.010 | 0.003 | 0.019 | 0.020 |
| Red against green, same fiber and exposure: correlation; scatter of the difference (pixels) | +0.83; 0.018 | | +0.91; 0.029 | |

The shift is a property of the fiber, the same in all exposures of a night
within about the errors. The first reduction of all nights used one value
per field, and a field of 4MOST is one or two exposures. A fiber with a
bright star then had no value, and kept its offset. The pipeline now uses
one value per fiber for the night (`fiber.pipeline.block_shifts`).

**Blue arms.** The HRS blue arm has no sky line, and the LRS blue arms
have few. The shifts that the LRS blue arms measured were 0.32 ± 0.01
times those of the green and red arms (43 000 fiber exposures), with a
scatter of 0.09 km/s over the fibers where the green arm has 0.39 km/s.
The reductions before the four-night reduction of 2026-12-01 concluded
from this factor that a blue arm must not take the shifts of its partner
arms: the HRS blue arm had no shift, and an LRS blue arm had its own small
values. The stars show that this was wrong. The test is the velocity of a
star in the blue arm minus its velocity in the green arm, against the
shift that the green arm applied to its fiber (four nights; velocities
with S/N above 15 and an error below 0.5 km/s; the median of each
exposure removed). A slope of -1 says that the blue arm lacks the whole
shift. A blue arm now takes the shifts of the green arm, as velocities
(`FiberArm.sky_shift_from`, `fiber.pipeline.partner_shifts`;
`algorithms.md`, C4). Each cell has the value before and after this
change (the four-night reduction of 2026-12-01 against the reduction
before it):

| Value | HRS | LRS-A | LRS-B |
|---|---|---|---|
| Pairs of a blue and a green velocity | 10 296, 9892 | 4571, 4564 | 4540, 4531 |
| Slope of blue minus green against the shift of the green arm | -0.986 ± 0.006, -0.021 ± 0.004 | -0.908 ± 0.032, -0.058 ± 0.030 | -0.805 ± 0.029, +0.042 ± 0.032 |
| Scatter of blue minus green (km/s); its formal error | 0.417, 0.104; 0.037 | 0.747, 0.643; 0.361 | 0.795, 0.698; 0.358 |
| Scatter of the mean difference of a fiber in a night (km/s; fibers with four or more star exposures) | 0.402, 0.074 (1320, 1239) | 0.541, 0.345 (277, 274) | 0.506, 0.380 (305, 302) |
| Red minus green against the same shift (no change of these arms) | -0.070 ± 0.004 | +0.031 ± 0.036 | +0.147 ± 0.037 |

A difference of two arms cannot say which arm has the error. Gaia DR3 is
the outer reference (a test only; it sets no value of the pipeline): the
velocity of a star in one arm minus its Gaia velocity, against the shift
of the green arm of its fiber.

| Arm | Slope before | Slope after | Scatter before, after (km/s) | Values before, after |
|---|---|---|---|---|
| HRS blue | -0.979 ± 0.041 | -0.079 ± 0.034 | 0.754, 0.509 | 2521, 2462 |
| HRS green | -0.052 ± 0.031 | no change | 0.507 | 3039 |
| HRS red | -0.130 ± 0.028 | no change | 0.511 | 3041 |
| LRS-A blue | -0.906 ± 0.143 | -0.208 ± 0.125 | 0.743, 0.596 | 344, 337 |
| LRS-A green | -0.054 ± 0.133 | no change | 0.660 | 371 |
| LRS-A red | +0.024 ± 0.115 | no change | 0.567 | 367 |
| LRS-B blue | -0.788 ± 0.126 | -0.054 ± 0.119 | 0.763, 0.636 | 349, 345 |
| LRS-B green | -0.154 ± 0.129 | no change | 0.736 | 399 |
| LRS-B red | +0.034 ± 0.121 | no change | 0.612 | 399 |

Before the change the three blue arms had the error, and the green and
red arms did not. After it the HRS blue arm agrees with Gaia as the green
and red arms do (0.51 km/s), and no blue arm has a significant slope (the
largest is LRS-A blue, -0.21 ± 0.13). The two tests came from scripts that
are not a part of the repository. The summary of
`validation/measure_velocities.py` shows the same change: the scatter of
blue minus green over the fibers of an exposure (`_arm_differences`) and
the scatter of the blue arms against Gaia ("Velocities").

In this reduction (90 exposures per arm; 70 and 74 exposures with a value
in the blue arms of LRS-A and LRS-B), the shift of a sky fiber in one
exposure against the applied value of its fiber:

| Value (pixels) | LRS blue | LRS green | LRS red | HRS green | HRS red |
|---|---|---|---|---|---|
| Scatter of the sky fibers before the correction, median of the exposures | 0.020 to 0.021 | 0.027 to 0.028 | 0.032 to 0.034 | 0.071 | 0.060 |
| All exposures | 0.014 to 0.047 | 0.017 to 0.035 | 0.024 to 0.046 | 0.043 to 0.090 | 0.039 to 0.072 |
| After the correction (with the noise of one measurement) | 0.025 | 0.009 to 0.011 | 0.004 | 0.016 | 0.017 |
| All exposures | 0.016 to 0.047 | 0.005 to 0.036 | 0.002 to 0.014 | 0.010 to 0.062 | 0.009 to 0.061 |
| Error of one measurement | 0.019 | 0.007 to 0.008 | 0.003 | 0.013 | 0.015 |

In the LRS blue arms the sky fibers scatter by 0.025 pixel about the
applied shifts, more than before any correction (0.020 to 0.021 pixel;
the error of one measurement is 0.019 pixel). The few sky lines of the
blue arm ask for 0.32 of the shift of the green arm. A test with the stars in three parts
of the blue arm shows that these sky lines are a biased measure (weak
lines), and not evidence against the shifts. On the products before the
blue arms took the shifts (four nights), the forward fit of the template
of each star (S/N above 15, cool templates) on the pixels of one part of
the blue arm gave these slopes of "part minus green arm" against the
shift of the green arm (-1: the part needs the whole shift):

| Spectrograph | Part 1 | Part 2 | Part 3 | Whole arm | Stars |
|---|---|---|---|---|---|
| HRS | 3940 to 4150 A: -0.987 ± 0.006 | 4150 to 4350 A: -0.993 ± 0.006 | - | - | 10 190 |
| LRS-A | 3900 to 4450 A: -1.008 ± 0.049 | 4450 to 5000 A: -0.840 ± 0.044 | 5000 to 5545 A: -0.663 ± 0.046 | -0.832 ± 0.038 | 1586 |
| LRS-B | -0.670 ± 0.059 | -0.752 ± 0.052 | -0.679 ± 0.055 | -0.685 ± 0.043 | 790 |

The LRS blue arms then applied small shifts of their own (0.14 of the
shift of the green arm). With them, the stars ask for 0.8 to 1.15 of the
shift of the green arm in every part, also in the part with the sky
lines of the blue arm (4860 to 5550 A: 0.80 and 0.82), where these sky
lines give 0.32. In HRS the two halves of the blue arm need the same
shift: the shift of a fiber is one velocity along the arm. The rest in
LRS (0.2 of the shift at most) is 0.08 km/s rms (0.004 pixel), far below
the target of 0.1 pixel. The reduction does not change for it. The HRS
blue arm has no sky lines and no measurement with sky lines: its shifts
are those of the green arm, and the stars are their only test (the tables
above; "Known limits").

### Halo of the fibers

The halo model of this reduction has four parts (`algorithms.md`, C2,
"Halo crosstalk" to "Near and far halo"): two profiles across the slit, a
kernel along the dispersion, terms along the rows for the nearest fibers,
and one fixed coefficient for the halo of the fibers within 5 pitches.
`validation/check_halo_residuals.py` tests the products. It fits the light
that stays in the sky fibers after the sky subtraction against the light
of the fibers at 1, 2, 3 to 5, 6 to 12, 13 to 20, 21 to 40, 41 to 80 and
81 to 200 places on the slit, with one offset per exposure. It also fits
the lines of a bright neighbor in the light that stays (`lines`), and the
coefficients of the nearest fibers in 64 parts of the rows (`--rows 64`).
The tests of this reduction use all four nights. The tests of the night
2026-11-29 alone are from the previous reduction.

**Two profiles.** The first profile is that of the halo image, which the
second extraction takes out of the frame before its scattered-light fit,
and of the first value of the halo coefficient
(`FiberArm.halo_image_profile`, 12 pitches). It is the profile of the
reductions of 2026-12-01: `scripts/measure_halo_regression.py
--extraction first` on the sky fibers of 65 exposures per arm (three
nights together; "Halo profile" in `algorithms.md`, C2).

| Value | LRA blue | LRA green | LRA red | LRB blue | LRB green | LRB red | HRS blue | HRS green | HRS red |
|---|---|---|---|---|---|---|---|---|---|
| Light from a neighbor at one pitch (10^-3) | 2.44 | 1.69 | 4.16 | 2.11 | 3.82 | 3.53 | 8.25 | 6.51 | 5.15 |
| At two pitches, relative to one pitch | 0.31 | 0.23 | 0.18 | 0.24 | 0.16 | 0.17 | 0.17 | 0.20 | 0.20 |
| At three pitches | 0.08 | 0.06 | 0.07 | 0.13 | 0.06 | 0.09 | 0.08 | 0.10 | 0.10 |
| At six pitches | 0.06 | 0.06 | 0.05 | 0.08 | 0.03 | 0.06 | 0.04 | 0.04 | 0.04 |
| Relative error of the predicted halo | 0.39 | 0.24 | 0.11 | 0.54 | 0.14 | 0.12 | 0.05 | 0.04 | 0.05 |

Two single nights give the same value at one pitch within their errors in
the green and red arms of LRS-A (1.79 ± 0.14 and 1.73 ± 0.06; 4.20 ± 0.17
and 4.41 ± 0.06) and 2.3 sigma apart in the blue arm (2.18 ± 0.25 and
2.80 ± 0.10). The first reductions used the profile of another spectrograph,
which falls much more slowly (0.51 at two pitches, 0.25 at five). In fields
with bright stars it removed too much light from fibers at 2 to 12 pitches,
and its error term was too large: the chi^2 of the sky fibers was 0.45 to
0.65 there. The 22 exposures of 2026-11-29, the night with the brightest
stars, give the same profile for HRS: 5.09 (red) and 6.50 (green) at one
pitch, with a relative error of 0.05 and 0.04.

The second profile is that of the light that the pipeline takes from each
fiber, and of the final halo coefficient (`FiberArm.halo_profile`). It
comes from the second extraction, with the steps of the pipeline
(`--extraction second --pitches 34`; 57 frames per arm of the first three
nights, and the 22 frames of 2026-11-29 as a test). Each profile ends at
the last distance with a signal (`reach`):

| Value | LRA blue | LRA green | LRA red | LRB blue | LRB green | LRB red | HRS blue | HRS green | HRS red |
|---|---|---|---|---|---|---|---|---|---|
| Light from a neighbor at one pitch (10^-3) | 2.48 | 1.67 | 4.26 | 2.11 | 3.80 | 3.57 | 8.34 | 6.61 | 5.25 |
| Last pitch with a signal | 25 | 22 | 34 | 27 | 27 | 26 | 27 | 27 | 27 |
| Scatter of the sky fibers with the halo removed (e-) | 2.25 | 2.89 | 2.53 | 2.59 | 3.06 | 2.69 | 0.80 | 1.77 | 1.68 |
| Relative error of the predicted halo | 0.35 | 0.22 | 0.10 | 0.48 | 0.16 | 0.11 | 0.04 | 0.04 | 0.04 |

The night 2026-11-29 alone gives 8.39, 6.60 and 5.26 × 10^-3 at one pitch
in HRS (blue, green, red), with a reach of 26, 26 and 24 pitches, and
4.25 × 10^-3 with a reach of 25 pitches in LRS-A red. The other LRS arms
reach 26 to 28 pitches on that night, with relative errors of 0.07 to
0.39. The sky fibers of that night scatter by 1.58 e- (HRS red) and
1.48 e- (HRS green) with the halo of the second extraction removed, and by
2.25 and 1.98 e- with the halo of the first extraction.

The two profiles differ because the halo and the scattered light cannot be
separated far from a star. A trial on 2026-11-29 with three passes (each
pass extracts the frames without the halo image of the pass before) did
not converge. In HRS red the profile reached 12, 26 and 27 pitches, the
coefficients beyond 10 pitches grew by 25% in the third pass, and the sky
fibers scattered by 2.25, 1.63 and 1.69 e- (HRS green 1.98, 1.53 and
1.71 e-; LRS-A red 2.04, 1.95 and 2.00 e-). The sky fibers scatter least
after the second pass, which is the second extraction of the pipeline.

With the longer profile, a saturated fiber row gives no value in 24 to 27
neighbor fiber rows, in place of 14 to 19 ("Saturated fibers" in
`algorithms.md`, C2). In one exposure of HRS green 164 fiber rows have no
value in place of 114, and in one of LRS-A red 97 in place of 55.

**The light that stays, against the distance.** On the products of the
four-night reduction of 2026-12-01 (the 12-pitch profile for both steps),
an earlier version of the test found light of the fibers at 6 to 20
places in the sky fibers of all arms. In HRS red the coefficient was
+2.7 × 10^-5 at 6 to 12 places (49 sigma) and +1.67 × 10^-5 at 13 to 20
places (34 sigma). At 13 to 20 places it was +2.6 × 10^-5 in HRS green
(38 sigma), +4.2 × 10^-5 in HRS blue (26 sigma) and +4.5 × 10^-5 in LRS-A
red (21 sigma). The test of this reduction (four nights; coefficient of
one fiber at each distance, in 10^-5 of its light):

| Places | HRS blue | HRS green | HRS red | LRS-A blue | LRS-A green | LRS-A red | LRS-B blue | LRS-B green | LRS-B red |
|---|---|---|---|---|---|---|---|---|---|
| 1 | -1.30 ± 0.72 | +1.31 ± 0.31 | +1.88 ± 0.26 | -12.3 ± 2.8 | -0.50 ± 0.93 | -4.28 ± 0.81 | -24.9 ± 3.1 | -6.55 ± 1.1 | -12.5 ± 0.7 |
| 2 | -0.14 ± 0.61 | -2.90 ± 0.28 | -0.65 ± 0.25 | +3.30 ± 1.5 | -0.79 ± 0.68 | +0.24 ± 0.59 | -4.05 ± 1.7 | -2.19 ± 0.62 | +1.50 ± 0.59 |
| 3 to 5 | -0.27 ± 0.23 | -0.33 ± 0.13 | -0.22 ± 0.09 | -0.59 ± 0.92 | +0.28 ± 0.32 | -0.61 ± 0.35 | -2.77 ± 0.88 | +0.07 ± 0.41 | -0.62 ± 0.31 |
| 6 to 12 | 0.00 ± 0.13 | +0.21 ± 0.07 | +0.27 ± 0.04 | +1.19 ± 0.60 | +0.58 ± 0.26 | +2.52 ± 0.23 | -2.61 ± 0.59 | -1.27 ± 0.25 | +1.41 ± 0.20 |
| 13 to 20 | -0.83 ± 0.13 | +0.05 ± 0.06 | -0.18 ± 0.05 | +1.39 ± 0.43 | +2.59 ± 0.17 | +3.05 ± 0.20 | +3.12 ± 0.47 | +1.56 ± 0.19 | +0.99 ± 0.18 |
| 21 to 40 | -0.56 ± 0.08 | -0.23 ± 0.04 | -0.37 ± 0.03 | -0.59 ± 0.32 | +0.43 ± 0.13 | +0.90 ± 0.11 | +0.24 ± 0.32 | +0.56 ± 0.13 | +0.53 ± 0.10 |
| 41 to 80 | -1.30 ± 0.05 | -0.92 ± 0.03 | -0.82 ± 0.02 | -0.86 ± 0.18 | -0.36 ± 0.09 | -0.54 ± 0.08 | -0.46 ± 0.19 | -0.24 ± 0.09 | -1.08 ± 0.07 |
| Scatter of the sky fibers before and after the fit (e-) | 0.47, 0.46 | 0.77, 0.69 | 0.77, 0.65 | 0.79, 0.75 | 0.74, 0.71 | 0.82, 0.72 | 0.87, 0.84 | 0.68, 0.63 | 0.74, 0.64 |

* In HRS the light at 6 to 20 places is gone: -0.8 to +0.3 × 10^-5.
* In LRS it is not zero. At 13 to 20 places all six LRS arms keep +1.0
  to +3.1 × 10^-5 (3 to 15 sigma). In LRS-A red the distances 6 to 12 and
  13 to 20 (11 and 15 sigma) explain 0.20 and 0.27 e- rms of the 0.82 e-
  that stay. The earlier version of the test gave +4.5 × 10^-5 there.
* At 41 to 80 places all arms have a negative coefficient: -0.8 to
  -1.3 × 10^-5 in HRS (25 to 41 sigma) and -0.2 to -1.1 × 10^-5 in LRS.
  The scattered-light fit takes a part of the far halo with the light of
  the gaps. In HRS red this distance explains 0.30 e- rms of the light
  that stays (0.80 e- in the sky fibers next to bright fibers).
* At one place the LRS arms keep 0 to -9% of the halo coefficient in this
  fit (LRS-B blue -25 ± 3 × 10^-5), within the relative error of their
  halo (0.10 to 0.48). The test of the rows below fits the nearest fibers
  in another way.

**Halo along the dispersion.** The reductions of 2026-12-01 and the first
intermediate reduction took the halo of a fiber away row by row. Each
absorption line of a bright star then appeared inverted in the fibers next
to it. In the first intermediate reduction (90 exposures of HRS green) the
reduced chi^2 of the sky fibers was 0.98, 1.09, 1.69 and 3.35 for a
neighbor at one place with less than 1000, 3000 to 10 000, 10 000 to
30 000 and more than 30 000 e- per row. The other arms showed the same
(HRS blue 1.63 at 3000 to 10 000 e-; LRS-A red 1.56 and 3.9, LRS-B red
1.42 and 3.0 in the two brightest groups), but for the blue and green
arms of LRS-B. Without the sky fibers with a neighbor above 10 000 e- at
one or two places, the HRS green exposure that was outside the range
(1.219) had 0.979. The line test of the first intermediate reduction
(night 2026-11-29; the light that stays above its running median against
the lines of the neighbor, over the halo coefficient) gave -0.63 ± 0.02
in HRS green (176 sky fibers; the chi^2 of these fibers was 1.268, and
0.966 after the removal of this term), -0.61 in HRS red, -0.67 and -0.58
in the green arms of LRS-A and LRS-B, and -0.41 and -0.43 in their red
arms. At two places it gave -0.14 to -0.16 (HRS, LRS-B).

The halo of a fiber image is the same in all directions: the kernel along
the dispersion (`along_kernel`) follows from the distance across the slit
and has no free parameter. A scan of the kernel on the first three nights,
with a free amplitude, confirmed it. It gave the scales 6 to 8 pixels at
one place, 12 at two and 18 at three places, and the applied halo
coefficient as the amplitude (HRS green: 5.98 × 10^-3 against
5.99 × 10^-3 at one place; 1.07 against 1.23 × 10^-3 at two; 0.52 against
0.61 × 10^-3 at three). In this scan the chi^2 of the sky fibers next to
bright fibers fell from 1.274 to 0.897 (HRS green), from 1.091 to 0.970
(HRS red), from 1.556 to 0.869 (HRS blue) and from 0.824 to 0.792 (LRS-A
red). The line test of this reduction (coefficient at one place over the
halo coefficient; sky fibers in brackets):

| Arm | Four nights | 2026-11-29, previous reduction | 2026-11-29, first intermediate reduction |
|---|---|---|---|
| HRS blue | -0.065 ± 0.004 (18) | - | - |
| HRS green | -0.056 ± 0.002 (621) | -0.058 ± 0.003 (197) | -0.63 ± 0.02 (176) |
| HRS red | -0.022 ± 0.002 (848) | -0.020 ± 0.003 (253) | -0.61 |
| LRS-A blue | +0.002 ± 0.027 (15) | - | - |
| LRS-A green | -0.096 ± 0.018 (72) | -0.09 ± 0.03 (9) | -0.67 |
| LRS-A red | -0.005 ± 0.004 (113) | -0.010 ± 0.010 (15) | -0.41 |
| LRS-B blue | -0.33 ± 0.06 (7) | - | - |
| LRS-B green | -0.095 ± 0.012 (51) | -0.04 ± 0.02 (7) | -0.58 |
| LRS-B red | -0.020 ± 0.005 (103) | -0.01 ± 0.03 (10) | -0.43 |

At two places the coefficient is -0.005 to -0.035 in this reduction. The
chi^2 of the light that stays above its running median in these sky
fibers is 0.880 (HRS green) and 0.980 (HRS red), and 0.878 and 0.979
after the removal of the term. The line pattern is gone in the red arms.
In the green arms and in HRS blue, 6 to 10% of the pattern of the model
stays at one place: the kernel at one pitch is a little narrow there
("Known limits").
The value of LRS-B blue comes from 7 sky fibers.

**Terms along the rows.** With one coefficient for an arm, the halo at one
place changes along the rows, and it is not the same on the two sides of
a fiber. `check_halo_residuals.py --rows 64` measures the coefficients of
the fiber one place below, of the fiber one place above, of a fiber at 2
places and of a fiber at 3 to 5 places in 64 parts of the rows (96 rows
each). `scripts/build_halo_rows.py` fits a broken line to each of them
(`instruments/qmost/halo_rows.json`). The table comes from the first
three nights in two steps: from the products of the first intermediate
reduction (no terms), and then from block reductions of 8 exposures with
the first table and the fixed near halo (24 exposures per arm;
`--previous`). A curve stays only in the sections of the rows where it
passes on the night 2026-11-29. The final table has no term in three
sections (LRS-B blue: the fiber above; LRS-B green and red: the fiber at 2
places). The curves of the final table, relative to the halo coefficient:

* HRS: from +14% at the blue end to -15% at the red end of the arms (HRS
  green, fiber below: +0.138 to -0.098; HRS red, fiber above: +0.026 to
  -0.153). On the first three nights the two sides differed by up to 4
  to 10% of the coefficient in the middle 80% of the rows.
* LRS red arms: a rise above 9000 A on both sides, by +1.5 to +1.9 times
  the coefficient at the red end (a halo of 2.5 to 2.9 times the
  coefficient).
* LRS blue and green arms: in the last 8% of the rows, where the dichroic
  cuts the light, a neighbor gives 6.5 to 41 times the coefficient on its
  larger side (LRS-B green 6.5, LRS-A blue and green 34, LRS-B blue 41),
  and at that row one side gives 1.1 to 7 times the light of the other.
  This is not the isotropic halo: it is a ghost that is displaced from the
  fiber.
* Below 3900 A the values of the LRS blue arms are negative and not
  stable.

The test of the first table on the night 2026-11-29 (the rms of the row
values about their median, in the middle 80% of the rows, without and
with the terms; fiber below, fiber above):

| Arm | Without the terms | With the terms |
|---|---|---|
| HRS blue | 0.019, 0.027 | 0.013, 0.008 |
| HRS green | 0.058, 0.046 | 0.007, 0.005 |
| HRS red | 0.067, 0.052 | 0.011, 0.008 |
| LRS-A blue | 0.265, 0.222 | 0.150, 0.176 |
| LRS-A green | 0.103, 0.089 | 0.043, 0.029 |
| LRS-A red | 0.215, 0.196 | 0.028, 0.040 |
| LRS-B blue | 0.314, 0.264 | 0.092, 0.167 |
| LRS-B green | 0.093, 0.055 | 0.028, 0.018 |
| LRS-B red | 0.211, 0.211 | 0.035, 0.047 |

The products of the previous reduction (median and rms of the row values
in the middle 80% of the rows; fiber below, fiber above). On the four
nights the row values of the final products differ from those of the
previous products by 0.008 or less in the median of an arm and 0.005 or
less in its rms; the night 2026-11-29 alone was not measured again:

| Arm | Four nights: median | Four nights: rms | 2026-11-29: median | 2026-11-29: rms |
|---|---|---|---|---|
| HRS blue | -0.005, -0.002 | 0.007, 0.005 | -0.008, +0.002 | 0.007, 0.006 |
| HRS green | +0.000, -0.000 | 0.004, 0.005 | -0.001, +0.002 | 0.004, 0.006 |
| HRS red | +0.000, +0.002 | 0.006, 0.006 | +0.001, +0.003 | 0.008, 0.008 |
| LRS-A blue | -0.010, -0.006 | 0.072, 0.067 | -0.039, +0.037 | 0.096, 0.065 |
| LRS-A green | +0.009, +0.025 | 0.029, 0.025 | +0.001, +0.009 | 0.046, 0.035 |
| LRS-A red | +0.007, +0.009 | 0.019, 0.021 | +0.007, +0.006 | 0.021, 0.029 |
| LRS-B blue | -0.009, -0.044 | 0.112, 0.099 | -0.129, +0.098 | 0.143, 0.123 |
| LRS-B green | +0.010, +0.003 | 0.026, 0.012 | +0.015, +0.038 | 0.033, 0.022 |
| LRS-B red | +0.006, -0.004 | 0.018, 0.017 | -0.004, +0.045 | 0.029, 0.036 |

In the middle 80% of the rows the near halo of HRS is right within 1% of
the coefficient, also on the test night. In the green and red arms of LRS
the medians are within 2.5% of the coefficient on the four nights and
within 4.5% on the test night. The LRS blue arms have few bright fibers,
and their values scatter by 7 to 14%.

**Near and far halo.** The pipeline fits the halo coefficient of each
calibration block from its sky fibers. This value differs by 1 to 15%
between nights and blocks. In blocks of 8 exposures of the first three
nights it was 0.9 to 15.5% below or 3.5 to 4.7% above the value of the
first intermediate reduction (LRS-A blue: 2.45 against
2.90 × 10^-3). With the fitted value for all distances, the light that
stayed at one place was minus the change of the coefficient, one to one,
in every arm (LRS-A blue: +0.17 and +0.16 of the coefficient on the two
sides; HRS red: +0.011 and +0.009 for a change of -0.9%). The blocks of
2026-11-29 followed the same rule. The products of the first intermediate
reduction show it too: against the first three nights, the night
2026-11-29 kept -22 ± 5 × 10^-5 at one place in LRS-A blue (coefficient
11% higher; prediction -31), +19 ± 3 in LRS-A red (8% lower; prediction
+30) and +6.9 ± 0.7 in HRS green (1% lower; prediction +6.0). The near
halo thus has the same strength on all nights, and a fit of one night put
the error of the far halo into it. The far halo follows the fitted value:
the change of the light that stays at 6 to 12 places against the
prediction for a constant far halo has a slope of 0.02 ± 0.25.

The pipeline subtracts `FiberArm.halo_near` times the light of the fibers
within 5 pitches, plus the fitted coefficient times the light of the
other fibers (header `SF HALO_NEAR`). `halo_near` is the coefficient of
the first intermediate reduction on the first three nights. The reductions
before the final one shrank the fitted coefficient toward 0; the final
reduction applies it as fitted. The two applied values differ by a factor
of 0.9987 to 0.99997 ("Unattended runs, wall time and identical
products").
In this reduction (10^-3; the fitted value is the median of the
calibration blocks, with the 16th to 84th percentile):

| Value | LRA blue | LRA green | LRA red | LRB blue | LRB green | LRB red | HRS blue | HRS green | HRS red |
|---|---|---|---|---|---|---|---|---|---|
| Coefficient within 5 pitches (fixed) | 2.90 | 1.73 | 3.85 | 2.70 | 3.70 | 3.45 | 7.98 | 5.99 | 4.60 |
| Fitted coefficient (far halo) | 2.5 (1.4 to 3.0) | 1.8 (1.8 to 1.8) | 4.0 (3.9 to 4.5) | 2.6 (2.5 to 3.0) | 3.6 (3.5 to 3.7) | 3.5 (3.4 to 3.8) | 7.6 (7.6 to 7.7) | 5.8 (5.8 to 5.9) | 4.5 (4.5 to 4.6) |

Block reductions of 8 exposures with this model and the first table keep
a median level at one place (relative to the coefficient; the two sides)
of -0.004 to +0.006 in HRS, -0.031 to +0.009 in the green and red arms of
LRS and -0.084 to -0.054 in the LRS blue arms on the first three nights,
and -0.011 to +0.014, -0.038 to +0.023 and -0.280 to -0.001 on 2026-11-29
(the blue arms have few bright fibers in 8 exposures). With one fitted
coefficient for all distances the same blocks kept +0.01 to +0.04 in HRS,
-0.05 in the LRS red arms and +0.17 in LRS-A blue. The second table, from
these blocks, changed the curves at one place by -0.003 to +0.005 in HRS
(median), -0.024 to +0.010 in the green and red arms of LRS and -0.077 to
-0.036 in the LRS blue arms.

Two other models were tested and are not in the pipeline:

* *A fit of the far fibers alone.* Its error is 15 times that of the fit
  with all neighbors (LRS-A red, 3 exposures: 1.8 × 10^-3 against
  1.2 × 10^-4), and the shrinkage moved it toward 0 by 16 to 24%.
* *A fit of the level of the near halo of each side per block*, from the
  sky fibers before the sky subtraction. It gave the wrong sign in HRS:
  the block of 6 exposures of 2026-11-29 got -0.034 and -0.028 in HRS
  red, and its products then kept +0.052 and +0.044 at one place (+0.015
  and +0.012 without the fit). Bright stars are in groups on the slit, and
  the over-subtraction of the scattered light at 41 to 80 places appeared
  as a level of the near halo. A second version with terms for the far
  fibers disagreed with the products by 0.02 to 0.05 in HRS.

### Fibers whose positioner did not converge

The table `METROLOGY` of each raw frame has, for each fiber, the number of
positioning steps (`FIB_ITER`) and a success value (`FIB_SUCCESS`). The
first reductions gave every fiber with `FIB_SUCCESS` 0 the flag
`OFF_TARGET`. The light in these fibers shows that this was wrong for most
of them. The measure is the median S/N per pixel of a target fiber over the
median of the converged target fibers of the same exposure (134 exposures,
green arms, 92 754 target fibers):

| Fibers | Number | Median light | With less than 0.1 | With less than 0.3 |
|---|---|---|---|---|
| Converged (`FIB_SUCCESS` 1) | 91 070 | 0.97 to 1.00 | 6% | 18% |
| Not converged after the largest number of steps (11) | 1 555 | 0.62 | 17% | 34% |
| Not converged after 1 to 10 steps | 91 | 0.73 | 24% | 36% |
| Not moved (`FIB_ITER` 0) | 38 | 0.07 | 58% | 79% |

A fiber that did not converge has the light of its target in most cases,
at a lower level. About one in nine of these fibers has no light beyond the
fraction of faint targets among the converged fibers (17% against 6%). The
positioning error that the table gives for these fibers (`FIB_SKY_ACC`,
median 0.065 arcsec) does not separate the two cases. The pipeline gives
these fibers the warning flag `NOT_CONVERGED` and keeps their spectra; only
a fiber that did not move, or that is not healthy, is `OFF_TARGET`.

### Test of the zero point model on held-out sky zero points

The zero point of an exposure is the comb drift of its calibration fibers
plus the offset to the sky lines (`algorithms.md`, C4). Two tests on the 68
exposures of LRS-A with the measured values of the green and red arms
(first reduction of all nights):

| Test | Green | Red |
|---|---|---|
| Every second sky zero point hidden: new model against the hidden ones, mean and rms (km/s) | +0.01, 0.09 | -0.02, 0.12 |
| The same with the first drift model (no comb, prior mean of zero) | +0.14, 0.13 | +0.04, 0.17 |
| All sky zero points hidden (the case of a blue arm): comb drift plus a fixed offset | +0.07, 0.21 | -0.07, 0.25 |

The first drift model moved the zero point of a night toward zero: by 0.06
to 0.12 km/s on average in the green arm and by up to 0.47 km/s at the first
exposure of a night. Without sky lines the error of the zero point is 0.2
to 0.25 km/s (0.013 pixel of the blue arm), if the offset of the arm is
known.

A second test uses stars: the median velocity difference of the stars in
common between two consecutive exposures (25 pairs of HRS exposures with 70
to 160 stars each). It changes by 0.03 to 0.07 km/s from pair to pair, in
the blue arm (no sky lines) as in the green and red arms. The comb drift of
the calibration fibers thus follows the spectrograph between two exposures
within 0.005 to 0.013 pixel.

The offset "sky zero point minus comb drift" is not the same in the arms
and spectrographs. In this reduction it is -0.61 (LRS-A green), -0.07
(LRS-A red), -2.22 (LRS-B green), -1.93 (LRS-B red), +2.12 (HRS green) and
+1.98 km/s (HRS red; medians of the 90 exposures), with a scatter of 0.1
to 0.4 km/s over the exposures. It depends on the arc lines that set the
comb wavelengths, so it must be measured again after each change of the
calibration. An LRS blue arm has a sky zero point of its own in 13 of 90
exposures (-1.07 km/s in LRS-A, -2.08 km/s in LRS-B, each with an error
of 0.8 km/s); its offset is the mean of this value and the green arm. The
HRS blue arm has no sky line. Its offset (+2.65 km/s) comes from the
stars: it made their velocities equal in the blue and green arms of the
first reduction of all nights, in which the mean of green and red (+2.0)
had given velocities 0.66 km/s above the green arm and 0.54 km/s above
Gaia. "Velocities" has the test of these offsets on this reduction.

**The error of the comb drift.** The comb drift of an exposure is the mean
drift of the calibration fibers. Each calibration fiber has a constant
residual of its own, the same in all exposures. On the night 2026-11-27
(products of the second intermediate reduction) these constants scatter
by 0.19 (HRS blue), 0.26 (HRS green), 0.30 (HRS red), 0.47 (LRS-A green),
0.60 (LRS-A red), 0.34 (LRS-B green) and 0.43 km/s (LRS-B red) between the
fibers. The constants do not change the drift from one exposure to the
next, but the reductions before this one took the scatter of the fibers
over the square root of their number as the error of the drift. On that
night this error was 0.062, 0.082, 0.095, 0.150, 0.184, 0.115 and
0.204 km/s, mostly from the constants. Without the constants it is 0.008,
0.006, 0.007, 0.012, 0.013, 0.015 and 0.018 km/s. All calibration fibers
had a comb in all exposures of that night, so the mean does not jump.
`fiber.pipeline.comb_drift_errors` now removes the constant of each fiber
before the scatter (`algorithms.md`, C4, step 7); the header keeps the old
value as `SF SIMCAL_DRIFT_SCATTER_KMS`. In the previous reduction the
error of the comb drift had a median of 0.009 to 0.011 km/s in the HRS
arms and 0.016 to 0.028 km/s in the LRS arms (0.07 to 0.21 km/s in the
four-night reduction of 2026-12-01; not measured again on the final
products).

The error that was too large also gave the own sky zero point of an
exposure a weight of 26 to 62% in the applied zero point of a green or
red arm, and this added 0.05 to 0.12 km/s of noise to each exposure. In a
block of 8 exposures of 2026-11-29, the applied zero points moved by -0.05
to +0.07 km/s with the new error. The part of the error of the applied
zero point that two exposures of a block do not share is the header value
`SF DRIFT_PAIR_ERR_KMS` (0.017 to 0.080 km/s in the green and red arms of
that block; a first value). The velocity tool uses it for the difference
of two exposures ("Velocities").

The applied zero point of an exposure has an error of 0.05 to 0.06 km/s in
the green and red arms of HRS (0.01 pixel), 0.06 to 0.12 km/s in the green
and red arms of LRS (0.004 to 0.008 pixel) and 0.38 to 0.42 km/s in the
blue arms (0.08 pixel in HRS, 0.02 pixel in LRS). In the four-night
reduction of 2026-12-01 it was 0.09 km/s, 0.10 to 0.21 km/s and 0.41 to
0.43 km/s.

### Sky subtraction

This reduction, 90 exposures per arm (`validation/measure_targets.py`). The
measure is the reduced chi^2 of the sky fibers. The sky model of a sky fiber
does not use that fiber. The first value has the photon and read noise
only. The second value has the error of the products, which adds the model
error of the sky (`algorithms.md`, C4). The parameters of the model error
come from every second sky fiber and the chi^2 from the other fibers, and
the reverse. Each value is the median of the exposures, with the 16th to
84th percentile. The values are those of the sky subtraction with one
throughput per fiber, before the shape of the sky at the field edge.

| Arm | Noise only | All exposures | In 0.8 to 1.2 | With the model error | All exposures | In 0.8 to 1.2 |
|---|---|---|---|---|---|---|
| HRS blue | 0.99 (0.96 to 1.02) | 0.92 to 1.05 | 100% | 0.99 (0.96 to 1.00) | 0.92 to 1.02 | 100% |
| HRS green | 1.01 (0.99 to 1.03) | 0.95 to 1.06 | 100% | 1.00 (0.99 to 1.02) | 0.95 to 1.04 | 100% |
| HRS red | 1.05 (1.02 to 1.09) | 0.97 to 1.23 | 99% | 1.03 (1.01 to 1.05) | 0.97 to 1.11 | 100% |
| LRS-A blue | 1.02 (0.99 to 1.05) | 0.97 to 1.15 | 100% | 1.01 (0.99 to 1.02) | 0.97 to 1.10 | 100% |
| LRS-A green | 0.99 (0.97 to 1.03) | 0.93 to 1.24 | 98% | 0.99 (0.97 to 1.00) | 0.93 to 1.09 | 100% |
| LRS-A red | 1.12 (1.10 to 1.16) | 1.02 to 1.86 | 96% | 1.07 (1.05 to 1.08) | 1.02 to 1.10 | 100% |
| LRS-B blue | 1.00 (0.97 to 1.04) | 0.84 to 1.12 | 100% | 0.99 (0.97 to 1.01) | 0.84 to 1.05 | 100% |
| LRS-B green | 1.01 (0.99 to 1.02) | 0.91 to 1.29 | 99% | 0.99 (0.97 to 1.00) | 0.91 to 1.10 | 100% |
| LRS-B red | 1.04 (1.00 to 1.08) | 0.95 to 1.56 | 98% | 1.00 (0.99 to 1.02) | 0.95 to 1.10 | 100% |

With the errors of the products, all 810 arm exposures are in the range.
The largest value is 1.11 (HRS red); the LRS arms have at most 1.10. In
the previous reduction the largest values were 1.154 (LRS-B red, the
exposure 34 degrees from the Moon, 2026-11-27 07:55 UT), 1.112 (HRS red,
2026-11-29 08:08 UT) and 1.045 (HRS green, 2026-11-30 07:28 UT, the
exposure of the night 2026-11-29 that is the subject of the next
paragraph). With the photon and read noise alone, 96 to 100% of the
exposures of an arm are in the range.

**The three HRS exposures of 2026-11-29.** In the four-night reduction of
2026-12-01, three HRS exposures of that night were above the range: the
green and red arms of the exposure of 07:28 UT (1.209 and 1.202; 1.40 and
1.44 with the noise alone) and the red arm of the exposure of 05:17 UT
(1.201). The first three nights had all their 612 arm exposures in the
range. These are the fields with the brightest targets of the four nights:
the fibers next to a sky fiber have 4400 and 9800 e- per pixel in the red
arm, against 900 in the median exposure, and the sky of HRS is 12 to 25 e-
per pixel. The mean residual of a sky fiber scattered by 3.4 and 5.0 e-
per pixel between the fibers of these two exposures, against 1.2 in the
median exposure. Over the 90 exposures of an HRS arm this scatter followed
the light of the neighbor fibers (correlation +0.87 and +0.89 in the green
and red arms; +0.30 and +0.26 with the level of the sky), and so did the
chi^2 (+0.71 and +0.77).

The changes of the halo model removed these exposures from the list
("Halo of the fibers"):

* *Two profiles* (test reduction of 2026-11-29; HRS red, 22 exposures):
  the largest value fell from 1.202 to 1.186, and no exposure was above
  1.2 (1.201 to 1.169 at 05:17 UT). With the noise alone the two
  exposures fell from 1.390 to 1.316 and from 1.436 to 1.379, and the
  scatter of the mean residual of the sky fibers from 3.44 to 2.23 and
  from 4.45 to 3.48 e- (median exposure 1.21 to 0.93 e-). The median
  stayed 1.053. In the first intermediate reduction one exposure was
  outside the range: HRS green at 07:28 UT, 1.219.
* *The kernel along the dispersion and the terms along the rows* (test
  reduction of 2026-11-29, against the first intermediate reduction):
  that exposure fell from 1.219 to 1.050 (1.344 to 1.064 with the noise
  alone), and the exposure of 05:17 UT from 1.177 to 1.016. The median and
  the largest value of each arm on that night:

  | Arm | Median | Largest |
  |---|---|---|
  | HRS blue | 1.020, 0.974 | 1.080, 1.009 |
  | HRS green | 1.043, 1.001 | 1.219, 1.050 |
  | HRS red | 1.053, 1.034 | 1.186, 1.109 |
  | LRS-A blue | 1.008, 1.002 | 1.045, 1.017 |
  | LRS-A green | 0.985, 0.981 | 1.038, 1.002 |
  | LRS-A red | 1.072, 1.067 | 1.173, 1.093 |
  | LRS-B blue | 0.987, 0.984 | 1.016, 1.014 |
  | LRS-B green | 0.984, 0.985 | 0.998, 0.997 |
  | LRS-B red | 1.003, 0.997 | 1.027, 1.012 |

  This night was not used for the design of the terms along the rows.
* *The fixed near halo and the second table* (second intermediate
  reduction, four nights, against the first): all 810 arm exposures are
  in the range. The largest value fell from 1.119 to 1.020 in HRS blue,
  from 1.219 to 1.045 in HRS green, from 1.186 to 1.112 in HRS red and
  from 1.173 to 1.104 in LRS-A red; it rose from 1.141 to 1.154 in LRS-B
  red. The sky residuals of the previous reduction are identical to these:
  the error of the comb drift does not change the sky. In the final
  reduction the largest values are 1.02 (HRS blue), 1.04 (HRS green),
  1.11 (HRS red), 1.10 (LRS-A red) and 1.10 (LRS-B red).

The sum of the sky that stays in the HRS sky fibers still shows a part of
this light on the night 2026-11-29 ("Sky at the field edge", the table of
HRS night by night).

The model error has three terms. Their medians over the exposures:

| Arm | Sky lines (fraction of the line) | Sky continuum (fraction) | Offset of a fiber (e- per pixel) |
|---|---|---|---|
| HRS blue, green, red | 0.000, 0.024, 0.026 | 0.000, 0.037, 0.098 | 0.00, 0.00, 0.00 |
| LRS-A blue, green, red | 0.033, 0.029, 0.026 | 0.013, 0.000, 0.042 | 0.00, 0.00, 0.00 |
| LRS-B blue, green, red | 0.025, 0.029, 0.025 | 0.015, 0.024, 0.000 | 0.00, 0.00, 0.00 |

In the four-night reduction of 2026-12-01 the offset term had a median of
0.81 and 0.93 e- per pixel in the HRS blue and red arms and 1.60 e- in
LRS-A red, and the continuum term 0.104 and 0.123 in the HRS green and
red arms. With the halo model of this reduction the offset term has a
median of 0 in all arms (84th percentile: 0.65 and 1.08 e- in the HRS
blue and red arms, 0.35 e- in LRS-B blue), and the continuum term of HRS
fell to 0.037 and 0.098: a part of these terms was light of the halo.

Two corrections of the method came from these numbers:

* **Gradient of the sky continuum.** The sky continuum of an exposure can
  change across the field (moonlight). The model fits a plane to the
  continuum of the sky fibers and uses it when the gradient is above 4
  sigma: in 32 to 66% of the exposures of an arm (404 of the 810 arm
  exposures, with a median of 3.1% per degree in the previous
  reduction). The largest case is the
  exposure 34 degrees from the Moon (2026-11-27 07:55 UT): 12 to 13% per
  degree in the green arms of LRS and 21 to 23% in the red arms. Without
  the plane, its chi^2 against the noise was 2.0 (LRS-A green) and 4.0
  (LRS-A red) in the first reduction of all nights; with the plane it is
  1.13 and 1.86, and 1.02 and 1.10 with the model error.
* **Error terms.** The first model error had one term in proportion to the
  sky lines and one constant. In the HRS blue arm, where the sky is a
  continuum that changes by a factor of 3 along the arm in bright time, the
  constant was too large for the faint end: 10% of its exposures had a
  chi^2 of 0.26 to 0.8. With a term in proportion to the continuum and a
  separate offset, all exposures of the HRS blue arm are in the range.

The red arm of LRS-A has the largest excess over the noise (1.12; 96% of
its exposures in the range). Its sky has the strongest lines.

**A surface of second order across the field (test).** After the
subtraction, the continuum of a sky fiber keeps 1.8 to 2.9% of the sky
continuum (median of 65 exposures longer than 300 s; the noise of this
value is 0.3 to 0.4%). The test predicts the value of each sky fiber from
the other sky fibers of its exposure, with no model, with a plane and with
a surface of second order (rms of the held-out fibers, % of the sky
continuum; reduction of 2026-11-30):

| Arm | No model | Plane | Second order | Second order over plane |
|---|---|---|---|---|
| LRS-A blue | 2.92 | 2.93 | 2.68 | 0.93 |
| LRS-A green | 1.85 | 1.86 | 1.91 | 1.02 |
| LRS-B green | 1.77 | 1.80 | 1.83 | 1.02 |
| LRS-A red | 2.58 | 2.54 | 2.61 | 1.01 |

The rest is not a smooth function of the position in the field: the
surface does not predict a held-out fiber better than the plane in the
green and red arms (worse in 38 to 53 of 65 exposures) and is 7% better in
the blue arm. The sky model keeps the plane. The rest belongs to the
single fibers (their sky throughput, "Limits of the method"). This test
was before the profile of the throughput against the field radius: a
surface of second order cannot follow the steep rise at the field edge
("Sky at the field edge").

### Noise floor of bright spectra

The error of a pixel has a floor in proportion to its flux, one value for
each spectrograph (`NOISE_FLOOR`). `validation/measure_noise_floor.py`
measures it on pairs: one target in the same fiber in two consecutive
single exposures, with S/N above 60 in both. For each pair it takes the
median over the pixels of the chi^2 of the difference over 0.4549 (the
median of chi^2 with one degree of freedom); the floor is right when the
median over the pairs is 1.

| Arm | Floor from the products of the previous reduction (pairs) | Floor from the final products (pairs) |
|---|---|---|
| HRS green | 0.0020 (203) | 0.00203 (202) |
| HRS red | 0.0021 (346) | 0.00208 (347) |

On the previous products one night and arm gave 0.0016 to 0.0026. The
final products have the floor 0.0020 in their errors, and the test of
these products gives 0.00203 and 0.00208: the applied floor is 1.5 to 4%
below the measured one. The HRS blue arm has no such pair and takes the
value of the other HRS arms. The LRS arms have 0 to 3 such pairs in four
nights: their floor (0.0014) is not a measurement on 4MOST data ("Known
limits").

The reductions before the final one fitted the floor in each block from
the flux before the sky subtraction. That fit measured the changes of the
sky lines, and it had pairs on one night only (2026-11-27: 0.0027 and
0.0028 in HRS, up to 0.0096 in LRS from 3 or 4 pairs). Stacks must not
enter this test: pairs of a stack and one of its exposures share the
noise of that exposure, and they gave a reduced chi^2 of 0.3 to 0.5.

### Signal-to-noise ratio against the exposure time calculator

`validation/measure_snr_etc.py` compares the S/N per pixel of each star with
the 4MOST exposure time calculator for the same star and conditions: the
Gaia G magnitude and color (a Pickles template), the exposure time, the
airmass, the seeing, and the phase of the Moon when it is above the
horizon. The calculator is `qmostetc` 2.6.1, the public Python package of
the 4MOST project and its newest release. Its instrument table
(`TOAD_4FS_ETC_interface_data.fits`) has the date 2023-05-08: it is a
prediction, older than the data. The S/N of a star is the median over the
central 30% of the arm (about 4620, 6230 and 8220 A in LRS). All 90
exposures; stars with S/N above 3.

The calculator takes the seeing of the atmosphere at the zenith and adds
the image quality of the telescope itself. Its fiber table
(`sersic_source_flux_loss_lut.fits`) has a fiber radius of 0.715 arcsec
and Gaussians of 0.38 arcsec (optics) and 0.2 arcsec (dome): the
calculator convolves a Moffat profile of the seeing with a Gaussian of
0.43 arcsec. For a site seeing of 0.6 arcsec its image has a FWHM of
0.8 arcsec. The frames have two values: the seeing of the site monitor,
and the image size of the guide star of the telescope (header; divided by
airmass^0.6 for the zenith). In good seeing the guide stars have an image
of 1.1 arcsec. The comparison uses three inputs
(`measure_snr_etc.py predict --seeing`):

* `monitor`: the seeing of the site monitor. The image of the calculator
  is then smaller than the image of the telescope.
* `guide`: the image size of the guide star as the seeing. The calculator
  adds its own image quality to it, so this input counts the telescope
  twice.
* `focal`: the seeing for which the image of the calculator has the FWHM
  of the guide star (Moffat beta 2.5, the conservative case). This is the
  image at the focal plane, with the telescope counted once. Its median
  over the 270 exposures is 1.06 arcsec, against 1.18 arcsec for `guide`.

The target is judged with the image size at the focal plane. The guide
camera measures the image of the telescope, and that image is larger than
the model of the calculator for the seeing of the site monitor. The image
size at the fibers is a condition of the exposure and not a loss of the
reduction. The table gives all three inputs (the S/N over the calculator,
median of the stars with the 16th to 84th percentile; the counts of the
star over the calculator; the exposures with a median in 0.8 to 1.2):

| Arm | Stars | Seeing of the site monitor | Image of the guide star | Image at the focal plane |
|---|---|---|---|---|
| HRS blue | 25 717 | 0.80 (0.70 to 0.91); 0.68; 47% | 1.01 (0.91 to 1.13); 1.02; 99% | 0.94 (0.85 to 1.05); 0.91; 100% |
| HRS green | 27 871 | 0.87 (0.77 to 0.98); 0.82; 84% | 1.08 (0.98 to 1.18); 1.22; 93% | 1.02 (0.92 to 1.11); 1.08; 99% |
| HRS red | 28 086 | 0.92 (0.83 to 1.03); 0.92; 99% | 1.14 (1.04 to 1.24); 1.34; 72% | 1.07 (0.97 to 1.17); 1.20; 92% |
| LRS-A blue | 12 630 | 0.78 (0.67 to 0.90); 0.73; 36% | 0.96 (0.83 to 1.06); 1.00; 96% | 0.89 (0.77 to 1.00); 0.89; 94% |
| LRS-A green | 13 663 | 0.95 (0.84 to 1.07); 0.95; 92% | 1.15 (1.04 to 1.27); 1.28; 63% | 1.07 (0.97 to 1.20); 1.15; 89% |
| LRS-A red | 13 680 | 0.94 (0.84 to 1.05); 0.96; 95% | 1.12 (1.01 to 1.22); 1.28; 72% | 1.05 (0.95 to 1.16); 1.15; 90% |
| LRS-B blue | 12 305 | 0.76 (0.66 to 0.88); 0.69; 30% | 0.94 (0.82 to 1.04); 0.95; 98% | 0.87 (0.76 to 0.98); 0.85; 93% |
| LRS-B green | 13 380 | 0.95 (0.84 to 1.07); 0.95; 94% | 1.14 (1.03 to 1.27); 1.29; 58% | 1.07 (0.97 to 1.20); 1.15; 84% |
| LRS-B red | 13 391 | 0.94 (0.84 to 1.05); 0.97; 94% | 1.12 (1.01 to 1.23); 1.30; 74% | 1.05 (0.96 to 1.17); 1.17; 89% |

With the image size at the focal plane, the median of every arm is
within 13% of the calculator (0.87 to 1.07), and 84 to 100% of the
exposures of an arm are within 20%. The blue arms are 6 to 13% low, and
the green and red arms are 2 to 7% high. With the seeing of the monitor,
the green and red arms agree with the calculator within 20% (the HRS
green arm is 13% low), and the LRS blue arms are 22 and 24% low. The HRS
blue arm is then at the limit: the median of the stars is 0.80 (0.795),
and the median of the exposure medians is 0.79 (0.63 to 1.05; 47% of the
exposures within 20%). With the image size of the guide star, the median
of every arm is within 15% (0.94 to 1.15): the blue arms agree with the
calculator (0.94 to 1.01), and the green and red arms are 8 to 15% above
it.

One value does not depend on the seeing input: the blue arms have less
light than the calculator gives them against their green arms. The S/N of
a blue arm over that of its green arm is 0.81 to 0.93 of the calculator at
the focal plane. The counts of the blue arm against the green arm of the
same spectrograph are 0.73 to 0.84 of the ratio in the calculator (HRS,
LRS-A and LRS-B: 0.83, 0.76 and 0.73 with the monitor; 0.84, 0.78 and
0.74 with the guide star; 0.84, 0.77 and 0.73 at the focal plane). Seven
tests give the cause:

* **The extraction does not lose the light.** A box sum on the raw frame
  (bias subtracted, 3.5 pixels on each side of the trace, no profile and no
  weights; `validation/check_box_extraction.py`) gives the same counts as the
  products for isolated bright stars: the ratio "product over box sum" is
  1.005 (HRS blue), 1.003 (HRS green), 1.000 (HRS red), 0.999 (LRS-A green)
  and 0.995 (LRS-A red), with 12 stars per arm (reduction of 2026-11-30).
  A second run on all isolated stars of the LRS arms of one night gave
  1.000 (blue, 453 stars), 0.997 (green, 644) and 0.992 (red, 875), with a
  scatter of 0.5 to 0.8% for the stars above 1000 e-. This test uses the
  raw frame and the trace positions only.
* **The noise is as predicted.** The error model of the flux passes on
  repeated exposures in all arms (0.98 to 1.01, "Targets"). The S/N is low
  because the star has fewer counts, not because the noise is larger: with
  the seeing of the monitor, the counts of the stars in the blue arms are
  0.68 to 0.73 of the calculator.
* **It does not depend on the star.** The S/N ratio is the same for all
  S/N above 10 (0.78 to 0.85 in the blue arms, seeing of the monitor), and
  the ratio of the counts in the blue arms is 0.65 to 0.75 in four bins of
  the color up to BP - RP = 1.6 (0.60 to 0.63 for redder stars, 1098
  spectra).
* **The templates of the stars are not the cause.** The Gaia XP flux of
  each star over the Pickles template that the comparison gives the
  calculator, at the S/N window of the arm, is 0.976 to 1.022 in the nine
  arms (HRS blue 0.994, LRS blue 0.976; products of 2026-12-01). With the
  XP spectrum in place of the template, the counts over the calculator in
  the blue arms of HRS, LRS-A and LRS-B are 0.676, 0.759 and 0.720 (0.673,
  0.741 and 0.704 with the templates; seeing of the monitor).
* **The seeing explains a part in all arms.** The counts of the stars over
  the calculator, in bins of the seeing of the site monitor (stars with S/N
  above 10):

  | Arms | Below 0.6 arcsec | 0.6 to 0.8 | 0.8 to 1.1 | Above 1.1 |
  |---|---|---|---|---|
  | Blue (HRS, LRS-A, LRS-B) | 0.57, 0.60, 0.56 | 0.62, 0.64, 0.61 | 0.77, 0.78, 0.74 | 0.75, 0.78, 0.74 |
  | Green | 0.70, 0.78, 0.77 | 0.75, 0.83, 0.83 | 0.93, 1.00, 1.00 | 0.95, 1.01, 1.02 |
  | Red | 0.79, 0.80, 0.81 | 0.85, 0.84, 0.85 | 1.04, 1.01, 1.02 | 1.04, 1.00, 1.02 |
  | Image size of the guide star (arcsec) | 1.17 to 1.18 | 1.13 to 1.16 | 1.24 to 1.25 | 1.75 to 1.86 |

  The guide stars of the telescope have an image size of 1.1 to 1.2 arcsec
  when the monitor gives less than 0.8 arcsec: the image at the fibers does
  not follow the monitor in good seeing. The green and red arms are then 15
  to 30% low. Above 0.8 arcsec they agree with the calculator within 7%.
* **The calculator is the public one, and it is a prediction.** No newer
  release or instrument table exists (2026-11-30). The table of 2023
  cannot have the measured throughput of the instrument at the telescope.
* **The comparison is fair per pixel.** The calculator gives electrons per
  pixel. Its pixel width agrees with the wavelength solutions of the
  products within 0.1% in the six LRS arms and within 0.3 to 1.5% in HRS,
  and its noise is the root of its counts, as in the products.

The rest in the blue arms (with the monitor, the counts are 22 to 26% low
above 0.8 arcsec, where the green and red arms agree; at the focal plane
the blue S/N is 0.81 to 0.93 of the green S/N against the calculator) is a
difference between the instrument and the calculator: its throughput below
5500 A, the losses at the fiber entrance in the blue, or the atmosphere of
these nights. The public frames cannot separate them. The sky counts are no
test: they are 0.59 to 0.84 of the calculator in all arms, and the
calculator has the phase of the Moon but not its distance from the field.

**Magnitude and Moon.** The S/N ratio with the seeing of the monitor in
bins of the Gaia G magnitude (medians; the counts of the stars over the
calculator in brackets):

| Arm | G below 13 | 13 to 14.5 | 14.5 to 16 | 16 to 17.5 | Above 17.5 |
|---|---|---|---|---|---|
| HRS blue | 0.81 (0.68) | 0.81 (0.68) | 0.79 (0.70) | 0.74 (0.64) | 0.72 (0.65) |
| HRS green | 0.91 (0.88) | 0.89 (0.82) | 0.86 (0.82) | 0.80 (0.77) | 0.73 (0.76) |
| HRS red | 0.96 (0.97) | 0.94 (0.92) | 0.92 (0.92) | 0.87 (0.87) | 0.81 (0.87) |
| LRS-A blue | 0.84 (0.77) | 0.82 (0.73) | 0.80 (0.73) | 0.75 (0.71) | 0.71 (0.70) |
| LRS-A green | 1.01 (1.05) | 0.97 (0.94) | 0.96 (0.95) | 0.93 (0.96) | 0.92 (0.94) |
| LRS-A red | 0.96 (0.98) | 0.95 (0.93) | 0.95 (0.95) | 0.93 (0.97) | 0.92 (0.96) |
| LRS-B blue | 0.81 (0.73) | 0.80 (0.70) | 0.79 (0.69) | 0.73 (0.68) | 0.70 (0.67) |
| LRS-B green | 1.00 (1.07) | 0.97 (0.95) | 0.96 (0.94) | 0.94 (0.96) | 0.93 (0.94) |
| LRS-B red | 0.97 (1.01) | 0.96 (0.95) | 0.95 (0.96) | 0.93 (0.99) | 0.91 (0.98) |

In LRS the counts of the stars over the calculator are the same within
0.04 for all stars fainter than G = 13 (the stars brighter than G = 13 are
0.03 to 0.12 higher). In HRS they fall by 0.03 to 0.12 from the brightest
to the faintest bin. The S/N ratio falls by 0.04 to 0.18 from the
brightest to the faintest bin in all arms: a faint star has more noise
than the calculator gives it. The HRS green arm has 0.80 and 0.73 in the
two faintest bins.

The same ratio by the Moon (below the horizon; above it, in bins of its
angle from the Sun; the median distance of the Moon from the field in the
four groups is 106 to 119, 70 to 74, 94 to 117 and 59 to 73 degrees):

| Arm | Moon down | Up, less than 120 degrees from the Sun | 120 to 135 | 135 to 180 |
|---|---|---|---|---|
| HRS blue, green, red | 0.76, 0.81, 0.88 | 0.82, 0.90, 0.95 | 0.75, 0.84, 0.90 | 0.83, 0.92, 0.97 |
| LRS-A blue, green, red | 0.77, 0.90, 0.91 | 0.80, 0.98, 0.97 | 0.73, 0.90, 0.90 | 0.77, 0.94, 0.92 |
| LRS-B blue, green, red | 0.76, 0.90, 0.91 | 0.79, 0.98, 0.97 | 0.72, 0.91, 0.91 | 0.76, 0.94, 0.93 |

The exposures with the Moon below the horizon are not the best ones: their
ratio is 0.76 to 0.91, as low as the lowest group with the Moon up. The
sky counts of these exposures are 0.81 to 1.25 of the calculator (0.54 to
0.94 with the Moon up). The public nights are between full Moon and last
quarter: the Moon is 101 to 145 degrees from the Sun in all exposures.

### Relative flux calibration against Gaia XP

`specforge flux-calibrate` (`algorithms.md`, C11): one
sensitivity function per arm and exposure from the stars of the field that
have a Gaia XP spectrum, and a test star by star. The sensitivity for a
star comes from the other stars. The value of a star is the rms of the
logarithm of "observed over XP" over the samples from 4000 to 9000 A, after
one gray value. Stars brighter than G = 15.5 have XP spectra with small
errors. The step runs inside the unattended cycle. Each cell: LRS-A, LRS-B.

| Night | Bright spectra | Rms, median | 16th to 84th percentile | Part from the noise | Excess | Rms below 5% | Excess below 5% |
|---|---|---|---|---|---|---|---|
| 2026-11-26 | 2090, 2056 | 2.7%, 2.6% | 2.0 to 3.9%, 1.9 to 3.9% | 1.8% | 1.9%, 1.8% | 92%, 93% | 96%, 96% |
| 2026-11-27 | 202, 203 | 3.1%, 3.1% | 2.3 to 5.4%, 2.3 to 5.1% | 2.2% | 2.2%, 2.0% | 81%, 82% | 91%, 94% |
| 2026-11-28 | 754, 679 | 3.0%, 3.0% | 2.3 to 4.2%, 2.2 to 4.5% | 2.1% | 1.9%, 2.0% | 92%, 88% | 96%, 94% |
| 2026-11-29 | 518, 499 | 3.0%, 3.0% | 2.3 to 4.3%, 2.4 to 4.2% | 2.3% | 1.8%, 1.9% | 90%, 93% | 96%, 98% |

The median exposure has 2.9% (134 exposures of one spectrograph with 5
bright stars or more; range 2.1 to 5.0%). 133 of the 134 exposures have a
median below 5%. The largest is 5.01% (LRS-A, 2026-11-28 07:37 UT, 14
bright stars, airmass 1.46); it was 4.86% in the previous reduction and
5.00% in the four-night reduction of 2026-12-01. The "part from the
noise" is the noise of the two spectra, most of it from the XP spectrum.
For single stars, 7 to 19% of the bright stars of a night are above 5% in
this test (2 to 9% after the noise of the two spectra).

**The measure of the target: synthetic photometry in the Gaia bands.** The
target is an rms per fiber from synthetic photometry against the BP and RP
spectra. `validation/check_photometry.py test` gives this value: the
synthetic color BP - RP of each observation (one star in one exposure)
minus the synthetic color BP - RP of the XP spectrum of the star. The two
pass bands are those of Gaia DR3, cut to the range of the test (4000 to
9000 A), and a gray loss of light in a fiber does not change the value.
The median of a group is removed. Values beyond 5 robust sigma are not in
the rms and are counted. Four nights:

| Observations | Number | Robust scatter (mag) | Rms (mag; as a flux ratio) | Beyond 5 sigma | Within 0.05 mag | Noise of one value (mag) |
|---|---|---|---|---|---|---|
| G < 15.5 | 6426 | 0.0217 | 0.0236; 2.2% | 33 | 95.4% | 0.0033 |
| LRS-A, LRS-B | 3325, 3101 | 0.0216, 0.0217 | 0.0236, 0.0237; 2.2%, 2.2% | 12, 21 | 95.6%, 95.2% | 0.0033 |
| Inside 1.0 degree | 4747 | 0.0209 | 0.0221; 2.1% | 5 | 97.0% | 0.0033 |
| Beyond 1.0 degree | 1679 | 0.0239 | 0.0279; 2.6% | 24 | 91.1% | 0.0033 |
| G 15.5 to 16.5 | 4599 | 0.0262 | 0.0300; 2.8% | 58 | 90.1% | 0.0067 |
| LRS-A, LRS-B | 2353, 2246 | 0.0261, 0.0265 | 0.0291, 0.0308; 2.7%, 2.9% | 29, 29 | 90.5%, 89.4% | 0.0067 |

By this measure the rms over the observations is 2.2% for the stars
brighter than G = 15.5 in both spectrographs, and 2.8% for the stars of G
= 15.5 to 16.5: below the target of 5%. The target is for each fiber, and
4.6% of the single observations of bright stars are beyond 0.05 mag (3.0%
inside 1.0 degree, 8.9% beyond it). The noise of one value from the errors
of the two spectra is 0.3%: this scatter is an error of the calibrated
spectra
("Independent photometry"). The rms along the spectrum of the table above
is the stricter test: a color of two wide bands does not see a step
between two arms inside a band or a slope inside an arm.

**One flux scale for the three arms.** This is the fourth correction of
the method from this test, after the fiber flat at the wavelength of each
pixel, the sky throughputs of the partner arms for a blue arm, and the
weights in the sensitivity of an exposure. The bright stars in four
reductions (median rms; stars below 5%; LRS-A, LRS-B):

| Night | First reduction of all nights | Reduction of 2026-11-30 | Three-night reduction of 2026-12-01 | This reduction |
|---|---|---|---|---|
| 2026-11-26 | 4.8%, 4.7%; 53%, 55% | 4.3%, 4.0%; 61%, 65% | 2.7%, 2.6%; 91%, 93% | 2.7%, 2.6%; 92%, 93% |
| 2026-11-27 | 5.7%, 5.3%; 40%, 46% | 3.5%, 3.6%; 72%, 74% | 3.1%, 3.1%; 82%, 82% | 3.1%, 3.1%; 81%, 82% |
| 2026-11-28 | 4.2%, 4.5%; 67%, 60% | 3.4%, 3.5%; 84%, 78% | 2.9%, 2.8%; 92%, 90% | 3.0%, 3.0%; 92%, 88% |
| 2026-11-29 | - | - | - | 3.0%, 3.0%; 90%, 93% |

The cause came from an error budget of the residual curves
(`specforge flux-calibrate --residuals`): each curve is a constant per
arm (the steps between the arms), a slope inside each arm, and a rest.
Bright stars with three arms, medians of the parts (6918 spectra in this
reduction):

| Part of the rms | Reduction of 2026-11-30 | Three-night reduction of 2026-12-01 | This reduction |
|---|---|---|---|
| Total | 3.9% | 2.75% | 2.82% |
| Steps between the arms | 2.75% (64% of the variance) | 1.22% | 1.31% |
| Slopes inside the arms | 0.9% | 0.90% | 0.89% |
| Rest | 2.07% | 2.05% | 2.07% |
| Noise of the two spectra | 1.89% | 1.89% | 1.96% |
| Correlation of a step with the ratio of the applied throughputs of its two arms (red and green; green and blue) | -0.91, -0.92 | -0.24, -0.29 | -0.39, -0.36 |
| Slope of that relation | -1.0, -1.1 | -0.09, -0.11 | -0.18, -0.20 |

Each arm divided its spectrum by the sky throughput of the fiber from its
own sky lines. A bright star hides the sky lines, so this value has an
error of several percent, another one in each arm, and the error went into
the flux with a slope of -1. The spectra of the three arms now have one
flux scale from the red arm, which has the strongest sky lines
(`fiber.pipeline.reference_throughputs`); each arm still subtracts the sky
with its own value. In this reduction the flux scale of an arm also has
the profile of that arm against the field radius ("Sky at the field
edge"). The correlation that stays is not an effect of the field edge
(the values by radius are from the reduction before the shape of the sky
was added). Inside 0.9 degrees it is -0.24 and -0.29 with slopes of -0.12 and -0.15
(4069 and 4017 spectra), as in the three-night reduction; from 1.05 to
1.15 degrees the slopes are -0.12 and -0.16. The value of all stars
together is larger because the profiles and the steps both change with
the radius. A slope of this size is what the sky subtraction gives: an
error of the throughput of an arm changes the subtracted sky of that arm,
and the sky is 3 to 15% of the light of these stars. The median rms of
this reduction is 0.0 to 0.2% above the three-night reduction. The stars
beyond 1.15 degrees now have a flux scale that is right within 7%, where
it was wrong by 21% (night 2026-11-27).

By arm (`validation/check_flux_trends.py`; 3547 and 3420 bright spectra of
LRS-A and LRS-B; medians over the stars of the rms over the samples of one
arm, with and without the mean of the arm; the scatter over the stars of
the mean of the arm; and the noise):

| Arm | Rms of the arm | Without its mean | Scatter of the arm means | Noise |
|---|---|---|---|---|
| Blue | 3.75%, 3.62% | 3.20%, 3.09% | 2.05%, 1.91% | 2.69%, 2.66% |
| Green | 1.95%, 1.93% | 1.66%, 1.63% | 1.08%, 1.09% | 1.40%, 1.40% |
| Red | 2.26%, 2.26% | 1.80%, 1.80% | 1.53%, 1.48% | 1.44%, 1.45% |

The ratio of the sky throughputs of two arms was noise for faint stars
too. The scatter over the stars of the step between two arms of a
spectrum (14 528 spectra of the three-night reduction, with each arm's own
throughput and with one flux scale; the noise of a step in brackets):

| Gaia G | Spectra | Red minus green: own throughputs, one flux scale | Green minus blue: own throughputs, one flux scale |
|---|---|---|---|
| Below 15.5 | 5957 | 6.0%, 2.3% (0.3%) | 6.3%, 1.9% (0.4%) |
| 15.5 to 16.5 | 3669 | 4.3%, 2.5% (0.6%) | 7.2%, 3.1% (0.8%) |
| 16.5 to 17.5 | 4100 | 4.2%, 3.0% (1.1%) | 11.7%, 5.9% (1.4%) |
| 17.5 to 18.5 | 715 | 4.9%, 3.5% (1.5%) | 10.1%, 6.7% (1.9%) |

For the faint stars the blue arm keeps a step of 6 to 7% against the green
arm: the sky is 2 to 5 times the light of such a star in bright time, and
the blue arm has no sky lines for the sky throughput of its fibers.

**The Moon.** In the reduction of 2026-11-30 the flux of a bright star was
worse near the Moon. The cause was the error of the throughputs, not the
sky model: the effect is gone (Moon altitude at the middle of the exposure;
exposures with 5 bright stars or more; four nights).

| Exposures | Number (LRS-A, LRS-B) | Bright spectra | Rms, median (LRS-A, LRS-B) | Rms below 5% | Reduction of 2026-11-30, three nights: rms; below 5% |
|---|---|---|---|---|---|
| Moon below the horizon | 9, 10 | 165, 145 | 2.9%, 2.9% | 90%, 90% | 3.2%, 3.3%; 85%, 85% |
| Moon up, more than 65 degrees from the field | 51, 48 | 1811, 1723 | 2.9%, 2.9% | 92%, 92% | 3.7%, 3.6%; 75%, 75% |
| Moon up, 45 to 65 degrees | 5, 5 | 561, 566 | 3.0%, 3.1% | 87%, 87% | 4.5%, 4.7%; 59%, 55% |
| Moon up, less than 45 degrees | 3, 3 | 1002, 967 | 2.5%, 2.3% | 94%, 93% | 4.3%, 4.1%; 59%, 64% |

The exposure 34 degrees from the Moon (2026-11-27 07:55 UT) was the worst
one with a median of 8.3 and 8.1%; it had 3.5 and 3.5% in the previous
reduction (not measured again on the final products). Its sky is 0.4
to 5 times the light of a star, and its continuum changes by 13 to 23% per
degree across the field.

**Two observations of one star.** `validation/check_flux_repeats.py`
compares the residual curves of two observations of one star. The part
that both curves share is the rms of their mean. The part that differs is
the rms of half their difference. Medians over the pairs (four nights):

| Stars | Pairs | Number | Correlation of the two curves | Part that repeats | Part that does not repeat | Steps between the arms: repeat, not | Noise of one curve |
|---|---|---|---|---|---|---|---|
| G < 15.5 | Same fiber, two exposures | 10 | +0.87 | 2.8% | 0.8% | 1.2%, 0.6% | 2.1% |
| | Other fiber | 9 | +0.82 | 3.9% | 1.2% | 1.1%, 0.7% | 2.2% |
| | Other spectrograph | 7 | +0.85 | 2.7% | 1.2% | 1.5%, 0.8% | 2.3% |
| G < 16.5 | Same fiber, two exposures | 115 | +0.94 | 5.0% | 1.0% | 1.5%, 0.5% | 4.3% |
| | Other fiber | 26 | +0.90 | 5.6% | 1.3% | 1.2%, 0.7% | 4.2% |
| | Other spectrograph | 60 | +0.89 | 4.9% | 1.3% | 1.4%, 0.8% | 4.1% |
| G < 18 | Same fiber, two exposures | 630 | +0.95 | 7.8% | 1.3% | 1.9%, 0.6% | 7.6% |
| | Other fiber | 78 | +0.94 | 7.0% | 1.3% | 1.3%, 0.6% | 6.9% |
| | Other spectrograph | 305 | +0.91 | 7.6% | 1.6% | 1.7%, 1.0% | 7.5% |

The two spectrographs give the same residual curve for a star (correlation
+0.85 to +0.91). The part that does not repeat is 0.8 to 1.2% for the
bright stars and 1.3 to 1.6% down to G = 18: the noise of the spectrum and
the errors that two observations do not share. No star has observations on
two nights.

The part that repeats is not the error of the star or of its XP spectrum
alone. The three-night report gave it to them ("the residual belongs to
the star and its XP spectrum"), and that was wrong. The two spectrographs
observe a star at the same place in the field, in similar conditions, and
the reduction is the same: an error that depends on the place in the field
repeats in both. The sky throughput at the field edge was such an error.
The tail of the test repeats for the same reason, and because two
observations share the noise of the XP spectrum: when one observation of a
star is above 5%, its observation in another fiber or spectrograph is
above 5% in 80% of the cases (10 cases, G < 15.5) and in 87% (85 cases,
G < 16.5), against 8 to 12% when the first one is below 5%. A repeat test
cannot say whose error this is.

**Independent photometry.** Photometry of a third instrument can.
`validation/check_photometry.py` takes the SkyMapper DR4 magnitudes g, r
and i of the stars of the flux test (pass bands at half maximum: 4250 to
5800, 5400 to 6950 and 7150 to 8500 A). For each star and each pair of
bands, `D` is the synthetic color of the calibrated spectrum minus the
synthetic color of the XP spectrum, and `E` is the SkyMapper color minus
the synthetic color of the XP spectrum, after a zero point and a color
term. The errors of the three instruments are independent, so the slope of
`E` against `D` is the part of the variance of `D` that belongs to the XP
spectrum. This reduction, four nights (9285 of the 17 971 stars of the
flux test have SkyMapper photometry and an XP spectrum):

| Stars | Color | Stars with both | Spectrum minus XP (mag, robust scatter) | SkyMapper minus XP (mag) | Part of the variance that belongs to XP |
|---|---|---|---|---|---|
| G < 15.5 | g - r | 1761 | 0.0171 | 0.0065 | +0.01 ± 0.01 |
| | r - i | 491 | 0.0245 | 0.0052 | +0.01 ± 0.01 |
| | g - i | 505 | 0.0274 | 0.0057 | +0.02 ± 0.01 |
| G 15.5 to 16.5 | g - r | 1354 | 0.0215 | 0.0100 | +0.01 ± 0.01 |
| | r - i | 90 | 0.0206 | 0.0109 | +0.06 ± 0.05 |
| | g - i | 103 | 0.0302 | 0.0103 | +0.05 ± 0.04 |
| G < 15.5, inside 1.0 degree | g - r, r - i, g - i | 1304, 353, 358 | 0.0134, 0.0219, 0.0278 | 0.0065, 0.0051, 0.0053 | +0.01 to +0.03 |
| G < 15.5, beyond 1.0 degree | g - r, r - i, g - i | 463, 138, 147 | 0.0231, 0.0235, 0.0270 | 0.0065, 0.0053, 0.0071 | +0.00 to +0.03 |

SkyMapper agrees with the XP spectra within 0.5 to 0.7% for the bright
stars (less than the errors of its catalog, 1.0%). The colors of the
calibrated spectra differ from the XP spectra by 1.7% (g - r), 2.5%
(r - i) and 2.7% (g - i), and the XP spectra have 1 to 2% of this
variance. The flux residual against Gaia XP is thus the error of the
calibrated spectra. Beyond 1.0 degree it is larger in g - r (2.3% against
1.3% inside) and about the same in the two other colors (2.4 and 2.7%
against 2.2 and 2.8%). The first run of this test was on the three-night reduction
(7245 stars, before the profile of the sky throughput at the field edge):
1.4, 2.6 and 3.5% for the bright stars, and 2.0, 2.3 and 3.0% beyond 1.0
degree. In this reduction g - i is smaller and g - r is larger.

**Trends** (`validation/check_flux_trends.py`; bright stars with three
arms; 3564, 3437 and 10 267 spectra of LRS-A, LRS-B and HRS). The median
rms of the exposures does not depend on the conditions: a straight line
changes it by 0.0 to +0.3% over the range of the airmass (1.00 to 1.72),
-0.3 to 0.0% over the seeing of the monitor (0.4 to 1.7 arcsec), -0.4 to
-0.2% over the image size of the guide star and -0.2 to +0.2% over the
distance of the Moon (34 to 119 degrees), each with an error of 0.1 to
0.2%. The values depend on the place in the field (medians in four parts
with equal numbers of stars):

| Value | Spectrograph | Distance from the field center: 0.0 to 0.58, 0.58 to 0.82, 0.82 to 1.01, 1.01 to 1.3 degrees | Slit position, four parts from 7 to 818 |
|---|---|---|---|
| Rms | LRS-A | 2.7%, 2.6%, 2.7%, 3.4% | 3.0%, 2.7%, 2.8%, 2.9% |
| | LRS-B | 2.6%, 2.5%, 2.7%, 3.4% | 3.0%, 2.7%, 2.6%, 2.9% |
| | HRS | 2.7%, 2.9%, 3.0%, 3.5% | 3.0%, 2.9%, 3.0%, 3.1% |
| Color term | LRS-A | -2.1%, -0.4%, +0.4%, +0.7% | -0.7%, -0.5%, 0.0%, -0.9% |
| | LRS-B | -2.3%, -0.1%, +0.6%, +0.4% | -0.4%, +1.1%, -0.9%, -1.4% |
| | HRS | -2.3%, -1.8%, +0.1%, +1.7% | 0.0%, +1.2%, -2.9%, -2.3% |
| Gray value | LRS-A | -1.8%, -1.4%, -0.3%, -0.4% | -1.0%, -0.9%, -1.3%, -0.8% |
| | LRS-B | -2.0%, -1.4%, -0.6%, -0.7% | -1.5%, -2.0%, -1.2%, -0.2% |
| | HRS | -0.9%, -0.5%, 0.0%, -1.4% | -1.9%, -1.1%, +0.4%, -0.1% |

The rms of the outer quarter of the stars is 0.5 to 0.9% above the other
quarters. The color term of the stars changes by 2.7 to 2.8% (LRS) and
4.0% (HRS) from the inner to the outer quarter, most of it inside 1
degree, and by 0.9% (LRS-A), 2.5% (LRS-B) and 4.1% (HRS) along the slit.
The gray value of the LRS stars rises by 1.4 to 1.5% from the inner
quarter to the third quarter and does not rise further in the outer
quarter (in the previous reduction it rose by 2.4% to the outer quarter).
These terms are errors of the reduction that a repeat test does not see.

**A color term of one observation, cause open.** Inside 1.0 degree the
calibrated spectra differ from the XP spectra by a smooth curve of about
2% per observation (three-night reduction, 5985 bright spectra). Tests
that exclude a cause: the green and red arms agree in their overlap within
0.7% (not a step between the arms); the extracted counts agree with a box
sum on the raw frame within 0.5 to 0.8% and do not follow the flux step
(correlation -0.01 ± 0.07 for red minus green); a plane across the field
for each exposure gains 6% of the scatter; the position error of the fiber
on the sky (median 0.055 arcsec), the tilt of the fiber, its distance from
its home position, its zenith angle (correlations 0.03 to 0.10) and the
success flag of the positioner (median rms 2.75 against 2.73%) do not
predict it. The curve repeats for the same star in the same fiber
(correlation 0.75 ± 0.11, 80 pairs), weakly in the other spectrograph
(0.36 ± 0.17), and not for another star in the same fiber (0.12 to 0.13).
The stars above 5% have a noise of 4.0% against 1.8% for the others: most
of that tail is noise.

**Weights of the sensitivity.** The weights give a faint star under a
bright sky a small weight. They do not change a normal exposure. In the
exposure 34 degrees from the Moon, the sensitivity with equal weights
followed the faint stars, whose sky error is a color error: the bright
stars (G = 14 to 15.5) then had a common color term of -0.13, and -0.01
with the weights (reduction of 2026-11-30).

**HRS.** The same test gives a median rms of 3.0, 2.9, 3.0 and 3.1% for the
stars brighter than G = 15.5 on the four nights (4357, 906, 2590 and 2414
spectra; 86, 86, 85 and 83% below 5%; 4.5, 3.6 and 4.7% on the first three
nights in the reduction of 2026-11-30). The 90 exposures have medians of
2.0 to 5.0% (median 2.9%); 89 are below 5%, and the largest is 5.04%
(2026-11-28 03:30 UT, 21 bright stars, airmass 1.66). HRS has no target
for the flux calibration.

### Sensitivity at the arm ends

The samples of full Gaia pixels stop 40 to 145 A before the ends of the HRS
arms (3960 to 4280, 5240 to 5640 and 6240 to 6720 A of arms of 3919 to
4359, 5155 to 5733 and 6097 to 6788 A). Windows at the arm ends add values
there (`algorithms.md`, C11, "Arm ends"). The test puts the windows at
pretend arm ends where the samples exist: inside the HRS arms (at 3960,
4280, 5240, 5640, 6240 and 6720 A; 90 exposures) and on the LRS arms at the
wavelengths of the real HRS arm ends (166 exposures). The difference is the
logarithm of the window value minus the samples interpolated to its center
(0.01 = 1%), median over the exposures (robust sigma), nights 2026-11-26 to
2026-11-29:

| Window | HRS, pretend ends | LRS, at the HRS arm ends |
|---|---|---|
| 20 A, center 10 A from the end | -28% at 3960 A (Ca II H), -0.4 to +3.5% elsewhere | -22% at 3919 A (Ca II K), -4.5% at 5155 A (Mg b), -3.4 to +0.5% elsewhere |
| 40 A, center 20 A from the end | -2.8 to +3.7% | -4.4% at 5155 A (Mg b), -1.4 to +2.3% elsewhere |
| 80 A, centers 40 to 160 A from the end | -2.6% at 3960 A (40 A; Ca II H), -1.1 to +1.2% elsewhere (sigma 0.04 to 0.3%) | +6.8% and -2.1% at 3919 A (40, 80 A; Ca II H and K), +4.3% at 5155 A (120 A; near the LRS dichroic), -1.6 to +1.3% elsewhere |

A window narrower than a Gaia pixel is biased by the absorption lines in
it, which the XP spectrum does not resolve, so only the windows of 80 A are
used, none below 4000 A, and only on HRS: the pretend ends near the LRS
dichroic crossovers (5230 to 5551 A) differ by -8 to -34%, where the
sensitivity changes faster than the samples follow. On the real arm ends
of the exposures of 2026-11-27, the calibrated HRS range becomes 3960 to
4318, 5197 to 5691 and 6139 to 6746 A (from 70% to 86% of the arms); 40 A
remain at each end, and 41 A below 3960 A (Ca II H and K and the blue end
of the arm). The windows used there differ by -1.6 to +0.9% in the test.

### Equivalent widths

`validation/check_equivalent_widths.py` measures the equivalent widths of
stellar lines in the products, with one function for all spectra: a window
and two side bands, a straight line through the bands as the continuum,
and the error from the errors of the pixels. The lines are the wide
features of the Lick system, H alpha and the Ca II triplet, and single
lines for HRS. The values of this section are from this reduction (four
nights; stars with a velocity and S/N above 10).

**Two exposures of one star.** The robust sigma of the difference of two
consecutive exposures over its error (1 for a correct error), for each
line; the range is over the lines of the arm:

| Arm | Lines | Pairs per line | Normalized sigma | Its statistical error |
|---|---|---|---|---|
| HRS blue | Ca 4227, G 4300, H delta | 1263 to 1476 | 1.03 to 1.08 | 0.03 to 0.04 |
| HRS green | Fe 5270, Fe 5335, Fe 5662, Mg I 5711, Na I 5688 | 1091 to 4739 | 0.97 to 1.05 | 0.02 to 0.03 |
| HRS red | Ca I 6162, Ca I 6717, Fe I 6677, Ni I 6643, H alpha (two sets of bands) | 4977 to 5242 | 1.00 to 1.07 | 0.02 |
| LRS-A blue | Ca 4227, G 4300, H beta, H gamma, H delta, Mg b | 102 to 109 | 0.87 to 1.12 | 0.11 to 0.13 |
| LRS-A green | H alpha, Na D | 224 to 258 | 1.03 to 1.11 | 0.07 to 0.08 |
| LRS-A red | Ca II 8498, 8542, 8662 | 242 to 307 | 0.92 to 1.14 | 0.06 to 0.07 |
| LRS-B blue | as LRS-A | 119 to 129 | 0.78 to 1.14 | 0.09 to 0.15 |
| LRS-B green | H alpha, Na D | 201 to 268 | 0.87 to 1.07 | 0.07 |
| LRS-B red | Ca II 8498, 8542, 8662 | 246 to 285 | 0.96 to 1.10 | 0.07 to 0.09 |

All 36 values are between 0.78 and 1.14 (the ends are G 4300 in LRS-B
blue, 0.78 ± 0.09, and Ca II 8498 in LRS-A red and H delta in LRS-B blue,
1.14 ± 0.07 and 1.14 ± 0.15): the errors of the products describe the
scatter of an equivalent width between two exposures. A single line of
HRS (median width 68 to 193 mA) has a scatter of 13 to 24 mA in one
exposure, and a wide feature of LRS 0.14 to 0.43 A.
An error that both exposures share does not show in this test.

**HRS against GALAH DR4.** 1183 of the 22 898 HRS targets with a Gaia source
are in GALAH DR4 (Buder et al. 2025), and 1156 have a measured line. The
same function measures the GALAH spectrum of each star, after a Gaussian
that lowers its resolving power to that of the arm. The lines are in the
two wavelength ranges that HERMES shares with HRS (in the green and red
arms).

| Line | Stars | Median width, this work and GALAH (mA) | Median difference (mA) | Ratio | Scatter of the difference (mA) | Difference over its error (robust sigma) |
|---|---|---|---|---|---|---|
| Fe 5662 | 64 | 149, 146 | +1.6 ± 2.0 | 1.013 | 12.5 | 0.97 ± 0.17 |
| Na I 5688 | 270 | 123, 126 | -2.1 ± 0.7 | 0.985 | 9.1 | 1.06 ± 0.09 |
| Mg I 5711 | 272 | 101, 102 | -1.4 ± 0.7 | 0.981 | 9.1 | 1.15 ± 0.08 |
| Ni I 6643 | 1152 | 88, 86 | +2.8 ± 0.3 | 1.028 | 8.9 | 1.51 ± 0.05 |
| Fe I 6677 | 1151 | 122, 123 | +0.9 ± 0.4 | 1.006 | 10.2 | 1.48 ± 0.05 |
| Ca I 6717 | 1154 | 117, 116 | +2.5 ± 0.4 | 1.016 | 9.8 | 1.43 ± 0.05 |
| H alpha, bands on both sides | 1117 | 2291, 2280 | +6.3 ± 3.5 | 1.003 | 94 | 2.66 ± 0.08 |

The single lines agree with GALAH within 3% (0.981 to 1.028), and H alpha
within 0.3%. For the lines of the red arm the differences are 1.4 to 1.5
times their errors (2.7 for H alpha). The GALAH service gives no errors, so
the error of a GALAH pixel is an estimate from the S/N of the catalog; the
atmospheric lines are not removed here; and a star whose lines change adds
to the scatter. Three findings of the test on the three-night reduction
(not measured again on this reduction):

* *Resolution.* Without the Gaussian for the GALAH spectra, Mg I 5711 was
  5.9% low against GALAH (ratio 0.941). With it the ratio is 0.982. A line
  and its neighbors have other parts in the window at another resolving
  power.
* *Side bands.* With the bands of H alpha on one side of the line (the blue
  band 37 A from it), the value was 5.6% above GALAH: a straight line
  through such bands does not describe the response of the arm. With bands
  on both sides it is 0.3%.
* *A second measurement.* A line-fitting code that is not a part of this
  package measured the same lines in both sets of spectra. For the three
  lines of the red arm it gives ratios of 0.995 to 1.013, with differences
  of 1.04 to 1.10 times their errors. For Na I 5688 it gives 0.93 to 0.96,
  against 0.985 here: the value of that line depends on the method.

### Redshifts of galaxies against public catalogs

A redshift is not a product of this package. An emission line of a galaxy
with a public redshift has a known wavelength, in each arm that it falls
in: the galaxies are a reference for the wavelength scale of the LRS arms
that does not depend on sky lines, lamps or stars.
`validation/check_redshifts.py` matches the LRS targets with six public
catalogs (2dFGRS, 6dFGS, GAMA DR4, DESI DR1, OzDES DR2 and SDSS DR17),
fits the emission lines ([O II], H beta, [O III], H alpha with [N II],
[S II]) in each exposure and arm, and gives the offset of the spectrum
from the catalog redshift as a velocity. The values are from this
reduction (four nights, 59 fields; 33 865 fits, 12 827 detections).

| Catalog | Matched targets | Galaxies with a secure redshift | Galaxies in the median (a detected line) | Spectrum minus catalog (km/s) | Scatter (km/s) | Median error of the catalog (km/s) | Not in the median: offsets above 300 km/s |
|---|---|---|---|---|---|---|---|
| DESI DR1 | 4203 | 2297 | 1516 | +0.5 ± 0.6 | 18 | 10 | 7 |
| SDSS DR17 | 1204 | 573 | 369 | -1.1 ± 1.6 | 24 | 10 | 1 |
| GAMA DR4 | 1040 | 996 | 703 | -12.7 ± 1.5 | 32 | 33 | 3 |
| 6dFGS | 808 | 761 | 512 | -7.9 ± 3.6 | 65 | 46 | 11 |
| 2dFGRS | 591 | 569 | 434 | +10.0 ± 5.4 | 90 | 85 | 6 |
| OzDES DR2 | 502 | 423 | 169 | -2.3 ± 5.3 | 55 | - | 3 |

The spectra agree with the two catalogs that have the smallest errors
within their errors: +0.5 ± 0.6 km/s against DESI and -1.1 ± 1.6 km/s
against SDSS (one pixel of an LRS arm is 16 to 20 km/s; the median error
of one velocity of this work is 2 to 5 km/s). Most of the offset against
GAMA belongs to GAMA: for 298 galaxies in both catalogs, DESI minus GAMA
is -7.6 ± 2.2 km/s, and DESI minus SDSS is +1.7 ± 1.6 km/s (263
galaxies). By arm and spectrograph against DESI:

| Group | Galaxies | Spectrum minus DESI (km/s) |
|---|---|---|
| Blue, green, red arm | 835, 890, 1440 | +0.5 ± 0.8, +1.2 ± 0.7, 0.0 ± 0.6 |
| LRS-A, LRS-B | 775, 758 | -0.3 ± 0.8, +1.0 ± 0.8 |

Differences in which the catalog redshift cancels (km/s):

| Difference | Number | Median | Robust scatter | Difference over its error (robust sigma) | Scatter beyond the errors |
|---|---|---|---|---|---|
| The same lines in two arms, blue minus green | 218 | -1.8 ± 0.8 | 9.2 | 1.28 ± 0.10 | 4.0 |
| The same lines in two arms, red minus green | 398 | +0.5 ± 0.5 | 8.4 | 1.79 ± 0.10 | 6.2 |
| All lines of two arms: blue minus green, red minus green, red minus blue | 1642, 1865, 1744 | -0.3 ± 0.3, -0.2 ± 0.3, -0.2 ± 0.4 | 11.2 to 13.2 | 1.7 to 1.8 | 7.6 to 9.8 |
| One group of lines against the others of the same spectrum ([O II], H beta, [O III], H alpha with [N II], [S II]) | 742 to 1821 | -0.6, -3.1, +3.9, -1.5, +1.5 (± 0.3 to 0.6) | 8.8 to 13.3 | 1.4 to 1.7 | 5.3 to 9.3 |
| Two exposures of a galaxy: blue, green, red arm | 123, 173, 204 | +1.7 ± 1.1, +0.5 ± 0.8, +0.3 ± 0.8 | 8.8 to 10.2 | 1.7 to 1.9 | 6.3 to 7.8 |

The arms agree with each other within 1.8 km/s in the median. The scatter
of a difference is 1.3 to 1.9 times its error from the noise: the lines of
a galaxy have several velocity components and stellar absorption below
them, and two exposures do not see the same part of a rotating galaxy. For
the same lines in two arms, the larger case is the overlap of the green
and red arms (6.2 km/s beyond the errors). It is not the wavelength scale: the comb lines of 165 fibers in
that overlap agree within 0.05 pixel between the two arms, with a scatter
of 0.6 to 1.3 km/s (`validation/check_arm_overlap.py`; "Wavelength scales
of two arms on the same comb lines").

### Velocities

`validation/measure_velocities.py` (`algorithms.md`, C12) on this reduction:
78 600 velocities of single arms in HRS and 39 200 in LRS, from targets
with S/N above 5, no flag and a correlation peak above 0.3. The velocities
are not a product of the pipeline: they test its wavelengths and its
errors. The templates are a library of 57 synthetic spectra of Payne Zero
(giants, subgiants and dwarfs of 4000 to 6500 K with [M/H] of 0 to -2, and
hotter stars), and the velocity is a fit of "template times a smooth
continuum" to the spectrum (`--library`, `--continuum model`, `--method
forward`). The reduction of 2026-11-30 used seven PHOENIX templates and a
correlation; "Templates" below compares the two.

**Repeatability.** Two consecutive exposures of a star; the value is the
robust scatter of the difference over sqrt(2), in bins of the S/N per pixel
(pairs in brackets; a bin with fewer than 10 pairs has no value).

| Arm | S/N 5 to 10 | S/N 10 to 20 | S/N 20 to 50 | S/N above 50 |
|---|---|---|---|---|
| HRS blue | 0.11 (2182) | 0.07 (1176) | 0.04 (882) | 0.03 (34) |
| HRS green | 0.22 (776) | 0.14 (2585) | 0.07 (1572) | 0.04 (552) |
| HRS red | 0.33 (334) | 0.23 (2396) | 0.13 (2086) | 0.06 (734) |
| HRS, arms together | 0.22 (279) | 0.13 (2406) | 0.07 (2095) | 0.05 (737) |
| LRS-A blue | 0.92 (202) | 0.63 (88) | 0.14 (13) | - |
| LRS-A green | 1.18 (43) | 0.67 (64) | 0.26 (16) | - |
| LRS-A red | 1.00 (13) | 1.01 (112) | 0.55 (40) | - |
| LRS-A, arms together | 0.41 (12) | 0.46 (103) | 0.36 (40) | - |
| LRS-B blue | 1.06 (190) | 0.68 (98) | 0.33 (21) | - |
| LRS-B green | 1.17 (39) | 0.40 (46) | 0.16 (21) | - |
| LRS-B red | 1.18 (14) | 0.59 (51) | 0.38 (39) | 0.15 (13) |
| LRS-B, arms together | - | 0.44 (56) | 0.25 (41) | 0.11 (11) |

**Error model.** The robust sigma of the difference of a pair over its
error (target 0.8 to 1.25), with its statistical error from a bootstrap of
the pairs. The error of a velocity is the error of the fit (the noise of
the pixels; it has no scale; for a hot template see below) and the error
of the zero point of the exposure. For two exposures of a block the tool
uses the part of the zero-point error that they do not share
(`SF DRIFT_PAIR_ERR_KMS`, "Test of the zero point model on held-out sky
zero points"). The arms together are the weighted mean of the arms of a
star, with the error of that mean. The groups are the templates of the
pair. The last two columns are a test of a calibrated error: the fit error
times one scale per arm (with a floor in km/s in six arms), where the
scale for a night comes from the other nights.

| Arm | Pairs | All pairs | Templates of 4000 to 6500 K (pairs) | 7000 K and hotter (pairs) | S/N 5 to 10, 10 to 20, 20 to 50, above 50 | Scale (floor) | With the scale of the other nights |
|---|---|---|---|---|---|---|---|
| HRS blue | 4274 | 1.15 ± 0.02 | 1.14 ± 0.02 (4226) | 1.39 ± 0.33 (48) | 1.02, 1.18, 1.46, 2.37 | 1.05 (0.026) | 0.99 |
| HRS green | 5485 | 1.16 ± 0.02 | 1.16 ± 0.02 (5423) | 1.20 ± 0.18 (62) | 1.04, 1.11, 1.21, 1.37 | 1.10 (0.030) | 0.99 |
| HRS red | 5550 | 1.09 ± 0.02 | 1.09 ± 0.02 (5523) | 1.62 ± 0.38 (27) | 0.88, 1.03, 1.17, 1.29 | 1.05 (0.034) | 1.00 |
| HRS, arms together | 5517 | 1.16 ± 0.02 | 1.16 ± 0.02 (5427) | 1.70 ± 0.39 (90) | 0.96, 1.09, 1.19, 1.50 | - | - |
| LRS-A blue | 310 | 0.93 ± 0.06 | 0.91 ± 0.06 (295) | 1.43 ± 0.62 (15) | 0.91, 0.97, 0.60, - | 0.90 (0.101) | 0.98 |
| LRS-A green | 125 | 1.14 ± 0.10 | 1.14 ± 0.10 (125) | - (0) | 1.06, 1.16, 0.93, - | 1.10 (0.132) | 0.90 |
| LRS-A red | 173 | 1.12 ± 0.09 | 1.11 ± 0.10 (172) | - (1) | 0.82, 1.14, 1.20, - | 1.05 (0.173) | 1.04 |
| LRS-A, arms together | 162 | 1.07 ± 0.10 | 1.05 ± 0.10 (161) | - (1) | 0.57, 1.00, 1.15, - | - | - |
| LRS-B blue | 315 | 1.11 ± 0.08 | 1.02 ± 0.08 (296) | 1.45 ± 0.51 (19) | 1.04, 1.13, 1.10, - | 1.05 | 1.00 |
| LRS-B green | 107 | 0.822 ± 0.113 | 0.822 ± 0.113 (107) | - (0) | 0.89, 0.67, 0.86, - | 0.80 | 1.03 |
| LRS-B red | 117 | 0.85 ± 0.11 | 0.856 ± 0.108 (115) | - (2) | 0.96, 0.81, 0.72, 0.90 | 0.85 | 0.95 |
| LRS-B, arms together | 115 | 1.02 ± 0.12 | 0.99 ± 0.12 (113) | - (2) | -, 1.00, 0.96, 1.00 | - | - |

For the stars with a template of 4000 to 6500 K all nine arms and the
arms together are in the range: 0.82 to 1.16 for the single arms, and
1.16 (HRS), 1.05 (LRS-A) and 0.99 (LRS-B) for the arms together. With all
pairs the single arms have 0.82 to 1.16. Notes:

* *The error of the comb drift.* In the second intermediate reduction,
  with the old error of the comb drift, the HRS arms had 0.80 to 0.83 for
  the cool templates (HRS blue 0.799), and the green and red arms of LRS-B
  0.775 and 0.738. The comb drift error was then 37 to 43% of the variance
  of a pair in HRS. With the error of the fit alone, HRS blue and green
  had 1.19 and 1.24; at S/N 30 to 100, where the comb term was 92% of the
  variance, the ratio was 0.54. The error without the constants of the
  calibration fibers gives 1.09 to 1.16 in HRS. The halo model of the
  second intermediate reduction had also lowered the scatter of the
  velocities of one exposure against the first (HRS blue 0.091 to
  0.079 km/s, HRS green 0.121 to 0.108, HRS red 0.163 to 0.154, LRS-B
  green 0.472 to 0.435, LRS-B red 0.549 to 0.505 km/s) and the scatter
  against Gaia (LRS-A green 0.606 to 0.579, LRS-B green 0.628 to 0.594,
  LRS-B red 0.643 to 0.618 km/s), with the same errors.
* *The arms together.* The first summary of the previous reduction gave
  1.36 for the HRS arms together. The tool took the error of the mean from
  other weights than the mean itself: the pair errors in place of the velocity
  errors, each with a minimum of 0.05 km/s. The tool now gives the arms
  together the error of their weighted mean (1.16 in HRS); the single arms
  do not change. A unit test fails with the old formula.
* *LRS-B green and red.* These two arms are near the lower limit: 0.822 ±
  0.113 (107 pairs) and 0.856 ± 0.108 (115 pairs) for the cool templates,
  0.82 and 0.85 with all pairs (0.805 and 0.799 for the cool templates in
  the previous reduction). Their twins in LRS-A have 1.14 ± 0.10 and 1.11
  ± 0.10, and the LRS-B arms together have 0.99 ± 0.12. The test of the
  errors alone (below) gives 0.99 ± 0.13 and 1.28 ± 0.17 for the two
  arms. Checks found no defect: the pairs contain no summed spectra; the
  shared error of the flat (`FLATERR`) is 0.1 to 2% of the error variance
  of the targets; the error of the forward fit is the plain delta
  chi^2 = 1 error; and the comb term was 2 to 8% of the variance of a pair
  in LRS-B (with the error of the fit alone 0.78 and 0.81; second
  intermediate reduction). With about 110 pairs the statistical error is
  0.11. A fluctuation of the sample is the probable cause, but four nights
  cannot show it.
* *Bright HRS stars.* At S/N 20 to 50 the single HRS arms have 1.17 to
  1.46, and above S/N 50 1.29 to 2.37. Bright HRS stars (S/N 30 and more)
  have 1.32 times their errors in single arms (previous reduction; not
  measured again on the final products). Giants and dwarfs show it
  alike: it is not an oscillation of the stars. Above S/N 50 the scatter
  of one exposure is 0.03 to 0.06 km/s, and the median error 0.016 to
  0.047 km/s. A velocity term per exposure that the arms share
  (0.023 km/s, fitted on the first three nights from bright HRS stars,
  arms together) was tested on the night 2026-11-29: it over-corrected the
  arms together (1.07 to 0.86), and it is not in the error ("Known
  limits").
* *Stars that Gaia marks as variable.* With the smaller errors of this
  reduction, the stars with a cool template that Gaia marks as variable
  do not pass in HRS: 2.09 ± 0.31 (blue), 1.65 ± 0.25 (green) and 1.50 ±
  0.21 (red; 115 to 143 pairs), against 1.07 to 1.14 for the other stars.
  With the larger errors of the four-night reduction of 2026-12-01 they had
  0.87 to 1.14. The repeat test is not a test of the error for a star that
  varies.
* *Single S/N bins.* A bin is outside the range in several cases: 0.57 to
  0.72 in four LRS bins of 12 to 46 pairs, and four of the six bins of
  the single HRS arms above S/N 20 (bright stars, above).
* *LRS-B blue.* It had 1.27 ± 0.09 with the 281 pairs of the three-night
  reduction, 1.18 ± 0.07 in the four-night reduction of 2026-12-01, 1.13
  ± 0.08 in the previous reduction (317 pairs) and 1.11 ± 0.08 in this
  reduction (315 pairs).

**The test of the errors alone.** The repeat test cannot separate an error
that is too small from a star that changes its velocity.
`validation/check_velocity_errors.py` fits each spectrum of a pair twice,
on two interleaved halves of its pixels (blocks of 150 pixels), and takes
the double difference D = (vA - vB) of the first exposure minus (vA - vB)
of the second. A change of the star and the zero point of the exposure
cancel in D. The robust sigma of D over its error, for a sample of the
pairs (pairs; the repeat test of the same pairs in brackets):

| Arm | Templates of 4000 to 6500 K | 7000 K and hotter |
|---|---|---|
| HRS blue | 1.28 ± 0.09 (297; 1.50) | 1.00 ± 0.19 (29; 2.21) |
| HRS green | 1.07 ± 0.06 (329; 1.23) | 1.19 ± 0.18 (61; 1.22) |
| HRS red | 1.09 ± 0.08 (329; 1.03) | 1.45 ± 0.45 (24; 1.55) |
| LRS-A blue | 1.06 ± 0.15 (102; 0.90) | 0.40 ± 0.26 (14; 1.35) |
| LRS-A green | 1.04 ± 0.11 (80; 1.17) | - |
| LRS-A red | 1.30 ± 0.10 (140; 1.21) | - |
| LRS-B blue | 1.07 ± 0.12 (111; 1.04) | 0.51 ± 0.23 (14; 1.69) |
| LRS-B green | 0.99 ± 0.13 (68; 0.78) | - |
| LRS-B red | 1.28 ± 0.17 (101; 0.78) | - |

In HRS the test gives 1.07 and 1.09 for the cool templates of the green
and red arms, and 1.28 ± 0.09 in the blue arm, a little above the range
(1.12 ± 0.09 with 301 pairs in the previous reduction; the difference is
1.3 times its error), where the repeat
test of the same pairs gives 1.50 and all cool pairs of the arm give
1.14. For the hot templates of HRS blue it gives 1.00 ± 0.19 where the
repeat test of the same pairs gives 2.21: there the stars change. In the
red arms of LRS-A and LRS-B it gives 1.30 ± 0.10 and 1.28 ± 0.17, a
little above the range, where the repeat test of the same pairs gives
1.21 and 0.78. The two tests bracket the error model of the LRS-B red arm
("Known limits").

**Hot templates.** In the first measurement of the three-night reduction,
the pairs with a template of 7000 K and hotter had differences of 4 to 7
times their errors in the blue arms and in HRS red, and 20 to 880 km/s in
LRS at S/N 5 to 10. Two causes were found then, with a test from outside
the pipeline for each:

* *Most of these LRS targets are not normal stars.* With Gaia (absolute
  magnitude, variability flag), 48 of the 106 pairs with a hot template in
  the two LRS blue arms are white dwarfs (absolute G magnitude above 8), 19
  have no Gaia source, 16 are Gaia variables and 23 are other stars (all
  pairs of the velocity table, also those with a low correlation peak).
* *The hydrogen lines.* The lines are 60 A wide and more, a template with
  another gravity does not describe their wings, and the H gamma line is
  at the end of the HRS blue arm.

The fit of a hot template thus does not use the hydrogen lines, and it
gives a velocity only if the other lines of the template are detected
(`algorithms.md`, C12). The spectra of white dwarfs with a velocity fell
from 79 to 1 (LRS-A blue) and from 96 to 2 (LRS-B blue). The pairs with a
hot template (robust sigma of the normalized differences; pairs; scatter
of one exposure in km/s):

| Arm | Before | After, three nights | Four-night reduction of 2026-12-01 (error of the fit) | This reduction (noise error) |
|---|---|---|---|---|
| HRS blue | 6.84 ± 1.73 (48; 4.3) | 3.14 ± 0.74 (45; 2.6) | 2.97 ± 0.69 (51; 2.0) | 1.39 ± 0.33 (48; 1.9) |
| HRS green | 1.10 ± 0.21 (53; 0.3) | 1.15 ± 0.22 (53; 0.3) | 1.17 ± 0.21 (62; 0.3) | 1.20 ± 0.18 (62; 0.3) |
| HRS red | 2.71 ± 0.85 (48; 3.4) | 2.00 ± 0.69 (24; 1.9) | 1.95 ± 0.60 (27; 2.3) | 1.62 ± 0.38 (27; 1.9) |
| LRS-A blue | 4.04 ± 0.88 (36; 16) | 1.48 ± 0.58 (13; 4.3) | 1.25 ± 0.67 (15; 5.9) | 1.43 ± 0.62 (15; 5.8) |
| LRS-B blue | 4.30 ± 0.85 (43; 19) | 1.24 ± 0.79 (15; 3.6) | 1.88 ± 0.62 (19; 3.5) | 1.45 ± 0.51 (19; 3.3) |

In the four-night reduction of 2026-12-01 the differences of the hot pairs
were still 2 to 3 times their errors in the HRS blue and red arms and in
the LRS-B blue arm. This reduction has 174 such pairs in the nine arms, 1%
of all pairs. Two causes, and both hold:

* *Many of these stars change their velocity between two exposures.* The
  repeat test takes the velocity of a star as constant. The templates of
  7500 K with log g = 3.0 and [M/H] = -1.5 and of 8500 K are those of RR
  Lyrae and horizontal-branch stars, and a pulsating star changes its
  velocity by several km/s in 20 minutes. Gaia DR3 marks 48 of the 174
  pairs as variable (`phot_variable_flag`), and it does not find all
  variable stars. In the Gaia color-magnitude diagram the HRS blue pairs
  that Gaia does not mark contain 22 pairs of main-sequence stars in the
  instability strip (absolute G magnitude 1.8 to 3.8, BP - RP 0.2 to 0.6:
  delta Scuti and SX Phoenicis stars). These had 3.65 with the error of the
  fit, and 41% of them were beyond 3 sigma (changes of 5 to 23 km/s in 12
  to 68 minutes). Eleven pairs of distant stars (parallax below 0.08 mas)
  had 0.77, and five pairs of blue giants or horizontal-branch stars 1.76.
  In HRS red 13 pairs of main-sequence stars had 1.76 (first values, with
  the error of the fit of 2026-12-01). Two or three arms show the same
  change in single stars (velocity tables of 2026-12-01). The Gaia
  variable 4MOST J01152237-2208476 falls by 5.8 ± 0.4 and 3.3 ± 0.5 km/s
  in the blue arm and by 4.8 ± 0.6 and 3.2 ± 0.8 km/s in the green arm
  between three exposures (27 minutes). The Gaia variable 4MOST
  J06055896-3206176 changes by 4.0 ± 0.6 (blue), 4.3 ± 0.6 (green) and
  2.4 ± 1.3 km/s (red) in 20 minutes. Two stars that Gaia does not mark
  also change in more than one arm: 4MOST J06442297-4735394 by 6.3 ± 0.5
  (blue) and 7.2 ± 0.1 km/s (green), and 4MOST J01131916-2159200 by 8.8 ±
  0.8, 12.0 ± 0.4 and 4.2 ± 2.7 km/s.
* *With few lines, chi^2 has several minima within a few km/s, and its
  curvature gives an error that is too small.* In a test with 30 copies of
  each spectrum with added noise (products of 2026-12-01), the copies of a
  hot star scattered by 1.29 (HRS blue; 16th to 84th percentile 0.73 to
  3.59) and 1.26 (HRS red) times the error of a copy, where only the added
  noise gives 0.71: 1.8 times the error of the fit in the median, and up
  to 5 times for some stars (the template of 8500 K is the worst). In HRS
  red 13% of the copies (44% for 8500 K) lost the minimum. HRS green
  had 0.81 (117 spectra), 1.1 times; the LRS blue arms 0.60 and 0.85. The
  velocity tool now gives a hot template the larger of the curvature error
  and the scatter of 24 copies with added noise (`noise_error`; fixed
  seed), and no velocity if more than a quarter of the copies lose the
  minimum. It removes 4 to 7 velocities per arm of 23 000 to 28 000.

The pairs with a hot template in this reduction, by the Gaia flag
(`error_by_variability`; a group with fewer than 5 pairs has no value, and
one with fewer than 10 has no error), and the test of the errors alone:

| Arm | All hot pairs | Gaia variable | Not variable | Errors alone |
|---|---|---|---|---|
| HRS blue | 1.39 ± 0.33 (48) | 3.5 ± 1.7 (10) | 1.10 ± 0.26 (37) | 1.00 ± 0.19 (29) |
| HRS green | 1.20 ± 0.18 (62) | 2.5 ± 1.2 (15) | 1.11 ± 0.17 (47) | 1.19 ± 0.18 (61) |
| HRS red | 1.62 ± 0.38 (27) | 2.2 (5) | 1.38 ± 0.46 (21) | 1.45 ± 0.45 (24) |
| HRS, arms together | 1.70 ± 0.39 (90) | 4.5 ± 4.3 (20) | 1.19 ± 0.29 (69) | - |
| LRS-A blue | 1.43 ± 0.62 (15) | 1.6 ± 1.0 (12) | - (3) | 0.40 ± 0.26 (14) |
| LRS-B blue | 1.45 ± 0.51 (19) | 2.1 (5) | 1.55 ± 0.53 (14) | 0.51 ± 0.23 (14) |

With the error of the fit alone (four-night reduction of 2026-12-01) the
pairs that Gaia does not mark had 2.72 ± 0.66 (HRS blue), 2.16 ± 0.62
(HRS red) and 2.04 ± 0.63 (LRS-B blue). With the noise error they have
1.10 ± 0.26, 1.38 ± 0.46 and 1.55 ± 0.53: in the range, or above it by
less than their statistical error. The test of the errors alone gives
1.00 ± 0.19 and 1.19 ± 0.18 in HRS blue and green and 1.45 ± 0.45 in HRS
red. For the hot stars that Gaia marks, the test of the errors alone gives
1.53 ± 0.54 in HRS green (15 pairs) and 0.72 in HRS blue (8 pairs), where
the repeat test of the same pairs gives 2.49 and 4.95. Further results:

* *The green arm is not a test of the same stars.* An earlier version of
  this report said that the same hot stars pass in the HRS green arm. This
  does not hold pair by pair (velocity tables of 2026-12-01). Of the 41
  pairs with a hot template in the blue arm that Gaia does not mark, 14
  have a velocity in the green arm. The green arm takes a cool template
  for them (5000 to 6250 K), and their normalized sigma is 3.3 there. The
  47 pairs with a hot template in the green arm have 0.96 in the green
  arm, 1.5 in the blue arm (44 pairs) and 1.35 in the red arm (46 pairs).
* *Broad lines.* An earlier version of this report said that rotation is
  not the cause, because the hot pairs of the green arm pass. That was too
  strong. A fit with the strength of the lines as a free parameter gives
  the hot stars 0.65 to 0.87 of the strength of their template. These are
  the strengths of lines 1.5 to 2 times wider than the template, and the
  error of the fit is then too small by a factor of 1.3 to 1.6. The noise
  error covers this.
* *Five changes of the fit do not help.* They were designed on the hot
  pairs of the nights 2026-11-27 and 2026-11-29 and tested on the nights
  2026-11-26 and 2026-11-28 (velocity tables of 2026-12-01 or before): the
  template over its own running maximum of 4 or 8 A, so that the wings of
  the hydrogen lines carry no velocity (the velocities change by
  0.02 km/s); a mask of 15 A in place of 30 A around the hydrogen lines;
  a mask of 50 A; continuum knots at 30 A in place of 60 A; and the
  strength of the lines as a free parameter. On the test nights no change
  lowers the normalized sigma (HRS blue, 17 pairs that Gaia does not mark:
  3.3 with the fit of 2026-12-01, 4.6 with the mask of 50 A and 5.0 with
  the mask of 15 A; with the free strength 2.24 to 2.11 on the design
  nights and 3.07 to 3.67 on the test nights). The mask of 50 A gave 1.0
  on the design nights, with 4 pairs.

The split by the Gaia flag is in the summary of
`validation/measure_velocities.py`, and the test of the errors alone is
`validation/check_velocity_errors.py`. The comparisons of the arms pair by
pair, the classes in the color-magnitude diagram, the first test with
copies with added noise and the tests of the changes of the fit came from
scripts that are not a part of the repository.

**Zero point against Gaia DR3.** Stars with a Gaia velocity error below 1
km/s; this work minus Gaia (km/s), with the correction of Katz et al.
(2023).

| Arm | Stars | Median | Robust scatter | Per night (stars) |
|---|---|---|---|---|
| HRS blue | 3031 | -0.02 ± 0.01 | 0.56 | -0.04 (1345); -0.11 (166); +0.03 (728); -0.04 (792) |
| HRS green | 3114 | +0.20 ± 0.01 | 0.55 | +0.22 (1422); +0.22 (168); +0.16 (733); +0.18 (791) |
| HRS red | 3122 | -0.05 ± 0.01 | 0.56 | -0.03 (1426); -0.07 (169); -0.06 (734); -0.06 (793) |
| HRS, arms together | 3120 | +0.09 ± 0.01 | 0.54 | +0.12 (1424); +0.03 (169); +0.06 (734); +0.07 (793) |
| LRS-A blue | 377 | -0.05 ± 0.03 | 0.64 | 358 of the stars are from the first night |
| LRS-A green | 314 | -0.00 ± 0.03 | 0.57 | 301 from the first night |
| LRS-A red | 388 | +0.10 ± 0.03 | 0.60 | 367 from the first night |
| LRS-A, arms together | 380 | +0.05 ± 0.03 | 0.60 | 360 from the first night |
| LRS-B blue | 394 | +0.03 ± 0.04 | 0.69 | 377 of the stars are from the first night |
| LRS-B green | 238 | +0.38 ± 0.04 | 0.61 | 234 from the first night |
| LRS-B red | 399 | +0.05 ± 0.03 | 0.62 | 380 from the first night |
| LRS-B, arms together | 387 | +0.14 ± 0.03 | 0.62 | 370 from the first night |

The same for the stars of each group of templates (km/s; stars in
brackets):

| Arm | Template of 4000 to 5000 K | 5500 to 6000 K | 6500 and 7600 K |
|---|---|---|---|
| HRS blue | -0.03 ± 0.01 (1341) | +0.01 ± 0.02 (1338) | -0.13 ± 0.04 (352) |
| HRS green | +0.21 ± 0.01 (1720) | +0.19 ± 0.02 (1061) | +0.04 ± 0.04 (333) |
| HRS red | -0.04 ± 0.01 (1738) | -0.04 ± 0.02 (1096) | -0.24 ± 0.05 (288) |
| LRS-A blue | -0.05 ± 0.05 (155) | -0.03 ± 0.05 (196) | -0.14 ± 0.20 (26) |
| LRS-A green | +0.03 ± 0.03 (270) | -0.23 ± 0.11 (44) | - |
| LRS-A red | +0.14 ± 0.03 (331) | -0.05 ± 0.12 (47) | -0.58 ± 0.59 (10) |
| LRS-B blue | +0.07 ± 0.04 (189) | -0.02 ± 0.05 (187) | -0.46 ± 0.20 (18) |
| LRS-B green | +0.38 ± 0.04 (233) | +0.39 ± 0.40 (5) | - |
| LRS-B red | +0.06 ± 0.03 (336) | +0.02 ± 0.10 (60) | - |

Every arm is within 0.4 km/s of Gaia. Two green arms are above it (+0.20
km/s in HRS, +0.38 km/s in LRS-B). The scatter of the blue arms against
Gaia fell from 0.79, 0.76 and 0.79 km/s to 0.56, 0.65 and 0.69 km/s (HRS,
LRS-A, LRS-B) when the blue arms took the shifts of the fibers ("Sky-line
shift of the fibers"); in this reduction it is 0.56, 0.64 and 0.69 km/s.
The green arm of LRS-A moved from +0.36 km/s in the three-night reduction
to -0.00 km/s with the correction of its wavelength scale, and the green
arm of LRS-B from +0.47 to +0.38 km/s ("Wavelength scale along an arm").
Gaia is the test and does not set an offset of the pipeline.

**Trends of the offset against Gaia** (`gaia_trends` of the summary): the
change of a straight line over the range of the stars in Gaia G, in BP - RP,
in the slit position and in the distance from the field center (km/s).

| Arm | Gaia G | BP - RP | Slit position | Field radius |
|---|---|---|---|---|
| HRS blue | +0.02 ± 0.04 | +0.12 ± 0.04 | -0.06 ± 0.03 | -0.05 ± 0.04 |
| HRS green | +0.03 ± 0.04 | +0.12 ± 0.04 | -0.05 ± 0.03 | -0.08 ± 0.03 |
| HRS red | +0.02 ± 0.04 | +0.08 ± 0.04 | -0.15 ± 0.03 | -0.08 ± 0.03 |
| LRS-A blue | -0.10 ± 0.12 | +0.57 ± 0.13 | -0.18 ± 0.11 | -0.19 ± 0.12 |
| LRS-A green | -0.08 ± 0.11 | +0.12 ± 0.12 | -0.40 ± 0.11 | -0.31 ± 0.11 |
| LRS-A red | +0.01 ± 0.11 | +0.50 ± 0.13 | -0.50 ± 0.09 | +0.07 ± 0.10 |
| LRS-B blue | +0.13 ± 0.13 | +0.71 ± 0.14 | +0.42 ± 0.11 | +0.35 ± 0.13 |
| LRS-B green | -0.07 ± 0.14 | +0.17 ± 0.15 | +0.02 ± 0.11 | +0.43 ± 0.14 |
| LRS-B red | +0.02 ± 0.11 | +0.35 ± 0.13 | +0.31 ± 0.10 | +0.31 ± 0.11 |

In HRS no trend is above 0.15 km/s. In LRS the offset changes with the
color of the star by 0.4 to 0.7 km/s in the blue and red arms (2.8 to 5.1
sigma), by -0.4 to -0.5 km/s along the slit in the green and red arms of
LRS-A and +0.3 to +0.4 km/s in the blue and red arms of LRS-B, and by 0.3
to 0.4 km/s with the field radius in LRS-B (-0.3 km/s in the green arm of
LRS-A). The trend along the slit in the blue arm of LRS-B came with the
shifts of the green arm: +0.03 ± 0.13 km/s before them, +0.44 ± 0.11 in
the four-night reduction of 2026-12-01, +0.32 ± 0.11 in the previous
reduction and +0.42 ± 0.11 in this reduction; the red arm of the same
spectrograph has +0.31 ± 0.10. The LRS
values are from 240 to 400 stars, 95 to 98% of them from one night: they
need more nights before a cause is named.

**Arms against each other.** The same star in the same exposure, both arms
with S/N above 10 (km/s):

| Spectrograph | Blue minus green | Red minus green | Exposure medians, blue minus green | Exposure medians, red minus green |
|---|---|---|---|---|
| HRS | -0.18 (14 535 differences) | -0.30 (24 628) | -0.17; scatter 0.09; -0.39 to -0.01 | -0.29; scatter 0.07; -0.46 to -0.18 |
| LRS-A | -0.02 (2145) | +0.12 (3040) | +0.04; scatter 0.33; -0.87 to +0.58 | +0.08; scatter 0.26; -0.56 to +0.69 |
| LRS-B | -0.22 (1233) | -0.20 (1871) | -0.15; scatter 0.23; -0.78 to +0.93 | -0.27; scatter 0.37; -1.18 to +0.41 |

The HRS blue arm has no sky lines, and its zero point is the comb drift
plus one offset for all nights. It is within 0.11 km/s of Gaia on each
night. Against the green arm it changes by 0.09 km/s from exposure to
exposure: the offset between the lamp and the stars is not the same in all
exposures at this level. In LRS-A the three arms agree within 0.12 km/s
after the correction of the green arm (-0.27 and -0.20 km/s in the
three-night reduction).

The scatter of the stars of an exposure about its median is a test of the
zero points of the single fibers. For blue minus green it fell with the
shifts of the fibers in the blue arms: in HRS from 0.43 to 0.125 km/s
(formal error 0.05 km/s; the part beyond the errors from 0.43 to 0.115
km/s), in LRS-A from 0.63 to 0.54 km/s and in LRS-B from 0.62 to 0.53 km/s
(formal errors 0.34 and 0.36 km/s; four-night reduction of 2026-12-01). In
this reduction it is 0.12 km/s in HRS (formal 0.05; 0.11 km/s beyond the
errors, which is 0.021 pixel of the blue arm), and 0.53 and 0.53 km/s in
LRS-A and LRS-B (formal 0.34 and 0.36). Red minus green: 0.20 km/s in HRS
(formal 0.12), 0.74 and 0.71 km/s in LRS (formal 0.42 and 0.45).

**Templates.** The zero point of a velocity depends on the templates at the
level of 0.1 to 1 km/s. This work minus Gaia with the two sets (the PHOENIX
values are from the reduction of 2026-11-30, before the corrections of the
wavelength scale; the library values of the three-night reduction, with
the correction of the red arms only, and of this reduction; robust scatter
in brackets):

| Arm | Seven PHOENIX templates, correlation | Library of 57 spectra, forward fit, three nights | This reduction |
|---|---|---|---|
| HRS blue, green, red | -0.12 (0.80), +0.11 (0.59), +0.02 (0.55) | -0.05 (0.81), +0.20 (0.56), -0.04 (0.57) | -0.02 (0.56), +0.20 (0.55), -0.05 (0.56) |
| LRS-A blue, green, red | -0.50 (0.79), -0.12 (0.86), +0.92 (0.87) | -0.03 (0.77), +0.36 (0.59), +0.12 (0.60) | -0.05 (0.64), -0.00 (0.57), +0.10 (0.60) |
| LRS-B blue, green, red | +0.02 (0.96), +0.09 (0.86), +1.06 (0.86) | +0.06 (0.78), +0.47 (0.62), -0.01 (0.66) | +0.03 (0.69), +0.38 (0.61), +0.05 (0.62) |

With the library, the offset of the LRS red arms is gone, and the scatter
against Gaia in LRS falls from 0.79 to 0.96 km/s to 0.59 to 0.78 km/s
(three nights; 0.57 to 0.69 km/s in this reduction, where the blue arms
also have the shifts of the fibers). In
the three-night reduction the green arms moved up by 0.1 to 0.5 km/s with
the library in all three spectrographs, on the same wavelengths: this is a
difference of the templates.

**The red arm of LRS.** With the PHOENIX templates the red arm was 0.9 to
1.1 km/s above Gaia, for the stars with a template of 4000 to 5000 K only
(+1.09 and +1.17 km/s; warmer stars -0.15 and +0.41). An offset that
depends on the star is not a zero point error. Two causes, and a test of
each:

* *The templates.* The PHOENIX set has one gravity and one metallicity per
  temperature. The library has giants and dwarfs of four metallicities:
  the cool stars are then at +0.14 and +0.06 km/s.
* *The tilt of the wavelength scale* ("Wavelength scale along an arm"). It
  shows in the velocities of parts of the arm
  (`validation/check_velocity_regions.py`; reduction of 2026-11-30 and
  three-night reduction; night 2026-11-26, Gaia stars with S/N above 30;
  PHOENIX templates in both columns, so the templates do not change; cool:
  BP - RP of 1.1 or more; km/s against Gaia):

  | Case | Before the correction: cool, other | After: cool, other |
  |---|---|---|
  | LRS-A red, whole arm | +1.04 ± 0.06, -0.36 ± 0.18 | +0.91 ± 0.06, -0.43 ± 0.19 |
  | LRS-A red, 7750 to 8100 A | +1.77 ± 0.07, +0.77 ± 0.10 | +1.42 ± 0.07, +0.39 ± 0.10 |
  | LRS-A red, 8400 to 8750 A (Ca II triplet) | +0.46 ± 0.05, +0.07 ± 0.14 | +0.54 ± 0.05, +0.15 ± 0.14 |
  | LRS-B red, whole arm | +1.13 ± 0.07, +0.17 ± 0.17 | +0.79 ± 0.06, -0.27 ± 0.17 |
  | LRS-B red, 7750 to 8100 A | +1.83 ± 0.07, +1.20 ± 0.17 | +1.09 ± 0.07, +0.39 ± 0.15 |
  | LRS-B red, 8400 to 8750 A (Ca II triplet) | +0.41 ± 0.07, +0.11 ± 0.13 | +0.44 ± 0.07, +0.16 ± 0.13 |

  The stars are 155 and 34 (LRS-A) and 160 and 41 (LRS-B). For the stars
  that are not cool, the two parts of the arm differed by 0.70 and 1.09
  km/s; they differ by 0.24 and 0.23 km/s after the correction. For the
  cool stars a difference of 0.9 and 0.7 km/s stays with these templates.
  This test was not run again on this reduction.
* The atmospheric absorption lines in the spectra of bright stars give the
  zero point of the starlight without a stellar template
  (`validation/measure_telluric_zero.py`; about 5000 spectra per arm; a
  positive value means that the wavelengths are too red): -0.00 ± 0.02
  km/s in the red arm of LRS-A and -0.28 ± 0.02 in LRS-B (water band at
  8950 A), +0.46 ± 0.01 and +0.39 ± 0.01 km/s in the green arms (B band at
  6900 A; "Wavelength scale along an arm").

### Wavelength scale along an arm

The zero point of an exposure is one value for the arm: it makes the mean
offset of the sky lines zero. `validation/check_sky_line_regions.py` measures
the offset of the sky lines against the catalog in windows of the arm, with
no stellar template (every third exposure, every fourth sky fiber; km/s;
positive: the lines of the product are redder; the errors of the medians
are 0.01 to 0.07 km/s), and the slope of a straight line through the
windows. The green arms have four windows with a value (5860 to 6000, 6280
to 6400, 6450 to 6620 and 6820 to 7100 A) and the red arms five (7230 to
7430, 7700 to 8110, 8270 to 8560, 8750 to 9100 and 9300 to 9480 A).

**The tilt, before a correction** (reduction of 2026-11-30; the nights
2026-11-26 and 2026-11-28):

| Arm | Centers of the windows (A) | Offsets, 2026-11-26 | Offsets, 2026-11-28 | Slope (km/s per 1000 A) |
|---|---|---|---|---|
| LRS-A green | 5930, 6340, 6535, 6960 | +0.88, +0.22, +0.23, -0.74 | +1.02, +0.29, +0.17, -0.62 | -1.52, -1.56 |
| LRS-B green | 5930, 6340, 6535, 6960 | +0.27, +0.30, +0.19, -0.09 | +0.26, +0.42, +0.56, -0.16 | -0.36, -0.38 |
| LRS-A red | 7330, 7905, 8415, 8925, 9390 | +0.35, +0.39, +0.21, +0.09, -0.28 | +0.02, +0.46, +0.10, -0.17, +0.13 | -0.30, -0.08 |
| LRS-B red | 7330, 7905, 8415, 8925, 9390 | +1.05, +0.77, +0.27, -0.34, -0.61 | +1.11, +0.65, +0.01, -0.28, -0.39 | -0.86, -0.77 |
| HRS red | 6217, 6443, 6669 | +0.25, +0.10, -0.03 | +0.28, +0.21, -0.04 | -0.63, -0.70 |

The HRS green arm has one window with sky lines (+0.04 km/s on both
nights), and the blue arms have none.

The wavelength scale of an arm has a tilt against the sky lines: the lines
are redder than the catalog at the blue end of the arm and bluer at the red
end, by up to 1.6 km/s (0.10 pixel) at an end of an LRS arm and 0.3 km/s in
HRS red. It is a property of the instrument and not of the catalog: the two
LRS spectrographs differ in the same windows, the offset changes sign
between the red end of a green arm and the blue end of the red arm of the
same spectrograph (-0.74 at 6960 A, +0.35 at 7330 A), and the catalog has
no trend against laboratory wavelengths (`scripts/build_sky_linelist.py`).
The light of the stars has it too (the water band below).

**Two parts.** The difference of the slope between the two LRS red arms is
in the comb wavelengths ("Comb wavelengths of the three spectrographs":
+0.6 to +1.0 km/s per 1000 A in the comb lists, +0.5 to +0.9 in the sky
lines). And the slope changes during a night. The comb of the calibration
fibers shows the same change: the slope of the comb lines of the
calibration fibers of an exposure (the median of the fibers, after the
constant of each fiber) follows the sky slope of the exposure. Each
exposure has a sky slope from the sky lines of its segments (km/s per
1000 A):

| Arm | Night | Sky slope of the exposures: median (range) | Its error | Change of the comb slope in the night | Correlation of sky slope and comb slope |
|---|---|---|---|---|---|
| LRS-A green | 2026-11-26 | -0.79 (-1.35 to -0.41) | 0.14 | 1.06 | +0.90 |
| | 2026-11-27 | -0.68 (-0.83 to -0.56) | 0.13 | 0.16 | +0.25 |
| | 2026-11-28 | -0.71 (-1.10 to -0.58) | 0.13 | 0.75 | +0.80 |
| | 2026-11-29 | -0.39 (-0.69 to -0.25) | 0.13 | 0.35 | +0.62 |
| LRS-B green | 2026-11-26 | +0.19 (-0.56 to +0.57) | 0.14 | 0.82 | +0.94 |
| | 2026-11-27 | +0.17 (+0.03 to +0.43) | 0.12 | 0.20 | +0.55 |
| | 2026-11-28 | +0.04 (-0.35 to +0.23) | 0.12 | 0.38 | +0.84 |
| | 2026-11-29 | -0.02 (-0.43 to +0.26) | 0.12 | 0.40 | +0.72 |
| LRS-A red | 2026-11-26 | -0.28 (-0.64 to +0.17) | 0.11 | 0.71 | +0.93 |
| | 2026-11-27 | +0.04 (-0.04 to +0.18) | 0.13 | 0.12 | +0.42 |
| | 2026-11-28 | -0.17 (-0.29 to +0.05) | 0.12 | 0.47 | +0.71 |
| | 2026-11-29 | -0.31 (-0.42 to -0.03) | 0.13 | 0.23 | +0.87 |
| LRS-B red | 2026-11-26 | -0.74 (-1.24 to -0.47) | 0.12 | 0.67 | +0.98 |
| | 2026-11-27 | -0.89 (-0.99 to -0.83) | 0.12 | 0.08 | +0.62 |
| | 2026-11-28 | -0.67 (-0.89 to -0.57) | 0.12 | 0.26 | +0.70 |
| | 2026-11-29 | -0.81 (-1.05 to -0.63) | 0.12 | 0.36 | +0.84 |

The correlation is +0.7 to +0.98 on the nights in which the comb slope
changes by more than 0.4 km/s per 1000 A, and +0.25 to +0.87 on the
others, where the change is a few times the error of one sky slope or
less.

**The correction of the four LRS green and red arms.** It has two parts
(`algorithms.md`, C4, step 8):

* *The tilt.* The tilt of an exposure is its comb slope plus an offset
  that changes slowly in the night, as for the zero point
  (`fiber.pipeline.wavelength_tilts`). The wavelengths of the exposure
  turn about the center of the arm (6232 and 8217 A). All 360 exposures of
  the four arms use the model with the comb. The applied tilt has an error
  of 0.05 to 0.06 km/s per 1000 A, about half the error of one sky slope,
  and it differs from the sky slope of its exposure by 0.03 to 0.10 (rms).
* *The curve.* The offsets of the sky lines along the arm are not a
  straight line. The block measures the offsets in 8 parts of the arm in
  each exposure and takes the median over its exposures
  (`fiber.pipeline.scale_curve`; 7 or 8 nodes from 17 to 28 exposures; the
  error of a node is 0.03 to 0.16 km/s). In the green arm of LRS-A the
  nodes are -0.4 to -0.6 km/s at 5624 A, +0.5 to +0.9 at 5881 A, +0.3 to
  +0.7 at 6135 A, 0.0 at 6386 A, +0.3 at 6634 A, -0.2 to -0.3 at 6876 A
  and -0.6 to -0.8 at 7112 A on the four nights: an arch. In LRS-B the
  two ends are low too (-0.1 to -0.4 km/s at 5622 A, -0.4 to -0.7 at
  7112 A), and the nodes between them are within 0.40 km/s. In the red
  arms the nodes are within 0.6 km/s.

The three-night reduction had the tilt in the red arms only. A straight
line through the arch of a green arm had been tested and not kept: it
moved the stars of LRS-A green from -0.01 to -0.45 km/s against Gaia. The
test with `check_sky_line_regions.py`, before
(no correction in the green arms; the tilt alone in the red arms) and in
this reduction:

| Arm | Night | Offsets of the windows before | Slope before | Offsets of the windows in this reduction | Slope |
|---|---|---|---|---|---|
| LRS-A green | 2026-11-26 | +0.88, +0.22, +0.23, -0.74 | -1.52 | -0.00, +0.12, +0.18, -0.08 | -0.06 |
| | 2026-11-27 | +1.12, +0.38, +0.05, -0.75 | -1.82 | -0.06, +0.13, -0.03, -0.08 | -0.04 |
| | 2026-11-28 | +1.02, +0.29, +0.17, -0.62 | -1.56 | -0.04, +0.08, +0.11, +0.06 | +0.10 |
| | 2026-11-29 | +1.07, +0.15, +0.30, -0.59 | -1.53 | +0.16, -0.04, +0.25, -0.07 | -0.17 |
| LRS-B green | 2026-11-26 | +0.27, +0.30, +0.19, -0.09 | -0.36 | +0.03, +0.26, +0.03, +0.01 | -0.07 |
| | 2026-11-27 | no values | -0.31 | +0.17, +0.21, +0.13, +0.07 | -0.11 |
| | 2026-11-28 | +0.26, +0.42, +0.56, -0.16 | -0.38 | +0.07, +0.38, +0.25, +0.14 | +0.04 |
| | 2026-11-29 | no values | no value | +0.05, +0.22, +0.34, +0.07 | +0.04 |
| LRS-A red | 2026-11-26 | +0.06, +0.24, +0.18, +0.17, -0.03 | -0.04 | +0.32, +0.06, +0.13, +0.15, +0.22 | -0.03 |
| | 2026-11-27 | +0.20, +0.29, +0.15, +0.01, +0.20 | -0.06 | +0.35, +0.04, +0.11, +0.13, +0.16 | -0.06 |
| | 2026-11-28 | -0.12, +0.38, +0.08, -0.13, +0.24 | +0.04 | +0.23, +0.01, +0.07, +0.12, +0.07 | -0.05 |
| | 2026-11-29 | -0.21, +0.39, -0.04, -0.22, +0.34 | +0.10 | +0.12, -0.03, +0.04, +0.10, +0.16 | +0.04 |
| LRS-B red | 2026-11-26 | -0.06, +0.20, +0.11, -0.10, +0.10 | +0.01 | +0.19, -0.04, +0.12, +0.01, +0.16 | -0.01 |
| | 2026-11-27 | +0.54, +0.14, +0.23, +0.06, -0.07 | -0.26 | +0.53, +0.09, +0.23, +0.08, +0.03 | -0.20 |
| | 2026-11-28 | +0.27, +0.15, -0.13, -0.08, +0.18 | -0.09 | +0.33, -0.03, +0.11, +0.01, +0.07 | -0.10 |
| | 2026-11-29 | +0.25, +0.18, -0.50, -0.14, +0.19 | -0.10 | +0.22, +0.02, +0.13, +0.07, +0.11 | -0.04 |

The values before are from the reductions without the correction of that
arm: the reduction of 2026-11-30 and the three-night reduction, and a test
reduction of the night 2026-11-29.

* *Green arms.* The slope of LRS-A falls from -1.5 to -1.8 to within 0.10
  km/s per 1000 A on the first three nights, and the largest offset of a
  window from 1.12 to 0.25 km/s (0.07 to 0.02 pixel). In LRS-B the
  largest offset falls from 0.56 to 0.38 km/s. The method was designed on
  the first three nights. The night 2026-11-29 was not used: its slope is
  -0.17 in LRS-A (-1.53 before; -0.07 in the four-night reduction of
  2026-12-01) and +0.04 in LRS-B.
* *Red arms.* The curve does not change the slope (it is within 0.10 km/s
  per 1000 A in seven of the eight cases, and -0.20 in LRS-B on
  2026-11-27, where it was -0.26). It lowers the spread of the five
  windows on 2026-11-29 (from 0.6 and 0.75 km/s to 0.2 km/s) and in LRS-A
  on 2026-11-28 (0.5 to 0.2 km/s); in the other cases the spread stays 0.2
  to 0.5 km/s. With the curve the first window (7230 to 7430 A) is +0.1 to
  +0.5 km/s in both arms on all nights (-0.2 to +0.5 with the tilt
  alone): the curve does not remove it. The largest offset of a window
  stays 0.53 km/s (0.03 pixel; LRS-B on 2026-11-27).
* The slopes of the two halves of the slit differ by 0.0 to 0.5 km/s per
  1000 A in the green arms and by 0.15 or less in the red arms. The
  slope changes by up to 0.6 km/s per 1000 A between the thirds of a night
  in the green arms (one sky slope has an error of 0.13) and by less than
  0.15 in the red arms.

Tests that do not use the sky lines:

* **Atmospheric bands in the spectra of bright stars**
  (`validation/measure_telluric_zero.py`; 4900 to 5500 spectra per arm, four
  nights; a positive value means that the wavelengths are too red). Water
  band at 8950 A in the red arms: -0.00 ± 0.02 km/s in LRS-A and -0.28 ±
  0.02 in LRS-B (three nights: -0.13 and -0.56 before the tilt, -0.05 and
  -0.21 with the tilt alone). B band at 6900 A in the green arms: +0.46 ±
  0.01 km/s in LRS-A and +0.39 ± 0.01 in LRS-B, against -0.33 and +0.09
  without the correction. The band is at the red end of the green arm,
  where the correction moves the wavelengths by +0.7 km/s in LRS-A (the
  window of sky lines at 6820 to 7100 A on 2026-11-26: -0.74 before, -0.08
  now). The band of the stars is redder than the sky lines of the same
  window, before and after the correction: the band of the four nights is
  +0.40 to +0.54 km/s above the window of each night in LRS-A and +0.25 to
  +0.38 km/s in LRS-B (in the previous reduction, night by night +0.37 to
  +0.83 and +0.29 to +0.62; the largest values are from the night
  2026-11-27, with 324 and 328 spectra). The correction makes the sky
  lines right and leaves this
  difference between the light of the stars and of the sky. The medians
  of the exposures scatter by 0.2 to 0.3 km/s.
* **Velocities of the stars against Gaia** ("Velocities"). Green arm of
  LRS-A: +0.36 km/s without the correction and -0.00 with it. Green arm of
  LRS-B: +0.47 and +0.38. Red arms with the PHOENIX templates: +0.92 and
  +1.06 km/s without the tilt, +0.80 and +0.71 with it; the rest was the
  templates (+0.10 and +0.05 km/s with the library in this reduction). In
  LRS-A the velocities of the three arms of a star agree within 0.12 km/s
  with the correction (-0.27 and -0.20 km/s against the green arm
  without).
* **The parts of the red arm** ("Velocities", the red arm of LRS): for the
  stars that are not cool, the part at 7750 to 8100 A was 0.70 and 1.09
  km/s above the part with the Ca II triplet; it was 0.24 and 0.23 km/s
  with the tilt (three-night reduction). The test was not run with the
  curve.

**Arms without a correction.** `FiberArm.sky_tilt` (the tilt and the
curve) is set for the four LRS green and red arms.

* *HRS.* The sky slope of one exposure has an error of 0.4 to 1.2 km/s per
  1000 A (few lines over 600 to 700 A), and two estimates gave it
  different signs. The slope of HRS red is 0.3 km/s over the arm (0.06
  pixel).
* *Blue arms.* No sky lines.

### Unattended runs, wall time and identical products

This reduction is four unattended runs of `specforge nightly`, one per
night, each on one node of the cluster: nodes with 40 cores for the
nights 2026-11-26 and 2026-11-27, and with 48 cores for the two other
nights. Every night ended with the status "complete", no arm without
products, and the flux calibration step complete.

| Night | Frames | Exposures | Arm exposures | Sensitivity files | L1 containers | Wall time (cores of the node) |
|---|---|---|---|---|---|---|
| 2026-11-26 | 204 | 28 | 252 | 82 | 84 | 3 h 03 min (40) |
| 2026-11-27 | 141 | 17 | 153, and 18 sums of the exposures of a field | 43 | 51 | 1 h 48 min (40) |
| 2026-11-28 | 159 | 23 | 207 | 67 | 69 | 2 h 13 min (48) |
| 2026-11-29 | 245 | 22 | 198 | 58 | 66 | 2 h 00 min (48) |

The time includes the calibrations of the night, the flux calibration, the
L1 containers, the QC pages and the database. The runs use 24 cores
(`--nproc 6 --cores 24`): three arms at the same time, each with eight
extraction processes. The green arms wait for the red arms (the flux
scale) and the blue arms for both (the sky throughputs), so a night has
three phases. The records of this reduction do not give the memory of the
runs; the four-night reduction of 2026-12-01 needed 62 to 75 GB.

The wall time depends on the node and on the halo model. A second run of
the night 2026-11-27 with the final code took 1 h 35 min on a node with
48 cores, against 1 h 48 min on a node with 40 cores. The previous
reduction took 2 h 38 min for the night 2026-11-26 on a node with 48
cores. The second intermediate reduction (the same halo model as the
final reduction) ran on nodes with 40 cores: the night 2026-11-26 took
3 h 04 min. Its three phases of the reduction took 53, 46 and 35 min, and
then the flux calibration 28 min, the L1 containers 10 min and the QC
pages 6 min, one after the other. The HRS arms finished last in each
phase, so HRS alone needs about 2 h 30 min on such a node. For the same
night the first intermediate reduction needed 2 h 27 min on a node with
48 cores, and the four-night reduction of 2026-12-01 2 h 33 min on a node
with 40 cores. The halo model of the reductions of 2026-12-02 (the halo of
each fiber to 22 to 34 pitches, with the kernel along the dispersion)
takes more time than the model of 2026-12-01. The three-night reduction
needed 2 h 02 min for the largest night, without the flux calibration.

**Removal of legacy code.** The final reduction removed the code that no
4MOST reduction reaches: about 540 lines of `src`, with the arc solution
without a seed, the old branches of the halo model, the 2D wavelength
model, the tracing with centroids, the compatibility with files of the
versions before 0.2.0, and the other items that `CHANGELOG.md` lists.
Reductions of four frames of the three arms of LRS-A and the three arms of
HRS of 2026-11-27 with the code before and after these removals gave
identical products, calibrations and headers. The removal of the
shrinkage of the halo coefficient changed the applied coefficient by a
factor of 0.9987 to 0.99997: the flux changed by less than 0.01 sigma in
all but 1421 of 136 million pixels, and by 1.4 sigma at most in one
pixel.

**Flux calibration inside the cycle.** The cycle makes the Gaia reference
of the targets of the night if it is not there, and the sensitivity
function of each exposure (`ops.nightly.flux_step`). 250 of the 270
exposures of a spectrograph have a function from their own stars. The 20
others are LRS exposures with fewer than 9 calibrator stars (11 of LRS-A,
9 of LRS-B). All 270 L1 containers have the sensitivity function of each
arm (`SENSFUNC_<arm>`, `FLUXCAL = 'GAIAXP'`): 250 from the stars of their
own exposure and 20 from the nearest exposure of the same spectrograph
(header `FLUXFRAM`). The fiber table of a container has the line spread
function of each fiber (`RESOLUTION`; "Resolving power").

**Identical products.** `validation/compare_products.py` compares every
image pixel and every table cell of two reductions.
`validation/check_regression.py` compares a reduction of the night
2026-11-27 with a stored reference: a digest of the data of each of its
153 products of single exposures, and summary values with tolerances.

| Comparison | Files | Identical |
|---|---|---|
| Final reduction: a second run of the same code, night 2026-11-27 (another node; 1 h 35 min): the regression check | 153 | 153 |
| Final reduction: the code before and after the removal of legacy code, four frames of the three arms of LRS-A and of HRS, night 2026-11-27 (products, calibrations and headers) | 4 frames, 6 arms | all |
| Previous reduction: a second run of the same code, night 2026-11-27 (another node; 1 h 36 min): the regression check | 153 | 153 |
| Four-night reduction of 2026-12-01: a second run of the same code, night 2026-11-27 (another node) | 153 | 153 |
| Four-night reduction of 2026-12-01: the green and red arms against the reduction before the change of the blue arms, four nights (every pixel and table cell) | 552 | 552 |
| Four-night reduction of 2026-12-01: the removal of unused code, the four nights before and after it | 828 | 828 |
| Three-night reduction: a second run of the same code, night 2026-11-27 (another node) | 171 | 171 |
| Reduction of 2026-11-30: a second run of the same code, night 2026-11-27 (another node) | 171 | 171 |
| Three-night reduction: the red arms against a run of the same code without the flux scale (other nodes), three nights | 210 | 210 |
| Three-night reduction: the HRS red arm against the reduction of 2026-11-30 (no change of this arm), three nights | 70 | 70 |
| Reduction of 2026-11-30: 6 arms and 24 processes against 4 arms, nights 2026-11-27 and 2026-11-26 | 423 | 423 |

The halo coefficient without the shrinkage changes every product by a
small amount, so no product of this reduction is identical to a product
of the reductions before it. The regression check of the second run used
a reference from the first run of the final reduction of 2026-11-27. The unit
tests use synthetic data, and they do not cover all of the block
reduction after the sky subtraction. The guards for these steps are the
regression check on real exposures and a short run on four frames of one
arm before a full reduction.

**Comparison with other products.** `specforge compare` compares two
reductions of the same exposures fiber by fiber. It reads the native
products and, with `--reader-a l1` or `--reader-b l1`, containers in the
L1 layout of the User Manual. This is the tool for the comparison with the
official Level 1 products when they exist; it has no result on real
official products yet.

A test of the tool and of the containers: the native products of the night
2026-11-27 against their own L1 containers (17 exposures of the three
spectrographs). All 125 766 spectra of the arm products have a match in
the 51 containers. The wavelengths are the same: the velocity of a
container spectrum against its native spectrum has a median of
0.000 km/s and a robust scatter of 0.010 km/s (23 825 target spectra with
S/N above 10; 0.0014 pixel). Eleven spectra differ by more than 0.5 km/s.
The S/N per Angstrom from the inverse variance of a container is 1.26
times that of the native spectrum (median; scatter 0.03 over the
spectra). The pixels of a container are resampled, so neighbor pixels are
correlated, and the inverse variance has no covariance (`operations.md`):
the error of a sum over pixels from these values is too small by up to
this factor. 245 spectra have more structure in the ratio of the two
spectra than their errors allow, and 180 differ in their valid pixels by
more than 5%. In the four-night reduction of 2026-12-01 the same test
(58 minutes and 72 GB on one core) gave 0.005 km/s in the HRS arms and
0.04 to 0.09 km/s in the LRS arms, and 1.22 to 1.27 for the S/N in the
nine arms. Before this test the tool tested every
pair of spectra of an exposure and used a correlation step of 0.02 km/s:
one exposure needed more than 20 minutes, and one night did not end in 3
hours. One exposure now needs 2 minutes, with the same values (a velocity
scatter of 0.00626 and 0.00630 km/s on the same exposure).

### Gaia DR4 verification

After the release of **Gaia DR4** (2026-12-02), every Gaia-dependent test in
this report was re-run on the same four-night `v0.2.0` reduction (90 exposures,
810 arm exposures) using Gaia DR4 astrometry, photometry, radial velocities,
variability/non-single-star flags, and continuous XP spectra (`ops.gaiaxp`
verified against `gaiaxpy 3.0.0` `release="dr4", input_correction=True` to
`< 1e-15` relative precision). All five purely internal targets (sky-line zero
point, RV repeatability, sky residual `chi^2_nu`, valid fiber fraction, and
flux repeat error model) do not use Gaia and are unchanged.

* **Catalog coverage ($G < 19$):** 50,560 matched 4MOST targets across all 12
  HEALPix faces (vs. 49,966 in DR3; 49,807 in common), 50,468 DR4 continuous XP
  spectra, and 8,151 targets with Gaia RV error `< 1 km/s` (1.98x DR3's 4,124).
  Among bright stars ($G < 15.5$), DR4's 66-month baseline flags 4,730
  `non_single_star` (vs. 724 in DR3) and 5,720 `VARIABLE` stars (vs. 1,561).

**Radial velocity zero point against Gaia DR4 (km/s; 4MOST minus Gaia, error < 1 km/s; no Katz et al. 2023 polynomial)**

| Arm | DR3 stars | DR3 median (km/s) | DR3 scatter | DR4 stars | DR4 median (km/s) | DR4 scatter | Target |
|---|---:|---:|---:|---:|---:|---:|---|
| `HR_ALL` | 3,120 | `+0.086 ± 0.010` | 0.543 | 6,103 | `-0.083 ± 0.008` | 0.594 | `< 0.5` |
| `HR_BLUE` | 3,031 | `-0.020 ± 0.010` | 0.560 | 5,947 | `-0.176 ± 0.008` | 0.625 | `< 0.5` |
| `HR_GREEN` | 3,114 | `+0.196 ± 0.010` | 0.549 | 6,094 | `+0.027 ± 0.008` | 0.603 | `< 0.5` |
| `HR_RED` | 3,122 | `-0.049 ± 0.010` | 0.555 | 6,108 | `-0.215 ± 0.008` | 0.607 | `< 0.5` |
| `LRA_ALL` | 380 | `+0.052 ± 0.031` | 0.596 | 653 | `-0.129 ± 0.028` | 0.726 | `< 1.0` |
| `LRA_BLUE` | 377 | `-0.049 ± 0.033` | 0.637 | 648 | `-0.211 ± 0.029` | 0.743 | `< 1.0` |
| `LRA_GREEN` | 314 | `-0.004 ± 0.032` | 0.567 | 509 | `-0.122 ± 0.033` | 0.749 | `< 1.0` |
| `LRA_RED` | 388 | `+0.095 ± 0.031` | 0.605 | 666 | `-0.057 ± 0.029` | 0.759 | `< 1.0` |
| `LRB_ALL` | 387 | `+0.135 ± 0.032` | 0.621 | 619 | `+0.008 ± 0.031` | 0.761 | `< 1.0` |
| `LRB_BLUE` | 394 | `+0.027 ± 0.035` | 0.685 | 641 | `-0.159 ± 0.031` | 0.773 | `< 1.0` |
| `LRB_GREEN` | 238 | `+0.378 ± 0.040` | 0.614 | 375 | `+0.195 ± 0.040` | 0.779 | `< 1.0` |
| `LRB_RED` | 399 | `+0.053 ± 0.031` | 0.624 | 645 | `-0.116 ± 0.031` | 0.783 | `< 1.0` |

* **Common-star RV precision and zero-point stability:** Every night of
  `HR_ALL` lies between `-0.053` and `-0.126 km/s` (`2026-11-26`: `-0.053`,
  `2026-11-27`: `-0.108`, `2026-11-28`: `-0.126`, `2026-11-29`: `-0.091`). The
  larger full-sample DR4 scatter (`0.594` vs. `0.543 km/s`) comes entirely from
  the ~3,000 newly added fainter DR4-only stars (median Gaia RV error `0.74`
  km/s). On the 2,965 exact common HRS stars, `4MOST - Gaia` robust scatter
  drops from `0.524 km/s` (DR3, median DR3 err `0.51`) to **`0.378 km/s`**
  (DR4, median DR4 err `0.35`, leaving ~`0.14 km/s` in quadrature), and to
  `0.235 km/s` for bright stars (`G_RVS < 10`, 352 stars). The DR3-to-DR4
  median offset (`-0.16 km/s`) matches the global `DR4 - DR3(Katz+23)` shift
  (`+0.159 km/s`). Without the Katz et al. (2023) polynomial, `HR_ALL` shows
  no significant trend with magnitude (`+0.032 ± 0.027 km/s` across `G = 5` to
  `15.3`), slit position (`+0.014 ± 0.023 km/s`), or field radius
  (`-0.018 ± 0.026 km/s`).
* **Hot-star variability split (`check_velocity_errors.py`):** Gaia DR4 flags
  21 of 48 hot `HR_BLUE` repeat pairs as `VARIABLE` (vs. 10/48 in DR3), 20 of
  62 in `HR_GREEN` (vs. 15/62), and 10 of 27 in `HR_RED` (vs. 5/27), further
  confirming the pulsating-star origin of the hot-template repeat excess. For
  non-variable hot `HR_GREEN` stars, the split-spectrum double-difference
  normalized scatter is `1.001 ± 0.223` (repeat `1.153 ± 0.178`).

**Relative flux calibration against Gaia DR4 XP (4000 to 9000 A, `G < 15.5`; HRS also `S/N > 20`)**

| Night | Spectrograph | DR3 N | DR3 rms | DR3 < 5% | DR3 noise | DR4 N | DR4 rms | DR4 < 5% | DR4 excess | DR4 noise |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2026-11-26` | LRS-A | 2,090 | 2.7% | 92.5% | 1.8% | 1,659 | **2.3%** | **96.5%** | 2.0% | 0.9% |
| `2026-11-26` | LRS-B | 2,056 | 2.6% | 92.8% | 1.8% | 1,669 | **2.2%** | **95.9%** | 1.9% | 1.0% |
| `2026-11-26` | HRS | 2,495 | 2.4% | 93.1% | 1.6% | 1,737 | **1.9%** | **96.5%** | 1.7% | 0.8% |
| `2026-11-27` | LRS-A | 202 | 3.1% | 81.2% | 2.2% | 127 | **2.6%** | **94.5%** | 2.1% | 1.4% |
| `2026-11-27` | LRS-B | 203 | 3.1% | 81.8% | 2.2% | 126 | **2.5%** | **97.6%** | 2.1% | 1.4% |
| `2026-11-27` | HRS | 801 | 2.7% | 90.9% | 2.2% | 514 | **2.2%** | **95.5%** | 1.5% | 1.4% |
| `2026-11-28` | LRS-A | 754 | 3.0% | 91.8% | 2.1% | 625 | **2.3%** | **96.8%** | 1.9% | 1.3% |
| `2026-11-28` | LRS-B | 679 | 3.0% | 87.9% | 2.1% | 556 | **2.4%** | **94.6%** | 2.0% | 1.3% |
| `2026-11-28` | HRS | 1,816 | 2.7% | 89.2% | 1.8% | 1,259 | **2.2%** | **94.4%** | 1.8% | 1.0% |
| `2026-11-29` | LRS-A | 518 | 3.0% | 89.6% | 2.3% | 434 | **2.3%** | **97.5%** | 1.9% | 1.4% |
| `2026-11-29` | LRS-B | 499 | 3.0% | 93.2% | 2.3% | 417 | **2.4%** | **98.6%** | 1.9% | 1.3% |
| `2026-11-29` | HRS | 1,719 | 2.7% | 90.8% | 2.1% | 1,235 | **2.2%** | **96.1%** | 1.7% | 1.3% |

* **Exposure medians, BP - RP color, and SkyMapper DR4 3-way:** Because DR4 XP
  noise drops roughly in half (`1.8-2.3%` to `0.8-1.4%`), every calibrated
  exposure in all four nights now has a median full-spectrum rms well below 5%
  (maximum exposure median: `4.09%` LRS-A vs. `5.01%` in DR3; `3.23%` LRS-B vs.
  `3.81%`; `3.10%` HRS across all 90/90 exposures vs. `5.04%`). Synthetic Gaia
  BP - RP color for bright stars (`G < 15.5`, 5,200 observations) gives
  **`2.13%` robust sigma** (`2.33%` rms; `95.48%` within 0.05 mag overall and
  **`97.06%`** inside 1.0 deg; XP color noise `0.21%` vs. `0.33%` in DR3);
  `G = 15.5 to 16.5` (4,113 observations) improves to `2.92%` rms (`90.62%`
  within 0.05 mag). In the three-way SkyMapper DR4 check (`G < 15.5`), the XP
  error share drops to `0.0 ± 1.0%` in `g - r` (`+1.3 ± 1.6%` inside 1.0 deg,
  `+0.5 ± 0.9%` in `g - i`), confirming that DR4 XP contributes negligible
  broad-color error and the ~2% floor is intrinsic to the 4MOST observations.
  The sky-throughput color-term slope remains zero (`-0.02`, correlation
  `-0.02`, 4,277 spectra), and non-repeating flux scatter in `check_flux_repeats.py`
  remains `0.9 to 1.1%` (`G < 15.5`). Under strict `non_single_star` and
  `phot_variable_flag` cuts, DR4 calibrates 90/90 HRS exposures and 159/180 LRS
  exposures (gaining 2 and losing 3 sparse extragalactic fields relative to
  DR3's 160/180); `ops.fluxcal` includes a sparse-exposure fallback relaxing
  those two flags only when fewer than 9 strict calibrators are available.

**S/N against the 4MOST ETC with Gaia DR4 photometry (ratio measured / ETC; target 0.80 to 1.20)**

| Arm | DR3 focal | DR4 focal (`N`) | DR3 monitor | DR4 monitor | DR3 guide | DR4 guide |
|---|---:|---|---:|---:|---:|---:|
| `HR_BLUE` | 0.945 | **0.959** (25,035; 99% exp in range) | 0.795 | **0.807** | 1.013 | 1.029 |
| `HR_GREEN` | 1.016 | **1.024** (27,179; 99%) | 0.869 | **0.876** | 1.082 | 1.092 |
| `HR_RED` | 1.070 | **1.076** (27,392; 91%) | 0.923 | **0.929** | 1.137 | 1.144 |
| `LRA_BLUE` | 0.892 | **0.904** (12,477; 96%) | 0.780 | **0.790** | 0.956 | 0.969 |
| `LRA_GREEN` | 1.072 | **1.081** (13,485; 88%) | 0.950 | **0.959** | 1.145 | 1.156 |
| `LRA_RED` | 1.052 | **1.058** (13,501; 89%) | 0.936 | **0.943** | 1.116 | 1.123 |
| `LRB_BLUE` | 0.873 | **0.885** (12,174; 96%) | 0.764 | **0.774** | 0.936 | 0.948 |
| `LRB_GREEN` | 1.073 | **1.083** (13,228; 82%) | 0.949 | **0.958** | 1.144 | 1.155 |
| `LRB_RED` | 1.054 | **1.060** (13,237; 88%) | 0.940 | **0.946** | 1.119 | 1.126 |

Every arm shifts upward by +0.7 to +1.4% relative to DR3 — moving `HR_BLUE`
above 0.80 even under site-monitor seeing (`0.795` to `0.807`) — because Gaia
DR4's recalibrated `G` zero point is `+0.0170 mag` fainter than DR3 across the
47,546 common stars (`+0.0073 mag` in `BP - RP`), lowering the ETC's predicted
flux by ~1.5%.

## Targets

Final reduction: 90 exposures per arm, four nights. Each
value is a median over the exposures or over the stars; "Results" has the
distributions. The column "State" says which value decides.

| Target | LRS | HRS | State |
|---|---|---|---|
| Wavelength zero point per fiber and exposure (below 0.1 pixel rms) | Sky fibers before the correction of each fiber: 0.020 to 0.034 pixel (all exposures 0.014 to 0.047). After it: 0.004 to 0.011 in the green and red arms (all exposures 0.002 to 0.036) and 0.025 in the blue arms, which take the shifts of the green arm (all exposures 0.016 to 0.047; 0.020 to 0.021 before). Along an arm, the largest offset of a window of sky lines: 0.03 pixel in the red arms and 0.02 pixel in the green arms (0.07 before the correction of the green arms) | Green and red arm: 0.060 to 0.071 pixel before (all exposures 0.039 to 0.090), 0.016 to 0.017 after (all exposures 0.009 to 0.062). Blue arm: no sky lines; it takes the shifts of the green arm, and the stars in the blue and green arms give an upper limit of 0.021 pixel (0.08 before these shifts) | Met in the arms with sky lines, in all exposures. HRS blue: no direct measurement; the upper limit from the stars is below the target |
| RV repeatability of one exposure (LRS below 2, HRS below 0.5 km/s) | Single arms 0.14 to 1.18 km/s in all S/N bins with 10 pairs or more; arms together 0.11 to 0.46 | Arms together 0.22, 0.13, 0.07 and 0.05 km/s at S/N 5 to 10, 10 to 20, 20 to 50 and above 50; single arms 0.03 to 0.33 | Met in all S/N bins |
| RV zero point against Gaia DR4 (LRS below 1, HRS below 0.5 km/s) | Arms together: LRS-A -0.13 ± 0.03 (653 stars), LRS-B +0.01 ± 0.03 (619 stars). Blue -0.21 and -0.16, green -0.12 and +0.20, red -0.06 and -0.12 | Blue -0.18 ± 0.01, green +0.03 ± 0.01, red -0.22 ± 0.01 (5,947 to 6,108 stars); arms together -0.083 ± 0.008 (6,103 stars); each night -0.05 to -0.13; no Katz+23 polynomial | Met in all nine arms and for the arms together (Gaia DR3 comparison in "Gaia DR4 verification") |
| Relative flux calibration, 400 to 900 nm (below 5% rms per fiber) | Synthetic photometry in the Gaia bands: 2.13% robust sigma / 2.33% rms in BP - RP against Gaia DR4 XP for G < 15.5 (5,200 observations; 95.5% within 0.05 mag, 97.1% inside 1.0 deg) and 2.92% rms for G = 15.5 to 16.5. Stricter test along the spectrum: median per night 2.3 and 2.2%, 2.6 and 2.5%, 2.3 and 2.4%, 2.3 and 2.4% (LRS-A and LRS-B); 100% of calibrated exposures have a median below 5% (max 4.09% LRS-A, 3.23% LRS-B); 94.5 to 98.6% of bright stars are below 5% | - (stricter test along the spectrum: 1.9, 2.2, 2.2 and 2.2%; max exposure median 3.10% across all 90 exposures; 94.4 to 96.5% below 5%) | Met as an rms over the observations (2.13% robust sigma / 2.33% rms) and across 100% of exposure medians. 4.5% of bright single observations exceed 0.05 mag in color; SkyMapper DR4 3-way (`g - r` `xp_share = 0.0 ± 1.0%`) confirms this residual belongs to the calibrated spectra |
| Sky residuals of the sky fibers (reduced chi^2 0.8 to 1.2) | With the errors of the products: 0.99 to 1.07 per arm; all 540 arm exposures in the range (0.84 to 1.10). Photon and read noise only: 0.99 to 1.12; 96 to 100% of the exposures | With the errors of the products: 0.99 to 1.03; all 270 arm exposures in the range (0.92 to 1.11). Noise only: 0.99 to 1.05; 99 to 100% | Met in all 810 arm exposures, with the errors of the products (largest value 1.11) |
| S/N against the exposure time calculator (within 20%) | Image size at the focal plane (Gaia DR4 photometry): blue 0.90 and 0.89, green 1.08 and 1.08, red 1.06 and 1.06 of the calculator (82 to 96% of exposures within 20%). Site monitor: green/red 0.94 to 0.96, blue 0.79 and 0.77. Guide star: blue 0.97 and 0.95, green 1.16 and 1.16, red 1.12 and 1.13 | Focal plane: blue 0.96, green 1.02, red 1.08 (91 to 99% of exposures in range). Site monitor: blue 0.81, green 0.88, red 0.93. Guide star: 1.03, 1.09 and 1.14 | Met in all nine arms with the image size at the focal plane (0.89 to 1.08), which decides. With site-monitor seeing, HRS blue is now above 0.80 (0.81) while LRS blue arms are 21 to 23% low; with guide-star seeing, all arms are within 16% |
| Target fibers with a valid flagged spectrum (above 97%) | 99.5% (LRS-A) and 99.2% (LRS-B); all exposures 98.5 to 99.6% | 98.7%; all exposures 97.5 to 99.2% | Met in all exposures. Without any flag (also no warning): 97.8%, 97.3% and 96.8% |
| Wall time of one night on one node (LRS below 6 h, HRS below 3 h) | 3 h 03 min for the nine arms of the largest night (28 exposures) on a node with 40 cores, with the flux calibration; 1 h 48 min for 17 exposures on such a node. On nodes with 48 cores: 2 h 00 min and 2 h 13 min for 22 and 23 exposures, 1 h 35 min for 17 exposures, and 2 h 38 min for the largest night in the previous reduction | The same runs. On a node with 40 cores the HRS arms finished last in each phase: about 2 h 30 min for HRS alone (second intermediate reduction) | Met. On a node with 40 cores the whole largest night took 3 h 03 min: the LRS arms are below 6 h, and HRS alone about 2 h 30 min. On nodes with 48 cores a whole night takes 1 h 35 min to 2 h 38 min |
| Error model, flux (robust sigma of normalized repeat differences 0.8 to 1.25) | 0.98 to 0.99 per arm; all S/N bins 0.98 to 1.01 | 1.00 to 1.01 per arm; all S/N bins 1.00 to 1.04 | Met |
| Error model, velocity (0.8 to 1.25) | Stars with a template of 4000 to 6500 K: 0.82 to 1.14 in the six arms, arms together 1.05 and 0.99. All pairs: 0.82 to 1.14, arms together 1.07 and 1.02. The green and red arms of LRS-B: 0.822 ± 0.113 and 0.856 ± 0.108 (107 and 115 pairs); the test of the errors alone 0.99 ± 0.13 and 1.28 ± 0.17. Hot templates in the LRS blue arms: 1.43 ± 0.62 and 1.45 ± 0.51 (15 and 19 pairs) | Templates of 4000 to 6500 K: 1.09 to 1.16 per arm, arms together 1.16. All pairs: 1.09 to 1.16, arms together 1.16. Stars with S/N 30 and more: 1.32 in single arms (previous reduction). Hot templates: 1.39 ± 0.33 (blue), 1.20 ± 0.18 (green), 1.62 ± 0.38 (red); without the stars that Gaia marks as variable 1.10 ± 0.26, 1.11 ± 0.17 and 1.38 ± 0.46; the test of the errors alone 1.00 ± 0.19, 1.19 ± 0.18 and 1.45 ± 0.45 | Met in all nine arms for the stars with a template of 4000 to 6500 K and with all pairs. Notes: the green and red arms of LRS-B are near the lower limit (0.82 and 0.86), with about 110 pairs each (statistical error 0.11); checks found no defect (no summed spectra in the pairs, the shared error `FLATERR` is 0.1 to 2% of the variance, the fit error is the plain delta chi^2 = 1 error). Bright HRS stars have 1.32 times their errors. The test of the errors alone is 1.30 and 1.28 in the red arms of LRS-A and LRS-B, and 1.28 for the cool templates of HRS blue. The hot templates of HRS blue and red are above the range in the repeat test because of pulsating stars; without the Gaia variables and in the test of the errors alone they are in the range or above it by less than their statistical error (1% of the pairs) |

Software targets:

| Target | State |
|---|---|
| The pipeline processes all ingested exposures unattended | Four runs of `specforge nightly`, one per night: 90 exposures, 810 arm exposures, status "complete", no arm without products, the flux calibration inside the run. The daily schedule on the cluster is not set up |
| L1 container layout of the User Manual | 270 containers (one per exposure and spectrograph): per-arm spectrum and inverse variance before and after the sky subtraction, the sensitivity function of each arm (all 270), the fiber table with the line spread function of each fiber (`tests/test_qmost.py`) |
| Every science and sky fiber has a quality flag | Column `QUALITY` of the fiber table of each product, and the L1 fiber table |
| A tagged version gives reproducible output | A second run of this reduction gives identical products in 153 of 153 files of single exposures (night 2026-11-27, another node). The code before and after the removal of legacy code gives identical products, calibrations and headers (four frames of the LRS-A and HRS arms of 2026-11-27). In the four-night reduction of 2026-12-01 a second run gave 153 of 153, the green and red arms were identical to the reduction before the change of the blue arms (552 of 552 files, four nights), and the removal of unused code gave identical products on the four nights (828 of 828 files) |
| The regression tests pass | `python -m pytest -q`, and `validation/check_regression.py` on the reference night (153 of 153 identical) |

## Known limits

Each limit has its size, its cause and the evidence. The evidence for a
target that is not met does not come from the reduced products alone.

**Notes on targets that are met, and targets that are not met for each fiber**

* **S/N of the blue arms against the calculator.** The target is judged
  with the image size at the focal plane, where the blue arms are 6 to 13%
  below the calculator and all arms are within 13% (0.87 to 1.07). The
  guide camera measures the image of the telescope, and that image is
  larger than the model of the calculator for the seeing of the site
  monitor: the image size at the fibers is a condition of the exposure.
  With the seeing of the site monitor, the S/N of the LRS blue arms is 22
  to 24% below the calculator, because the stars have 27 to 31% fewer
  counts; the HRS blue arm is 20% low (0.795), with 32% fewer counts: at
  the limit. With the image size of the guide star as the seeing, which
  counts the telescope twice, the blue arms agree with the calculator
  (0.94 to 1.01), and the green and red arms are 8 to 15% above it.
  Evidence that the cause is not the pipeline ("Signal-to-noise ratio
  against the exposure time calculator"): a box sum on the raw frames
  gives the counts of the products within 0.8%; the noise is as predicted
  (the error model of the flux passes); the ratio does not depend on the
  color of the star; the templates of the stars agree with their Gaia XP
  spectra within 3%. One value does not depend on the seeing input: the
  counts of a blue arm against its green arm are 0.73 to 0.84 of the ratio
  in the calculator, and the S/N of a blue arm over its green arm is 0.81
  to 0.93 of the calculator at the focal plane. This is a difference
  between the instrument on these nights and the instrument table of the
  calculator, which has the date 2023-05-08. The public frames cannot say
  which part of the light path it is.
* **Flux of single stars against Gaia XP.** The rms over the observations
  of the synthetic color BP - RP against the XP spectrum is 2.2% for the
  stars brighter than G = 15.5, but 4.6% of the single observations are
  beyond 0.05 mag (3.0% inside 1.0 degree, 8.9% beyond it). In the stricter
  test along the spectrum, 7 to 19% of these stars have an rms above 5%
  against their XP spectrum (2 to 9% after the noise of the two spectra);
  133 of the 134 exposures have a median below 5% (the largest is 5.01%,
  14 stars; 4.86% in the previous reduction). The residual is an error of
  the calibrated spectra: SkyMapper photometry agrees with the XP spectra
  within 0.5 to 0.7%, and the XP spectra have 1 to 2% of the variance of
  the color difference ("Independent photometry"). Known parts: the field
  edge (the median rms is 3.4% in the outer quarter of the stars and 2.5
  to 2.7% inside); a color term against the field radius of 2.7 to 2.8% in
  LRS and along the slit of 0.9 to 2.5%; and a smooth color curve of about
  2% per observation inside 1 degree, whose cause is open (it is not a
  step between the arms,
  the extraction, a plane across the field, or the position of the fiber
  on the star).
* **Velocity errors of the green and red arms of LRS-B.** For the stars
  with a cool template the error model is 0.822 ± 0.113 (107 pairs) and
  0.856 ± 0.108 (115 pairs): in the target, but near its lower limit (0.8;
  0.805 and 0.799 in the previous reduction). The test of the errors
  alone gives 0.99 ± 0.13 and 1.28 ± 0.17, and the LRS-B arms together
  have 0.99 ± 0.12. The twin arms of LRS-A have 1.14 and 1.11. Checks
  found no defect: no summed spectra in the pairs, the shared error
  `FLATERR` is 0.1 to 2% of the error variance, and the fit error is the
  plain delta chi^2 = 1 error. A fluctuation of about 110 pairs is the
  probable cause; four nights cannot show it.
* **Errors of bright HRS stars.** The stars with S/N 30 and more have 1.32
  times their errors in single HRS arms (previous reduction; 1.17 to 1.46
  at S/N 20 to 50 and 1.29 to 2.37 above 50 in the final reduction).
  Giants and dwarfs show it alike. Above S/N 50 the
  scatter of one exposure is 0.03 to 0.06 km/s, and the median error 0.016
  to 0.047 km/s. A velocity term per exposure that the arms share
  (0.023 km/s, fitted on the first three nights) over-corrected the arms
  together on the night 2026-11-29 (1.07 to 0.86), and it is not in the
  error. The cause is open.
* **The test of the errors alone in the LRS red arms and in HRS blue.**
  The double difference of two halves of each spectrum gives 1.30 ± 0.10
  (LRS-A red, 140 pairs) and 1.28 ± 0.17 (LRS-B red, 101 pairs), a little
  above the range, where the repeat test gives 1.11 and 0.86 for the cool
  templates. For the cool templates of HRS blue it gives 1.28 ± 0.09 (297
  pairs), where the repeat test gives 1.14 for all cool pairs of the arm;
  the previous reduction gave 1.12 ± 0.09 (301 pairs). The cause of this
  change is not known.
* **Velocity errors of hot stars.** For the stars with a template of 7000
  K and hotter (1% of the pairs) the repeat test gives 1.39 ± 0.33 and
  1.62 ± 0.38 in the HRS blue and red arms (48 and 27 pairs; 1.20 in the
  green arm), and 1.43 ± 0.62 and 1.45 ± 0.51 in the LRS blue arms. Many
  of these stars pulsate: Gaia DR3 marks 48 of the 174 hot pairs as
  variable, and single stars change by 3 to 12 km/s in 12 to 35 minutes
  in two or three arms; the repeat test is not a test of the error for
  such a star. Without the Gaia variables the hot pairs have 1.10 ± 0.26
  (HRS blue), 1.38 ± 0.46 (HRS red) and 1.55 ± 0.53 (LRS-B blue), and the
  test of the errors alone gives 1.00 ± 0.19 and 1.45 ± 0.45 in HRS blue
  and red. Gaia does not find all variable stars. The error of a hot
  template is the larger of the curvature error and the scatter of copies
  with added noise: with few lines chi^2 has several minima, and the
  curvature error alone was too small by a factor of 1.8 in HRS blue and
  red. A part of the stars have lines 1.5 to 2 times wider than their
  template.

**Limits of the halo model**

* **Light at 6 to 20 places in LRS.** In HRS the sky fibers keep no light
  of the fibers at 6 to 20 places (-0.8 to +0.3 × 10^-5 of the light of a
  fiber). In LRS they keep +1.0 to +3.1 × 10^-5 at 13 to 20 places in all
  six arms (3 to 15 sigma) and +2.5 × 10^-5 at 6 to 12 places in LRS-A red;
  in LRS-A red these distances explain 0.2 to 0.3 e- rms of the 0.82 e-
  that stay ("Halo of the fibers").
* **Scattered light at 41 to 80 places.** All arms have a negative
  coefficient there: -0.8 to -1.3 × 10^-5 in HRS (25 to 41 sigma) and
  -0.2 to -1.1 × 10^-5 in LRS. The scattered-light fit takes a part of the
  far halo with the light in the gaps between the slitlets. In HRS red
  this explains 0.30 e- rms of the light that stays, and 0.80 e- in the
  sky fibers next to bright fibers. Halo and scattered light cannot be
  separated far from a star; a third extraction does not help.
* **The kernel at one pitch.** In the green arms and in HRS blue, 6 to 10%
  of the line pattern of the model stays at one place (line test: -0.056
  ± 0.002 in HRS green, -0.096 ± 0.018 and -0.095 ± 0.012 in the LRS
  green arms, -0.065 ± 0.004 in HRS blue): the kernel at one pitch is a
  little narrow there. A scale of the kernel per arm could close it. In
  the red arms the pattern is gone (-0.005 to -0.022).
* **The halo of the lamp fibers.** On the products of 2026-12-01 the halo
  of the lamp (comb) fibers was taken from the science fibers next to them
  row by row, and a fit found the comb-line pattern of the model too
  sharp: 2 to 8 e- at a comb line, 0.1 sigma per pixel in the 5 fibers next
  to each lamp group. The kernel of this reduction smooths the halo of all
  fibers. The fibers next to the lamp groups were not tested again with
  it; the line test of this reduction uses the light of stars.
* **The dichroic ends of the row terms.** In the last 8% of the rows of
  the LRS blue and green arms a neighbor gives 6.5 to 41 times the halo
  coefficient on its larger side, and one side 1.1 to 7 times the other:
  a ghost that is displaced from the fiber. A curve of the table cannot
  follow a change within one part of the rows (96 rows), and the edge of
  the dichroic is sharper.
* **Row terms of the LRS blue arms.** Below 3900 A their values are
  negative and not stable, and the blue arms have few bright fibers: the
  row values scatter by 7 to 14% of the coefficient about their median in
  the products of the previous reduction (the final products differ by
  0.01 or less).
* **Near halo of LRS at one place.** The fit of all distances gives the
  LRS arms 0 to -9% of the halo coefficient at one place (LRS-B blue
  -25 ± 3 × 10^-5), within the relative error of their halo (0.10 to
  0.48). On the four nights the fit of the rows gives medians within
  2.5% (green and red arms) and 4.4% (blue arms; previous reduction).
* **The HRS sky on 2026-11-29.** The sum of the sky that stays in the HRS
  sky fibers is +2.2 to +3.5% of the sky inside 0.5 degree on 2026-11-29,
  and the red arm keeps +2.4 to +2.5% inside 0.95 degree. This is the
  night with the brightest stars ("Sky at the field edge").

**Limits at the field edge**

* **Flux scale of the stars.** The flux scale of a fiber comes from its
  sky lines and from the profile of the sky throughput against the field
  radius. The stars do not follow the sky there in full: beyond 1.15
  degrees they are 7 to 8% faint (night 2026-11-27), and beyond 1.05
  degrees (18% of the fibers) their flux has slopes of 2 to 3% inside an
  arm against Gaia XP (blue rising, green and red falling; four nights).
  Two models that give the stars the wavelength dependence of the sky
  failed the test against Gaia XP ("Sky at the field edge"). The cause of
  the difference between sky and stars is not known.
* **Blue arms.** A blue arm has no profile of its own: it uses the mean of
  its partner arms. With the shape of the sky inside the arm, the sky that
  stays in the sky fibers of the LRS blue arms is within 1.2% at all radii.
  The flux scale of the stars keeps the mean of the partner arms.
* **Ends of the arms.** The first part of the LRS blue arm (below 3910 A)
  and the last part of the blue and green arms keep up to 11% of the sky
  beyond 1.15 degrees and up to 6% inside it.
* **Sky continuum beyond 9000 A.** With the shape of the sky, the
  continuum of the sky fibers beyond 1.05 degrees was still over-subtracted
  by 1.4 to 3.9% of the continuum at 9000 to 9500 A in a test on the
  night 2026-11-27, where the sky lines are right within 0.5%: an additive
  term. The table of this reduction has lines and continuum together and
  does not show it.
* **Outermost part of the HRS field.** The scatter of the sky throughput
  against the field radius does not cover all fibers at the edge of the
  HRS field. In the bin at 1.26 to 1.30 degrees (44 to 49 targets) the
  shrinkage still takes 6.8% (HRS red) and 8.2% (HRS green) of the
  targets for failed measurements and gives them the profile (13.3% and
  11.8% with one scatter for the field). The sky lines of such a target
  can keep 20 to 30% of their flux. In the LRS arms the fraction is 0.0 to
  0.7% in all bins beyond 1.15 degrees ("Sky at the field edge").
* **HRS.** The sum of the sky that stays in the HRS sky fibers is -0.2 to
  +0.9% of the sky inside 1.2 degrees on 2026-11-26 and 2026-11-27, -0.7
  to +1.8% on 2026-11-28 and -1.0 to +4.8% on 2026-11-29. The excess of
  the last night is not an effect of the field edge: it is the light of
  bright neighbor fibers ("The HRS sky on 2026-11-29" above). Beyond 1.20
  degrees the value is +0.9 to +7.8% on three nights.
* **No test on another night.** The profile, the shape and the scatter
  against the field radius were designed on the four public nights. The
  test of the scatter with four exposures of LRS-A red is on one of these
  nights (2026-11-29).

**Limits of the wavelength scale**

* **LRS green and red arms.** After the tilt and the curve, a window of
  sky lines has an offset of up to 0.38 km/s in the green arms (0.02
  pixel) and 0.53 km/s in the red arms (0.03 pixel; the blue end of LRS-B
  on 2026-11-27). The first window of the red arms (7230 to 7430 A) is
  +0.1 to +0.5 km/s on all nights. The slope of the green arm of LRS-A on
  the test night 2026-11-29 is -0.17 km/s per 1000 A.
* **Starlight against sky lines.** The zero point of a product comes from
  lamp light and sky light, which fill a fiber in another way than a star.
  The atmospheric B band in the spectra of bright stars is 0.25 to 0.54
  km/s redder than the sky lines of the same window in the green arms of
  LRS: +0.46 and +0.39 km/s after the correction of the scale (-0.33 and
  +0.09 before it). The water band gives -0.00 and -0.28 km/s in the red
  arms (the A band does not fit the line model of the script, so the red
  arms use a water band).
* **HRS.** No tilt correction: the slope of the red arm is -0.6 to -0.7
  km/s per 1000 A (0.3 km/s over the arm; reduction of 2026-11-30), and
  the sky slope of one exposure has an error of 0.4 to 1.2. The comb
  wavelengths of HRS are 3.5 to 6.7 km/s redder than those of LRS for the
  same lines (3.0 to 8.7 km/s against LRS-A blue); the zero point of an
  exposure removes a constant.
* **Blue arms.** No sky lines for a test of the scale inside the arm. The
  shifts of the single fibers are those of the green arm, as velocities.
  In the LRS blue arms the few sky lines ask for 0.32 of these shifts.
  They are a biased measure: the stars ask for 0.8 to 1.15 of the shifts
  in each of three parts of the arm, also in the part with these sky
  lines, and in HRS the two halves of the blue arm need the same shift.
  The rest in LRS is at most 0.2 of the shift, 0.08 km/s rms (0.004
  pixel). The sky fibers of the LRS blue arms scatter by 0.025 pixel about
  the applied shifts, with a noise of 0.019 pixel. The offset against Gaia
  along the slit in the blue arm of LRS-B is +0.42 ± 0.11 km/s in this
  reduction (+0.32 ± 0.11 in the previous reduction, +0.44 ± 0.11 in the
  four-night reduction of 2026-12-01 and +0.03 ± 0.13 before these
  shifts; 394 stars, 377 of them from one night).
* **Templates.** The velocity zero point depends on the templates by 0.1
  to 1 km/s. With the library two green arms are 0.20 and 0.38 km/s above
  Gaia, and the stars with the hottest templates of the Gaia sample are
  0.1 to 0.5 km/s below it in three arms (HRS blue and red, LRS-B blue).
  In LRS the offset against Gaia changes by 0.4 to 0.7 km/s
  with the color of the star in the blue and red arms, and by 0.3 to 0.5
  km/s along the slit or with the field radius in some arms (240 to 400
  stars, most of them from one night). The velocity of a luminous cool
  star in the red arm can be wrong by several km/s. The library is 69 MB
  and is not in the repository.

**Limits of the data**

* **Four nights in bright time.** All values are from 90 exposures of
  four nights between full Moon and last quarter (the Moon is 101 to 145
  degrees from the Sun). Distributions over seasons, dark time and other
  fields do not exist yet. No star has observations on two nights.
* **Blue end.** Below about 3950 A the comb has no detected lines and the
  lamp flat has less than 100 e- per pixel (raw frames, "Annotated
  frames"). The wavelengths, traces and flat field are extrapolated there.
  The arc lines start at 3857 A. The comb line lists of the spectrographs
  differ by up to 22 km/s below 3950 A.
* **Zero point of the HRS blue arm.** The night sky has no emission lines
  from 3918 to 4361 A. The zero point of an exposure is the comb drift plus
  one offset for all nights, which comes from the stars in the blue and
  green arms. Size: against Gaia the arm is within 0.11 km/s on each night;
  against the green arm it changes by 0.09 km/s from exposure to exposure.
  The zero point of the single fibers has no measurement with sky lines:
  the fibers take the shifts of the green arm, and the stars give an upper
  limit of 0.021 pixel (0.11 km/s) for their scatter against the green
  arm (0.08 pixel before these shifts).
* **Zero point of the LRS blue arms.** An LRS blue arm has a sky zero point
  of its own in 13 of 90 exposures, with an error of 0.8 km/s. The stars
  in its blue arm are within 0.22 km/s of the green arm (median: -0.02
  km/s in LRS-A, -0.22 km/s in LRS-B).
* **Resolving power of the blue arms.** The blue arms have no isolated sky
  line: the line spread function of the calibration has no test there. In
  HRS the sky lines are 2 to 9% wider than the calibration gives.
* **Faint stars in bright time.** For a star of G = 16.5 to 18.5 the blue
  arm has a step of 6 to 7% against the green arm (10 to 12% before the
  common flux scale; three-night reduction). The sky is 2 to 5 times the
  light of such a star, and a blue arm has no sky lines for the sky
  throughput of its fibers. The S/N of a faint star is 4 to 18% lower
  against the calculator than that of a bright star.

**Limits of the method**

* **Flux scale of a fiber.** The flux scale of the three arms is the sky
  throughput of the fiber from the sky lines of the red arm. For a bright
  star this value has an error of several percent: it is a gray error of
  the spectrum (the test removes one gray value per star).
* **Offset of each fiber.** The model error of the sky has a term for an
  offset of a sky fiber that does not depend on the sky. With the halo
  model of this reduction its median is 0 in all arms; the 84th
  percentile is 0.65 and 1.08 e- per pixel in the HRS blue and red arms
  (the medians were 0.8 to 1.6 e- in three arms in the four-night
  reduction of 2026-12-01). The noise of the bias level of a row gives
  0.37 e- per pixel (bias frames, "Detector"). The offset is in the error
  of the products; it is not removed.
* **Sky against the photon noise.** Without the model error, the chi^2 of
  the sky fibers is 1.12 in the red arm of LRS-A, and 4% of its exposures
  are above 1.2. The sky continuum that stays in a sky fiber (1.8 to 2.9%;
  reduction of 2026-11-30) is not a smooth function of the position in the
  field.
* **Sources in sky fibers.** 2 to 11% of the sky fibers of an exposure have
  a source of their own or the halo of a bright neighbor. The sky model
  rejects them; they count in the residual statistics.
* **Detector values.** The gain is level-dependent at the few-percent level
  and its value at low levels is not established.
* **Noise floor of the LRS arms.** The noise floor of bright spectra is one
  value for each spectrograph ("Noise floor of bright spectra"). The HRS
  green and red arms measure it (0.00203 and 0.00208 on the final
  products, from 202 and 347 pairs with S/N above 60; the applied value is
  0.0020), and the HRS blue arm takes their value. The LRS arms
  have 0 to 3 such pairs in four nights: their floor (0.0014) is not a
  measurement on 4MOST data. The errors of bright LRS spectra have no test
  of their floor.
* **Bad detector rows.** The mask has the 10 rows that
  `scripts/measure_detector_traps.py` finds in the frames of the four
  nights. The scan of the final products finds no other row in the blue
  and green arms, but a trap below its threshold (most bright fibers below
  0.6 of a running median) or a trap that appears later is not in the
  mask. In the red arms the scan also finds the rows of the water band
  near 9300 A, a real absorption; it cannot separate a trap at these rows.
* **Twilight flats.** They are a test, not a calibration. As a correction
  of the fiber flat they give no gain for the flux of the stars ("Fiber
  flat on the twilight frames").
* **Fibers with a warning.** 1.5 to 2% of the target fibers have a valid
  spectrum of a positioner that did not converge; the median light in these
  fibers is 0.6 to 0.7 of the others.
* **Sensitivity function.** It needs the Gaia XP spectra of the stars of
  the field: the cycle downloads them, or they must be there before it
  runs. It has the resolution of Gaia and is relative: its level includes
  the light that the median fiber of the exposure loses. An exposure with
  fewer than 9 calibrator stars takes the function of the nearest exposure
  (20 of 270).
* **Tests of earlier reductions.** Some tests were not run again on this
  reduction: the three findings of the comparison with GALAH (resolution,
  side bands, second measurement), the velocities of the parts of the red
  arm and of the blue arm, the stars at the field edge (the two models
  that failed, the gray value by radius on 2026-11-27, the slopes inside
  the arms), the error budget of the flux by field radius, the reduced
  chi^2 of the sky fibers against the light of their neighbor, the
  classes of the hot stars in the color-magnitude diagram, the test of
  the templates against Gaia XP, and the values of the L1 comparison per
  arm. Some values come from the previous reduction and were not measured
  again on the final products: the line test and the row values of the
  halo on the night 2026-11-29, the row values of the four nights, the
  error of the comb drift, the atmospheric band night by night, the
  median gradient of the sky continuum, the flux of the exposure 34
  degrees from the Moon and the error model of the HRS stars with S/N 30
  and more. The text says so at each place. The values of
  the second halo profile at 2 to 20 pitches are in `instruments/qmost`
  and not in this report.
* **Tests of the code.** The unit tests use synthetic data and do not
  cover all of the block reduction after the sky subtraction. The
  regression check on real exposures covers it. The removal of legacy
  code has a test of identical products on four frames of the LRS-A and
  HRS arms of one night; the LRS-B arms have no such test.
* **Errors of the L1 containers.** The pixels of a container are resampled
  to a linear wavelength grid, and neighbor pixels are correlated. The
  inverse variance has no covariance: the S/N per Angstrom from it is 1.26
  times that of the native product (one night; "Unattended runs").
* **Product size.** One arm of one exposure is 142 MB and an L1 container
  329 MB. A night of the three spectrographs is about 60 GB.
* **Operations.** The unattended cycle reduces a night 36 hours after the
  noon of its evening date, when the day calibrations exist. The daily
  schedule on the cluster and the publication of the products are not set
  up. The arms run in three phases (red, green, blue); with all nine arms
  at the same time the largest night would need more than the memory of a
  standard node. The wall time depends on the type of the node: the
  largest night took 3 h 03 min on a node with 40 cores in the final
  reduction, and 2 h 38 min on a node with 48 cores in the previous
  reduction.

## Reproduce

```bash
specforge ingest QMOST ROOT/raw ROOT/ledger.sqlite --since 2026-11-26T12:00:00 --until 2026-11-30T12:00:00
specforge nightly ROOT --since 2026-11-26 --until 2026-11-29 --nproc 6 --cores 24   # with the flux calibration

python validation/report_calibration.py OUT/2026*
python validation/measure_targets.py OUT/2026* --out targets.json
python scripts/build_template_library.py --out LIBRARY.npz    # once; needs Payne Zero (an environment of its own)
python validation/measure_velocities.py measure OUT/NIGHT --arms ARM --out rv_NIGHT_ARM.csv \
    --library LIBRARY.npz --continuum model --method forward                             # each night and arm
specforge gaia-reference OUT/2026* --out GAIA --xp
python validation/measure_velocities.py summarize rv_*.csv --out rv.json --gaia GAIA/targets_gaia.csv
specforge flux-calibrate OUT/NIGHT --gaia GAIA --out fluxcal_NIGHT --residuals   # each night
python validation/check_flux_repeats.py fluxcal_*/fluxcal_residuals.npz
python validation/check_flux_trends.py fluxcal_*/fluxcal_stars.csv --reduced OUT/2026* \
    --residuals fluxcal_*/fluxcal_residuals.npz --out flux_trends.json
python validation/check_photometry.py fetch fluxcal_*/fluxcal_stars.csv --out SKYMAPPER
python validation/check_photometry.py test fluxcal_*/fluxcal_residuals.npz --gaia GAIA \
    --photometry SKYMAPPER --out photometry.json
python validation/measure_telluric_zero.py OUT/2026* --arms ARM --out telluric_ARM.json    # LRS green and red arms
python validation/measure_snr_etc.py measure OUT/2026* --gaia GAIA/targets_gaia.csv --out snr.csv
venv_etc/bin/python validation/measure_snr_etc.py predict snr.csv --out snr_etc.json --stars snr_etc.csv
venv_etc/bin/python validation/measure_snr_etc.py predict snr.csv --out snr_etc_guide.json --seeing guide
venv_etc/bin/python validation/measure_snr_etc.py predict snr.csv --out snr_etc_focal.json --seeing focal
python validation/report_targets.py targets.json --velocities rv.json --fluxcal fluxcal_*/fluxcal_summary.json \
    --telluric telluric_*.json --snr snr_etc.json
python validation/check_velocity_errors.py measure OUT/2026* --tables RV_DIR --library LIBRARY.npz \
    --arm ARM --out halves_ARM.csv                                                       # each arm
python validation/check_velocity_errors.py summary halves_*.csv --out velocity_errors.json --gaia GAIA/targets_gaia.csv
python validation/check_halo_residuals.py OUT/2026* --arm ARM --rows 64 --out halo_residuals_ARM.json

python validation/check_line_widths.py OUT/2026* --out line_widths.json
python validation/check_sky_throughput.py OUT/2026* --fluxcal fluxcal_*/fluxcal_stars.csv
python validation/check_sky_throughput.py OUT/NIGHT --radius ARM --wavelength ARM
python validation/check_sky_line_regions.py OUT/NIGHT LRA_GREEN \
    --windows 5570-5585 5860-6000 6280-6400 6450-6620 6820-7100
python validation/check_sky_line_regions.py OUT/NIGHT LRB_RED \
    --windows 7230-7430 7700-8110 8270-8560 8750-9100 9300-9480
python validation/check_comb_scales.py OUT/2026* --windows 6
python validation/check_arm_overlap.py RAW/20261126 OUT/20261126/calib LRA

python validation/check_equivalent_widths.py repeat OUT/2026* --velocities rv_*.csv --out ew_repeat.json
python validation/check_equivalent_widths.py galah OUT/2026* --velocities rv_*.csv --gaia GAIA/targets_gaia.csv \
    --cache GALAH --out ew_galah.json
python validation/check_redshifts.py targets OUT/2026* --out z_targets.csv
python validation/check_redshifts.py catalogs z_targets.csv CATALOGS
python validation/check_redshifts.py match z_targets.csv CATALOGS --out z_matches.csv
python validation/check_redshifts.py measure z_matches.csv OUT/NIGHT --out z_lines_NIGHT.csv   # each night
python validation/check_redshifts.py summarize z_lines_*.csv --matches z_matches.csv --out z_summary.json

python validation/check_regression.py OUT/20261127 --identical                   # against validation/reference/
python validation/compare_products.py OUT/NIGHT OTHER_RUN/NIGHT                  # identical products of two runs
specforge compare OUT/NIGHT L1/NIGHT compare.json --reader-b l1                  # native products against L1 containers

python validation/check_twilight_flat.py RAW/20261126 OUT/20261126/calib LRA
python validation/check_box_extraction.py RAW_FILE OUT/NIGHT/calib PRODUCT
python validation/check_velocity_regions.py OUT/20261126 LRA_RED --gaia GAIA/targets_gaia.csv
python scripts/measure_halo_regression.py RAW/20261126 OUT/20261126/calib LRA_GREEN \
    --also RAW/20261127 OUT/20261127/calib --extraction second --pitches 34
python scripts/build_halo_rows.py halo_design_*.json --test halo_test_*.json --previous TABLE --out halo_rows.json
python scripts/measure_fiber_gain.py RAW/20261127 LRA_GREEN
python scripts/measure_detector_traps.py RAW/2026* --kind science --out traps_science.json   # and --kind traceflat
python validation/measure_noise_floor.py OUT/2026* --out noise_floor.json
```

`OUT` is `ROOT/reduced` and `L1` is `ROOT/l1`. `report_targets.py` and
`report_calibration.py` print the tables of this report. `specforge
nightly` makes the Gaia reference and the sensitivity functions of each
night (`ROOT/gaia/<night>`, `ROOT/sensitivity/<night>`); `specforge
gaia-reference` and `specforge flux-calibrate` do the same by hand, for
the residual curves of the tests. Both need the extra `fluxcal` (GaiaXPy).
`check_photometry.py fetch`, `check_equivalent_widths.py galah` and
`check_redshifts.py catalogs` need a network connection. The exposure time
calculator needs an environment of its own (`operations.md`). The template
library needs Payne Zero (https://github.com/tingyuansen/payne-zero) and
is 69 MB; without `--library` the velocity script downloads PHOENIX
templates, which give other values for cool stars in the red arms
("Velocities").
