# Algorithms

A raw spectrograph frame is not yet a spectrum. The detector adds an offset
and noise, the optics scatter light, and each pixel has its own response.
The wavelength of a pixel is unknown until a lamp calibrates it. A reduction
removes these effects in a fixed order, because each step needs the products
of earlier steps.

`specforge` reduces the raw frames of 4MOST (ESO instrument `QMOST`) to
Level 1 spectra. 4MOST has three spectrographs (LRS-A, LRS-B and HRS), each
with a blue, a green and a red arm. This document describes each step of the
reduction: the problem in the data, the method, its parameters, the reasons
for the choices and the checks. The section titles give the functions and
modules.

Part A holds the general steps and Part C the fiber chain: one block of lamp
flats, one comb frame and the frames of the calibration fibers give the
calibrations. These are the fiber traces and the profile (C1), the fiber
flat, the fiber identities and the wavelengths (C3, C10). The extraction
corrects flexure, scattered light and the halo of bright fibers (C2). The
sky fibers give the sky model, per-fiber corrections and the wavelength zero
point (C4). C5 gives the products. Section C10 gives the steps for the dense
slit and the comb of 4MOST. The other sections describe measurements on the
products: the relative sensitivity from Gaia XP spectra (C6, C11), the
velocities of single stars (C12) and the S/N against the exposure time
calculator (C13).

The section numbers are stable labels, because other documents cite them.
Some labels are not used: the letter B, and the numbers C7 to C9. Measured
results are in `validation_4most.md`.

## Conventions

* Images are `[spectral row, spatial column]`: the dispersion runs along axis 0.
  The dispersion of a raw 4MOST frame runs along the x axis, so the
  instrument sets `Detector.transpose`. It sets `Detector.flip` for an arm
  whose wavelength decreases with x: the wavelength then increases with the
  row in every arm (C10).
* Pixel values are electrons. Each image has a variance image (e-^2) and a bit
  mask (`MASK_BAD = 1`, `MASK_SAT = 2`).
* Wavelengths are vacuum Angstrom. `vac_to_air` and `air_to_vac` convert
  (Morton 2000 and the VALD3 inverse).
* An arm is one camera of one spectrograph, for example `LRA_GREEN`. Some
  names in the code call an arm a setup (for example `SETUP_STATUS`).
* A frame is one arm of one raw file (C10). The frame identifier is the start
  time of the exposure, for example `20261127T051215`.

## Part A. General steps (`specforge.core`)

### A1. Detector (`core.detector`)

A raw frame gives counts in detector units (DU) above an electronic offset,
the bias. Later steps need electrons, the noise of each pixel and a mask of
bad pixels. Thus `preprocess` converts each frame into electrons, with a
variance image and a bit mask.

1. **Amplifiers and bias.** Each 4MOST detector has one amplifier per
   quadrant, each with its own bias, gain and read noise
   (`Detector.amplifiers`). Each amplifier has overscan columns next to its
   data. They are read out but receive no light. The bias of a row is the
   mean of these pixels within 4 robust sigma of their median
   (`amplifier_bias`): the counts are integers, and a median would have
   steps of 0.5 DU. A running median (`Detector.overscan_smooth` rows;
   default 51) and a boxcar of one third of that length then smooth the
   bias vector of each amplifier.
2. **Gain.** The gain converts DU to electrons. `preprocess` multiplies the
   data of each amplifier by its gain in the instrument description. These
   gains are measured values. The pipeline does not use the header values
   (`validation_4most.md`, "Detector"). `scripts/measure_fiber_gain.py`
   measures the gain and the read noise of each amplifier by the
   photon-transfer method from pairs of lamp flats. It compares the scatter
   of the difference of two flats with their mean level, at the pixels of
   the fiber centers. It selects the same detector configuration and flat
   block as the pipeline.
3. **Variance and mask.** The variance is max(counts, 0) + read noise^2: the
   photon noise plus the noise of the readout. Pixels at or above the
   saturation level of the raw frame get `MASK_SAT`. The bad rows of the
   detector (`Detector.traps`) get `MASK_BAD`: dead runs, and charge traps
   that take a few to 60 electrons from each pixel of their row that passes
   them. The flat field does not remove a trap (the loss is not in
   proportion to the light), and in a faint spectrum it is a false
   absorption line at one row. `scripts/measure_detector_traps.py` finds
   the bad rows in the lamp flats and in the science frames
   (`validation_4most.md`, "Detector").
4. **Mosaic and orientation.** The result is the mosaic of the data regions
   of the amplifiers without the strips between them. `Detector.transpose`
   and `Detector.flip` then give an image with the dispersion along the rows
   and wavelengths that increase with the row.
5. **Stacking** (`combine`). As an option, `combine` first scales each frame to
   the median level of the stack (lamp flats change slightly from frame to
   frame). For each pixel, the result is the mean of the values within 4 sigma
   of the median. The sigma comes from the propagated variance. A parallel
   numba kernel does this step.

### A2. Observing log (`core.obslog`)

Each step needs the right frames, so the pipeline first classifies them.
`scan` reads the header of each FITS file of a directory. One 4MOST file
gives three frames, one for each arm (C10). The instrument gives these
values for each frame:

* the arm: the spectrograph and the color, for example `LRA_GREEN`;
* the frame type, from the header keyword `DPR TYPE`: `traceflat` (the lamp
  flat, `FLAT,DAY`), `arc` (`WAVE,DAY`: for 4MOST this is the comb in all
  fibers), `simarc` and `simcomb` (the arc lamp and the comb in the
  calibration fibers only), `science`, `twilight`, `bias` and `dark`;
* the object, the exposure time and the mid-exposure time.

The frame type selects the step. Lamp flats give the traces and the fiber
flat (C1, C3). The comb frame and the frames of the calibration fibers give
the wavelengths (C3, C10). The pipeline does not use the twilight, bias and
dark frames; it only reports them.

The mid-exposure time also gives the barycentric correction (to the
barycenter of the solar system). `barycentric_correction` uses astropy with
the IERS table of the astropy package. It does not download a table. The
error from this is much less than 1 m/s.

### A3. Scattered light (`core.background`)

The optics scatter part of the light into a smooth glow over the detector.
This glow adds to every trace (the strip of one fiber on the detector). The
gaps between the traces receive mostly this light, so they measure it.

`scattered_light` measures the light between the traces in bands of 16 rows.
Each gap between two traces gives one value:

* a wide gap (8 pixels or more): the median of its central half;
* a narrow gap (in 4MOST the gap of a dead fiber): its minimum. The wings of
  the adjacent traces contaminate a narrow gap least at its deepest point.

An option replaces each gap value by the median over adjacent gaps
(`gap_median`). A gap next to a very bright trace contains the wing of that
trace, and the median rejects it. The fiber pipeline uses 5 gaps.

The gaps at the detector edges are not used: they can contain light of a
trace that is only partly on the detector. A shape-preserving cubic (PCHIP)
interpolates the gap values across the columns. Two gaps give linear
interpolation. Trace pixels cannot replace a background measurement. A band
with fewer than two gaps takes the linear interpolation of the nearest
measured bands along the rows. The function refuses an image without any
such band. Beyond the outermost gaps, the value is constant. A Gaussian of 48 rows then
smooths the result along the rows.

The fiber pipeline subtracts this model from all frames (C2, C3). The gaps
of the dense slit of 4MOST are the gaps between the slitlets (C10).

### A4. Line lists and line centers (`core.wavecal`)

An arc is an exposure of a lamp with emission lines of known wavelength; here,
thorium-argon (ThAr). The wavelength calibration matches the lines of an arc
to a catalog. Thus it needs an accurate catalog and accurate centers of the
detected lines. In 4MOST the arc lamp reaches only the calibration fibers.
All fibers get the lines of a comb, and the same tools find and match them
(C10).

* **ThAr lines** (`src/specforge/data/linelists/thar_vacuum.csv`; builder
  `scripts/build_thar_linelist.py`):
  * 3785-6915 A: Lovis & Pepe (2007), the HARPS lamp lines (the most accurate
    set);
  * outside that range: the FTS lamp lines and the thorium Ritz wavelengths of
    Redman et al. (2014), and the NIST Ar I/II lines.

  If two lines are closer than 0.01 A, the line of the source with the higher
  priority stays.
* **Blends.** Lines closer than the resolution of the spectrograph merge into
  one detected line, a blend. `linelist_for_resolution` replaces each line by
  the intensity-weighted centroid of all lines within 2 FWHM. It drops a line
  that makes less than 80% of its blend. The pipeline uses this function for
  the arc line list of each arm, at the nominal resolving power of the arm
  (`FiberArm.resolution`). `identify_and_fit` (A5) has a second blend guard.
* **Line centers** (`find_lines`). A candidate is a local maximum more than
  `nsigma` above a smooth background (running minimum, then running median).
  A weighted Gaussian fit (Gauss-Newton, numba) gives its center and error.

### A5. Wavelength solution (`core.wavecal`)

The wavelength changes smoothly along a trace. Thus a polynomial, fitted to
the identified lines, gives the wavelength of every row. `WaveSolution` is a
Chebyshev polynomial of the row: the solution of one fiber. The model that
all fibers share is the joint fit of C3.

`identify_and_fit` matches each detected line to the nearest catalog line
(the identification). It accepts a match if two conditions are true:

1. the distance is less than the tolerance;
2. no second catalog line is within max(2 x tolerance, 1.2 FWHM) (blend guard).

The first two iterations use a degree of at most 3. The tolerance starts at
2.5 pixels. It then decreases to 4 x the rms, but not below 0.25 pixels. Each
fit iterates a 3-sigma clip. The option `exclude` removes given catalog lines
from the fit after the identification has converged. These lines still count
in the blend guard. The fiber pipeline uses this option for blends (C3).

The match needs a first solution that is correct within the tolerance. For
the arc lines of a calibration fiber, it is the solution of a checked night
(the seed; C3, C10). For the comb lines, it is the solution of the last
solved fiber along the slit (C10).

### A6. Spectrum container (`core.spectrum`)

The extraction gives, for each fiber, a spectrum with its errors and
calibration arrays. The pipeline and all later steps use one container for
them, the class `EchelleSpectrum`. It holds one array per quantity, with the
shape (fibers, rows): `WAVE`, `FLUX`, `ERR`, `FLATERR`, `SKY` and `BLAZE`.
`FLATERR` is the part of `ERR` that the exposures of a field share (the sky
model error and the error of the crosstalk correction; C5). A stack adds
`FLATERR` linearly over its exposures, because the shared error is fully
correlated between them. The table `ORDERS` holds values for each fiber
(C5). The names come from the class: one "order" is one fiber, and the
column `ORDER` has its slit position.

`resample_counts` moves counts per pixel to another wavelength grid, as a flux
density. The stack (`stack`, C5) and the L1 container (`ops.l1`) use it. Let
an output pixel be between the input pixels j and j+1, with the weight t.
Then its variance is `(1 - t)^2 v_j + t^2 v_j+1`. `pixel_width` gives the
pixel widths for this conversion from the complete wavelength array: widths
from an array without its masked pixels are too large next to a gap.


### A7. QC metrics (`core.qc`, `validation/telluric.py`)

A reduced spectrum needs three kinds of checks: its velocity, the zero point
of its wavelengths, and the agreement of its errors with its noise. The
functions of `core.qc` and of the validation module `validation/telluric.py`
serve the first two checks, in the scripts of the validation. Telluric
lines, the absorption lines of the atmosphere of the Earth, enter both.

**Velocities.**

* `ccf_shift` uses the weighted correlation coefficient. At each shift,
  it removes the template mean and normalizes by its variance over the
  observed window. Changes of line power at the window edges cannot
  determine the velocity. The data window must have template coverage at
  every trial shift. A constant spectrum gives no measurement.
* `telluric_free_pixels` (`validation/telluric.py`) gives the pixels outside the atmospheric bands. The
  mask stays in the observed frame. It covers 6865-6935, 7590-7700 and
  8925-9005 A. The water mask extends beyond the telluric zero-point fit
  window to include the remaining lines in the shipped list and their
  wings. A velocity search keeps the masked pixels in place with zero
  weight; deleting them would interpolate across the excluded band. This
  mask does not remove every weak telluric line.
* `validation/measure_velocities.py` measures the velocity of each target
  fiber in each arm: a search with `ccf_shift` over the templates, then
  (with `--method forward`) a fit of the template, shifted and multiplied
  by a smooth continuum, to the spectrum. Its error comes from the
  curvature of chi^2 (for a hot template, from copies of the spectrum with
  added noise). Atmospheric bands have zero weight in both steps. The
  velocities of C12 come from this tool.
* `continuum_normalize` divides a spectrum by a running percentile (the
  velocity tools use it). Masked pixels stay masked. A value of 0 would act
  as a deep line at a fixed pixel. The masked rows that two exposures share
  would then pull their velocity difference toward 0.
* `phoenix_template` (`validation/measure_velocities.py`) makes a
  continuum-normalized PHOENIX-ACES template (Husser et al. 2013) for a
  wavelength range and a resolving power. It downloads the source files
  once into a cache directory.

**Telluric zero point.** Telluric lines are at rest in the observatory frame.
Thus their apparent shift measures the wavelength zero point of the
starlight, with no stellar template and no reference catalog.

* `telluric_model` (`validation/telluric.py`) gives a model transmission of one band from HITRAN lines
  (builder `scripts/build_telluric_linelist.py`): the O2 A band, the O2 B
  band, or the H2O band W (8925-8986 A; `TELLURIC_BANDS`). The model lines
  have a Gaussian profile. The band edges lie between lines.
* `fit_transmission` (`validation/telluric.py`) fits a resolved atmospheric template to
  one spectrum. It scales the intrinsic transmission by the fitted
  column before convolution with a Gaussian line-spread function. It fits
  the velocity, resolving power and quadratic continuum on native pixels.
  The covariance includes the fitted width, column and continuum. Excess
  residual variance increases the parameter errors. The returned full
  covariance uses velocity, ln(resolving power) and ln(column scale).
  Missing samples stay excluded. Fits with poor coverage, unconstrained
  parameters or a parameter at a search boundary give no measurement.
* `validation/measure_telluric_zero.py` uses both functions on the target
  fibers with `QUALITY` 0 and a high S/N (`--min-snr`). It makes the
  resolved template of each band with `telluric_model` and fits each band
  that the arm covers completely. The fit of the resolving power and of the
  column matters: a band is not symmetric, and a model with the wrong line
  width or depth moves the velocity. Stellar lines in a band move the value
  of one star; the median over many stars is the zero point. The script
  applies no correction: the result is a test of the zero point
  (`validation_4most.md`).

**Errors.** The test of the errors is not in `core.qc`.
`validation/measure_targets.py` takes two consecutive exposures of one field.
It divides the difference of the two spectra of a target by their combined
reported error. A running median of 201 pixels of both spectra removes
changes of throughput and seeing first. The robust standard deviation of
this ratio is 1 if the errors are correct (`validation_4most.md` has the
values). The test cannot see an error that both exposures share, for
example the noise of the fiber flat.

## Part C. Fiber spectra (`specforge.fiber`)

A fiber spectrograph collects the light of many fibers on one slit. Each
fiber sees one target, a patch of blank sky, or a calibration lamp, and the
spectra lie side by side on the detector. Three properties set the method.
The profiles of adjacent fibers overlap, so the extraction fits neighbors
together. The sky comes from separate sky fibers. Each fiber has its own
throughput and wavelength zero point.

A run first selects the calibration frames (C3). This document describes C1
and C2 before the rest of C3, because C3 uses their extraction for the flat,
the arc lamp and the comb.

### C1. Fiber traces and profile (`fiber.trace`)

The extraction (C2) models each detector row as a sum of fiber profiles.
Thus it needs the center, the width and the shape of the profile of every
fiber at every row. The lamp flat gives them, because it lights the fibers
with a smooth spectrum. `trace_fibers` works on the stacked lamp flat:

1. The peaks of the background-subtracted spatial cut of the central row band
   are the seeds.
2. It follows each seed up and down the detector.
3. A 2D Chebyshev polynomial of the row and of the seed position models the
   centers and widths of all fibers. Each fiber also gets a constant offset.

`refine_profiles` then fits a Gaussian (a parabola in log flux) to the core of
each fiber, in bands of 32 rows. This gives the center and the width sigma of
each fiber. One empirical profile, in units of sigma, describes all fibers.

`profile_template` gives a first profile: it bins the light near each fiber.
This profile is too wide, for two reasons:

* Each pixel averages the profile over its width, and the extraction averages
  over the pixel again. The error is largest where the profile falls steeply.
* The fiber pitch is the distance between adjacent fibers. Halfway between
  two fibers, the neighbor fiber adds as much light as the fiber itself. The
  pitch of 4MOST is 5 sigma (C10), so this point is at 2.5 sigma.

The binned profile is therefore too high in the wings and too low in the core.

Thus `fit_profile_template` fits the profile to the flat jointly with all
fibers. Each pixel is the sum of the fibers that reach it. With the fiber
amplitudes of the extraction fixed, the profile (linear between knots every
0.1 sigma) is a linear least-squares problem. The fit uses the pixel model of
the extraction: 5 sub-pixel samples and a window of 4 sigma. Let u be the
distance from the fiber center. A flat with a regular pitch cannot separate
the profile at u from the profile at (pitch - u). Beyond 3 sigma the profile
is therefore the Gaussian continuation of its value at 3 sigma. The fit
needs the amplitudes, and the amplitudes need the profile. Thus the pipeline
alternates the fit and the extraction twice. A wrong wing makes the 6-sigma
rejection remove good wing pixels of bright stars, a different set in each
exposure (`tests/test_fiber.py` has a known-truth case).

### C2. Extraction (`fiber.extract`, `fiber.pipeline`)

The profiles of adjacent fibers overlap, so a sum over a fixed window would
mix the light of neighbors. Thus the extraction fits all fibers of a row
together. Before the fit, the pipeline corrects the trace positions and
subtracts the scattered light. After the fit, it treats cosmic rays, the
noise of bright spectra, the halo of bright fibers and saturated fibers.

**Trace shift (flexure).** Flexure (small mechanical motions in the
spectrograph) moves the spectra on the detector. The fibers of a science
frame can lie a fraction of a pixel from the fibers of the lamp flat.
`trace_offset` (`fiber.trace`) measures the shift in bands of 50 rows: a
linear fit of the profile and its derivative to each bright fiber. The
flux-weighted median of the offsets is one shift for all traces. The pipeline
measures it twice (the second time with the shifted traces) and writes it as
`SF TRACE_SHIFT_PX`.

**Scattered light and fit.** `fiber_background` measures the scattered light
between the fibers (A3; fiber edges at +-3.5 sigma). It takes the median over
5 adjacent gaps, because the gaps next to a bright star or a lit calibration
fiber contain its wing. After its subtraction, `extract_fibers` fits the
amplitudes of all fibers of a row together, with pixel-integrated template
profiles. Each fiber overlaps at most `bw` neighbors on each side, so the
normal matrix of one row is banded. A banded Cholesky solver gives the
amplitudes. Their variances are the diagonal of the inverse matrix, from a
recursion on the band (Takahashi et al. 1973). The weights come from the
model: the fitted fibers plus the subtracted background (photon noise) plus
the read noise.

The function rejects pixels more than 6 sigma from the model. The threshold
includes two model errors. The first is 5% of the model (profile-shape errors
on bright frames). The second is 2% of the peak of the brightest fiber at the
pixel. Starlight has narrower wings than the lamp flat. Without the second
error, the rejection removes good wing pixels of bright stars and biases
their flux (`tests/test_fiber.py` has a known-truth case). `extract_exposure`
then divides each spectrum by the fiber flat (C3).

**Cosmic rays.** A cosmic ray that covers the whole profile of one row
agrees with the profile, so the fit of the row keeps it. In the extracted
spectrum it is a spike of 1 or 2 rows, narrower than the line spread
function. `cosmic_ray_rows` marks a row when two conditions are true:

* its flux is more than 6 errors above the running median of 5 rows;
* this excess is also more than half of its excess above the running median
  of 41 rows (the continuum).

The error includes a model error of 1% of the flux: bright spectra have
structure at the scale of one row beyond their errors. A line with a FWHM of
3 rows or more keeps at least 60% of its peak in the median of 5 rows. Thus a
line does not pass the second condition. The function also marks the rows
next to a marked row if their excess is more than 3 errors. Marked rows get
no value; `SF CR_ROWS` gives their number.

**Noise floor.** Bright fiber spectra have noise beyond the photon noise
(modal noise of the fibers, variable fringing). `extract_exposure` adds
`noise_floor * flux` in quadrature to `ERR` (`FiberArm.noise_floor`, one
value per spectrograph, in the header as `SF NOISE_FLOOR`).
`validation/measure_noise_floor.py` measures it from one target in the same
fiber in two consecutive exposures with a S/N above 60 in both: a running
median of the flux ratio absorbs changes of throughput and seeing, and the
floor is the value for which the median over the pairs of the reduced
chi^2 of the differences is 1 (the chi^2 of a pair is the median over its
pixels divided by 0.4549, so lines and cosmic rays do not count). The HRS
value is such a measurement; the LRS arms have too few bright pairs
(`validation_4most.md`, "Known limits"). The term is independent between
exposures, so the test of the errors with two exposures (A7) includes it.

**Halo crosstalk.** The image of a fiber has a faint halo far beyond the
profile of C1. Thus a bright star adds light to the spectra of other fibers.
The model puts light of each fiber into its neighbors on the slit. In the
extracted spectra, fiber `k` contains `c1 * L_k * sum_j w(d_kj) F_j`
(`neighbor_light`):

* `d_kj` is the distance in fiber pitches;
* `F_j` is the spectrum of fiber `j`, smoothed along the dispersion (see
  "Halo along the dispersion" below);
* `w` is the halo profile of the instrument (`FiberArm.halo_profile`,
  `w(1) = 1`). `halo_weight` interpolates log `w` linearly between the
  tabulated distances. Beyond the last distance, `w` falls linearly to 0 over
  two pitches;
* `c1` has no unit: the fraction of the light of a fiber that its next
  neighbor receives, for an extraction with uniform weights;
* `L_k` is the leak factor of fiber `k` in each row (`extract_fibers`): the
  response of the fit to a flat pedestal, relative to uniform weights. The fit
  weights the pixels by the model variance. A bright fiber has less weight in
  its center, so it picks up more of a pedestal (`tests/test_fiber.py`). The
  leak factor keeps the correction valid for faint and bright fibers alike.

`fit_crosstalk` (`fiber.pipeline`) measures `c1` of an arm from the sky
fibers. Each sky fiber gives one point: its median excess over the sky model,
and its median `L_k * sum_j w(d_kj) f_j`. A line through the points of one
exposure gives `c1`. The function combines the exposures of an arm. The
pipeline applies `c1` as it is (`applied_crosstalk`; `SF CROSSTALK_APPLIED`);
a negative `c1` becomes 0. A block without a fit (no exposure with enough
sky fibers) takes `FiberArm.halo_near` for the far halo, with an error of
100%.

The halo also reaches the gaps between the fibers, where `fiber_background`
measures the scattered light. The scattered-light fit takes the halo of a
bright star in the nearest gaps for scattered light. The smooth model then
spreads this light over the fibers on both sides of the star, and the
pipeline subtracts too much light from them. Thus `extract_with_halo`
extracts each exposure a second time. Before the scattered-light fit, it
removes the halo of the first extraction from the image (`halo_image`: the
halo of every fiber, per pixel). This second extraction gives the final `c1`.
Then the pipeline subtracts `c1 * L_k * neighbor_light` from every fiber.

The variance gets the error of this correction: the relative error of the
halo profile (`FiberArm.crosstalk_rel_err`) and the posterior error of `c1`.
The header has `SF CROSSTALK`, `SF CROSSTALK_ERR` and
`SF CROSSTALK_APPLIED`.

**Halo profile.** Each arm has two halo profiles: the light from a
neighbor at 1, 2, ... fiber pitches relative to one pitch, for the two
steps of the correction, and the relative error of the halo that the model
predicts (`FiberArm.crosstalk_rel_err`).
`scripts/measure_halo_regression.py` measures them from the sky fibers of
many exposures. In a field with hundreds of targets, each sky fiber has
neighbors of many brightnesses at many distances. The continuum of a sky
fiber above the sky model is a linear function of the light of the fibers
at each distance, with one coefficient per distance and one offset per
exposure. A non-negative least-squares fit gives the coefficients; sky
fibers with a source of their own are rejected; a bootstrap over the sky
fibers gives the errors. The profile is the best sequence through the
coefficients that does not increase with the distance (weighted least
squares, pool adjacent violators), to the last distance whose summed
coefficients are above twice their error (`reach`). The variance of the
residuals as a function of the predicted halo gives the relative error.
The pipeline fits the coefficient at one pitch for each night with these
profiles.

1. `FiberArm.halo_image_profile` (12 pitches) is the profile of the halo
   image that the second extraction takes out before its scattered-light
   fit, and of the first `c1`. It comes from the first extraction
   (`--extraction first`).
2. `FiberArm.halo_profile` (22 to 34 pitches) is the profile of the light
   that the pipeline takes from each fiber, and of the final `c1`. It comes
   from the second extraction (`--extraction second`, the two extractions
   of `extract_with_halo`).

The two differ because the halo and the scattered light cannot be
separated far from a star. The gaps between the slitlets carry the far
halo of bright fibers into the scattered-light fit of the first
extraction, which takes a part of it away from the fibers: there the
coefficients end at 12 pitches. In the second extraction the gaps are
clean, and the same fibers show a halo to about 26 pitches. With the
12-pitch profile for both steps, the light that stayed in the sky fibers
followed the light of the fibers at 6 to 20 pitches in all arms
(`validation/check_halo_residuals.py`). Each further halo-removal pass
would move more of the smooth light into the halo: in a third extraction
the coefficients beyond 10 pitches were 25% larger again, and the sky
fibers did not scatter less. Two extractions are the convention of the
pipeline.

**Halo along the dispersion.** The halo of a fiber image is the same in all
directions on the detector. The light that fiber `k` gets from a row of
fiber `j` then spreads over the rows of fiber `k`, and the width of this
spread is the distance of the two fibers across the slit. The halo falls
with the distance `r` from a fiber about as `r^-3.3` (the profile `w`
falls as `d^-2.3` at the first pitches). At the distance `D` (pixels)
across the slit, the light of one row then spreads along the rows as
`(1 + (dy / D)^2)^-1.65` (`along_kernel`). `neighbor_light` smooths the
spectrum of each neighbor with this kernel before it takes the sum
(`FiberArm.halo_along`: the scale of the kernel over `D`; 1 for 4MOST, 0
for a halo in the same row). The distances of `HALO_ALONG_CLASSES` have a
kernel each; a neighbor takes the kernel of the nearest one. Rows of a
neighbor without a value do not enter: the halo of such a row comes from
the rows around it.

Without the kernel, the pipeline took the halo away row by row. The
continuum of a neighbor was right, but each absorption line of a bright
star appeared inverted in the fibers next to it: the sky fibers with a
star above 10000 e- per row at one place had a residual of -0.63 times the
halo coefficient times the lines of the star (HRS green; -0.58 to -0.67 in
the other arms with such fibers), and a reduced chi^2 of 1.4 to 3.9 in all
arms but the LRS-B blue and green arms. A scan of the kernel on these sky fibers
(three nights, free amplitude) gave the scales 6 to 8 pixels at one pitch,
12 at two and 18 at three pitches, and the applied halo coefficient as the
amplitude: the isotropic halo, with no free parameter.

**Row terms of the near halo.** The halo of the nearest fibers is not the
same along an arm, and not the same on the two sides of a fiber. With one
coefficient per arm, the halo at one pitch changes along the HRS arms
from +14% of the coefficient at the blue end to -15% at the red end, and
the two sides differed by up to 4 to 10% of the coefficient. In the LRS
red arms the halo at one pitch rises to 2.5 to 2.9 times the coefficient
above 9000 A (both sides). In the last 8% of the rows of the LRS blue and
green arms, where the dichroic cuts the light, a neighbor gives 6.5 to 41
times the coefficient on its larger side, and one side 1.1 to 7 times the
other: this is not the isotropic halo.

`FiberArm.halo_rows` has four curves along the rows for these terms
(`halo_row_terms`): the light of the fiber one pitch below, of the fiber
one pitch above, of a fiber at 2 pitches and of a fiber at 3 to 5 pitches
(`near_weight` gives the weights between these distances). A curve is a
broken line: the change of the halo coefficient, relative to it. The
weight of a neighbor at the row `y` is `w(d)` plus the row term of its
side and distance. The halo image of the second extraction has the same
terms.

**Near and far halo.** The halo of the fibers within 5 pitches has the
same strength on all nights. `FiberArm.halo_near` is its coefficient: the
value of `c1` of the reduction that the curves were measured on.
`neighbor_light` gives the light of the neighbors in two parts (`parts`):
the fibers within 5 pitches (a fiber between 5 and 6 pitches counts in
part) and the others. The pipeline subtracts `halo_near` times the first
part plus `c1` times the second part.

`fit_crosstalk` fits `c1` of a calibration block as before, with the light
of all neighbors. This value differs by 1 to 15% from night to night. The
far halo follows it: with the fitted value, the light that stays in the
sky fibers does not depend on the fibers at 6 to 12 places (slope of the
change of that light on the change of `c1`: 0.02 ± 0.25 of the value for a
constant far halo). The near halo does not follow it: with the fitted
value for all distances, the light that stayed in the sky fibers at one
pitch was the difference of `c1` to its usual value, one to one, in all
arms (for example 17% of `c1` in blocks of 8 exposures of the LRS-A blue
arm, where `c1` was 15% low). Two other models were tested and are not in
the pipeline: a fit of the far fibers alone (its error is 15 times that of
`c1`), and a fit of the level of the near halo per block from the sky
fibers before the sky subtraction (it did not agree with the products).

The header values `SF HALO_ALONG`, `SF HALO_ROW_TERMS` and `SF HALO_NEAR`
say which halo model a product has; `SF CROSSTALK_APPLIED` is the fitted
coefficient, which the far halo has.

`validation/check_halo_residuals.py --rows 64` measures the terms: the
light that stays in the sky fibers against the light of their nearest
fibers, in 64 parts of the rows, with errors from a bootstrap over the
exposures. `scripts/build_halo_rows.py` fits the broken lines
(`instruments/qmost/halo_rows.json`). The table comes from three nights,
in two steps: from a reduction without the terms, and from block
reductions with the first table and the fixed near halo (`--previous`). A
curve stays only in the sections of the rows where it passes on a fourth
night. A curve stays at or above minus the weight of the profile at its
distance: the halo is not negative. Limits: a curve cannot follow a change
within one part of the rows (96 rows; the edge of the dichroic is
sharper), and below 3900 A the values of the LRS blue arms are not stable.

**Saturated fibers.** A fiber row with a saturated pixel within 2 sigma of the
trace center (`saturated_counts`) gets no value. Its light is unknown, and so
is its halo in the other fibers. Bright stars and the lamp light in the
calibration fibers can saturate. The fiber profile with its
peak at the saturation level gives a lower bound of the counts. Then
`c1 * L_k * neighbor_light` of these bounds gives a lower bound of the halo
in fiber `k` (`halo_near` for the fibers within 5 pitches). A pixel
where this bound is above its error gets no value. Elsewhere the bound
enters the error. `fit_crosstalk` does not use the rows of a sky fiber with
a saturated fiber within the reach of the halo. The header has
`SF SATURATED_ROWS`, the number of detector rows with a saturated fiber.

C4 subtracts the sky from these spectra.

### C3. Fiber flat, identification and wavelengths (`fiber.pipeline`, `fiber.wavecal`)

The science frames of an arm need three calibrations: the fiber flat, the
identity of each trace and the wavelengths. The pipeline makes them from one
block of lamp flats, one comb frame and the frames of the calibration fibers
(C10), with the fit of C2 (`extract_fibers`).

* **Calibration block** (`calibration_block`). Lamp flats with a gap of more
  than one hour belong to different blocks (for example, the afternoon before
  and the morning after a night). The fibers can move between two blocks. A
  combination of their flats then rejects the steep slopes of the fiber
  profiles as outliers, and the fiber flat gets holes. The pipeline uses the
  block nearest in time to the science frames of the arm, and the comb frame
  (frame type `arc`, A2) nearest in time to that block. The frames with the
  arc lamp and with the comb in the calibration fibers are those nearest in
  time to that comb frame (`sequence_frames`, C10).

  First, `calibration_frames` keeps only calibrations with the detector
  configuration of the science frames. `Instrument.detector_configuration`
  defines this key. For 4MOST it is the CCD name, the readout mode and the
  binning. Science frames with different configurations need separate
  runs. Without science frames, the latest flat defines the configuration.
  4MOST refuses a frame without one of these keywords. It also refuses a
  readout mode other than the science mode without binning: the gain and
  the read noise of other modes are not measured.
* **Fiber flat.** The extracted lamp flat of each fiber, divided by the lamp
  spectrum, is the relative throughput times the 1D pixel response
  (`fiber.pipeline.flat_response`). The lamp spectrum is a function of the
  wavelength: the median over the fibers at each wavelength, after each
  fiber is scaled by its throughput. It is not the median at each detector
  row. A fiber is offset from other fibers by tens of rows at a fixed
  wavelength, and the lamp spectrum times the efficiency of the arm is steep
  at the dichroic edges and at the blue end. A flat that is normalized at a
  fixed row has an error of several percent there, different for each
  fiber. The dispersion of a fiber needs no term: the flat and a science
  spectrum have the same counts per pixel for the same flux density. A
  fiber without wavelengths keeps the median at each row.
* **Flat-field noise is not in `ERR`.** The pipeline does not propagate the
  noise of the extracted fiber flat into the science spectra. The median
  normalization also correlates the fibers at one wavelength. Repeat-exposure
  differences cannot measure these errors, because both exposures share the
  flat. For a faint star they are small against its noise; for a very
  bright star they are not. The twilight frames give a test of the fiber
  flat that does not use science frames (`validation_4most.md`, "Fiber flat
  on the twilight frames").
* **Fiber identification.** Each trace must be linked to its slit position
  and its target. `Instrument.slit_layout` gives the slit positions and the
  slitlet of each position (4MOST: 824 positions; C10). `match_slit_layout`
  assigns the traces to these slots by dynamic programming:
  * the expected gap between two traces is one pitch per slot, plus an extra
    gap at each slitlet boundary;
  * a gap that differs from its expected value costs its squared difference
    (in units of 3 pixels);
  * a slot without a trace (a dead fiber) has a fixed cost.

  Without a slit layout the pipeline stops: a numbering of the traces in
  order is wrong after any missing fiber.

  The fiber table of each frame (`Instrument.fiber_table`) then gives the
  target and the type of each slit position: `OBJECT`, `SKY`, `SIMCAL` (a
  calibration fiber) or `UNUSED`. For 4MOST the type comes from the column
  `FIB_USE` of the table `FIBINFO`. The calibration fibers carry the comb
  during a science exposure. A fiber that is not healthy, or whose
  positioner did not move, is `UNUSED`: the catalog entry does not describe
  its light, and its spectrum gets the flag `OFF_TARGET`. A fiber whose
  positioner moved but did not converge keeps its type and gets the warning
  flag `NOT_CONVERGED`: in most cases it has the light of its target at a
  lower level (`validation_4most.md`; `operations.md`, "Quality flags").
* **Arm values.** `FiberArm.wave_range` and `FiberArm.resolution` are priors
  (`instruments.qmost`). The range selects the arc lines. The nominal
  resolving power sets the blends of the arc line list (A4), the line groups
  of the sky zero point (C4) and the templates of the velocities (C12). The
  wavelength solution of each night gives the range of the data.
* **Wavelengths of the calibration fibers** (`fiber_wavelengths`). The arc
  lamp reaches only the calibration fibers, so this function runs on these
  fibers alone (`fiber.comb.calibration_fiber_stage`). The comb then gives
  the wavelengths of all fibers (C10). Each calibration fiber needs its own
  solution, and the match of A5 needs a first solution. The steps are:
  1. *Seed.* Each fiber starts from its wavelengths on a checked night, moved
     by the shift of its detected lines against that seed (`seed_shift`;
     C10 has the conditions). `identify_and_fit` (A5) then fits all rows
     with degree 5. Before the removal of the blends (step 4), a fit needs
     26 lines and an rms below 0.8 pixel (a guard against chance
     identifications). A search without a seed is not safe on the
     calibration fibers of 4MOST (C10): without a seeded solution in any
     fiber the arm stops (`RuntimeError`).
  2. *Sweeps along the slit* (`_sweep`): each fiber starts from the solution
     of its neighbor, shifted by the cross-correlation of the two arc
     spectra. The new fit replaces the old one if it has 2% more lines per
     unit rms. The sweeps go in both directions until no fit changes (at
     most 4 sweeps). Thus a fiber without a solution from its seed gets the
     solution of a neighbor, and a wrong solution (for example, no correct
     lines at one end of the detector) cannot stay between correct
     neighbors.
  3. *Degree* (`cv_degree`): the lines of each fiber, sorted by pixel, go into 5
     interleaved groups, and each group is predicted from the others. The
     robust rms of all fibers together is the CV error. The pipeline uses
     the lowest degree within one standard error of the best (paired
     bootstrap over the lines). All degrees use the same fibers. Each
     training fold must contain at least as many lines as the largest
     model has coefficients. A degree that no fiber can support leaves
     the comparison.
  4. *Blends* (`common_offsets`): at the resolving power of an arm, many
     catalog lines are blends with lines that the catalog intensities do not
     predict. A blend has the same offset in all fibers. The pipeline removes
     each line whose median residual over the fibers is larger than 0.1
     pixel (a line counts if 10 fibers have it). Then it fits all fibers and
     selects the degree again. After the removal, the seeds are established
     solutions, and a fit needs 2 lines per coefficient. A fiber whose new
     fit fails keeps its earlier fit with the blends.
  5. *Joint fit* (`joint_fit`): the identified lines of all fibers together
     fit one model, lambda(y, k) = P(y, s_k) + z_k. P is a 2D Chebyshev
     polynomial in the row y and the slit position s_k of fiber k (the trace
     center at the middle row). z_k is a free zero point per fiber. The
     optics change smoothly along the slit, so all fibers share the shape of
     the solution. One fiber alone has few lines near the ends of the
     detector, and its own polynomial is badly constrained there. The fit
     rejects lines more than 3 robust sigma from it. Cross-validation (5
     interleaved groups of
     the lines of each fiber, one-standard-error rule, fewest coefficients
     first) selects both degrees. The fit uses the deviations of the lines
     from the mean of each fiber; this removes the zero points, so the fit
     has only the coefficients of P. Known blends stay excluded, including
     in retained solutions whose individual refit failed. A fiber needs
     at least three clean lines for its zero point after each rejection. The
     common model gives its dispersion shape. Fibers with fewer clean
     lines leave the fit and remain unsolved. The final solve uses the
     final line mask.

### C4. Sky (`fiber.sky`, `fiber.pipeline.reduce_exposures`)

Every fiber receives sky light: emission lines of the atmosphere and a
continuum. A fiber gives no sky next to the object, so sky fibers point at
blank sky, and the pipeline models the sky from them. The fibers differ
slightly in throughput and wavelength zero point. The sky lines measure these
differences and the wavelength zero point of each exposure.

**Groups of exposures.** The per-fiber corrections combine several
exposures. The shift and the line width of a fiber combine all exposures of
the calibration block, and its throughput combines the exposures of one
field (step 4). Exposures belong to one field only if their field label and
fiber assignment agree. The assignment uses the type, target name and
coordinates of each row. Coordinates are rounded to 0.036 arcsec. The
noise-floor fit and the field stacks use the same groups. A repeated
`OBJECT` label alone does not identify a repeated observation of the same
targets.

**Steps.** The pipeline reduces all exposures of an arm together:

1. **Crosstalk** (C2): `c1` from all exposures; the halo light leaves every
   fiber.
2. **Master sky** (`master_sky`). One cubic B-spline fits the pixels of all
   sky fibers (Kelson 2003, in one dimension). A fiber needs pixels with
   valid wavelength, flux and positive error. The fibers have different
   wavelength zero points. Thus together they sample the sky at sub-pixel
   offsets. The knot spacing is half a pixel with 24 or more sky fibers.
   With fewer fibers it is 12 pixels divided by the number of fibers, but
   not more than one pixel: a knot interval then has the pixels of 12 fibers
   or more. With one knot per pixel, each bright sky line leaves a residual
   with alternating signs, the same in all fibers. The knots are at
   quantiles of the data, so each interval has data. `master_sky` rejects a
   sky fiber that contains a star. The test: its median level differs from
   the median of all sky fibers by more than 3 robust sigma plus 10%. Sky
   fibers within 3 traces of a lit calibration fiber do not enter
   (`FiberExposure.sky_fibers`). A lit fiber has a lamp spectrum more than
   20 times brighter than the sky. Its wings, halo and saturated lines would
   look like sky. Each fiber adds a banded block to the normal equations.
   Thus a fit without one fiber (`leave_one_out`) subtracts that block and
   solves again; it is exact.

   The weights of the fit do not use the error of each pixel
   (`model_variances`). The variance of an extracted pixel comes from its
   own counts, so a pixel that is high by chance has a larger variance.
   Weights from these variances give a sky that is too low, and then every
   sky-subtracted spectrum is too high. The variance of a pixel in the fit
   is the median variance of all sky fibers at its wavelength, times the
   running median (201 pixels) of the ratio of the fiber's variance to that
   median. The pixel rejection uses the same variances.
3. **Shift, throughput and line width of each fiber** (`fit_sky_lines`). A
   range without catalog sky lines gives no relative correction.
   Stellar absorption in blue sky fibers is not a sky-line reference. The
   model is the sky model `S` with a shift `d` and a change of its line
   width, times the throughput `a`, plus a continuum:
   `a (S + d S' + b S'') + continuum`, a linear fit of `a`, `a d` and `a b`.
   `b` is half the difference of the squared line widths (sigma) of the
   fiber and the model. The line spread function changes along the slit by
   a few percent. Without the width term, the least-squares amplitude of a
   fiber with wide lines is too low, because its line peaks are lower; the
   throughput of the fiber and thus its flux scale are then wrong. `S''`
   has no net flux, so `a` is the ratio of the line fluxes. The term is the
   first order of the broadening: for lines that are 6% wider than the
   model it gives 90% of `b`. The continuum (for example a star) is a cubic
   B-spline with a knot every 30 pixels. A banded weighted fit removes it
   from data and model. The 3-parameter fit that follows gives the same
   result as the joint fit (Frisch-Waugh-Lovell theorem). `fit_sky_lines`
   rejects pixels more than 5 robust sigma from the fit (stellar lines). It
   fits a sky fiber against the sky model without that fiber. It does not
   use pixels within 150 km/s of nebular emission lines (H II regions):
   these lines have their own velocities.
4. **Combination and shrinkage** (`block_shifts`, `combine_fibers`,
   `shrink`). **Shift and line width: one value per fiber for the night.**
   Both are properties of the fiber: its position on the slit and its
   line-spread function. In one night the shift of a fiber changes between
   the exposures as its errors predict, and by less than the fibers differ
   (`validation_4most.md`, "Sky-line shift of the fibers"). `block_shifts`
   removes the median shift of each exposure (each exposure measures
   against its own sky fibers), and takes the inverse-variance mean over
   all exposures of the calibration block, without values more than 4
   errors from the median of the fiber. A fiber with a bright star has no
   usable sky lines in its own exposure; it gets its value from the
   exposures in which it had a faint target. With one value per field, such
   a fiber kept its offset. **Throughput: one value per fiber and field.**
   The throughput of a fiber for the sky changes from field to field (the
   fiber moves), so the inverse-variance mean runs over the exposures of
   one field only. **Partner arms.** The throughput that the sky lines
   measure is the throughput of the fiber for the light of the sky,
   relative to its lamp flat. The two differ by several percent. The
   difference is a property of the fiber, and it is nearly the same in the
   arms of a spectrograph: the ratio of the green and red arms of a fiber
   has a scatter of about 3%, which is the value of `PARTNER_SCALE_TAU`
   (`validation_4most.md`, "Sky throughput of the fibers", has the measured
   values). A blue arm has few (LRS) or no (HRS) sky lines and cannot
   measure it. Without a value, the blue spectrum of a fiber has another
   flux scale than its green and red spectra, and the sky of the blue arm
   is subtracted with the wrong scale. Such an arm
   (`FiberArm.sky_throughput_from`) takes the throughputs that its partner
   arms measured for the same fibers in the same exposures
   (`partner_throughputs`): the mean over the exposures of the field for
   each partner arm, with 0.03 added to its error once
   (`PARTNER_SCALE_TAU`, `partner_corrections`). These values enter the
   inverse-variance mean with the fiber's own value. The partner arms are
   reduced first; `SF SKY_SCALE_PARTNERS` gives the number of partner
   products of an exposure, and the column `sky_scale_applied` of the fiber
   table gives the applied throughput. The line width does not use partner
   arms. The shift of a fiber is its place on the slit along the
   dispersion, the same velocity in the arms of a spectrograph. A blue arm
   cannot measure it (no sky line in HRS blue; a few weak lines in LRS
   blue), so it applies the shift of the green arm as a velocity
   (`FiberArm.sky_shift_from`, `partner_shifts`): the applied shift of the
   fiber in the green product (Angstrom) over the median wavelength of the
   fiber there, times the median wavelength of the fiber in the blue arm.
   `SF SKY_SHIFT_PARTNER` is 1 if the green product was there. The
   velocities of stars in two arms and against Gaia are the test
   (`validation_4most.md`, "Sky-line shift of the fibers"). Shrinkage then
   moves a noisy value toward the mean of the sky fibers. The mean `m` and
   the intrinsic scatter `tau` come from the sky fibers (`random_effects`,
   the Paule-Mandel estimator:
   `tau^2` solves `sum w (v - m)^2 = n - 1` with `w = 1 / (tau^2 + err^2)`).
   A value with a large error thus has a small weight. A sky fiber more than
   4 sigma from a robust first estimate (median and MAD) is a failed
   measurement. It does not enter `m` and `tau`, because one failed fiber
   would increase `tau` and stop the shrinkage of all fibers. Each fiber gets
   the posterior mean `m + (v - m) tau^2 / (tau^2 + err^2)` (empirical Bayes).
   A fiber with a faint sky or a bright star stays near `m`; a fiber more
   than 4 sigma from `m` (a failed measurement) gets `m`. In short
   exposures of a very bright star, the sky fibers carry the light of the
   star. Their shifts are then wrong but have small errors: the rejection
   over the exposures of the block (`block_shifts`), the rejection of sky
   fibers with a deviant level in the sky model (`master_sky`) and the
   rejection of failed measurements remove them.

   **Throughput against the field radius** (`throughput_profile`,
   `profile_at`, `field_radius`). The lamp flat does not light the field as
   the sky does. At the edge of the 4MOST field the throughput of a fiber
   for the sky is far above its lamp flat, and the change is steep
   (`validation_4most.md`, "Sky throughput of the fibers", has the
   profiles). A constant mean `m` is then wrong: the fibers at the edge are
   more than 4 sigma from it, they were taken for failed measurements, and
   their sky was subtracted with the mean throughput. The mean is thus a
   profile against the distance of the fiber from the field center (header
   `RA`, `DEC`; coordinates of the fiber table). The profile is one
   function for the calibration block, because it belongs to the lamp flat
   of the block: the medians of the sky-line throughputs of the sky fibers
   of all exposures in parts of the radius (the values of the arm, and of
   its partner arms). The outermost part and the next part have 30 fibers
   each; the parts then double in size toward the center, up to one tenth
   of all fibers, because the profile is steep only at the edge. Between
   the nodes the profile is linear; beyond the last node it continues with
   the last slope for at most the distance of the last two nodes. The
   shrinkage works on the ratio of the throughput of a fiber to the profile
   at its position: `m` and `tau` are those of the ratio, a fiber at the
   edge is a normal fiber, and a fiber without a measurement gets the value
   of the profile. With fewer than 3 parts (fewer than 90 sky-fiber
   measurements in the block) there is no profile, and the mean is a
   constant. A fiber without coordinates has the profile value 1.

   **Scatter against the field radius** (`scatter_profile`). The fibers
   also scatter more about the profile at the edge of the field than in its
   center. The scatter of each part is 1.4826 times the median of
   `|ratio - 1|` of its sky fibers, with the parts of the profile. In the
   shrinkage it is the lower limit of the intrinsic scatter of a fiber
   (`shrink(tau_min=...)`): a precise value of a fiber at the edge is not a
   failed measurement, and it keeps its value. A fiber without coordinates
   has no such limit.

   **Throughput along the slit** (`slit_profile`). The light of the lamp
   and the light of the sky also do not fill the spectrograph in the same
   way. The throughput of the sky fibers over the profile against the
   radius changes along the slit by 1 to 3%, and not by the same amount in
   the arms. The second factor of the profile is thus a function of the
   position on the slit: the medians of 12 parts of the sky-fiber
   measurements of the block, sorted by slit position (equal numbers;
   at least 30 in each part, else there is no such factor), divided by
   their median, linear between the parts. The profile of a fiber is the
   product of the two factors. The column `sky_scale_profile` of the fiber
   table has it for each fiber, and the header has the nodes
   (`SF SCALE_PROFILE_R<n>` in degrees and `SF SCALE_PROFILE_T<n>`;
   `SF SCALE_SLIT_X<n>`, the index of the trace, and `SF SCALE_SLIT_T<n>`).
5. **Subtraction** (`subtract_sky`). The function shifts the wavelengths by
   `d` and divides the fluxes by `a`. It fits a master sky, removes the
   width term `b S''` from each sky fiber, and fits the master sky again:
   this model has the mean line width of the sky fibers. The sky of a fiber
   is `S + b S''` with the `b` of that fiber; the function subtracts it.

   **Gradient of the sky continuum** (`continuum_gradient`). In bright time
   the sky continuum is moonlight, and it changes across the field
   (`validation_4most.md`, "Sky subtraction", has the sizes). The emission
   lines of the sky do not follow it. For each sky fiber, the function
   measures the residual of the continuum against the master sky as a
   fraction of the continuum (the pixels where the lines are below half of
   the continuum). A plane through
   these values against the position of the fibers in the field gives the
   gradient; a fiber more than 4 robust deviations from the plane does not
   enter (a source in a sky fiber). If the gradient is more than 4 errors
   from zero, the sky of a fiber is `S + g C + b S''`: `C` is the continuum
   of the model (the model without its lines) and `g` the value of the
   plane at the fiber. The function then removes `g C` from the sky fibers
   and fits the master sky again. The test of a sky fiber uses the plane
   fitted without that fiber. A fiber without coordinates keeps the mean
   sky. Header: `SF SKY_GRADIENT` (fraction of the continuum per degree),
   `SF SKY_GRADIENT_ERR` and `SF SKY_GRADIENT_APPLIED`.

   **Errors at the expected flux** (`expected_errors`). The variance of an
   extracted pixel follows its own noise (step 2). An inverse-variance mean
   of the pixels of a faint spectrum is then too low by about one count per
   pixel. The extraction returns the derivative of the variance of each
   fiber row to its flux (`extract_fibers` with `dvar`: `var^2 sum(w^2
   P^3)`, 1 for photon noise and up to 1.2 when the read noise dominates).
   The expected flux of a pixel is the sky of the fiber plus the running
   median (31 pixels) of the flux above the sky. The variance moves to that
   flux along the derivative. A pixel more than 4 sigma from its expected
   flux keeps its variance: the line of a bright star is not noise, and its
   photon noise is that of its real counts. The change is limited to a
   factor of 4. Limit: when the fitted flux of a row is so negative that
   the model of a pixel has no counts, the variance does not fall further,
   and the correction along the derivative is then too large.

   The error of each fiber includes two more terms:
   * the variance of the sky model (the variance of one sky fiber divided by
     the number of sky fibers);
   * the sky model error (`sky_model_error`), with the variance
     `(eps * lines)^2 + (frac * continuum)^2 + sig_a^2`. The sky lines
     differ between fibers in shape and wavelength (`eps`). The sky
     continuum differs in proportion to its level (`frac`: the sky
     throughput of the fiber, a gradient of the moonlight across the field)
     and by an offset in counts that does not depend on the sky (`sig_a`:
     the bias level of the rows of the fiber, scattered light). The
     residuals of the sky fibers against the sky model without them give
     the three values: `sig_a` on the third of the continuum pixels with the
     faintest sky and `frac` on the third with the brightest sky (in turns,
     until both agree), then `eps` on the line pixels. Each parameter makes
     the median of `z^2` equal to 0.455, the median of a chi^2 variable
     with one degree of freedom. If the sky level of the bright third is
     below 1.5 times that of the faint third, `frac` is 0 and `sig_a` comes
     from all continuum pixels. The first model had no term with the sky
     level. In bright time the continuum is far above the noise, and the
     errors of the HRS blue arm with the Moon up were then too large
     (`validation_4most.md`, "Sky subtraction").

   A fit without one fiber returns no value beyond the wavelength range
   of the remaining fitted pixels. Its derivative has the same limit.
   The fixed knot range alone does not establish data coverage. The
   sky-line estimate subtracts a running minimum. That filter interpolates
   missing values only for its own use; they remain missing in its output.
   Thus they cannot set a zero baseline for nearby continuum pixels.
6. **Zero point** (`sky_zero_point`). A synthetic sky from catalog lines fits
   the master sky in 4 wavelength segments:
   * the lines come from the UVES sky atlas (Hanuschik 2003), moved to the
     laboratory scale. The builder (`scripts/build_sky_linelist.py`)
     measures the median offset of the atlas with 10 atomic lines (NIST) and
     about 250 isolated OH lines (Osterbrock et al. 1996, 1997; laboratory
     wavelengths of Abrams et al. 1994);
   * lines closer than 1.5 FWHM form a group with the catalog intensity
     ratios, and each group has a free amplitude;
   * one velocity, one Gaussian LSF width, and a smooth continuum are free.

   Each segment error includes a systematic term (`SKY_ZERO_SYS_KMS`:
   catalog wavelengths of blended lines). The result is the weighted mean of
   the segments.
7. **Zero point of each exposure** (`comb_zero_points`, `drift_model`). In
   4MOST every science exposure has the comb in the calibration fibers. The
   comb gives the drift of the spectrograph since the day calibration, in
   every exposure and arm (`measure_comb_drift`). The calibration fibers
   are at the two ends of the slit, and the drift is not the same at both
   ends. A straight line through the drifts of the calibration fibers
   against their position across the slit (`comb_tilt`) gives the mean
   drift and the tilt. The pipeline applies the tilt to the wavelengths of
   all fibers before step 3 (`slit_tilt`), so the sky-line shifts of the
   fibers measure only what the tilt does not explain. A tilt needs two
   calibration fibers in the first and in the last quarter of the slit; a
   difference above 15 km/s between the slit ends is not applied. The error
   of the mean drift comes from the residuals of the calibration fibers
   around the line, not around their mean: a tilt is not an error of the
   mean drift. Each calibration fiber has a constant residual of its own,
   the same in all exposures (0.2 to 0.6 km/s rms between the fibers): it
   does not change the mean drift from one exposure to the next.
   `comb_drift_errors` removes the constant of each fiber (its median over
   the exposures of the block) and takes the scatter that stays, with the
   factor `m / (m - 1)` for `m` exposures. This is 0.006 to 0.018 km/s; the
   scatter with the constants was 8 to 14 times larger
   (`SF SIMCAL_DRIFT_SCATTER_KMS`), and with it the sky zero point of each
   exposure had a weight of 26 to 62% in the applied zero point of a green
   or red arm, which added 0.05 to 0.12 km/s of noise to each exposure.
   With fewer than three exposures the constants are not measured and the
   scatter with them stays. The smallest error of a drift is 0.01 km/s
   (`COMB_ERR_MIN_KMS`).
   Lamp light and sky light do not have the same zero point: the sky zero
   point minus the comb drift is an offset that changes slowly. The model is
   `zero point = comb drift + offset`. The offset is a Gaussian process over
   time around a constant: a scatter of 0.3 km/s with a correlation time of
   2 hours, and for the constant the measured value of the spectrograph
   (`FiberArm.comb_sky_offset`) or, without it, zero with a scatter of
   1 km/s. An exposure has up to two independent estimates of its zero
   point: its own sky zero point, and its comb drift plus the offset that
   the other exposures predict. The applied value is their inverse-variance
   mean. A sky zero point more than 4 sigma from the prediction of the
   others does not enter. The blue arm has almost no sky lines: its
   exposures get the comb drift plus the offset. `DRIFT_SOURCE` is COMB+SKY
   or COMB. The offset changes slowly and the exposures of a block share
   it; the own sky zero point and the own comb drift are independent.
   `SF DRIFT_PAIR_ERR_KMS` is the independent part of the error of the
   applied zero point, `hypot(f * sky error, (1 - f) * comb error)` with
   `f` the weight of the own sky zero point: the error of the zero point in
   the difference of two velocities of a star in one block.

   A comb drift needs two calibration fibers with comb lines. An exposure
   without a comb drift gets the comb drift of the other exposures at its
   time (`drift_model`: a Gaussian process over time, a constant plus a part
   that changes with time, with a scatter of 0.5 km/s and a correlation time
   of 1 hour; the constant has a wide prior of 5 km/s, so the estimates do
   not move toward zero), with the error of that prediction; it gets no
   tilt along the slit. In a block without any comb drift the sky zero
   points alone give the zero points (`drift_model` of these; an exposure
   without sky lines gets the drift of its neighbors in time). `DRIFT_SOURCE`
   is then SKY, or ARC if no exposure has a sky zero point: the wavelengths
   of the day calibration stay. All exposures of the four nights had a comb
   drift.

8. **Tilt of the wavelength scale along the arm** (`wavelength_tilts`; arms
   with `FiberArm.sky_tilt`). The zero point is one velocity for the arm.
   The sky lines of the parts of an arm do not give the same velocity: the
   offset changes along the arm, to first order as a straight line. Two
   effects give this tilt. The comb wavelengths come from the arc lamp in
   the calibration fibers, and this transfer is not the same in each
   spectrograph: the three spectrographs give different wavelengths to the
   same comb lines of one etalon (`validation/check_comb_scales.py`). And the
   spectrograph stretches the spectrum between the day calibration and an
   exposure, by an amount that changes during the night.

   The four wavelength segments of the sky zero point (step 6) give the
   tilt of an exposure: the slope of a weighted straight line through
   their velocities (`fiber.sky.sky_slope`; at least 3 segments), with an
   error of 0.1 to 0.2 km/s per 1000 A. The comb in the calibration fibers
   gives the change of the stretch from exposure to exposure with an error
   of 0.02 to 0.05: for each calibration fiber, the slope of a straight
   line through the offsets of its comb lines against the comb line list
   (`fiber.comb.comb_slope`). The slope of a fiber has a constant of its
   own (2 to 3 km/s per 1000 A, the residual of its wavelength solution),
   which is larger than the change during a night. `common_comb_slope`
   removes the constant of each fiber (its median over the exposures) and
   takes the median over the fibers. The level of this comb slope has no
   meaning.

   The model is that of the zero point: `tilt = comb slope + offset`. The
   offset "sky slope minus comb slope" is a Gaussian process over time
   around a constant (a scatter of 0.2 km/s per 1000 A, a correlation time
   of 2 hours, a wide prior on the constant). The sky lines thus give the
   level of the tilt, and the comb gives its fast changes. A sky slope
   more than 4 sigma from the prediction of the others does not enter.
   Without a comb slope in every exposure, the sky slopes alone give the
   tilt (a scatter of 0.5). With fewer than 3 sky slopes in the block, the
   pipeline applies no tilt.

   **Shape of the scale beyond a line** (`scale_curve`; arms with
   `FiberArm.sky_tilt`). The offsets of the sky lines along an arm are
   not a straight line. In the green arms of LRS they are an arch of 1 to
   2 km/s, the same in every exposure and night: a straight line through
   it does not make the scale better. The shape comes from the transfer of
   the arc wavelengths to the comb, so it is a property of the calibration
   block and not of an exposure. The sky zero point fit of step 6 runs a
   second time with 8 parts of the arm (`CURVE_SEGMENTS`). For each part,
   the value is the median over the exposures of the block of "offset of
   the part minus zero point minus tilt x distance from the pivot", with
   the robust error of that median (at least 0.03 km/s, the catalog
   wavelengths). A part needs 5 exposures (`CURVE_MIN_EXPOSURES`); a value
   above 5 km/s in one exposure does not enter. The weighted mean and the
   weighted slope of the parts are removed: the zero point and the tilt
   keep their meaning. The curve is linear between the parts and constant
   beyond the first and the last part. With fewer than 4 parts
   (`CURVE_MIN_NODES`) there is no curve. An exposure cannot measure the
   curve alone: the error of one part in one exposure is 0.2 to 0.5 km/s.

   The pipeline applies zero point, tilt and curve together:
   `lambda / (1 + (zero + tilt (lambda - pivot) + curve(lambda)) / c)`.
   The pivot is the central wavelength of the arm. The sky zero point of
   an exposure is the value of its straight line at the weighted mean
   wavelength of its segments; the pipeline refers it to the pivot before
   step 7. The correction is the same for all fibers, so the sky values
   per pixel do not change. For 4MOST, the green and red arms of LRS have
   the tilt and the curve. The blue arms have no sky lines for them, and
   the sky slope of an HRS arm has an error of 0.4 to 1.2 km/s per 1000 A:
   these arms have neither (`validation_4most.md`, "Wavelength scale along
   an arm", has the tests of each choice).

9. **Flux scale of the arms** (`reference_throughputs`, `flux_scale`). The
   sky subtraction of a fiber uses the throughput from the sky lines of its
   arm (step 3). For a fiber with a bright star this value has an error of
   several percent, and each arm has its own error: with it, the spectrum
   of a bright star had steps between the arms. The twilight frames show
   that the throughput of a fiber is the same in the three arms to a much
   better level (`validation_4most.md`, "Relative flux calibration against
   Gaia XP" and "Fiber flat on the twilight frames"). So the spectra of all
   arms of a spectrograph are on the throughput of one arm
   (`FiberArm.flux_scale_from`; for 4MOST the red arm, which has the most
   sky lines): the spectrum, its error and its sky of a fiber are
   multiplied by `s / r`, with the throughput `s` of the arm and the flux
   scale `r` from the reference arm in the same exposure. What the arms
   share is the value of the fiber relative to the throughput profile of
   step 4, not the profile: at the edge of the field the profile of the
   green arm of LRS is 3 to 9% above that of the red arm, and along the
   slit the two arms differ by 1 to 3%. So
   `r = (throughput of the fiber in the reference arm / profile of the
   reference arm at the fiber) x profile of this arm at the fiber`
   (`flux_scale`). The sky
   subtraction itself does not change, and the residual of a sky fiber
   keeps its ratio to its error. The column `flux_scale` of the fiber
   table has `r`, the column `sky_scale_applied` has `s`, and the header
   `FLUXSCAL` names the reference arm. A fiber without a value in the
   reference arm keeps `s`. The reference arm is reduced first, then the
   arms that read its products (`instruments.base.reduction_rank`): red,
   green, blue.

10. **Sky of a fiber as a function of wavelength** (`shape_values`,
    `throughput_shape`, `shape_at`, `shape_factor`). The throughput of
    step 4 is one number per fiber and arm. At the edge of the field the
    sky of a fiber also changes against the sky model inside an arm. With
    one number per fiber, the sky that stays in the sky fibers beyond 1.05
    degrees goes from -4 to +4% of the sky along the blue arm of LRS, from
    +1 to -2% along the green arm and from +4 to -2% along the red arm.
    The values are the same on four nights, in the sky lines and in the
    sky continuum. The step measures this shape in the block. Each sky
    fiber of each exposure gives the sum of its light over the sum of its
    subtracted sky in 8 parts of the arm (a part needs 200 valid pixels
    and an error below 2% of its sky). Each part gets a profile against
    the distance from the field center, with the nodes of the throughput
    profile (medians of the outermost 30 sky fibers, the next 30, then
    larger parts). The shape of a fiber is linear between the nodes and
    constant beyond them, linear in wavelength between the centers of the
    parts and constant beyond the first and the last center. The
    subtracted sky of a fiber is the sky model times its throughput times
    this shape.

    The light of the target does not change. A test with the shape as a
    throughput of the whole fiber (spectrum and sky divided by it) made
    the flux of the stars at the field edge flat against Gaia XP in the
    green arms, but it gave them the opposite slope in the blue and red
    arms: there the stars have about half of the shape of the sky. A part
    of the sky of an edge fiber is thus not on the light path of its
    target. The same follows from the gray values: with the throughput
    profile from the sky, the stars beyond 1.15 degrees are 7% faint.

    A product has the number of parts and their central wavelengths
    (`SF SHAPE_PARTS`, `SF SHAPE_W<j>`), the value of each part at the
    outermost node (`SF SHAPE_EDGE<j>`) and the shape of each fiber (the
    column `sky_scale_shape`, one value per part). The sky QC values of
    the header are those before this step.

QC values in the header:

* `SKY_CHI2`: the chi^2 of each sky fiber against the sky model without it
  (nebular windows excluded), without the model error;
* `SKY_CHI2_CV`: the same with the model error, from the parameters of the
  other half of the sky fibers (2-fold cross-validation);
* the model error (`SKY_LINE_ERR`, a fraction of the line flux;
  `SKY_CONT_ERR`, a fraction of the sky continuum; `SKY_ADD_ERR`, counts per
  pixel), the crosstalk `c1`, the intrinsic scatter of the shifts (pixels)
  and of the throughputs;
* the measured zero point and its error;
* `SIMCAL_DRIFT_KMS`: the comb drift of the calibration fibers, and
  `LAMP_SKY_OFFSET_KMS`: the offset between the sky zero point and the comb
  drift at the exposure;
* `DRIFT_SOURCE` (COMB+SKY or COMB; SKY or ARC for a block without a comb
  drift), `DRIFT_APPLIED_KMS` and `DRIFT_APPLIED_ERR_KMS`;
* for an arm with the tilt step, in km/s per 1000 A: `SKY_SLOPE` and
  `SKY_SLOPE_ERR` (the sky lines of the exposure), `COMB_SLOPE` and
  `COMB_SLOPE_ERR` (the calibration fibers), `TILT_APPLIED` and
  `TILT_APPLIED_ERR`, `TILT_SOURCE` (COMB+SKY, SKY or NONE) and
  `TILT_PIVOT` (Angstrom);
* for an arm with the curve: `CURVE_NODES` (the number of parts with a
  value), `CURVE_EXPOSURES` (the smallest number of exposures of a part),
  and for each part `CURVE_W<n>` (Angstrom), `CURVE_V<n>` and
  `CURVE_E<n>` (km/s);
* `SCALE_PROFILE_NODES`, `SCALE_PROFILE_R<n>` (degrees) and
  `SCALE_PROFILE_T<n>`: the throughput profile against the field radius,
  and `SCALE_SLIT_X<n>`, `SCALE_SLIT_T<n>`: its factor along the slit
  (step 4);
* `SHAPE_PARTS`, `SHAPE_W<j>` (A) and `SHAPE_EDGE<j>`: the parts of the
  arm for the shape of the sky of a fiber, and the value of each part at
  the outermost node of its profile (step 10);
* `SKY_WIDTH_TAU_PX2`: the intrinsic scatter of the line-width term of the
  sky fibers (pixels^2);
* `SETUP_STATUS`: the validation status of the arm
  (`Instrument.setup_status`). All arms of 4MOST have PROVISIONAL.

### C5. Products (`fiber.pipeline`)

The fiber chain writes the sky-subtracted spectra in the container of A6. It
writes one file per exposure and arm, `<arm>_<frame>_fibers.fits` (for
example `LRA_GREEN_20261127T051215_fibers.fits`). The table `ORDERS` gives
for each fiber:

* the slit position (column `ORDER`), the target name, the type, the type in
  the observation plan (`assigned`), the quality flags (`quality`;
  `operations.md`, "Quality flags") and the coordinates;
* the barycentric correction at the coordinates of the fiber;
* the sky-line shift (Angstrom), throughput and line-width term that this
  exposure measured, and the applied values (`sky_shift_applied`,
  `sky_scale_applied`, `sky_width_applied`);
* the throughput profile at the fiber (`sky_scale_profile`; C4, step 4) and
  the shape of its sky in the parts of the arm (`sky_scale_shape`, a vector
  with one value per part; C4, step 10);
* the flux scale (`flux_scale`; C4, step 9) in an arm with a reference arm.

One more file, `<arm>_<field>_stack_fibers.fits`, is the sum of the exposures
of a field (`core.spectrum.stack`). The pipeline writes it for two or more
exposures with the same field label and fiber assignment. The function moves
each exposure to the wavelength grid of the first one as a flux density
(`resample_counts`, A6) and sums the counts. A sum of counts is not biased
when the exposures differ in level; an inverse-variance mean is. The
function rejects cosmic rays: a value more than 5 sigma from the median of
the scaled exposures or, with two exposures, the higher of two values that
differ by more than 5 sigma. The independent parts of the errors add in
quadrature, and `FLATERR` adds linearly.

`BLAZE` holds the throughput that divides the fluxes. `FLATERR` holds the part
of `ERR` that the exposures of a field share: the sky model error and the
error of the crosstalk correction.

### C6. Gaia XP references and sensitivity (`fiber.fluxcal`, `ops.gaiaxp`, `ops.gaiaref`)

The products of C5 are in electrons. Physical flux needs the sensitivity:
the conversion from count rate to flux density at each wavelength. The
stars of a field with a Gaia DR4 XP spectrum (the low-resolution BP/RP
spectra of Gaia; DR3 is also supported) give it. This section has the functions that sample the XP
spectra and compare a fiber spectrum with them. C11 has the sensitivity of
an exposure and its test (`ops.fluxcal`).

The reduction of an arm does not calibrate flux. The flux calibration is
a step of its own after the arms of a night: it needs the three arms of
each spectrograph and the Gaia tables of the targets, which
`specforge gaia-reference` downloads from a public Gaia DR3 or DR4 service
(`ops.gaiaref`: the sources of each field, the match at the epoch of the
observation with the proper motion, and the continuous XP spectra — via TAP
for DR3 or HEALPix-indexed VOParquet Range reads across all 12 faces `0-9, A, B`
for DR4). The unattended cycle runs both (`ops.nightly.flux_step`). Install
the `fluxcal` extra to sample Gaia DR3 references with GaiaXPy 2.1.4 (Python
3.10) or Gaia DR3 and DR4 references with GaiaXPy 3.0+ (Python 3.11+).

**References.** `load_references` reads local continuous XP ECSV (DR3) or
Parquet (DR4) tables and auto-detects the Gaia release from basis IDs and
parameter counts (`55/55` and IDs `56/57` for DR3; `51/55` and IDs `0/1`
for DR4). For DR4 it applies the official magnitude-dependent `C5PPV-204`
input coefficient correction prior to linear basis evaluation and skips rare
single-band rows lacking BP or RP coefficients. It checks source ID
uniqueness, basis IDs, and coefficient dimensions without modifying the cache.

**Sampling.** A continuous XP spectrum is a vector of coefficients of basis
functions. `ops.gaiaxp.coefficient_bases` measures the public linear
calibrator with unit coefficient vectors (`input_correction=False` so the
basis remains purely linear while `C5PPV-204` is applied to DR4 coefficients).
The maps include the BP/RP merge weights and convert flux density to
erg s^-1 cm^-2 Angstrom^-1.
`fiber.fluxcal.sample_reference` propagates the published coefficient
errors and correlations through both indices of each band's map. It treats
the two bands as independent. It does not use the merged correlations
returned by GaiaXPy or apply the fitted standard deviation to the published
coefficient errors a second time.

**Comparison response.** The comparison needs the fiber spectrum at the
effective resolution of the XP spectra. `ops.gaiaxp.comparison_response`
uses the effective one-pixel comparison of Montegriffo et al. (2023,
Section 8). Its endpoints are the inverse dispersion at pseudo-wavelength
plus or minus half a pixel. The function sorts the endpoints because the BP
dispersion decreases. It divides each integral by its wavelength width to
preserve flux density. This states the normalization and bounds explicitly;
the printed equations need that interpretation. The model's BP/RP transition
is 635-643 nm for DR3 and 634-642 nm for DR4. The operator is an effective
resolution approximation for externally calibrated XP spectra. It is not the
raw instrumental line-spread function. Tests with external spectra must
establish its accuracy for each wavelength range.

`ComparisonResponse.matrix` integrates the native flux-density bins.
It rejects a comparison sample if any active interval reaches a masked
pixel or extends beyond the observed grid. It does not fill a gap or
renormalize a partly covered interval.

**Units.** The comparison takes the observed spectrum in electron s^-1
Angstrom^-1. The script converts the native counts and errors with the
exposure time and the local pixel width (`core.spectrum.pixel_width`). The
XP samples are in erg s^-1 cm^-2 Angstrom^-1. The products keep the native
counts. The L1 container has the sensitivity of each arm as an image of its
own (`operations.md`, "L1 container").

### C10. Dense slits and comb wavelengths (4MOST; `fiber.trace`, `fiber.comb`)

Three properties of 4MOST set the steps C1 and C3: one file has three arms,
the slit is dense, and the science fibers get no arc lamp.

**Files and frames.** One 4MOST file has the three arms of one spectrograph
as image extensions. The pipeline treats each extension as one frame, with
the path `<file>[<EXTNAME>]` (`Instrument.frame_paths`). The fiber table of a
frame comes from the tables `FIBINFO` and `METROLOGY` of its file: the rows
of its spectrograph, by slit position. A fiber that is not healthy, or whose
positioner did not move, is UNUSED. A fiber whose positioner moved but did
not converge keeps its type (C3).

**Dense slit.** The fiber pitch is 6.5 pixels, or 5 sigma, and the slitlets
are about 26 pixels apart.

* *Centers.* A flux-weighted centroid in a window of several pixels contains
  the wings of the neighbors. A fiber with a third of the flux of its
  neighbors then moves toward one of them, band after band, and the trace
  is lost; a curved trace falls behind. `trace_fibers` takes the center
  and the width from the three pixels at the local maximum: a parabola in
  the logarithm of the flux, which is exact for a Gaussian core. The peaks
  are at least `FiberArm.trace_min_sep` pixels apart.
* *Profile fit.* `refine_profiles` then uses only the pixels within
  `trace_min_sep` of the center.
* *Slit layout.* `match_slit_layout` needs the extra distance at a slitlet
  boundary. The largest gaps, one per boundary, give it: the slitlet gaps
  are 3.5 pitches, the gap of a dead fiber 2 pitches.
* *Background.* The fibers of a slitlet leave no free pixels between them.
  The scattered light comes from the slitlet gaps only.

**Comb wavelengths** (`fiber.comb.comb_wavelengths`). The arc lamp (ThAr)
reaches only the 12 calibration fibers at the ends of the slit. All fibers
get a Fabry-Perot comb: hundreds of lines per arm with unknown wavelengths
(`validation_4most.md`, "Calibration", has the numbers).

1. *Arc.* `fiber_wavelengths` (C3) gives the wavelengths of the calibration
   fibers from the mean of the frames with the arc lamp
   (`sequence_frames`: the day calibrations repeat each lamp setting five
   times). The solution of each calibration fiber starts from a seed: its
   wavelengths on a checked night (`Instrument.arc_seed`, built by
   `scripts/build_arc_seed.py`). `seed_shift` finds the shift of the
   detected lines against the seed, up to 25 pixels: at the true shift
   most lines match the line list. The shift must have 15 matches and 1.5
   times the matches of any other shift. The fit that follows gives the
   wavelengths of the night; the seed only selects the lines. If no fiber
   has a solution from its seed, the arm stops: a search without a seed is
   not safe on 11 or 12 fibers, because it can lock onto a solution that is
   wrong by a few pixels (`validation_4most.md`).
2. *Comb line list* (`comb_points`, `fit_comb`, `comb_linelist`). The comb
   frame of the same fibers gives the pixel of each comb line, and step 1
   gives its wavelength. A comb line has the wavenumber n / (2 d), with an
   integer n and the gap d of the etalon. The lines are numbered by their
   wavenumber steps. A cubic spline of the number then fits the wavenumbers
   of all calibration fibers; its knot spacing comes from a
   cross-validation over the lines. The spline takes up the slow change of d
   with wavelength and the unknown origin of the numbers. The fit averages
   the errors of the single arc solutions.

   Two rules keep the errors of the arc solutions out of the comb. First,
   only the comb lines between the first and the last arc line of a fiber
   enter (`arc_span`): beyond its arc lines, an arc solution is an
   extrapolation, and it is wrong by pixels there. The arc lines of an arm
   do not reach the ends of its range. Second, the three arms of a
   spectrograph see the same etalon, so their comb lines are the same lines
   (`FiberArm.comb_group`). The fit uses the comb lines of all three
   arms together (`group_comb_points`): where one arm has no arc lines,
   another arm has them. Beyond the range of all arms, the comb continues
   with a constant step in wavenumber. This continuation alone is not
   accurate: it is wrong by several pixels beyond the last arc line
   (`validation_4most.md`, "Wavelength scales of two arms on the same comb
   lines").
3. *All fibers* (`propagate_comb`). The comb line list replaces the arc line
   list in `identify_and_fit`. A comb is periodic: a seed that is wrong by
   one line spacing gives a good fit with wrong wavelengths, and the rms
   cannot show it. The identification therefore starts in the calibration
   fibers of one slit end, with their arc solutions as seeds, and moves
   along the slit. Each fiber takes the solution of the last solved fiber
   as its seed. Three tests guard the numbering:
   * the solution differs from its seed by less than 0.45 of the smallest
     line spacing (the offsets of the slitlets are 1 to 2 pixels);
   * this difference is nearly constant along the rows. A numbering error
     of one line is the local line spacing, which changes by a factor of
     about 2 along the detector;
   * a second pass starts at the other slit end. The two passes must agree,
     and each must arrive at the arc solutions of its far end.
   All comparisons use only the rows between the first and the last comb
   line of both solutions.

   *Slitlet offsets of the high-resolution slit* (`line_offset`). The
   slitlets of the HRS slit are tilted, and the solution jumps at each
   slitlet end by more than the step limit; in the blue arm by more than
   one comb spacing. A cross-correlation within the step limit finds a
   wrong comb line there. The offset of a fiber against the last solved
   fiber is constant in wavelength, not in pixels, and the comb spacing
   changes along the detector: only the true offset matches all lines.
   Before each fit, the function measures the offset in wavelength from all
   comb lines of the fiber, over 2.5 comb spacings on each side. It accepts
   the offset only if at least 60% of the lines match within 0.5 pixel and
   no other offset reaches 70% of that fraction. For an offset beyond the
   step limit, the seed is the last solution plus this offset, and the step
   and variation tests apply to the difference between the fit and this
   seed. For an offset within the limit, the cross-correlation step runs as
   before, and the line-offset seed is tried only if that step is rejected.
4. *Joint fit.* `joint_fit` (C3) fits the comb lines of all fibers.

**Line spread function of each fiber** (`line_fwhm`, `etalon_fwhm`,
`lsf_fwhm`). The resolving power of a fiber needs the width of unresolved
lines. Only the comb reaches all fibers, and a comb line is not unresolved:
a line of a Fabry-Perot etalon has a width of its own, close to a
Lorentzian. The calibration fibers have both lamps. The steps:

1. The width of the lines of one spectrum is the median FWHM of the
   Gaussian fits of its bright lines (center error below 0.05 pixel; at
   least 15 lines).
2. In the calibration fibers, the arc lines give the line spread function
   (taken as a Gaussian) and the comb lines give its fold with the etalon
   line. The measured width follows that of a Voigt profile,
   `f = 0.5346 f_L + sqrt(0.2166 f_L^2 + f_G^2)` (Olivero and Longbothum
   1977), which gives the FWHM `f_L` of the etalon lines. The value of the
   arm is the median over the calibration fibers. The comb lines of the
   same frame are used for all fibers: the comb of the frame with the
   calibration fibers alone is narrower by up to 5%.
3. The same relation, solved for `f_G`, gives the line spread function of
   every fiber from its comb lines.

The etalon lines are 0.5 to 1.6 pixels wide in LRS and 2.8 to 3.5 pixels in
HRS, where they are wider than the line spread function (2.3 to 2.6
pixels). A Gaussian fit does not see the wings of the etalon lines, so the
differences between the fibers come out too small: for a fiber that
differs by 10% from the calibration fibers the result is wrong by 3 to 4%
toward their value (a simulation with Voigt profiles). The lamps do not
light the fibers through the telescope; `validation/check_line_widths.py`
compares the result with the isolated sky lines of the sky fibers
(`validation_4most.md`, "Resolving power"). The calibration file has the
FWHM of each fiber in pixels (`FIBERS.LSF_FWHM_PIX`) and the values of the
arm (`META`: `widths`); the L1 container has it in Angstrom at the center
of the arm (`FIBINFO.RESOLUTION`).

The wavelength direction on the detector differs between the arms. The sky
steps (C4) interpolate on the wavelengths of a fiber, so the pipeline image
of an arm with decreasing wavelengths has its rows reversed
(`Detector.flip`), and a solution that decreases with the row is refused.

### C11. Relative flux calibration against Gaia XP, tested star by star (4MOST)

`specforge flux-calibrate` (`ops.fluxcal`) makes one sensitivity function
per arm and exposure and measures how well it calibrates the relative flux
of a fiber. It uses the stars of the field that have a Gaia DR3 or DR4 XP
spectrum (`specforge gaia-reference`).

1. *Calibrators.* A target is a calibrator if it has one Gaia source within
   1 arcsec at the epoch of the observation, with a continuous XP spectrum,
   no second source within 3 arcsec, no variability or non-single-star flag
   and `ruwe` below 1.4, a valid spectrum without a flag in the three arms,
   and a median S/N per pixel of at least 5 in the green arm. If an exposure
   has fewer than `MIN_STARS + 1` (9) strict calibrators — which can occur
   in sparse extragalactic fields under Gaia DR4's deeper variability and
   non-single-star flagging — `ops.fluxcal.run` retries that exposure while
   relaxing the variability and non-single-star flags (retaining `ruwe < 1.4`
   and `neighbor == 0`), relying on the weighted-median solver to reject
   genuine outliers.
2. *Comparison at the resolution of Gaia.* The XP spectrum is sampled every
   40 A (`ops.gaiaxp.coefficient_bases`). The observed spectrum, in
   electrons per second and Angstrom, is averaged over one Gaia pixel at
   each sample (`ops.gaiaxp.comparison_response`; C6). A sample needs
   complete pixels of one arm.
3. *Model.* The logarithm of "observed over XP" of star `k` in sample `j`
   of an arm is `g_k + s_j`: a gray value per star (the light that the
   fiber loses) and a sensitivity per sample and arm (the instrument and
   the atmosphere of the exposure, at the resolution of Gaia). Weighted
   medians over the stars and over the samples give both; a sample needs 8
   stars. The weight of a sample of a star is the inverse of its variance:
   the noise of the two spectra, the scatter between bright stars (3%), and
   the error of the subtracted sky. The sky error is the sky over the star
   in that sample times the relative error of the sky model: the continuum
   term of the product (`SF SKY_CONT_ERR`) and 3% for the sky throughput of
   the fiber. A faint star under a bright sky thus has a small weight. Its
   sky error is a color error of the star, not a property of the
   instrument, and with equal weights the median star of a field near the
   Moon is such a star (`validation_4most.md` has the numbers).
4. *Test.* The sensitivity for star `k` comes from the other stars only.
   The residual of star `k`, after one gray value for the range of the
   three arms, is the error of its relative flux calibration. The script
   gives its standard deviation over the samples from 4000 to 9000 A, the
   part that the noise of the two spectra explains (the XP covariance and
   the errors of the spectrum), and the slope of the residual with
   wavelength (a color term). The test does not use the photometry or the
   XP spectrum of the tested star for its calibration.

Limits: the sensitivity has the resolution of Gaia (60 to 220 A), so it
does not describe the atmospheric absorption bands at the resolution of
4MOST. A color term of a single star (a loss of light that changes with
wavelength, from the position of the fiber on the star and the seeing)
is not in the model: the test measures it.

*Arm ends (HRS).* A sample needs the whole Gaia pixel inside one arm, so
the samples stop half a Gaia pixel (30 to 110 A) before the ends of an arm:
about 30% of an HRS arm had no sensitivity. Windows of 80 A at the ends of
the HRS arms (`EDGE_WINDOWS`, centers 40 to 160 A from the end that 90% of
the stars reach) add values there: the mean observed flux density over the
window, over the XP flux density at its center, minus the gray value of the
star, with the weighted median over the stars as above. `arm_curve` joins
them with the samples, for the L1 sensitivity function and the portal. A
narrower window is biased by the stellar absorption lines inside it, which
the XP spectrum does not resolve (no window starts below 4000 A, because
of Ca II H and K), and the LRS arm ends lie at the dichroic
crossovers, where the sensitivity changes too fast for a window of 80 A
(`validation_4most.md`, "Sensitivity at the arm ends").

5. *Error budget and repeats.* With `--residuals` the script writes the
   residual curve of each star. A curve has three parts: the steps between
   the arms (the mean of each arm), the slope inside each arm, and the
   rest. Their correlations with the applied sky throughputs, the sky over
   the star, the position in the field, the fiber and the color of the
   star say where an error comes from. `validation/check_flux_repeats.py`
   compares two observations of one star with nothing in common in the
   instrument (the two LRS spectrographs): the mean of the two curves is
   the part that repeats, and half their difference is the part of one
   observation, with its noise. The part that repeats is not the error of
   the XP spectrum alone. The two spectrographs observe a star at the same
   place in the field with the same method, so an error of the reduction
   that depends on these is in it.

6. *Independent photometry.* `validation/check_photometry.py` separates
   the error of the XP spectra from the error of the calibrated spectra.
   For each star with SkyMapper DR4 photometry in g, r and i it takes two
   color differences: `D`, the synthetic color of the calibrated spectrum
   minus that of the XP spectrum (from the residual curve), and `E`, the
   SkyMapper color minus the synthetic color of the XP spectrum, after a
   zero point and a color term. The errors of the three instruments are
   independent. Then the covariance of `E` and `D` is the variance of the
   XP error, and the slope of `E` against `D` is the part of the variance
   of `D` that belongs to the XP spectra. The rest is the error of the
   calibrated spectra.

### C12. Velocities of single stars (4MOST)

`validation/measure_velocities.py` measures a velocity for each arm of each
star. It has two methods and two sources of templates.

*Templates.* The first source is seven PHOENIX spectra (4000 to 7600 K, one
gravity and one metallicity per temperature; A7), whose continuum is a
running maximum over 6 A. The second is a library of synthetic spectra over
the continuum of their model (`--library`,
`scripts/build_template_library.py`): 57 spectra of Payne Zero (giants,
subgiants and dwarfs of 4000 to 6500 K with [M/H] of 0 to -2, hot stars to
10 000 K and horizontal-branch stars), each at the resolving power of the
arm. With the PHOENIX set, cool stars were above Gaia in the LRS red arms;
the library removes this offset (`validation_4most.md`, "Velocities", has
the numbers).

*Forward fit* (`--method forward`, with `--library` and `--continuum
model`). The spectrum is not normalized. The model is the template at a
trial velocity times a smooth continuum: a cubic spline with one knot per
250 A, whose coefficients come from linear least squares at each trial
velocity. The correlation (below) gives the start velocity and the five
templates with the highest peaks. For each of them chi^2 is scanned in
steps of 4 km/s within 40 km/s, then in steps of 1 km/s after the rejection
of pixels beyond 5 robust sigma. A parabola through the five values around
the minimum gives the velocity; the template with the smallest chi^2
counts. The error is that of a change of chi^2 by 1. It is not scaled with
the reduced chi^2: a template that does not match raises chi^2 in the same
way in every exposure of the star.

*Correlation.* The peak of the weighted correlation of the
continuum-normalized spectrum with the templates at the resolving power of
the arm (A7).
The weights are the inverse variances of the pixels, limited to 10 times
their median; the atmospheric bands have zero weight. The noise changes
along an arm by a large factor, so a correlation without these weights is
not the best estimate.

The error of the velocity is that of this estimate. The velocity is the
zero of `sum w dM (f - M)` with the weights `w` and the slope `dM` of the
template in velocity, so its variance is
`sum (w dM)^2 err^2 / (sum w dM^2)^2`, divided by the square of the line
strength: the least-squares depth of the lines of the star relative to the
template. A star with weaker lines than the template has less information.
An error from the template alone (the Fisher limit for a star that equals
the template) is too small for most stars. The summaries add the error of
the zero point of the exposure. `tests/test_scripts.py` injects velocities
into spectra with strong and with weak lines and with a noise that changes
along the spectrum.

*Hot templates.* A star hotter than about 7000 K has few lines besides
its hydrogen lines, and these are 60 A wide and more. A template with
another gravity does not describe their wings, a line at the end of an arm
is not symmetric there, and a white dwarf or a quasar has no other line at
all. The velocity then follows the error of the wings and not the noise:
the differences of two exposures are several times their errors
(`validation_4most.md` has the numbers). If the template with the highest
correlation peak is hotter than 6750 K, the forward fit thus changes in
three ways
(`fiber_velocity`, `hydrogen_free_pixels`):

1. The pixels within 30 A of a Balmer line and within 15 A of a Paschen
   line, at the start velocity, have zero weight.
2. The continuum has one knot per 60 A, so it follows the wings outside
   these masks.
3. A velocity needs a detection of the other lines: the template must
   lower chi^2 by 25 against the continuum alone. A spectrum without such
   lines has no velocity.

With few lines, chi^2 has several minima within a few km/s. The noise
moves the fit from one minimum to the next, and the curvature of chi^2 at
its minimum does not show this. The error of a velocity with a hot
template is thus the larger one of the curvature error and the scatter of
24 copies of the spectrum with added noise (`noise_error`: Gaussian noise
of the size of the errors of the pixels, a fixed seed, each copy fitted
from the velocity of the spectrum). The added noise has the size of the
noise of the spectrum, so the scatter of the copies is the error of the
velocity. A star whose copies lose the minimum in more than a quarter of
the cases has no velocity.

The error of such a velocity is large, because the star has few lines; it
is the error of the measurement. The summaries give the error model per
group of templates (`error_by_template`), and each robust sigma has its
statistical error from a bootstrap of the pairs. Many targets with such a
template are pulsating stars (RR Lyrae and stars near them), whose
velocity changes by several km/s between two exposures of a night. The
repeat test is not a test of the error for them. With the Gaia table of
the targets, the summaries give the test of each group of templates for
the targets that Gaia DR3 marks as variable and for the others
(`error_by_variability`); the flag does not find all variable stars.

*Test of the errors without a constant star.*
`validation/check_velocity_errors.py` cuts the pixels of a spectrum into
blocks of 150 pixels and fits the blocks with even and with odd numbers as
two halves, each with the template and the method of the whole spectrum.
For two exposures of a star, the double difference
`(vA - vB) of the first - (vA - vB) of the second` has no change of the
velocity of the star (the same in the two halves) and no offset of the
template between the halves (the same in the two exposures). Its robust
sigma over its error is 1 if the errors of the fit are right. This test,
and not the repeat test, decides for the stars with a hot template.

### C13. S/N against the exposure time calculator (4MOST)

`validation/measure_snr_etc.py` compares the S/N of single stars with the
4MOST exposure time calculator (`qmostetc`, a public package of the 4MOST
consortium), for the conditions of each exposure.

1. **Measured values.** For each target with `QUALITY` 0 and a Gaia source
   (no second source within 3 arcsec): the median over the central 30% of
   the arm of the S/N per pixel, of the flux, of its error and of the sky
   model.
2. **Conditions.** From the header of the exposure: the exposure time, the
   mean of the airmass at the start and the end (`TEL AIRM`), and the mean
   of the seeing of the site monitor (`TEL AMBI FWHM`). The calculator's
   fraction of the light in a fiber already has the image quality of the
   telescope, so the seeing of the site monitor is its input. With
   `predict --seeing guide` the input is the image size of the guide star
   (`TEL GUID FWHM`) divided by airmass^0.6. That value has the image
   quality of the telescope in it, so the calculator counts it twice: the
   two inputs are the two limits of the image at the fibers. With
   `predict --seeing focal` the input is the seeing for which the image of
   the calculator has the FWHM of the guide star (`focal_seeing`). The
   fiber table of the calculator is a Moffat profile of the seeing at the
   airmass, convolved with Gaussians for the optics and the dome (FWHM
   0.38 and 0.2 arcsec, from the header of the table). The script computes
   the FWHM of this image for a grid of seeing values (Moffat index 2.5,
   which gives the smallest seeing for an image size) and takes the seeing
   that gives the measured FWHM. This is the comparison at the image size
   of the focal plane: the calculator counts the telescope once. It is the
   comparison that decides the target, because the image size at the
   fibers is a condition of the exposure and the guide camera measures it.
   The comparison with the seeing of the site monitor shows by how much
   the image of the telescope is larger than the model of the calculator.
   The calculator describes the Moon by its angle from the Sun; the script
   computes it for the time of the exposure and uses 0 (new Moon) when the
   Moon is below the horizon. The calculator has no distance of the Moon
   from the field.
3. **Prediction.** `QMostObservatory` for a point source. The spectrum of a
   star is a Pickles template scaled to its Gaia G magnitude (+0.11 mag
   from Vega to AB), interpolated between the two templates nearest in
   BP - RP. The calculator's result table gives the counts of the star, the
   sky, the dark current and the read noise of one pixel (5 spatial
   pixels); the S/N of a star of another magnitude follows from them.
4. **Result.** The ratio "measured over calculator" of the S/N of each
   star, and its two parts: the ratio of the counts of the star (the
   throughput, with the light that the fiber loses) and the ratio of the
   sky counts. Per arm: the distribution over the stars, in bins of S/N,
   and the medians of the exposures with at least 10 stars.

Two checks separate the reduction from the instrument when the counts of
the stars differ from the calculator:

* **Box sum on the raw frame** (`validation/check_box_extraction.py`). The sum
  of the pixels within 3.5 pixels of the trace of an isolated bright star,
  with no profile and no weights, against the counts of the product (flux
  plus sky model, times the fiber flat). The two share only the bias, the
  gain and the position of the trace. A ratio of 1 means that the
  extraction keeps the counts of the raw frame.
* **Image quality at the fibers.** The header has the FWHM of the guide
  star (`TEL GUID FWHM`). If it does not follow the seeing of the site
  monitor, the calculator's gain of light at good seeing does not arrive
  at the fibers.
* **Spectra of the stars.** The Gaia XP spectrum of a star against the
  template that the comparison gives the calculator, at the wavelength of
  the S/N window. A ratio of 1 means that the template is not the cause of
  a difference of the counts.

## Blue-arm zero point for 4MOST

The sky lines give the wavelength zero point of an exposure (C4). The blue
arms have few (LRS) or no (HRS) catalog sky lines. Their zero point comes
from the comb in the calibration fibers of each science exposure, plus the
offset between the sky zero point and the comb drift (C4, step 7). The blue
arm uses one value per arm (`COMB_SKY_OFFSET_KMS`).

What is measured, and what is not:

* The comb drift of an arm follows its spectrograph. Tests: treat the green
  or the red arm as an arm without sky lines (comb drift plus the fixed
  offset) and compare with its own sky zero points, which this estimate did
  not use; and compare the velocities of the same stars in two consecutive
  exposures of the blue arm.
* The offset is not the same in the arms of a spectrograph: the green and
  the red arm differ by a few tenths of a km/s (`validation_4most.md`,
  "Test of the zero point model on held-out sky zero points"). The offset
  depends on the arc lines of the day calibration, because they set the
  wavelengths of the comb lines. The offsets of the green and red arms thus
  give the offset of the blue arm only within that difference.
* **LRS blue.** A part of the exposures has a sky zero point of its own. The
  value of the arm is the mean of these exposures and the green arm of its
  spectrograph. The velocities of the stars in the blue and green arms are
  a test (`validation_4most.md`, "Velocities", has the difference of the
  two arms).
* **HRS blue.** There is no sky line, so the frames have no information on
  the offset. The value of the arm makes the velocities of the stars in the
  blue arm equal to those in the green arm of the same exposures (the "arm
  differences" of `validation/measure_velocities.py`). The mean of the green
  and red offsets gave velocities above the green arm
  (`validation_4most.md`). This calibration uses the stellar templates of
  the velocity measurement, and no reference catalog.
* Measure the offsets again after a change of the calibration method, and
  for each spectrograph.

The velocities of stars against Gaia are a validation test for all arms. Do
not use them to select an offset or the model. For the HRS blue arm, the
agreement with the green arm is the calibration and not a test.

## References

* Kelson D. D. 2003, PASP 115, 688: sky subtraction on unresampled pixels.
* Hanuschik R. W. 2003, A&A 407, 1157: UVES sky emission atlas.
* Osterbrock D. E. et al. 1996, PASP 108, 277; Osterbrock D. E., Fulbright
  J. P., Bida T. A. 1997, PASP 109, 614: night-sky OH atlas (VizieR III/211).
* Abrams M. C. et al. 1994, ApJS 93, 351: laboratory wavelengths of the OH
  Meinel bands.
* Paule R. C., Mandel J. 1982, J. Res. Natl. Bur. Stand. 87, 377: the
  intrinsic variance of measurements with different errors.
* Lovis C., Pepe F. 2007, A&A 468, 1115: ThAr line list (HARPS).
* Redman S. L., Nave G., Sansonetti C. J. 2014, ApJS 211, 4: ThAr lamp lines
  and thorium Ritz wavelengths.
* Morton D. C. 2000, ApJS 130, 403: air-vacuum conversion.
* Olivero J. J., Longbothum R. L. 1977, J. Quant. Spectrosc. Radiat.
  Transfer 17, 233: the width of a Voigt profile.
* Takahashi K., Fagan J., Chin M.-S. 1973: sparse inverse subset (banded
  covariance).
* Husser T.-O. et al. 2013, A&A 553, A6: PHOENIX spectra (RV template).
* Bouchy F., Pepe F., Queloz D. 2001, A&A 374, 733: photon-limited velocity
  precision.
* Montegriffo P. et al. 2023, A&A 674, A3: external calibration of the Gaia
  DR3 BP/RP spectra (the comparison at the resolution of Gaia).
