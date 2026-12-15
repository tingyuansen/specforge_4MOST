# Algorithms

A raw spectrograph frame is not yet a spectrum. The detector adds an offset
and noise. The optics scatter light. Each pixel has its own response. The
wavelength of a pixel is unknown until a lamp calibrates it. A reduction
removes these effects in a fixed order, because each step needs the products
of earlier steps.

`specforge` reduces the raw frames of 4MOST (ESO instrument `QMOST`) to
Level 1 spectra. 4MOST has three spectrographs (LRS-A, LRS-B and HRS). Each
spectrograph has a blue, a green and a red arm. This document describes each
step of the reduction: the problem in the data, the method, its parameters,
the reasons for the choices and the checks. The section titles give the
functions and modules.

Part A has the general steps. Part B has the steps for the fiber spectra,
in the order of the reduction:

* B1 gives the fiber traces and the profile.
* B2 gives the extraction. It corrects flexure, scattered light and the halo
  of bright fibers.
* B3 gives the fiber flat, the fiber identities and the wavelengths. B4 adds
  the steps for the dense slit and the comb of 4MOST.
* B5 gives the sky model, the corrections for each fiber and the wavelength
  zero point.
* B6 gives the products. B7 to B10 use them.
* B7 and B8 give the relative sensitivity from Gaia XP spectra and its
  test.
* B9 gives the velocities of single stars. B10 compares the S/N with the
  exposure time calculator.

`validation_4most.md` has the measured results.

## Conventions

* Images are `[spectral row, spatial column]`: the dispersion is along
  axis 0. In a raw 4MOST frame, the dispersion is along the x axis. The
  instrument sets `Detector.transpose`. For an arm whose wavelength decreases
  with x, the instrument also sets `Detector.flip`. The wavelength
  increases with the row in every arm (B4).
* Pixel values are electrons. Each image has a variance image (e-^2) and a bit
  mask (`MASK_BAD = 1`, `MASK_SAT = 2`).
* Wavelengths are vacuum Angstrom. `vac_to_air` and `air_to_vac` convert
  between vacuum and air (Morton 2000 and the VALD3 inverse).
* An arm is one camera of one spectrograph, for example `LRA_GREEN`. Some
  names in the code call an arm a setup (for example `SETUP_STATUS`).
* A frame is one arm of one raw file (B4). The frame identifier is the start
  time of the exposure, for example `20261127T051215`.
* A slot is one place for a fiber in the slit layout of the instrument.
  `match_slit_layout` gives the slot of each trace (B3).

## Part A. General steps (`specforge.core`)

### A1. Detector (`core.detector`)

A raw frame gives counts in detector units (DU) above an electronic offset,
the bias. Later steps need electrons, the noise of each pixel and a mask of
bad pixels. `preprocess` converts each frame into electrons, with a
variance image and a bit mask.

1. **Amplifiers and bias.** Each 4MOST detector has one amplifier per
   quadrant. Each amplifier has its own bias, gain and read noise
   (`Detector.amplifiers`). Each amplifier also has overscan columns next to
   its data. The overscan columns are read out but receive no light. The
   bias of a row is the mean of the overscan pixels within 4 robust sigma of
   their median (`amplifier_bias`). The function does not use the median,
   because the counts are integers. A median has steps of 0.5 DU. A running
   median (`Detector.overscan_smooth` rows, default 51) and a boxcar of one
   third of that length then smooth the bias vector of each amplifier.
2. **Gain.** The gain converts DU to electrons. `preprocess` multiplies the
   data of each amplifier by its gain in the instrument description. These
   gains are measured values. The pipeline does not use the header values
   (`validation_4most.md`, "Detector"). `scripts/measure_fiber_gain.py`
   measures the gain and the read noise of each amplifier with the
   photon-transfer method from pairs of lamp flats. The script compares the
   scatter of the difference of two flats with their mean level, at the
   pixels of the fiber centers. The script uses the same detector
   configuration and flat block as the pipeline.
3. **Variance and mask.** The variance is max(counts, 0) + read noise^2: the
   photon noise plus the noise of the readout. Pixels at or above the
   saturation level of the raw frame get `MASK_SAT`. The bad rows of the
   detector (`Detector.traps`) get `MASK_BAD`. Bad rows are dead runs and
   charge traps. A charge trap takes a few to 60 electrons from each pixel of
   its row that passes the trap. The flat field does not remove a trap,
   because the loss is not in proportion to the light. In a faint spectrum, a
   trap gives a false absorption line at one row.
   `scripts/measure_detector_traps.py` finds the bad rows in the lamp flats
   and in the science frames (`validation_4most.md`, "Detector").
4. **Mosaic and orientation.** The result is the mosaic of the data regions
   of the amplifiers, without the strips between them. `Detector.transpose`
   and `Detector.flip` then give an image with the dispersion along the rows
   and wavelengths that increase with the row.
5. **Stacking** (`combine`). As an option, `combine` first scales each frame
   to the median level of the stack, because lamp flats change slightly from
   frame to frame. For each pixel, the result is the mean of the values
   within 4 sigma of the median. The sigma comes from the propagated
   variance. A parallel numba kernel does this step.

### A2. Observing log (`core.obslog`)

Each step needs the correct frames. The pipeline first classifies the
frames. `scan` reads the header of each FITS file in a directory. One 4MOST
file gives three frames, one for each arm (B4). The instrument gives these
values for each frame:

* The arm: the spectrograph and the color, for example `LRA_GREEN`.
* The frame type, from the header keyword `DPR TYPE`:
  * `traceflat`: the lamp flat (`FLAT,DAY`).
  * `arc` (`WAVE,DAY`): for 4MOST, the comb in all fibers.
  * `simarc` and `simcomb`: the arc lamp and the comb in the calibration
    fibers only.
  * `science`, `twilight`, `bias` and `dark`.
* The object, the exposure time and the mid-exposure time.

The frame type selects the step. Lamp flats give the traces and the fiber
flat (B1, B3). The comb frame and the frames of the calibration fibers give
the wavelengths (B3, B4). The pipeline only reports the twilight, bias and
dark frames. It does not use them.

The mid-exposure time also gives the barycentric correction (to the
barycenter of the solar system). `barycentric_correction` uses astropy with
the IERS table of the astropy package. It does not download a table. The
error from this table is much less than 1 m/s.

### A3. Scattered light (`core.background`)

The optics scatter part of the light into a smooth glow over the detector.
This scattered light adds to every trace (the strip of one fiber on the
detector). The gaps between the traces receive mostly scattered light. The gaps measure it.

`scattered_light` measures the light between the traces in bands of 16 rows.
Each gap between two traces gives one value:

* A wide gap (8 pixels or more) gives the median of its central half.
* A narrow gap (in 4MOST, the gap of a dead fiber) gives its minimum. The
  wings of the adjacent traces contaminate a narrow gap least at its deepest
  point.

As an option, the median over adjacent gaps replaces each gap value
(`gap_median`). A gap next to a very bright trace contains the wing of that
trace. The median rejects this wing. The fiber pipeline uses 5 gaps.

The gaps at the detector edges can contain light of a trace that is only
partly on the detector. The function does not use these gaps. A
shape-preserving cubic (PCHIP) interpolates the gap values across the
columns. Beyond the outermost gaps, the value is constant. Two gaps give a
linear interpolation. A band with fewer than two gaps takes the linear
interpolation of the nearest measured bands along the rows. The function
does not use trace pixels in place of a gap. It refuses an image without a
measured band. A Gaussian of 48 rows then smooths the result along the rows.

The fiber pipeline subtracts this model from all frames (B2, B3). The gaps
of the dense slit of 4MOST are the gaps between the slitlets (B4).

### A4. Line lists and line centers (`core.wavecal`)

An arc is an exposure of a lamp with emission lines of known wavelength.
Here, the lamp is thorium-argon (ThAr). The wavelength calibration matches
the lines of an arc to a catalog. It needs an accurate catalog and
accurate centers of the detected lines. In 4MOST, the arc lamp reaches only
the calibration fibers. All fibers get the lines of a comb. The same tools
find and match the comb lines (B4).

* **ThAr lines** (`src/specforge/data/linelists/thar_vacuum.csv`, with the
  builder `scripts/build_thar_linelist.py`):
  * 3785-6915 A: Lovis & Pepe (2007), the HARPS lamp lines (the most accurate
    set).
  * Outside that range: the FTS lamp lines and the thorium Ritz wavelengths
    of Redman et al. (2014), and the NIST Ar I/II lines.

  If two lines are closer than 0.01 A, the list keeps only the line of the
  source with the higher priority.
* **Blends.** Lines closer than the resolution of the spectrograph merge into
  one detected line, a blend. `linelist_for_resolution` replaces each line by
  the intensity-weighted centroid of all lines within 2 FWHM. It drops a line
  that gives less than 80% of the intensity of its blend. The pipeline uses
  this function for the arc line list of each arm, at the nominal resolving
  power of the arm (`FiberArm.resolution`). `identify_and_fit` (A5) has a
  second blend guard.
* **Line centers** (`find_lines`). A candidate is a local maximum more than
  `nsigma` above a smooth background (running minimum, then running median).
  A weighted Gaussian fit (Gauss-Newton, numba) gives the center of the
  candidate and its error.

### A5. Wavelength solution (`core.wavecal`)

The wavelength changes smoothly along a trace. A polynomial fit to the
identified lines gives the wavelength of every row. `WaveSolution` is a
Chebyshev polynomial of the row: the solution of one fiber. The joint fit of
B3 gives the model that all fibers share.

`identify_and_fit` matches each detected line to the nearest catalog line
(the identification). It accepts a match if two conditions are true:

1. The distance is less than the tolerance.
2. No second catalog line is within max(2 x tolerance, 1.2 FWHM) (the blend
   guard).

The first two iterations use a degree of at most 3. The tolerance starts at
2.5 pixels. Then the tolerance decreases to 4 x the rms, but not below 0.25
pixels. Each fit iterates a 3-sigma clip. The option `exclude` removes given
catalog lines from the fit after the identification converges. These lines
still count in the blend guard. The fiber pipeline uses this option for
blends (B3).

The match needs a first solution that is correct within the tolerance. For
the arc lines of a calibration fiber, the first solution is the solution of
a checked night, the seed (B3, B4). For the comb lines, the first solution
is the solution of the last solved fiber along the slit (B4).

### A6. Spectrum container (`core.spectrum`)

The extraction gives a spectrum for each fiber, with its errors and
calibration arrays. The pipeline and all later steps keep these arrays in one
container, the class `EchelleSpectrum`. The container holds one array for
each quantity, with the shape (fibers, rows): `WAVE`, `FLUX`, `ERR`,
`FLATERR`, `SKY` and `BLAZE`. `FLATERR` is the part of `ERR` that the
exposures of a field share. This part is the sky model error (B5) and the
error of the crosstalk correction (B2). A stack adds `FLATERR` linearly over
its exposures, because the shared error is fully correlated between the
exposures. The table `ORDERS` holds values for each fiber (B6). The names
come from the class. One "order" is one fiber, and the column `ORDER` has
the slot of the fiber.

`resample_counts` moves counts per pixel to another wavelength grid, as a flux
density. The stack (`stack`, B6) and the L1 container (`ops.l1`) use this
function. Let an output pixel be between the input pixels j and j+1, with the
weight t. Then the variance of the output pixel is
`(1 - t)^2 v_j + t^2 v_j+1`. `pixel_width` gives the pixel widths for this
conversion from the complete wavelength array. Widths from an array without
its masked pixels are too large next to a gap.

### A7. QC metrics (`core.qc`, `validation/telluric.py`)

A reduced spectrum needs three checks: its velocity, the zero point of its
wavelengths, and the agreement of its errors with its noise. The validation
scripts use the functions of `core.qc` and of the validation module
`validation/telluric.py` for the first two checks. Telluric lines, the
absorption lines of the atmosphere of the Earth, enter both checks.

**Velocities.**

* `ccf_shift` uses the weighted correlation coefficient. At each shift, the
  function removes the template mean and divides by the template variance
  over the observed window. Changes of line power at the window edges
  cannot determine the velocity. The function uses only data that the
  template covers at every trial shift. A constant spectrum gives no
  measurement.
* `telluric_free_pixels` (`validation/telluric.py`) gives the pixels outside
  the atmospheric bands. The mask stays in the observed frame. It covers
  6865-6935, 7590-7700 and 8925-9005 A. The water band of the mask is wider
  than the fit window of the telluric zero point. The mask also includes
  the remaining lines of the shipped list and their wings. A velocity search
  keeps the masked pixels in place with zero weight. A search without these
  pixels interpolates across the excluded band. This mask does not remove
  every weak telluric line.
* `validation/measure_velocities.py` measures the velocity of each target
  fiber in each arm with these functions. A search with `ccf_shift` over the
  templates gives the start of a forward fit (`--method forward`).
  Atmospheric bands have zero weight in both steps. B9 gives the method and
  its errors.
* `continuum_normalize` divides a spectrum by a running percentile. The
  velocity tools use this function. Masked pixels stay masked. A value of 0
  at these pixels acts as a deep line at a fixed pixel. Then the masked rows
  that two exposures share pull their velocity difference toward 0.
* `phoenix_template` (`validation/measure_velocities.py`) makes a
  continuum-normalized PHOENIX-ACES template (Husser et al. 2013) for a
  wavelength range and a resolving power. It downloads the source files
  once into a cache directory.

**Telluric zero point.** Telluric lines are at rest in the observatory frame.
Their apparent shift measures the wavelength zero point of the
starlight, with no stellar template and no reference catalog.

* `telluric_model` (`validation/telluric.py`) gives a model transmission of
  one band from HITRAN lines (builder `scripts/build_telluric_linelist.py`).
  The bands are the O2 A band, the O2 B band and the H2O band W (8925-8986 A,
  `TELLURIC_BANDS`). The model lines have a Gaussian profile. The band edges
  are between lines.
* `fit_transmission` (`validation/telluric.py`) fits a resolved atmospheric
  template to one spectrum. It scales the intrinsic transmission by the
  fitted column before the convolution with a Gaussian line-spread function.
  It fits the velocity, the resolving power and a quadratic continuum on the
  native pixels. The covariance includes the fitted width, column and
  continuum. Excess residual variance increases the parameter errors. The
  returned full covariance uses velocity, ln(resolving power) and ln(column
  scale). The fit does not use missing samples. Fits with poor coverage,
  unconstrained parameters or a parameter at a search boundary give no
  measurement.
* `validation/measure_telluric_zero.py` uses both functions on the target
  fibers with `QUALITY` 0 and a high S/N (`--min-snr`). The script makes the
  resolved template of each band with `telluric_model`. It fits each band
  that the arm covers completely. The fit includes the resolving power and
  the column, because a band is not symmetric. A model with an incorrect line
  width or depth moves the velocity. Stellar lines in a band move the value
  of one star. The median over many stars is the zero point. The script
  applies no correction. The result is a test of the zero point
  (`validation_4most.md`).

**Errors.** The test of the errors is not in `core.qc`.
`validation/measure_targets.py` takes two consecutive exposures of one field.
First, a running median of 201 pixels of both spectra removes changes of
throughput and seeing. Then the script divides the difference of the two
spectra of a target by their combined reported error. If the errors are
correct, the robust standard deviation of this ratio is 1
(`validation_4most.md` has the values). The test cannot find an error that
both exposures share, for example the noise of the fiber flat.

## Part B. Fiber spectra (`specforge.fiber`)

A fiber spectrograph collects the light of many fibers on one slit. Each
fiber sees one target, a patch of blank sky or a calibration lamp. The
spectra of the fibers are side by side on the detector. Three properties set
the method. The profiles of adjacent fibers overlap, so the extraction fits
neighbors together. The sky comes from separate sky fibers. Each fiber has
its own throughput and wavelength zero point.

A run first selects the calibration frames (B3, "Calibration block"). B3
uses the traces (B1) and the extraction (B2) for the flat, the arc lamp and
the comb. B1 and B2 come first.

### B1. Fiber traces and profile (`fiber.trace`)

The extraction (B2) models each detector row as a sum of fiber profiles.
The extraction needs the center, the width and the shape of the profile
of every fiber at every row. The lamp flat gives these values, because it
lights the fibers with a smooth spectrum. `trace_fibers` works on the stacked
lamp flat:

1. The peaks of the background-subtracted spatial cut of the central row band
   are the seeds.
2. The function follows each seed up and down the detector.
3. A 2D Chebyshev polynomial of the row and of the seed position models the
   centers and widths of all fibers. Each fiber also gets a constant offset.

`refine_profiles` then fits a Gaussian (a parabola in log flux) to the core of
each fiber, in bands of 32 rows. This fit gives the center and the width
sigma of each fiber. One empirical profile, in units of sigma, describes all
fibers.

`profile_template` gives a first profile from the binned light near each
fiber. This profile is too wide, for two reasons:

* Each pixel averages the profile over its width. The extraction then
  averages over the pixel again. The error is largest where the profile
  falls steeply.
* The fiber pitch is the distance between adjacent fibers. Halfway between
  two fibers, the neighbor fiber adds as much light as the fiber itself. The
  pitch of 4MOST is 5 sigma (B4). The halfway point is at 2.5 sigma.

The binned profile is too high in the wings and too low in the core.

`fit_profile_template` fits the profile to the flat for all fibers together.
In this model, each pixel is the sum of the fibers that reach it. The profile
is linear between knots every 0.1 sigma. With the fiber amplitudes of the
extraction fixed, the fit of the profile is a linear least-squares problem.
The fit uses the pixel model of the extraction: 5 sub-pixel samples and a
window of 4 sigma. Let u be the distance from the fiber center. A flat with a
regular pitch cannot separate the profile at u from the profile at
(pitch - u). Beyond 3 sigma, the profile is the Gaussian continuation
of its value at 3 sigma. The fit needs the amplitudes, and the amplitudes
need the profile. The pipeline alternates the fit and the extraction
twice. With an incorrect wing, the 6-sigma rejection removes good wing pixels
of bright stars. The removed pixels are different in each exposure
(`tests/test_fiber.py` has a known-truth case).

### B2. Extraction (`fiber.extract`, `fiber.pipeline`)

The profiles of adjacent fibers overlap, so a sum over a fixed window mixes
the light of neighbors. The extraction fits all fibers of a row
together. Before the fit, the pipeline corrects the trace positions and
subtracts the scattered light. After the fit, the pipeline treats cosmic
rays, the noise of bright spectra, the halo of bright fibers and saturated
fibers.

**Trace shift (flexure).** Flexure (small mechanical motions in the
spectrograph) moves the spectra on the detector. The fibers of a science
frame can be a fraction of a pixel from the fibers of the lamp flat.
`trace_offset` (`fiber.trace`) measures the shift in bands of 50 rows. It
does a linear fit of the profile and its derivative to each bright fiber.
The flux-weighted median of the offsets is one shift for all traces. The
pipeline measures the shift twice, the second time with the shifted traces.
The header keyword `SF TRACE_SHIFT_PX` has the shift.

**Scattered light and fit.** `fiber_background` measures the scattered light
between the fibers (A3, with the fiber edges at +-3.5 sigma). It takes the
median over 5 adjacent gaps. This median rejects the wing of a bright star
or a lit calibration fiber in a gap. After the subtraction of the scattered
light, `extract_fibers` fits the amplitudes of all fibers of a row together,
with pixel-integrated template profiles. Each fiber overlaps at most `bw`
neighbors on each side. The normal matrix of one row is banded. A
banded Cholesky solver gives the amplitudes. The variances of the amplitudes
are the diagonal of the inverse matrix, from a recursion on the band
(Takahashi et al. 1973). The weights come from the model: the fitted fibers
plus the subtracted background (photon noise) plus the read noise.

The function rejects pixels more than 6 sigma from the model. The threshold
includes two model errors. The first error is 5% of the model, for
profile-shape errors on bright frames. The second error is 2% of the peak of
the brightest fiber at the pixel. Starlight has narrower wings than the lamp
flat. Without the second error, the rejection removes good wing pixels of
bright stars and biases their flux (`tests/test_fiber.py` has a known-truth
case). `extract_exposure` then divides each spectrum by the fiber flat (B3).

**Cosmic rays.** A cosmic ray that covers the whole profile of one row
agrees with the profile. The fit of the row keeps the cosmic ray. In
the extracted spectrum, the cosmic ray is a spike of 1 or 2 rows, narrower
than the line spread function. `cosmic_ray_rows` marks a row when two
conditions are true:

* The flux of the row is more than 6 errors above the running median of 5
  rows.
* This excess is also more than half of the excess of the row above the
  running median of 41 rows (the continuum).

The error includes a model error of 1% of the flux, because bright spectra
have structure at the scale of one row beyond their errors. A line with a
FWHM of 3 rows or more keeps at least 60% of its peak in the median of 5
rows. A line does not pass the second condition. The function also
marks the rows next to a marked row if their excess is more than 3 errors.
Marked rows get no value. `SF CR_ROWS` gives the number of marked rows.

**Noise floor.** Bright fiber spectra have noise beyond the photon noise
(modal noise of the fibers, variable fringing). `extract_exposure` adds
`noise_floor * flux` in quadrature to `ERR`. `FiberArm.noise_floor` has one
value for each spectrograph, and the header has it as `SF NOISE_FLOOR`.
`validation/measure_noise_floor.py` measures the noise floor from pairs. A
pair is one target in the same fiber in two consecutive exposures, with a S/N
above 60 in both. A running median of the flux ratio absorbs changes of
throughput and seeing. The floor is the value for which the median over the
pairs of the reduced chi^2 of the differences is 1. The chi^2 of a pair is
the median over its pixels divided by 0.4549, so lines and cosmic rays do
not count. The HRS value is such a measurement. The LRS arms have too few
bright pairs (`validation_4most.md`, "Known limits"). The noise floor is
independent between exposures. The test of the errors with two
exposures (A7) includes it.

**Halo crosstalk.** The image of a fiber has a faint halo far beyond the
profile of B1. A bright star adds light to the spectra of other fibers.
The model puts light of each fiber into its neighbors on the slit. In the
extracted spectra, fiber `k` contains `c1 * L_k * sum_j w(d_kj) F_j`
(`neighbor_light`):

* `d_kj` is the distance in fiber pitches.
* `F_j` is the spectrum of fiber `j`, smoothed along the dispersion (see
  "Halo along the dispersion" below).
* `w` is the halo profile of the instrument (`FiberArm.halo_profile`,
  `w(1) = 1`). `halo_weight` interpolates log `w` linearly between the
  tabulated distances. Beyond the last distance, `w` falls linearly to 0 over
  two pitches.
* `c1` has no unit. It is the fraction of the light of a fiber that its next
  neighbor receives, for an extraction with uniform weights.
* `L_k` is the leak factor of fiber `k` in each row (`extract_fibers`). It is
  the response of the fit to a flat pedestal, relative to uniform weights.
  The fit weights the pixels by the model variance. A bright fiber has less
  weight in its center, so its fit picks up more of a pedestal
  (`tests/test_fiber.py`). The leak factor makes the correction valid for
  faint and for bright fibers.

`fit_crosstalk` (`fiber.pipeline`) measures `c1` of an arm from the sky
fibers. Each sky fiber gives one point: its median excess over the sky model,
and its median `L_k * sum_j w(d_kj) f_j`. A line through the points of one
exposure gives `c1`. The function combines the exposures of an arm. The
pipeline applies `c1` as it is (`applied_crosstalk`, `SF CROSSTALK_APPLIED`).
A negative `c1` becomes 0. A block without a fit (no exposure with enough
sky fibers) takes `FiberArm.halo_near` for the far halo, with an error of
100%.

The halo also reaches the gaps between the fibers, where `fiber_background`
measures the scattered light. The scattered-light fit takes the halo of
a bright star in the nearest gaps as scattered light. The smooth model then
spreads this light over the fibers on both sides of the star. Then the
pipeline subtracts too much light from these fibers. `extract_with_halo` extracts each exposure a second time. Before the
scattered-light fit, the second extraction removes the halo of the first
extraction from the image (`halo_image`: the halo of every fiber, per
pixel). The second extraction gives the final `c1`. Then the pipeline
subtracts `c1 * L_k * neighbor_light` from every fiber.

The variance gets the error of this correction: the relative error of the
halo profile (`FiberArm.crosstalk_rel_err`) and the posterior error of `c1`.
The header has `SF CROSSTALK`, `SF CROSSTALK_ERR` and
`SF CROSSTALK_APPLIED`.

**Halo profile.** Each arm has two halo profiles, one for each of the two
steps of the correction. A halo profile is the light from a neighbor at 1,
2, ... fiber pitches, relative to the light at one pitch. Each arm also has
the relative error of the halo that the model predicts
(`FiberArm.crosstalk_rel_err`). `scripts/measure_halo_regression.py`
measures these values from the sky fibers of many exposures. In a field with
hundreds of targets, each sky fiber has neighbors of many brightnesses at
many distances. The continuum of a sky fiber above the sky model is a linear
function of the light of the fibers at each distance. This linear model has
one coefficient for each distance and one offset for each exposure. A
non-negative least-squares fit gives the coefficients. The fit rejects sky
fibers with a source of their own. A bootstrap over the sky fibers gives the
errors. The profile is the best sequence through the coefficients that does
not increase with the distance (weighted least squares, pool adjacent
violators). The profile ends at the last distance whose summed coefficients
are above twice their error (`reach`). The variance of the residuals as a
function of the predicted halo gives the relative error. With these
profiles, the pipeline fits the coefficient at one pitch for each night.

1. `FiberArm.halo_image_profile` (12 pitches) is the profile of the first
   `c1` and of the halo image. The second extraction takes this halo image
   out before its scattered-light fit. The profile comes from the first
   extraction (`--extraction first`).
2. `FiberArm.halo_profile` (22 to 34 pitches) is the profile of the final
   `c1` and of the light that the pipeline takes from each fiber. The
   profile comes from the second extraction (`--extraction second`, the two
   extractions of `extract_with_halo`).

The two profiles differ, because far from a star the halo and the scattered
light cannot be separated. In the first extraction, the gaps between the
slitlets carry the far halo of bright fibers into the scattered-light fit.
This fit takes a part of the far halo away from the fibers. The
coefficients of the first extraction end at 12 pitches. In the second
extraction, the gaps are clean. There, the same fibers show a halo to about
26 pitches. The 12-pitch profile is not sufficient for both steps. With it,
the light that stays in the sky fibers follows the light of the fibers at 6
to 20 pitches in all arms (`validation/check_halo_residuals.py`). Each
further halo-removal pass moves more of the smooth light into the halo. In a
third extraction, the coefficients beyond 10 pitches are 25% larger again.
The scatter of the sky fibers does not decrease. The pipeline uses two
extractions.

**Halo along the dispersion.** The halo of a fiber image is the same in all
directions on the detector. The light that fiber `k` gets from a row of
fiber `j` spreads over the rows of fiber `k`. The width of this spread is the
distance of the two fibers across the slit. The halo falls with the distance
`r` from a fiber about as `r^-3.3`. At the first pitches, the profile `w`
falls as `d^-2.3`. At the distance `D` (pixels) across the slit, the light
of one row spreads along the rows as `(1 + (dy / D)^2)^-1.65`
(`along_kernel`). `neighbor_light` smooths the spectrum of each neighbor with
this kernel before it takes the sum. `FiberArm.halo_along` is the scale of
the kernel over `D`. It is 1 for 4MOST, and 0 for a halo in the same row.
Each distance of `HALO_ALONG_CLASSES` has its own kernel. A neighbor takes
the kernel of the nearest distance. Rows of a neighbor without a value do not
enter. The halo of such a row comes from the rows around it.

Without the kernel, each absorption line of a bright star appears inverted in
the fibers next to it. The sky fibers with a star above 10000 e- per row at
one place test the kernel. A scan of the kernel on these sky fibers uses
three nights and a free amplitude. The scan gives the scales 6 to 8 pixels
at one pitch, 12 at two and 18 at three pitches. The best amplitude is the
applied halo coefficient. The data agree with the isotropic halo, with
no free parameter.

**Row terms of the near halo.** The halo of the nearest fibers is not the
same along an arm. It is also not the same on the two sides of a fiber. The
next values are relative to one halo coefficient for each arm. Along the HRS
arms, the halo at one pitch changes from +14% of the coefficient at the blue
end to -15% at the red end. The two sides differ by up to 4 to 10% of the
coefficient. In the LRS red arms, the halo at one pitch rises to 2.5 to 2.9
times the coefficient above 9000 A (both sides). In the last 8% of the rows
of the LRS blue and green arms, the dichroic cuts the light. There, a
neighbor gives 6.5 to 41 times the coefficient on its larger side. One side
gives 1.1 to 7 times the other side. This is not the isotropic halo.

`FiberArm.halo_rows` has four curves along the rows for these terms
(`halo_row_terms`). Two curves are for the fiber one pitch below and the
fiber one pitch above. The other two curves are for a fiber at 2 pitches and
for a fiber at 3 to 5 pitches. `near_weight` gives the weights between these
distances. Each curve is a broken line. It gives the change of the halo
coefficient, relative to the coefficient. The weight of a neighbor at the row
`y` is `w(d)` plus the row term of its side and distance. The halo image of
the second extraction has the same terms.

**Near and far halo.** The halo of the fibers within 5 pitches has the
same strength on all nights. `FiberArm.halo_near` is the coefficient of this
near halo. Its value is the `c1` of the reduction that gave the curves.
`neighbor_light` gives the light of the neighbors in two parts (`parts`).
The first part is the fibers within 5 pitches. A fiber between 5 and 6
pitches counts partly in the first part. The second part is the other
fibers. The pipeline subtracts `halo_near` times the first part plus `c1`
times the second part.

`fit_crosstalk` fits `c1` of a calibration block with the light of all
neighbors. This value changes by 1 to 15% from night to night. The far halo
follows this value. With the fitted value, the light that stays in the sky
fibers does not depend on the fibers at 6 to 12 places. The slope of the
change of that light on the change of `c1` is 0.02 ± 0.25 of the value for a
constant far halo. The near halo does not follow the fitted value. In all
arms, a fitted value for all distances leaves light in the sky fibers at one
pitch. This light equals the change of `c1` from its usual value. The
pipeline does not use two other models. A fit of the far fibers alone has an
error 15 times that of `c1`. A second model fits the level of the near halo
for each block from the sky fibers before the sky subtraction. This model
does not agree with the products.

The header values `SF HALO_ALONG`, `SF HALO_ROW_TERMS` and `SF HALO_NEAR`
give the halo model of a product. `SF CROSSTALK_APPLIED` is the fitted
coefficient of the far halo.

`validation/check_halo_residuals.py --rows 64` measures the terms. It
compares the light that stays in the sky fibers with the light of their
nearest fibers, in 64 parts of the rows. A bootstrap over the exposures gives
the errors. `scripts/build_halo_rows.py` fits the broken lines
(`instruments/qmost/halo_rows.json`). The table comes from three nights, in
two steps. The first step uses a reduction without the terms. The second
step uses block reductions with the first table and the fixed near halo
(`--previous`). A curve stays only in the sections of the rows where it
passes the test on a fourth night. A curve stays at or above minus the
weight of the profile at its distance, because the halo is not negative. A
curve cannot follow a change within one part of the rows (96 rows). The edge
of the dichroic is sharper than one part. Below 3900 A, the values of the LRS
blue arms are not stable.

**Saturated fibers.** A fiber row with a saturated pixel within 2 sigma of
the trace center (`saturated_counts`) gets no value. The light of such a row
is unknown. Its halo in the other fibers is also unknown. Bright stars
and the lamp light in the calibration fibers can saturate. The fiber profile
with its peak at the saturation level gives a lower bound of the counts.
Then `c1 * L_k * neighbor_light` of these bounds gives a lower bound of the
halo in fiber `k` (with `halo_near` for the fibers within 5 pitches). A
pixel where this bound is above its error gets no value. At other pixels,
the bound enters the error. `fit_crosstalk` does not use the rows of a sky
fiber with a saturated fiber within the reach of the halo. The header
keyword `SF SATURATED_ROWS` gives the number of detector rows with a
saturated fiber.

B5 subtracts the sky from these spectra.

### B3. Fiber flat, identification and wavelengths (`fiber.pipeline`, `fiber.wavecal`)

The science frames of an arm need three calibrations: the fiber flat, the
identity of each trace and the wavelengths. The pipeline makes these
calibrations from one block of lamp flats, one comb frame and the frames of
the calibration fibers (B4). It uses the fit of B2 (`extract_fibers`).

* **Calibration block** (`calibration_block`). Lamp flats with a gap of more
  than one hour belong to different blocks, for example the afternoon before
  and the morning after a night. The fibers can move between two blocks. A
  stack of the flats of two blocks then rejects the steep slopes of the fiber
  profiles as outliers. The fiber flat gets holes. The pipeline uses the
  block nearest in time to the science frames of the arm. It uses the comb
  frame (frame type `arc`, A2) nearest in time to that block. The frames
  of the calibration fibers (arc lamp and comb) are the frames nearest in
  time to that comb frame (`sequence_frames`, B4).

  First, `calibration_frames` keeps only the calibrations with the detector
  configuration of the science frames. `Instrument.detector_configuration`
  defines this configuration. For 4MOST, the configuration is the CCD name,
  the readout mode and the binning. Science frames with different
  configurations need separate runs. Without science frames, the latest flat
  defines the configuration. 4MOST refuses a frame without one of these
  keywords. It also refuses a readout mode other than the science mode
  without binning. The gain and the read noise of other modes have no
  measurement.
* **Fiber flat.** The extracted lamp flat of each fiber, divided by the lamp
  spectrum, is the relative throughput times the 1D pixel response
  (`fiber.pipeline.flat_response`). The lamp spectrum is a function of the
  wavelength. It is the median over the fibers at each wavelength, after the
  pipeline scales each fiber by its throughput. It is not the median at each
  detector row. At a fixed wavelength, a fiber is offset from other fibers by
  tens of rows. The lamp spectrum times the efficiency of the arm is steep at
  the dichroic edges and at the blue end. A flat that is normalized at a
  fixed row has an error of several percent there, different for each fiber.
  The flat needs no term for the dispersion of a fiber. For the same flux
  density, the flat and a science spectrum have the same counts per pixel. A
  fiber without wavelengths keeps the median at each row.
* **Flat-field noise is not in `ERR`.** The pipeline does not propagate the
  noise of the extracted fiber flat into the science spectra. The median
  normalization also correlates the fibers at one wavelength. Repeat-exposure
  differences cannot measure these errors, because both exposures share the
  flat. For a faint star, these errors are small relative to its noise. For a
  very bright star, they are not small. The twilight frames give a test of
  the fiber flat that does not use science frames (`validation_4most.md`,
  "Fiber flat on the twilight frames").
* **Fiber identification.** The pipeline links each trace to its slot and
  its target. `Instrument.slit_layout` gives the slots and the slitlet of
  each slot (824 slots for 4MOST, B4). `match_slit_layout` assigns the
  traces to these slots by dynamic programming:
  * The expected gap between two traces is one pitch for each slot, plus an
    extra gap at each slitlet boundary.
  * A gap that differs from its expected value costs its squared difference,
    in units of 3 pixels.
  * A slot without a trace (a dead fiber) has a fixed cost.

  Without a slit layout, the pipeline stops. A numbering of the traces in
  order is incorrect after a missing fiber.

  The fiber table of each frame (`Instrument.fiber_table`) then gives the
  target and the type of each slot. The types are `OBJECT`, `SKY`,
  `SIMCAL` (a calibration fiber) and `UNUSED`. For 4MOST, the type comes from
  the column `FIB_USE` of the table `FIBINFO`. The calibration fibers carry
  the comb during a science exposure. A fiber that is not healthy, or whose
  positioner did not move, is `UNUSED`. The catalog entry does not describe
  the light of such a fiber. Its spectrum gets the flag `OFF_TARGET`. A fiber
  whose positioner moved but did not converge keeps its type. It gets the
  warning flag `NOT_CONVERGED`. In most cases, such a fiber has the light of
  its target at a lower level (`validation_4most.md`, and `operations.md`,
  "Quality flags").
* **Arm values.** `FiberArm.wave_range` and `FiberArm.resolution` are priors
  (`instruments.qmost`). The range selects the arc lines. The nominal
  resolving power sets the blends of the arc line list (A4) and the line
  groups of the sky zero point (B5). It also sets the templates of the
  velocities (B9). The wavelength solution of each night gives the range of
  the data.
* **Wavelengths of the calibration fibers** (`fiber_wavelengths`). The arc
  lamp reaches only the calibration fibers. This function runs on these
  fibers only (`fiber.comb.calibration_fiber_stage`). The comb then gives the
  wavelengths of all fibers (B4). Each calibration fiber needs its own
  solution. The match of A5 needs a first solution. The steps are:
  1. *Seed.* Each fiber starts from its wavelengths on a checked night, the
     seed. The shift of its detected lines against that seed moves these
     wavelengths (`seed_shift`, B4 has the conditions). `identify_and_fit`
     (A5) then fits all rows with degree 5. Before the removal of the blends
     (step 4), a fit needs 26 lines and an rms below 0.8 pixel. This guard
     rejects chance identifications. If no fiber has a seeded solution, the
     arm stops (`RuntimeError`).
  2. *Sweeps along the slit* (`_sweep`): each fiber starts from the solution
     of its neighbor, shifted by the cross-correlation of the two arc
     spectra. The new fit replaces the old fit if it has 2% more lines per
     unit rms. The sweeps go in both directions until no fit changes (at
     most 4 sweeps). A fiber without a solution from its seed gets the
     solution of a neighbor. Also, an incorrect solution (for example, no
     correct lines at one end of the detector) cannot stay between correct
     neighbors.
  3. *Degree* (`cv_degree`): the lines of each fiber, sorted by pixel, go
     into 5 interleaved groups. A fit to the other groups predicts each
     group. The robust rms of all fibers together is the CV error. The
     pipeline uses the lowest degree within one standard error of the best
     degree (paired bootstrap over the lines). All degrees use the same
     fibers. Each training fold must contain at least as many lines as the
     largest model has coefficients. A degree that no fiber can support is
     not in the comparison.
  4. *Blends* (`common_offsets`): at the resolving power of an arm, many
     catalog lines are blends with lines that the catalog intensities do not
     predict. A blend has the same offset in all fibers. The pipeline
     removes each line whose median residual over the fibers is larger than
     0.1 pixel. A line counts only if 10 fibers have it. Then the pipeline
     fits all fibers and selects the degree again. After the removal, the
     seeds are established solutions. A fit then needs 2 lines per
     coefficient. A fiber whose new fit fails keeps its earlier fit with the
     blends.
  5. *Joint fit* (`joint_fit`): the identified lines of all fibers together
     fit one model, lambda(y, k) = P(y, s_k) + z_k. P is a 2D Chebyshev
     polynomial in the row y and the position s_k of fiber k across the
     slit. This position is the trace center at the middle row. The term z_k
     is a free zero point for each fiber. The optics change smoothly along
     the slit. All fibers share the shape of the solution. One fiber alone has few lines near the ends
     of the detector. The polynomial of one fiber has weak constraints
     there. The fit rejects lines more than 3 robust sigma from the model.
     Cross-validation (5 interleaved groups of the lines of each fiber,
     one-standard-error rule, fewest coefficients first) selects both
     degrees. The fit uses the deviations of the lines from the mean of each
     fiber. These deviations do not contain the zero points. The fit
     has only the coefficients of P. The fit excludes the known blends, also
     for a fiber that keeps its earlier fit. After each rejection, a fiber
     needs at least three clean lines for its zero point. The common model
     gives the dispersion shape of the fiber. A fiber with fewer clean lines
     leaves the fit and has no solution. The last fit uses the final line
     mask.

### B4. Dense slits and comb wavelengths (4MOST; `fiber.trace`, `fiber.comb`)

Three properties of 4MOST set the steps B1 and B3. One file has three arms,
the slit is dense, and the science fibers get no arc lamp.

**Files and frames.** One 4MOST file has the three arms of one spectrograph
as image extensions. The pipeline treats each extension as one frame, with
the path `<file>[<EXTNAME>]` (`Instrument.frame_paths`). The fiber table of a
frame comes from the tables `FIBINFO` and `METROLOGY` of its file. It has the
rows of its spectrograph, sorted by slot. B3 gives the types of the fibers.

The wavelength direction on the detector differs between the arms. The sky
steps (B5) interpolate on the wavelengths of a fiber. The pipeline
reverses the rows of the image of an arm with decreasing wavelengths
(`Detector.flip`). The pipeline refuses a solution that decreases with the
row.

**Dense slit.** The fiber pitch is 6.5 pixels, or 5 sigma, and the slitlets
are about 26 pixels apart.

* *Centers.* A flux-weighted centroid in a window of several pixels includes
  the wings of the neighbors. A fiber with a third of the flux of its
  neighbors then moves toward one of them, band after band. The pipeline
  then loses the trace. A curved trace falls behind. `trace_fibers`
  takes the center and the width from the three pixels at the local
  maximum. It fits a parabola to the logarithm of the flux, which is exact
  for a Gaussian core. The peaks are at least `FiberArm.trace_min_sep`
  pixels apart.
* *Profile fit.* `refine_profiles` then uses only the pixels within
  `trace_min_sep` of the center.
* *Slit layout.* `match_slit_layout` needs the extra distance at a slitlet
  boundary. The largest gaps, one per boundary, give this distance. A
  slitlet gap is 3.5 pitches, and the gap of a dead fiber is 2 pitches.
* *Background.* The fibers of a slitlet leave no free pixels between them.
  The measurement of the scattered light uses only the slitlet gaps.

**Comb wavelengths** (`fiber.comb.comb_wavelengths`). The arc lamp (ThAr)
reaches only the 12 calibration fibers at the ends of the slit. All fibers
get a Fabry-Perot comb, with hundreds of lines per arm with unknown
wavelengths (`validation_4most.md`, "Calibration", has the numbers).

1. *Arc.* `fiber_wavelengths` (B3) gives the wavelengths of the calibration
   fibers from the mean of the frames with the arc lamp. The day
   calibrations repeat each lamp setting five times (`sequence_frames`).
   `Instrument.arc_seed` gives the seed of each calibration fiber (B3, step
   1), and `scripts/build_arc_seed.py` makes the seed. `seed_shift` finds
   the shift of the detected lines against the seed, up to 25 pixels. At
   the true shift, most lines match the line list. The shift must have 15
   matches and 1.5 times the matches of any other shift. The fit that
   follows gives the wavelengths of the night. The seed only selects the
   lines. A search without a seed is not safe on 11 or 12 fibers. It can
   lock onto a solution that is wrong by a few pixels
   (`validation_4most.md`).
2. *Comb line list* (`comb_points`, `fit_comb`, `comb_linelist`). The comb
   frame of the same fibers gives the pixel of each comb line, and step 1
   gives its wavelength. A comb line has the wavenumber n / (2 d), with an
   integer n and the gap d of the etalon. The pipeline numbers the lines by
   their wavenumber steps. A cubic spline of the line number then fits the
   wavenumbers of all calibration fibers. A cross-validation over the lines
   gives the knot spacing of the spline. The spline takes up the slow
   change of d with wavelength and the unknown origin of the numbers. The
   fit averages the errors of the single arc solutions.

   Two rules keep the errors of the arc solutions out of the comb. First,
   only the comb lines between the first and the last arc line of a fiber
   enter (`arc_span`). Beyond its arc lines, an arc solution is an
   extrapolation, and it is wrong by pixels there. The arc lines of an arm
   do not reach the ends of its range. Second, the three arms of a
   spectrograph see the same etalon, so their comb lines are the same lines
   (`FiberArm.comb_group`). The fit uses the comb lines of all three arms
   together (`group_comb_points`). Where one arm has no arc lines, another
   arm has them. Beyond the range of all arms, the comb continues with a
   constant step in wavenumber. This continuation alone is not accurate.
   Beyond the last arc line, it is wrong by several pixels
   (`validation_4most.md`, "Wavelength scales of two arms on the same comb
   lines").
3. *All fibers* (`propagate_comb`). The comb line list replaces the arc line
   list in `identify_and_fit`. A comb is periodic. A seed that is wrong by
   one line spacing gives a good fit with wrong wavelengths, and the rms
   cannot show this error. The identification starts in the
   calibration fibers of one slit end, with their arc solutions as seeds. It
   then moves along the slit. Each fiber uses the solution of the last
   solved fiber as its seed. Three tests protect the numbering:
   * The solution differs from its seed by less than 0.45 of the smallest
     line spacing. The offsets of the slitlets are 1 to 2 pixels.
   * This difference is nearly constant along the rows. A numbering error
     of one line is the local line spacing, which changes by a factor of
     about 2 along the detector.
   * A second pass starts at the other slit end. The two passes must agree,
     and each pass must arrive at the arc solutions of its far end.

   All comparisons use only the rows between the first and the last comb
   line of both solutions.

   *Slitlet offsets of the high-resolution slit* (`line_offset`). The
   slitlets of the HRS slit are tilted. At each slitlet end, the solution
   jumps by more than the step limit. In the blue arm, it jumps by more
   than one comb spacing. A cross-correlation within the step limit then
   finds a wrong comb line. The offset of a fiber against the last solved
   fiber is constant in wavelength, not in pixels. The comb spacing changes
   along the detector, so only the true offset matches all lines. Before
   each fit, the function measures the offset in wavelength from all comb
   lines of the fiber, over 2.5 comb spacings on each side. It accepts the
   offset only if at least 60% of the lines match within 0.5 pixel and no
   other offset reaches 70% of that fraction. For an offset beyond the step
   limit, the seed is the last solution plus this offset. The step test and
   the variation test then apply to the difference between the fit and
   this seed. For an offset within the limit, the normal cross-correlation
   step runs. The function tries the line-offset seed only if it rejects
   that step.
4. *Joint fit.* `joint_fit` (B3) fits the comb lines of all fibers.

**Line spread function of each fiber** (`line_fwhm`, `etalon_fwhm`,
`lsf_fwhm`). The resolving power of a fiber needs the width of unresolved
lines. Only the comb reaches all fibers, but a comb line is not an
unresolved line. A line of a Fabry-Perot etalon has a width of its own,
close to a Lorentzian. The calibration fibers get both lamps. The steps are:

1. The width of the lines of one spectrum is the median FWHM of the
   Gaussian fits of its bright lines. The fit uses lines with a center error
   below 0.05 pixel and needs at least 15 lines.
2. In the calibration fibers, the arc lines give the line spread function,
   taken as a Gaussian. The comb lines give its convolution with the etalon
   line. The measured width follows that of a Voigt profile,
   `f = 0.5346 f_L + sqrt(0.2166 f_L^2 + f_G^2)` (Olivero and Longbothum
   1977). This relation gives the FWHM `f_L` of the etalon lines. The value
   of the arm is the median over the calibration fibers. All fibers use the
   comb lines of the same frame. The comb of the frame that lights only the
   calibration fibers is narrower by up to 5%.
3. The same relation, solved for `f_G`, gives the line spread function of
   every fiber from its comb lines.

The etalon lines are 0.5 to 1.6 pixels wide in LRS and 2.8 to 3.5 pixels
wide in HRS. In HRS, they are wider than the line spread function (2.3 to
2.6 pixels). A Gaussian fit does not see the wings of the etalon lines. The differences between the fibers are too small. For a fiber that differs
by 10% from the calibration fibers, the result is wrong by 3 to 4% toward
their value. A simulation with Voigt profiles gives this result. The lamps do
not light the fibers through the telescope. `validation/check_line_widths.py` compares the result with the isolated sky
lines of the sky fibers (`validation_4most.md`, "Resolving power"). The
calibration file has the FWHM of each fiber in pixels
(`FIBERS.LSF_FWHM_PIX`) and the values of the arm (`META`: `widths`). The L1
container has the FWHM in Angstrom at the center of the arm
(`FIBINFO.RESOLUTION`).

### B5. Sky (`fiber.sky`, `fiber.pipeline.reduce_exposures`)

Every fiber receives sky light: the emission lines of the atmosphere and a
continuum. A fiber does not measure the sky next to its object. Sky
fibers point at blank sky, and the pipeline models the sky from them. The
fibers differ slightly in throughput and in wavelength zero point. The sky
lines measure these differences and the wavelength zero point of each
exposure.

**Groups of exposures.** The corrections of each fiber combine several
exposures. The shift and the line width of a fiber combine all exposures of
the calibration block. The throughput of a fiber combines the exposures of
one field (step 4). Exposures belong to one field only if their field labels
and their fiber assignments agree. The fiber assignment uses the type, the
target name and the coordinates of each row, with the coordinates rounded to
0.036 arcsec. The noise-floor fit and the field stacks use the same groups.
A repeated `OBJECT` label alone does not identify a repeated observation of
the same targets.

**Steps.** The pipeline reduces all exposures of an arm together:

1. **Crosstalk** (B2). The pipeline fits `c1` with all exposures and
   subtracts the halo light from every fiber.
2. **Master sky** (`master_sky`). One cubic B-spline fits the pixels of all
   sky fibers (Kelson 2003, in one dimension). A fiber needs pixels with a
   valid wavelength, a valid flux and a positive error. The fibers have
   different wavelength zero points. Together they sample the sky at
   sub-pixel offsets. The knot spacing is half a pixel with 24 or more sky
   fibers. With fewer fibers, the knot spacing is 12 pixels divided by the
   number of fibers, but not more than one pixel. A knot interval then has
   the pixels of 12 fibers or more. With one knot per pixel, each bright sky
   line leaves a residual with alternating signs, the same in all fibers.
   The knots are at quantiles of the data, so each interval has data.
   `master_sky` rejects a sky fiber that contains a star. The median level
   of such a fiber differs from the median of all sky fibers by more than
   3 robust sigma plus 10%. Sky fibers within 3 traces of a lit calibration
   fiber do not enter (`FiberExposure.sky_fibers`). A lit fiber has a lamp
   spectrum more than 20 times brighter than the sky. The wings, the halo and
   the saturated lines of a lit fiber look like sky. Each fiber adds a banded
   block to the normal equations. A fit without one fiber
   (`leave_one_out`) subtracts that block and solves the equations again.
   This fit is exact. A fit without one fiber returns no value beyond the
   wavelength range of the remaining fitted pixels. Its derivative has the
   same limit. The fixed knot range alone does not show that data cover a
   wavelength.

   The weights of the fit do not use the error of each pixel
   (`model_variances`). The variance of an extracted pixel comes from its
   own counts. A pixel that is high by chance has a larger variance.
   Weights from these variances give a sky that is too low, and then every
   sky-subtracted spectrum is too high. In the fit, the variance of a pixel
   is the median variance of all sky fibers at its wavelength, times a
   factor for the fiber. This factor is the running median (201 pixels) of
   the ratio of the variance of the fiber to that median. The pixel
   rejection uses the same variances.
3. **Shift, throughput and line width of each fiber** (`fit_sky_lines`). A
   wavelength range without catalog sky lines gives no relative correction.
   Stellar absorption in blue sky fibers is not a sky-line reference. The
   model is the sky model `S` with a shift `d` and a change of line width,
   times the throughput `a`, plus a continuum:
   `a (S + d S' + b S'') + continuum`. This is a linear fit of `a`, `a d`
   and `a b`. `b` is half the difference of the squared line widths (sigma)
   of the fiber and the model. The line spread function changes along the
   slit by a few percent. A fiber with wide lines has lower line peaks.
   Without the width term, the least-squares amplitude of such a fiber is
   too low. The throughput of the fiber and its flux scale are then
   wrong. `S''` has no net flux, so `a` is the ratio of the line fluxes. The
   width term is the first order of the broadening. For lines that are 6%
   wider than the model, it gives 90% of `b`. The continuum (for example, a
   star) is a cubic B-spline with a knot every 30 pixels. A banded weighted
   fit removes the continuum from the data and from the model. The
   3-parameter fit that follows gives the same result as the joint fit
   (Frisch-Waugh-Lovell theorem). `fit_sky_lines` rejects pixels more than
   5 robust sigma from the fit (stellar lines). It fits a sky fiber against
   the sky model without that fiber. It does not use pixels within 150 km/s
   of nebular emission lines (H II regions), because these lines have their
   own velocities.
4. **Combination and shrinkage** (`block_shifts`, `combine_fibers`, `shrink`).
   **Shift and line width: one value per fiber for the night.** Both values
   are properties of the fiber. They come from its position on the slit and
   its line spread function. In one night, the shift of a fiber changes
   between the exposures as its errors predict. This change is smaller than
   the differences between the fibers (`validation_4most.md`, "Sky-line shift
   of the fibers"). `block_shifts` removes the median shift of each exposure,
   because each exposure measures against its own sky fibers. It then takes
   the inverse-variance mean over all exposures of the calibration block.
   Values more than 4 errors from the median of the fiber do not enter. A
   fiber with a bright star has no usable sky lines in its own exposure. It
   gets its value from the exposures in which it has a faint target. With one
   value per field, such a fiber keeps its offset. **Throughput: one value per
   fiber and field.** The throughput of a fiber for the sky changes from field
   to field, because the fiber moves. The inverse-variance mean uses the
   exposures of one field only. **Partner arms.** The sky lines measure the
   throughput of the fiber for the light of the sky, relative to its lamp
   flat. The throughput for the sky and the lamp flat differ by several
   percent. This difference is a property of the fiber. It is nearly the same
   in the arms of a spectrograph. The ratio of the green and red arms of a
   fiber has a scatter of about 3%. This scatter is the value of
   `PARTNER_SCALE_TAU` (`validation_4most.md`, "Sky throughput of the fibers",
   has the measured values). A blue arm has few (LRS) or no (HRS) sky lines
   and cannot measure the throughput. Without a value, the blue spectrum of a
   fiber has a different flux scale from its green and red spectra. The
   pipeline then subtracts the sky of the blue arm with the wrong scale. An arm without sky lines (`FiberArm.sky_throughput_from`) uses the
   throughputs that its partner arms measure for the same fibers in the same
   exposures (`partner_throughputs`). For each partner arm, this value is the
   mean over the exposures of the field, with 0.03 added to its error once
   (`PARTNER_SCALE_TAU`, `partner_corrections`). These values enter the
   inverse-variance mean together with the value of the fiber in its own arm.
   The pipeline reduces the partner arms first. `SF SKY_SCALE_PARTNERS` gives
   the number of partner products of an exposure. The column
   `sky_scale_applied` of the fiber table gives the applied throughput. The
   line width does not use partner arms. The shift of a fiber comes from its
   place on the slit along the dispersion. It is the same velocity in all arms
   of a spectrograph. A blue arm cannot measure the shift: HRS blue has no sky
   line, and LRS blue has a few weak lines. A blue arm applies the shift
   of the green arm as a velocity (`FiberArm.sky_shift_from`,
   `partner_shifts`). The pipeline divides the applied shift of the fiber in
   the green product (Angstrom) by the median wavelength of the fiber there.
   It multiplies the result by the median wavelength of the fiber in the blue
   arm. `SF SKY_SHIFT_PARTNER` is 1 if the green product is available. The
   velocities of stars in two arms and against Gaia are the test
   (`validation_4most.md`, "Sky-line shift of the fibers"). Shrinkage then
   moves a noisy value toward the mean of the sky fibers. The mean `m` and the
   intrinsic scatter `tau` come from the sky fibers (`random_effects`, the
   Paule-Mandel estimator). In this estimator, `tau^2` solves
   `sum w (v - m)^2 = n - 1` with `w = 1 / (tau^2 + err^2)`. A value with
   a large error has a small weight. A sky fiber more than 4 sigma from a
   robust first estimate (median and MAD) is a failed measurement. It does not
   enter `m` and `tau`. One failed fiber would increase `tau` and stop the
   shrinkage of all fibers. Each fiber gets the posterior mean
   `m + (v - m) tau^2 / (tau^2 + err^2)` (empirical Bayes). A fiber with a
   faint sky or a bright star stays near `m`. A fiber more than 4 sigma from
   `m` (a failed measurement) gets `m`. In short exposures of a very bright
   star, the sky fibers carry the light of the star. Their shifts are then
   wrong but have small errors. Three rejections remove these shifts. The
   first is the rejection over the exposures of the block (`block_shifts`).
   The second is the rejection of sky fibers with a deviant level in the sky
   model (`master_sky`). The third is the rejection of failed measurements.

   **Throughput against the field radius** (`throughput_profile`,
   `profile_at`, `field_radius`). The lamp flat does not light the field in
   the same way as the sky. At the edge of the 4MOST field, the throughput
   of a fiber for the sky is far above its lamp flat. The change is steep
   (`validation_4most.md`, "Sky throughput of the fibers", has the
   profiles). With a constant mean `m`, the fibers at the edge are more
   than 4 sigma from `m` and get the mean throughput as failed measurements.
   The mean is a profile against the distance of the fiber from the
   field center (header `RA` and `DEC`, coordinates of the fiber table).
   The profile is one function for the calibration block, because it
   belongs to the lamp flat of the block. Its nodes are the medians of the
   sky-line throughputs of the sky fibers of all exposures, in parts of the
   radius. The medians use the values of the arm and of its partner arms.
   The outermost part and the next part have 30 fibers each. Toward the
   center, the parts then double in size, up to one tenth of all fibers,
   because the profile is steep only at the edge. Between the nodes, the
   profile is linear. Beyond the last node, it continues with the last
   slope for at most the distance between the last two nodes. The shrinkage
   uses the ratio of the throughput of a fiber to the profile at its
   position. `m` and `tau` are those of the ratio, and a fiber at the
   edge is a normal fiber. A fiber without a measurement gets the value of
   the profile. With fewer than 3 parts (fewer than 90 sky-fiber
   measurements in the block), there is no profile, and the mean is a
   constant. A fiber without coordinates has the profile value 1.

   **Scatter against the field radius** (`scatter_profile`). The fibers
   also scatter more about the profile at the edge of the field than at its
   center. The scatter of each part is 1.4826 times the median of
   `|ratio - 1|` of its sky fibers. The parts are those of the throughput
   profile. In the shrinkage, this scatter is the lower limit of the
   intrinsic scatter of a fiber (`shrink(tau_min=...)`). A precise
   value of a fiber at the edge is not a failed measurement, and the fiber
   keeps its value. A fiber without coordinates has no such limit.

   **Throughput along the slit** (`slit_profile`). The light of the lamp
   and the light of the sky also do not fill the spectrograph in the same
   way. The ratio of the throughput of the sky fibers to the radial profile
   changes along the slit by 1 to 3%. This change is not the same in all
   arms. The second factor of the profile is a function of the
   position on the slit. The pipeline sorts the sky-fiber measurements of
   the block by this position into 12 parts with equal numbers. Each part
   needs at least 30 measurements, else there is no such factor. The
   factor is the median of each part divided by the median of these
   medians, linear between the parts. The profile of a fiber is the product
   of the two factors. The column `sky_scale_profile` of the fiber table has
   the profile of each fiber. The header has the nodes:
   `SF SCALE_PROFILE_R<n>` (degrees) and `SF SCALE_PROFILE_T<n>` for the
   radius, `SF SCALE_SLIT_X<n>` (the index of the trace) and
   `SF SCALE_SLIT_T<n>` for the slit.
5. **Subtraction** (`subtract_sky`). The function shifts the wavelengths by
   `d` and divides the fluxes by `a`. It fits a master sky, removes the
   width term `b S''` from each sky fiber, and fits the master sky again.
   This second model has the mean line width of the sky fibers. The sky of
   a fiber is `S + b S''` with the `b` of that fiber. The function
   subtracts this sky.

   **Sky lines and sky continuum** (`sky_lines_only`). The steps below
   separate the sky lines from the sky continuum. The sky-line estimate
   subtracts a running minimum from a sky spectrum. This filter interpolates
   missing values only for its own use, and they stay missing in its output.
   Missing values cannot set a zero baseline for nearby continuum
   pixels.

   **Gradient of the sky continuum** (`continuum_gradient`). In bright time,
   the sky continuum is moonlight, and it changes across the field
   (`validation_4most.md`, "Sky subtraction", has the sizes). The emission
   lines of the sky do not follow this change. For each sky fiber, the
   function measures the residual of the continuum against the master sky,
   as a fraction of the continuum. It uses the pixels where the lines are
   below half of the continuum. A plane through these values against the
   position of the fibers in the field gives the gradient. A sky fiber more
   than 4 robust deviations from the plane does not enter (a source in the
   sky fiber). If the gradient is more than 4 errors from zero, the sky of a
   fiber is `S + g C + b S''`. Here `C` is the continuum of the model (the
   model without its lines), and `g` is the value of the plane at the
   fiber. The function then removes `g C` from the sky fibers and fits the
   master sky again. The test of a sky fiber uses the plane fitted without
   that fiber. A fiber without coordinates keeps the mean sky. The header
   has `SF SKY_GRADIENT` (fraction of the continuum per degree),
   `SF SKY_GRADIENT_ERR` and `SF SKY_GRADIENT_APPLIED`.

   **Errors at the expected flux** (`expected_errors`). The variance of an
   extracted pixel follows its own noise (step 2). An inverse-variance
   mean of the pixels of a faint spectrum is too low by about one count per
   pixel. The extraction returns the derivative of the variance of each
   fiber row with respect to its flux (`extract_fibers` with `dvar`). This
   derivative is `var^2 sum(w^2 P^3)`: 1 for photon noise and up to 1.2
   when the read noise dominates. The expected flux of a pixel is the sky
   of the fiber plus the running median (31 pixels) of the flux above the
   sky. The variance moves to that flux along the derivative. A pixel more
   than 4 sigma from its expected flux keeps its variance. The line of a
   bright star is not noise, and its photon noise is that of its real
   counts. The change of the variance is at most a factor of 4. This method
   has a limit. The fitted flux of a row can be so negative that the model
   of a pixel has no counts. The variance then does not decrease further,
   and the correction along the derivative is too large.

   The error of each fiber includes two more terms:
   * The variance of the sky model. This is the variance of one sky fiber
     divided by the number of sky fibers.
   * The sky model error (`sky_model_error`), with the variance
     `(eps * lines)^2 + (frac * continuum)^2 + sig_a^2`. The sky lines
     differ between fibers in shape and wavelength (`eps`). The sky
     continuum differs in proportion to its level (`frac`). The causes are
     the sky throughput of the fiber and a gradient of the moonlight across
     the field. The sky continuum also differs by an offset in counts that
     does not depend on the sky (`sig_a`). The causes are the bias level of
     the rows of the fiber and scattered light. The residuals of the sky
     fibers against the sky model without them give the three values.
     `sig_a` comes from the third of the continuum pixels with the faintest
     sky. `frac` comes from the third with the brightest sky. The two fits
     alternate until both values agree. Then `eps` comes from the line
     pixels. Each parameter makes the median of `z^2` equal to 0.455, the
     median of a chi^2 variable with one degree of freedom. If the sky level
     of the bright third is below 1.5 times that of the faint third, `frac`
     is 0. `sig_a` then comes from all continuum pixels. In bright time, the
     continuum is far above the noise. Without the `frac` term, the errors
     of the HRS blue arm with the Moon up are then too large
     (`validation_4most.md`, "Sky subtraction").
6. **Zero point** (`sky_zero_point`). A synthetic sky from catalog lines fits
   the master sky in 4 wavelength segments. The fit has these properties:
   * The lines come from the UVES sky atlas (Hanuschik 2003), moved to the
     laboratory scale. The builder (`scripts/build_sky_linelist.py`)
     measures the median offset of the atlas with 10 atomic lines (NIST)
     and about 250 isolated OH lines. The OH lines are from Osterbrock et
     al. (1996, 1997), with the laboratory wavelengths of Abrams et al.
     (1994).
   * Lines closer than 1.5 FWHM form a group with the catalog intensity
     ratios. Each group has a free amplitude.
   * One velocity, one Gaussian width of the line spread function and a
     smooth continuum are free.

   The error of each segment includes a systematic term for the catalog
   wavelengths of blended lines (`SKY_ZERO_SYS_KMS`). The result is the
   weighted mean of the segments.
7. **Zero point of each exposure** (`comb_zero_points`, `drift_model`). In
   4MOST, every science exposure has the comb in the calibration fibers. The
   comb gives the drift of the spectrograph since the day calibration, in
   every exposure and arm (`measure_comb_drift`). The calibration fibers
   are at the two ends of the slit, and the drift is not the same at the
   two ends. A straight line through the drifts of the calibration fibers
   against their position across the slit gives the mean drift and the
   tilt (`comb_tilt`). The pipeline applies the tilt to the wavelengths of
   all fibers before step 3 (`slit_tilt`). The sky-line shifts of the
   fibers measure only what the tilt does not explain. A tilt needs two
   calibration fibers in the first quarter and two in the last quarter of
   the slit. The pipeline does not apply a difference above 15 km/s between
   the slit ends. The error of the mean drift comes from the residuals of
   the calibration fibers around the line, not around their mean. A tilt is
   not an error of the mean drift. Each calibration fiber has a constant
   residual of its own, the same in all exposures (0.2 to 0.6 km/s rms
   between the fibers). This constant does not change the mean drift from
   one exposure to the next. `comb_drift_errors` removes the constant of
   each fiber (its median over the exposures of the block). It takes the
   scatter that stays, with the factor `m / (m - 1)` for `m` exposures.
   This scatter is 0.006 to 0.018 km/s. With the constants, the scatter is
   8 to 14 times larger (`SF SIMCAL_DRIFT_SCATTER_KMS`). With this error,
   the sky zero point gets 26 to 62% of the weight of the applied zero
   point in a green or red arm. This adds 0.05 to 0.12 km/s of noise to
   each exposure. With fewer than three exposures, the pipeline cannot
   measure the constants, and the scatter with the constants stays. The
   smallest error of a drift is 0.01 km/s (`COMB_ERR_MIN_KMS`).

   Lamp light and sky light do not have the same zero point. The sky zero
   point minus the comb drift is an offset that changes slowly. The model is
   `zero point = comb drift + offset`. The offset is a Gaussian process over
   time around a constant. The process has a scatter of 0.3 km/s and a
   correlation time of 2 hours. For the constant, the model uses the
   measured value of the arm (`FiberArm.comb_sky_offset`). Without this
   value, it uses zero with a scatter of 1 km/s. An exposure has up to two
   independent estimates of its zero point. The first is its own sky zero
   point. The second is its comb drift plus the offset that the other
   exposures predict. The applied value is the inverse-variance mean of the
   two. A sky zero point more than 4 sigma from the prediction of the other
   exposures does not enter. `DRIFT_SOURCE` is COMB+SKY or COMB. The offset
   changes slowly, and the exposures of a block share it. The sky zero
   point and the comb drift of one exposure are independent.
   `SF DRIFT_PAIR_ERR_KMS` is the independent part of the error
   of the applied zero point: `hypot(f * sky error, (1 - f) * comb error)`.
   Here `f` is the weight of the sky zero point of the exposure. This value
   is the error of the zero point in the difference of two velocities of a
   star in one block.

   **Offset of the blue arms** (`COMB_SKY_OFFSET_KMS`). The blue arms have
   few (LRS) or no (HRS) catalog sky lines. The zero point of most of
   their exposures is the comb drift plus the offset. The constant of the
   offset has one measured value per arm. The measurements and their limits:

   * The comb drift of an arm follows its spectrograph. There are two tests.
     The first test treats the green or the red arm as an arm without sky
     lines (comb drift plus the fixed offset). It compares the result with
     the sky zero points of that arm, which this estimate does not use. The
     second test compares the velocities of the same stars in two
     consecutive exposures of the blue arm.
   * The offset is not the same in the arms of a spectrograph. The green and
     red arms differ by a few tenths of a km/s (`validation_4most.md`, "Test
     of the zero point model on held-out sky zero points"). The offset
     depends on the arc lines of the day calibration, because they set the
     wavelengths of the comb lines. The offsets of the green and red
     arms give the offset of the blue arm only within that difference.
   * **LRS blue.** Some exposures have a sky zero point of their own. The
     value of the arm is the mean of these exposures and the green arm of its
     spectrograph. The velocities of the stars in the blue and green arms are
     a test (`validation_4most.md`, "Velocities", has the difference of the
     two arms).
   * **HRS blue.** The arm has no sky line, so the frames have no information
     on the offset. The value of the arm makes the velocities of the stars in
     the blue arm equal to those in the green arm. The comparison uses the
     same exposures (the "arm differences" of
     `validation/measure_velocities.py`). The mean of the green and red
     offsets gives velocities above those of the green arm
     (`validation_4most.md`). This calibration uses the stellar templates of
     the velocity measurement and no reference catalog.
   * Measure the offsets again after a change of the calibration method, and
     for each spectrograph.

   The velocities of stars against Gaia are a validation test for all arms.
   Do not use them to select an offset or the model. For the HRS blue arm,
   the agreement with the green arm is the calibration and not a test.

   A comb drift needs two calibration fibers with comb lines. An exposure
   without a comb drift gets the comb drift that the other exposures
   predict at its time, with the error of that prediction (`drift_model`).
   This model is a Gaussian process over time: a constant plus a part that
   changes with time. The part that changes has a scatter of 0.5 km/s and a
   correlation time of 1 hour. The constant has a wide prior of 5 km/s, so
   the estimates do not move toward zero. Such an exposure gets no tilt
   along the slit. In a block without any comb drift, the sky zero points
   alone give the zero points (`drift_model` of the sky zero points). An
   exposure without sky lines then gets the drift of its neighbors in time.
   `DRIFT_SOURCE` is then SKY. It is ARC if no exposure has a sky zero
   point, and the wavelengths of the day calibration stay. All exposures of
   the four nights have a comb drift.

8. **Tilt of the wavelength scale along the arm** (`wavelength_tilts`, for
   the arms with `FiberArm.sky_tilt`). The zero point is one velocity for
   the arm. The sky lines in different parts of an arm do not give the same
   velocity. The offset changes along the arm, to first order as a straight
   line. Two effects cause this tilt. First, the comb wavelengths come from
   the arc lamp in the calibration fibers, and this transfer is not the
   same in each spectrograph. The three spectrographs give different
   wavelengths to the same comb lines of one etalon
   (`validation/check_comb_scales.py`). Second, the spectrograph stretches
   the spectrum between the day calibration and an exposure. The amount of
   this stretch changes during the night.

   The four wavelength segments of the sky zero point (step 6) give the
   tilt of an exposure. This tilt is the slope of a weighted straight line
   through their velocities (`fiber.sky.sky_slope`, at least 3 segments).
   Its error is 0.1 to 0.2 km/s per 1000 A. The comb in the calibration
   fibers gives the change of the stretch from exposure to exposure, with
   an error of 0.02 to 0.05. For each calibration fiber, a straight line
   through the offsets of its comb lines against the comb line list gives a
   slope (`fiber.comb.comb_slope`). The slope of a fiber has a constant of
   its own (2 to 3 km/s per 1000 A, the residual of its wavelength
   solution). This constant is larger than the change during a night.
   `common_comb_slope` removes the constant of each fiber (its median over
   the exposures) and takes the median over the fibers. The level of this
   comb slope has no meaning.

   The model has the same form as the model of the zero point:
   `tilt = comb slope + offset`. The offset "sky slope minus comb slope" is
   a Gaussian process over time around a constant. The process has a
   scatter of 0.2 km/s per 1000 A, a correlation time of 2 hours and a wide
   prior on the constant. The sky lines give the level of the tilt,
   and the comb gives its fast changes. A sky slope more than 4 sigma from
   the prediction of the other exposures does not enter. If an exposure of
   the block has no comb slope, the sky slopes alone give the tilt (a
   scatter of 0.5). With fewer than 3 sky slopes in the block, the pipeline
   applies no tilt.

   **Shape of the scale beyond a line** (`scale_curve`, for the arms with
   `FiberArm.sky_tilt`). The offsets of the sky lines along an arm are not
   a straight line. In the green arms of LRS, they form an arch of 1 to
   2 km/s, the same in every exposure and night. A straight line through
   this arch does not make the scale better. The shape comes from the
   transfer of the arc wavelengths to the comb. It is a property of the
   calibration block and not of an exposure. The sky zero point fit of
   step 6 runs a second time with 8 parts of the arm (`CURVE_SEGMENTS`).
   For each part and exposure, the pipeline computes "offset of the part
   minus zero point minus tilt x distance from the pivot". The value of the
   part is the median over the exposures of the block, with the robust
   error of that median. This error is at least 0.03 km/s, for the catalog
   wavelengths. A part needs 5 exposures (`CURVE_MIN_EXPOSURES`). A value
   above 5 km/s in one exposure does not enter. The pipeline removes the
   weighted mean and the weighted slope of the parts, so the zero point and
   the tilt keep their meaning. The curve is linear between the parts and
   constant beyond the first and the last part. With fewer than 4 parts
   (`CURVE_MIN_NODES`), there is no curve. An exposure cannot measure the
   curve alone, because the error of one part in one exposure is 0.2 to
   0.5 km/s.

   The pipeline applies the zero point, the tilt and the curve together:
   `lambda / (1 + (zero + tilt (lambda - pivot) + curve(lambda)) / c)`.
   The pivot is the central wavelength of the arm. The sky zero point of an
   exposure is the value of its straight line at the weighted mean
   wavelength of its segments. The pipeline refers this value to the pivot
   before step 7. The correction is the same for all fibers, so the sky
   values per pixel do not change. For 4MOST, the green and red arms of LRS
   have the tilt and the curve. The blue arms do not have the sky lines for
   them. The sky slope of an HRS arm has an error of 0.4 to 1.2 km/s per
   1000 A. These arms have no tilt and no curve (`validation_4most.md`,
   "Wavelength scale along an arm", has the tests of each choice).

9. **Flux scale of the arms** (`reference_throughputs`, `flux_scale`). The
   sky subtraction of a fiber uses the throughput from the sky lines of its
   arm (step 3). For a fiber with a bright star, this value has an error of
   several percent, and each arm has its own error. With these values, the
   spectrum of a bright star has steps between the arms. The throughput of
   a fiber is the same in the three arms to a much better level. The
   twilight frames show this (`validation_4most.md`, "Relative flux
   calibration against Gaia XP" and "Fiber flat on the twilight frames").
   The spectra of all arms of a spectrograph use the throughput of one
   reference arm (`FiberArm.flux_scale_from`). For 4MOST, this is the red
   arm, which has the most sky lines. The pipeline multiplies the spectrum,
   the error and the sky of a fiber by `s / r`. Here `s` is the throughput
   of the arm, and `r` is the flux scale from the reference arm in the same
   exposure. The arms share the value of the fiber relative to the
   throughput profile of step 4, but not the profile. At the edge of the
   field, the profile of the green arm of LRS is 3 to 9% above that of the
   red arm. Along the slit, the two arms differ by 1 to 3%. `r = (throughput of the fiber in the reference arm / profile of the
   reference arm at the fiber) x profile of this arm at the fiber`
   (`flux_scale`). The sky subtraction itself does not change, and the
   residual of a sky fiber keeps its ratio to its error. The column
   `flux_scale` of the fiber table has `r`, and the column
   `sky_scale_applied` has `s`. The header `FLUXSCAL` names the reference
   arm. A fiber without a value in the reference arm keeps `s`. The
   pipeline reduces the reference arm first, then the arms that read its
   products (`instruments.base.reduction_rank`). The order is red, green,
   blue.

10. **Sky of a fiber as a function of wavelength** (`shape_values`,
    `throughput_shape`, `shape_at`, `shape_factor`). The throughput of step 4
    is one number per fiber and arm. At the edge of the field, the sky of a
    fiber also changes against the sky model inside an arm. With one number
    per fiber, the sky residual in the sky fibers beyond 1.05 degrees changes
    along the arm. Along the blue arm of LRS, it goes from -4 to +4% of the
    sky. It goes from +1 to -2% along the green arm and from +4 to -2% along
    the red arm. The values are the same on four nights, in the sky lines and
    in the sky continuum. This step measures the shape in the block. The
    pipeline divides the arm into 8 parts. In each part, each sky fiber of
    each exposure gives the sum of its light divided by the sum of its
    subtracted sky. A part needs 200 valid pixels and an error below 2% of its
    sky. Each part gets a profile against the distance from the field center,
    with the nodes of the throughput profile. These nodes are the medians of
    the outermost 30 sky fibers, the next 30, and then larger parts. Between
    the nodes, the shape of a fiber is linear, and beyond them it is constant.
    In wavelength, the shape is linear between the centers of the parts and
    constant beyond the first and the last center. The subtracted sky of a
    fiber is the sky model times its throughput times this shape.

    The light of the target does not change. A test uses the shape as a
    throughput of the whole fiber and divides the spectrum and the sky by
    it. In the green arms, the flux of the stars at the field edge is then
    flat against Gaia XP. In the blue and red arms, the stars then get the
    opposite slope, because they have about half of the shape of the sky.
    A part of the sky of an edge fiber is not on the light path of its
    target. The gray values show the same. With the throughput profile from
    the sky, the stars beyond 1.15 degrees are 7% too faint.

    A product has the number of parts and their central wavelengths
    (`SF SHAPE_PARTS`, `SF SHAPE_W<j>`). It has the value of each part at
    the outermost node (`SF SHAPE_EDGE<j>`). It also has the shape of each
    fiber (the column `sky_scale_shape`, one value per part). The sky QC
    values of the header are the values before this step.

QC values in the header:

* `SKY_CHI2`: the chi^2 of each sky fiber against the sky model without it
  (nebular windows excluded), without the model error.
* `SKY_CHI2_CV`: the same with the model error, from the parameters of the
  other half of the sky fibers (2-fold cross-validation).
* The model error: `SKY_LINE_ERR` (a fraction of the line flux),
  `SKY_CONT_ERR` (a fraction of the sky continuum) and `SKY_ADD_ERR`
  (counts per pixel).
* The crosstalk `c1`, the intrinsic scatter of the shifts (pixels) and the
  intrinsic scatter of the throughputs.
* The measured zero point and its error.
* `SIMCAL_DRIFT_KMS`, the comb drift of the calibration fibers, and
  `LAMP_SKY_OFFSET_KMS`, the offset between the sky zero point and the comb
  drift at the exposure.
* `DRIFT_SOURCE` (COMB+SKY or COMB, or SKY or ARC for a block without a
  comb drift), `DRIFT_APPLIED_KMS` and `DRIFT_APPLIED_ERR_KMS`.
* For an arm with the tilt step:
  * `SKY_SLOPE` and `SKY_SLOPE_ERR` (the sky lines of the exposure, km/s per
    1000 A).
  * `COMB_SLOPE` and `COMB_SLOPE_ERR` (the calibration fibers, km/s per
    1000 A).
  * `TILT_APPLIED` and `TILT_APPLIED_ERR` (km/s per 1000 A).
  * `TILT_SOURCE` (COMB+SKY, SKY or NONE) and `TILT_PIVOT` (Angstrom).
* For an arm with the curve: `CURVE_NODES` (the number of parts with a
  value) and `CURVE_EXPOSURES` (the smallest number of exposures of a
  part). For each part, `CURVE_W<n>` (Angstrom), `CURVE_V<n>` and
  `CURVE_E<n>` (km/s).
* `SCALE_PROFILE_NODES`, `SCALE_PROFILE_R<n>` (degrees) and
  `SCALE_PROFILE_T<n>`: the throughput profile against the field radius
  (step 4). `SCALE_SLIT_X<n>` and `SCALE_SLIT_T<n>`: the factor of the
  profile along the slit.
* `SHAPE_PARTS` and `SHAPE_W<j>` (A): the parts of the arm for the shape of
  the sky of a fiber (step 10). `SHAPE_EDGE<j>`: the value of each part at
  the outermost node of its profile.
* `SKY_WIDTH_TAU_PX2`: the intrinsic scatter of the line-width term of the
  sky fibers (pixels^2).
* `SETUP_STATUS`: the validation status of the arm
  (`Instrument.setup_status`). All arms of 4MOST have PROVISIONAL.

### B6. Products (`fiber.pipeline`)

The fiber chain writes the sky-subtracted spectra in the container of A6. It
writes one file per exposure and arm, `<arm>_<frame>_fibers.fits` (for
example, `LRA_GREEN_20261127T051215_fibers.fits`). The table `ORDERS` gives
for each fiber:

* The slot (column `ORDER`), the target name, the type and the type in the
  observation plan (`assigned`).
* The quality flags (`quality`, see `operations.md`, "Quality flags") and
  the coordinates.
* The barycentric correction at the coordinates of the fiber.
* The sky-line shift (Angstrom), the throughput and the line-width term that
  this exposure measures, and their applied values (`sky_shift_applied`,
  `sky_scale_applied`, `sky_width_applied`).
* The throughput profile at the fiber (`sky_scale_profile`, B5, step 4).
* The shape of the sky of the fiber in the parts of the arm
  (`sky_scale_shape`, a vector with one value per part, B5, step 10).
* The flux scale (`flux_scale`, B5, step 9) in an arm with a reference arm.

`BLAZE` has the throughput that divides the fluxes. `FLATERR` has the part of
`ERR` that the exposures of a field share (A6).

One more file, `<arm>_<field>_stack_fibers.fits`, is the sum of the exposures
of a field (`core.spectrum.stack`). The pipeline writes this file for two or
more exposures with the same field label and fiber assignment. The function
resamples each exposure to the wavelength grid of the first exposure as a
flux density (`resample_counts`, A6). It then adds the counts. A sum of
counts has no bias when the exposures differ in level, but an
inverse-variance mean has a bias. The function rejects cosmic rays. A cosmic
ray is a value more than 5 sigma from the median of the scaled exposures.
With two exposures, it is the higher of two values that differ by more than
5 sigma. The independent parts of the errors add in quadrature, and
`FLATERR` adds linearly.

### B7. Gaia XP references and sensitivity (`fiber.fluxcal`, `ops.gaiaxp`, `ops.gaiaref`)

The products of B6 are in electrons. Physical flux needs the sensitivity:
the conversion from count rate to flux density at each wavelength. The stars
of a field with a Gaia DR4 XP spectrum give the sensitivity. XP spectra are
the low-resolution BP/RP spectra of Gaia. The pipeline also accepts Gaia
DR3. This section has the functions that sample the XP spectra and compare a
fiber spectrum with them. B8 has the sensitivity of an exposure and its test
(`ops.fluxcal`).

The reduction of an arm does not calibrate flux. The flux calibration is a
separate step after the reduction of all arms of a night. It needs the three
arms of each spectrograph and the Gaia tables of the targets.
`specforge gaia-reference` downloads these tables from a public Gaia DR3 or
DR4 service (`ops.gaiaref`). The tables have the sources of each field and
their match at the epoch of the observation, with the proper motion. They
also have the continuous XP spectra. For DR3, the download uses TAP. For
DR4, it uses Range reads of HEALPix-indexed VOParquet files across all 12
faces `0-9, A, B`. The unattended cycle runs the download and the flux
calibration (`ops.nightly.flux_step`). To sample the XP references, install
the `fluxcal` extra. GaiaXPy 2.1.4 (Python 3.10) samples Gaia DR3
references. GaiaXPy 3.0+ (Python 3.11+) samples Gaia DR3 and DR4 references.

**References.** `load_references` reads local tables of continuous XP
spectra: ECSV (DR3) or Parquet (DR4). It finds the Gaia release from the
basis IDs and the parameter counts. DR3 has the counts `55/55` and the IDs
`56/57`. DR4 has the counts `51/55` and the IDs `0/1`. For DR4, it applies
the official magnitude-dependent `C5PPV-204` input correction to the
coefficients before it evaluates the linear basis. It skips the rare
single-band rows that have no BP or no RP coefficients. It checks that the
source IDs are unique, and it checks the basis IDs and the dimensions of the
coefficients. It does not change the cache.

**Sampling.** A continuous XP spectrum is a vector of coefficients of basis
functions. `ops.gaiaxp.coefficient_bases` measures the public linear
calibrator with unit coefficient vectors. It uses `input_correction=False`,
so the basis stays linear. The pipeline applies `C5PPV-204` to the DR4
coefficients separately. The maps include the BP/RP merge weights and
convert flux density to erg s^-1 cm^-2 Angstrom^-1.
`fiber.fluxcal.sample_reference` propagates the published coefficient
errors and correlations through both indices of the map of each band. It
treats the two bands as independent. It does not use the merged
correlations from GaiaXPy. It does not apply the fitted standard deviation
to the published coefficient errors a second time.

**Comparison response.** The comparison needs the fiber spectrum at the
effective resolution of the XP spectra. `ops.gaiaxp.comparison_response`
uses the effective one-pixel comparison of Montegriffo et al. (2023,
Section 8). The endpoints of each integral are the inverse dispersion at the
pseudo-wavelength plus or minus half a pixel. The function sorts the
endpoints, because the BP dispersion decreases. It divides each integral by
its wavelength width to keep the flux density. These two rules give the
normalization and the bounds explicitly. The printed equations of the paper
need this interpretation. The BP/RP transition of the model is 635 to
643 nm for DR3 and 634 to 642 nm for DR4. The operator is an approximation
of the effective resolution for externally calibrated XP spectra. It is not
the raw instrumental line spread function. Tests with external spectra must
find its accuracy for each wavelength range.

`ComparisonResponse.matrix` integrates the native flux-density bins.
It rejects a comparison sample if an active interval touches a masked pixel
or goes beyond the observed grid. It does not fill a gap or renormalize a
partly covered interval.

**Units.** The comparison uses the observed spectrum in electron s^-1
Angstrom^-1. The script converts the native counts and their errors with the
exposure time and the local pixel width (`core.spectrum.pixel_width`). The
XP samples are in erg s^-1 cm^-2 Angstrom^-1. The products keep the native
counts. The L1 container has the sensitivity of each arm as an image of its
own (`operations.md`, "L1 container").

### B8. Relative flux calibration against Gaia XP, tested star by star (4MOST)

`specforge flux-calibrate` (`ops.fluxcal`) makes one sensitivity function
per arm and exposure. It also measures how well this function calibrates
the relative flux of a fiber. It uses the stars of the field that have a
Gaia DR3 or DR4 XP spectrum (`specforge gaia-reference`).

1. *Calibrators.* A calibrator meets these conditions:
   * It has one Gaia source within 1 arcsec at the epoch of the
     observation, with a continuous XP spectrum.
   * It has no second source within 3 arcsec.
   * It has no variability flag and no non-single-star flag, and `ruwe` is
     below 1.4.
   * It has a valid spectrum without a flag in the three arms.
   * It has a median S/N per pixel of at least 5 in the green arm.

   An exposure can have fewer than `MIN_STARS + 1` (9) strict calibrators.
   This can occur in sparse extragalactic fields, because Gaia DR4 flags
   more stars as variable or non-single. `ops.fluxcal.run` then tries that
   exposure again without the variability and non-single-star conditions.
   It keeps `ruwe < 1.4` and `neighbor == 0`. The weighted medians of the
   solver reject the real outliers among these stars.
2. *Comparison at the resolution of Gaia.* The pipeline samples the XP
   spectrum every 40 A (`ops.gaiaxp.coefficient_bases`). At each sample, it
   averages the observed spectrum (electrons per second and Angstrom) over
   one Gaia pixel (`ops.gaiaxp.comparison_response`, B7). A sample needs
   complete pixels of one arm.
3. *Model.* The logarithm of "observed over XP" of star `k` in sample `j`
   of an arm is `g_k + s_j`. Here `g_k` is a gray value per star: the light
   that the fiber loses. `s_j` is a sensitivity per sample and arm: the
   instrument and the atmosphere of the exposure, at the resolution of
   Gaia. Weighted medians over the stars and over the samples give both
   terms. A sample needs 8 stars. The weight of a sample of a star is the
   inverse of its variance. This variance has three parts: the noise of the
   two spectra, the scatter between bright stars (3%), and the error of the
   subtracted sky. The sky error is the sky over the star in that sample
   times the relative error of the sky model. This relative error includes
   the continuum term of the product (`SF SKY_CONT_ERR`) and 3% for the sky
   throughput of the fiber. A faint star under a bright sky has a
   small weight. Its sky error is a color error of the star, not a property
   of the instrument. With equal weights, the median star of a field near
   the Moon is such a star (`validation_4most.md` has the numbers).

   *Limits.* The sensitivity has the resolution of Gaia (60 to 220 A). It does not describe the atmospheric absorption bands at the resolution
   of 4MOST. The model has no color term of a single star. Such a term is a
   loss of light that changes with wavelength, from the position of the
   fiber on the star and from the seeing. The test (step 4) measures this
   term.
4. *Test.* The sensitivity for star `k` comes from the other stars only.
   The residual of star `k`, after one gray value for the range of the
   three arms, is the error of its relative flux calibration. The script
   gives three values for this residual:
   * Its standard deviation over the samples from 4000 to 9000 A.
   * The part that the noise of the two spectra explains (the XP covariance
     and the errors of the spectrum).
   * The slope of the residual with wavelength (a color term).

   The test does not use the photometry or the XP spectrum of the tested
   star for its calibration.
5. *Arm ends (HRS).* A sample needs the whole Gaia pixel inside one arm.
   The samples stop half a Gaia pixel (30 to 110 A) before the ends of
   an arm. Without more values, about 30% of an HRS arm has no sensitivity.
   Windows of 80 A at the ends of the HRS arms add values there
   (`EDGE_WINDOWS`). The centers of the windows are 40 to 160 A from the end
   that 90% of the stars reach. For each star, the value is the ratio of the
   mean observed flux density over the window to the XP flux density at its
   center. The pipeline removes the gray value of the star from this ratio.
   The weighted median over the stars then gives the value of the window,
   as in step 3. `arm_curve` joins these values with the samples for the
   sensitivity function of the L1 container. A narrower window has a bias
   from the stellar absorption lines inside it, which the XP spectrum does
   not resolve. Because of Ca II H and K, no window starts below 4000 A. The
   LRS arm ends are at the dichroic crossovers. There, the sensitivity
   changes too fast for a window of 80 A (`validation_4most.md`,
   "Sensitivity at the arm ends").
6. *Error budget and repeats.* With `--residuals`, the script writes the
   residual curve of each star. A curve has three parts: the steps between
   the arms (the mean of each arm), the slope inside each arm, and the
   rest. The correlations of these parts with other values show where an
   error comes from. These values are the applied sky throughputs, the sky
   over the star, the position in the field, the fiber and the color of the
   star. `validation/check_flux_repeats.py` compares two observations of
   one star with nothing in common in the instrument (the two LRS
   spectrographs). The mean of the two curves is the part that repeats.
   Half their difference is the part of one observation, with its noise.
   The part that repeats is not the error of the XP spectrum alone. The two
   spectrographs observe a star at the same place in the field with the
   same method. The part that repeats includes the errors of the
   reduction that depend on the place and the method.
7. *Independent photometry.* `validation/check_photometry.py` separates
   the error of the XP spectra from the error of the calibrated spectra.
   For each star with SkyMapper DR4 photometry in g, r and i, it takes two
   color differences.
   * `D` is the synthetic color of the calibrated spectrum minus that of
     the XP spectrum (from the residual curve).
   * `E` is the SkyMapper color minus the synthetic color of the XP
     spectrum, after a zero point and a color term.

   The errors of the three instruments are independent. The
   covariance of `E` and `D` is the variance of the XP error. The slope of
   `E` against `D` is the part of the variance of `D` that belongs to the XP
   spectra. The rest is the error of the calibrated spectra.

### B9. Velocities of single stars (4MOST)

`validation/measure_velocities.py` measures a velocity for each arm of each
star. It has two methods and two sources of templates.

*Templates.* The first source is seven PHOENIX spectra (4000 to 7600 K, one
gravity and one metallicity per temperature, A7). The continuum of these
spectra is a running maximum over 6 A. The second source is a library of
synthetic spectra, divided by the continuum of their model (`--library`,
`scripts/build_template_library.py`). The library has 57 spectra of Payne
Zero, each at the resolving power of the arm. They are giants, subgiants and
dwarfs of 4000 to 6500 K with [M/H] of 0 to -2. The library also has hot
stars to 10 000 K and horizontal-branch stars. With the PHOENIX set, cool
stars are above Gaia in the LRS red arms. The library removes this offset
(`validation_4most.md`, "Velocities", has the numbers).

*Forward fit* (`--method forward`, with `--library` and `--continuum model`).
The method does not normalize the spectrum. The model is the template at a
trial velocity times a smooth continuum. The continuum is a cubic spline
with one knot per 250 A. Its coefficients come from linear least squares at
each trial velocity. The correlation (below) gives the start velocity and
the five templates with the highest peaks. For each of these templates, the
method scans chi^2 in steps of 4 km/s within 40 km/s. It then rejects pixels
beyond 5 robust sigma and scans in steps of 1 km/s. A parabola through the
five values around the minimum gives the velocity. The template with the
smallest chi^2 gives the result. The error is that of a change of chi^2
by 1. The method does not scale the error with the reduced chi^2. A
template that does not match increases chi^2 in the same way in every
exposure of the star.

*Correlation.* The velocity is the peak of the weighted correlation of the
continuum-normalized spectrum with the templates at the resolving power of
the arm (A7). The weights are the inverse variances of the pixels, limited
to 10 times their median. The atmospheric bands have zero weight. The noise
changes along an arm by a large factor. A correlation without these
weights is not the best estimate.

The error of the velocity is the error of this estimate. The velocity is the
zero of `sum w dM (f - M)`, with the weights `w` and the slope `dM` of the
template in velocity. Its variance is
`sum (w dM)^2 err^2 / (sum w dM^2)^2`, divided by the square of the line
strength. The line strength is the least-squares depth of the lines of the
star relative to the template. A star with weaker lines than the template
has less information. An error from the template alone (the Fisher limit
for a star that equals the template) is too small for most stars. The
summaries add the error of the zero point of the exposure.
`tests/test_scripts.py` injects velocities into spectra with strong lines
and with weak lines, and with a noise that changes along the spectrum.

*Hot templates.* A star hotter than about 7000 K has few lines other than
its hydrogen lines. The hydrogen lines are 60 A wide or more. A template
with a different gravity does not describe their wings. A line at the end
of an arm is not symmetric there. A white dwarf or a quasar has no other
line at all. The velocity then follows the error of the wings and not the
noise. The differences of two exposures are several times their errors
(`validation_4most.md` has the numbers). If the template with the highest
correlation peak is hotter than 6750 K, the forward fit changes in three
ways (`fiber_velocity`, `hydrogen_free_pixels`).

1. The pixels within 30 A of a Balmer line and within 15 A of a Paschen
   line, at the start velocity, have zero weight.
2. The continuum has one knot per 60 A, so it follows the wings outside
   these masks.
3. A velocity needs a detection of the other lines. The template must
   decrease chi^2 by 25 against the continuum alone. A spectrum without
   such lines has no velocity.

With few lines, chi^2 has several minima within a few km/s. The noise moves
the fit from one minimum to the next. The curvature of chi^2 at its minimum
does not show this. The error of a velocity with a hot template is the
larger of two values. The first is the curvature error. The second is the
scatter of 24 copies of the spectrum with added noise (`noise_error`). The
added noise is Gaussian, with the size of the errors of the pixels and a
fixed seed. The fit of each copy starts from the velocity of the spectrum.
The added noise has the size of the noise of the spectrum, so the scatter
of the copies is the error of the velocity. A star whose copies lose the
minimum in more than a quarter of the cases has no velocity.

The error of such a velocity is large, because the star has few lines. This
large error is the correct error of the measurement. The summaries give the
error model per group of templates (`error_by_template`). Each robust sigma
has its statistical error from a bootstrap of the pairs. Many targets with
such a template are pulsating stars (RR Lyrae and stars near them). Their
velocity changes by several km/s between two exposures of a night. The
repeat test is not a test of the error for these stars. With the Gaia table
of the targets, the summaries give the test of each group of templates in
two sets (`error_by_variability`). One set has the targets that Gaia DR3
marks as variable, and the other set has the remaining targets. The flag
does not find all variable stars.

*Test of the errors without a constant star.*
`validation/check_velocity_errors.py` cuts the pixels of a spectrum into
blocks of 150 pixels. It fits the blocks with even numbers and the blocks
with odd numbers as two halves. Each half uses the template and the method
of the whole spectrum. For two exposures of a star, the script computes the
double difference `(vA - vB) of the first - (vA - vB) of the second`. This
difference has no change of the velocity of the star, because this change
is the same in the two halves. It has no offset of the template between the
halves, because this offset is the same in the two exposures. If the errors
of the fit are correct, its robust sigma divided by its error is 1. For the
stars with a hot template, this test decides, not the repeat test.

### B10. S/N against the exposure time calculator (4MOST)

`validation/measure_snr_etc.py` compares the S/N of single stars with the
4MOST exposure time calculator, for the conditions of each exposure. The
calculator is `qmostetc`, a public package of the 4MOST consortium.

1. **Measured values.** The script uses each target with `QUALITY` 0 and a
   Gaia source with no second source within 3 arcsec. Over the central 30%
   of the arm, it takes the medians of the S/N per pixel, the flux, its
   error and the sky model.
2. **Conditions.** The header of the exposure gives three conditions. These
   are the exposure time, the mean airmass at the start and the end
   (`TEL AIRM`), and the mean seeing of the site monitor (`TEL AMBI FWHM`).
   In the calculator, the fraction of the light in a fiber already includes
   the image quality of the telescope. The seeing of the site monitor
   is its input. With `predict --seeing guide`, the input is the image size
   of the guide star (`TEL GUID FWHM`) divided by airmass^0.6. This value
   includes the image quality of the telescope, so the calculator counts it
   twice. The two inputs are the two limits of the image at the fibers.
   With `predict --seeing focal`, the input is the seeing for which the
   image of the calculator has the FWHM of the guide star (`focal_seeing`).
   The fiber table of the calculator is a Moffat profile of the seeing at
   the airmass. The calculator convolves this profile with Gaussians for the
   optics and the dome (FWHM 0.38 and 0.2 arcsec, from the header of the
   table). The script computes the FWHM of this image for a grid of seeing
   values (Moffat index 2.5). This index gives the smallest seeing for an
   image size. The script then takes the seeing that gives the measured
   FWHM. This is the comparison at the image size of the focal plane, and
   the calculator counts the telescope once. This comparison decides the
   target, because the image size at the fibers is a condition of the
   exposure. The guide camera measures this image size. The comparison with
   the seeing of the site monitor shows how much larger the image of the
   telescope is than the model of the calculator. The calculator describes
   the Moon by its angle from the Sun. The script computes this angle for
   the time of the exposure. It uses 0 (new Moon) when the Moon is below the
   horizon. The calculator has no distance of the Moon from the field.
3. **Prediction.** The script uses `QMostObservatory` for a point source.
   The spectrum of a star is a Pickles template scaled to its Gaia G
   magnitude (+0.11 mag from Vega to AB). The script interpolates between
   the two templates nearest in BP - RP. The calculator's result table
   gives the counts of the star, the sky, the dark current and the read
   noise of one pixel (5 spatial pixels). The S/N of a star of another
   magnitude follows from these values.
4. **Result.** The script gives the ratio "measured over calculator" of the
   S/N of each star, and its two parts. The first part is the ratio of the
   counts of the star (the throughput, with the light that the fiber
   loses). The second part is the ratio of the sky counts. For each arm,
   the script gives the distribution over the stars in bins of S/N. It also
   gives the medians of the exposures with at least 10 stars.

These checks separate the reduction from the instrument when the counts of
the stars differ from the calculator:

* **Box sum on the raw frame** (`validation/check_box_extraction.py`). This
  check compares the sum of the pixels within 3.5 pixels of the trace of an
  isolated bright star with the counts of the product. The sum uses no
  profile and no weights. The counts of the product are the flux plus the
  sky model, times the fiber flat. The two values share only the bias, the
  gain and the position of the trace. A ratio of 1 means that the
  extraction keeps the counts of the raw frame.
* **Image quality at the fibers.** The header has the FWHM of the guide
  star (`TEL GUID FWHM`). The calculator predicts a gain of light at good
  seeing. If this FWHM does not follow the seeing of the site monitor, this
  gain does not arrive at the fibers.
* **Spectra of the stars.** This check compares the Gaia XP spectrum of a
  star with the template that the comparison gives the calculator. It uses
  the wavelength of the S/N window. A ratio of 1 means that the template does
  not cause a difference of the counts.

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
