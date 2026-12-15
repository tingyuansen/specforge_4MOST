"""4MOST on VISTA (ESO instrument name ``QMOST``): two low-resolution and one high-resolution spectrograph.

One raw file holds one exposure of one spectrograph (header ``INS PATH``:
``CCDLRA``, ``CCDLRB`` or ``CCDHR``). It has three image extensions, one per
arm (``BLUE_DATA``, ``GREEN_DATA``, ``RED_DATA``), and two tables for all 2448
fibers of the instrument: ``FIBINFO`` (target, coordinates, magnitudes, fiber
use, spectrograph and slit position) and ``METROLOGY`` (measured fiber
positions). A pipeline frame is one image extension. Its path is the file
path with the extension name in brackets, for example
``QMOST.2026-11-27T05:12:15.963.fits[GREEN_DATA]`` (:meth:`QMOST.frame_paths`).
An arm name is the spectrograph and the color: ``LRA_GREEN``.

Detector: each CCD has 6144 x 6160 active pixels (x, y) and four amplifiers,
one per quadrant. Each quadrant has 32 prescan and 32 overscan pixels on both
axes, so the raw image is 6272 x 6288. The dispersion runs along x and the
slit along y; the pipeline image is the transposed mosaic of the four data
regions. In some arms the wavelength decreases with x (``FLIPPED``): the
pipeline image of these arms has its rows reversed, so the wavelength
increases with the row in every arm.

Slit: 824 positions along y. Positions 1-6 and 819-824 are the simultaneous
calibration fibers. Positions 7-818 are the 812 science fibers in 28 slitlets
of 29 fibers (``FIBINFO`` column ``SLIT_POS``). The slit position increases
with y (checked on 2026-11-27: the fiber flux follows the catalog magnitude
only in this direction). The fiber pitch is about 6.5 pixels and the gap
between two slitlets about 26 pixels.

Calibration frames (header ``DPR TYPE``): ``FLAT,DAY`` is a continuum lamp in
all fibers. ``WAVE,DAY`` is a Fabry-Perot comb in all fibers.
``WAVE,DAY,SIMUARC`` is the arc lamp and ``WAVE,DAY,SIMUFPE`` the comb, both
in the calibration fibers only. ``FLAT,SKY`` is the twilight sky. In science
frames the calibration fibers carry the comb.
"""

from __future__ import annotations

import re
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import EarthLocation
from astropy.io import fits

from ..base import (ARC, BIAS, DARK, SCIENCE, SIMARC, SIMCOMB, TRACEFLAT, TWILIGHT, UNKNOWN, Amplifier, Detector,
                    FiberArm, Instrument)

SPECTROGRAPHS = {"CCDHR": "HR", "CCDLRA": "LRA", "CCDLRB": "LRB"}  # header INS PATH
FIB_ROOT = {"HR": 1, "LRA": 2, "LRB": 3}  # FIBINFO column FIB_ROOT; 4 is a guide fiber
COLORS = {"BLUE_DATA": "BLUE", "GREEN_DATA": "GREEN", "RED_DATA": "RED"}  # image extension names
MAG_COLUMN = {"BLUE": "OBJ_BL", "GREEN": "OBJ_GR", "RED": "OBJ_RD"}

# Slit layout (module docstring).
N_SLIT = 824
N_SIMCAL = 6  # calibration fibers at each end of the slit
SLITLET_SIZE = 29
SLIT_POSITIONS = np.arange(1, N_SLIT + 1)
SLITLETS = np.where(SLIT_POSITIONS <= N_SIMCAL, 0,
                    np.where(SLIT_POSITIONS > N_SLIT - N_SIMCAL, (N_SLIT - 2 * N_SIMCAL) // SLITLET_SIZE + 1,
                             (SLIT_POSITIONS - N_SIMCAL - 1) // SLITLET_SIZE + 1))

# FIBINFO column FIB_USE: 0 SIMUCAL, 1 OBJ, 2 REF, 3 SKY, 4 WD, 5 SG, 6 INA-SG, 7 TS, 8 SP. Reference stars,
# white dwarfs and standards are targets; a guide fiber gives no spectrum.
FIB_USE = {0: "SIMCAL", 1: "OBJECT", 2: "OBJECT", 3: "SKY", 4: "OBJECT", 7: "OBJECT", 8: "OBJECT"}

# Wavelength range (vacuum Angstrom) and nominal resolving power of the arms. They are priors: the wavelength
# solution of each night gives the range of the data. LRS: the range of the first LRS-A solutions (2026-11-27).
# HRS: the range of all fibers in the first HRS solutions (2026-11-27). The slitlets of the HRS slit have offsets
# of up to 34 pixels along the dispersion, so the range of one fiber is about 5 A shorter.
ARMS = {
    "LRA_BLUE": (3690., 5553., 5000.), "LRA_GREEN": (5236., 7228., 6000.), "LRA_RED": (6908., 9526., 7000.),
    "LRB_BLUE": (3690., 5553., 5000.), "LRB_GREEN": (5236., 7228., 6000.), "LRB_RED": (6908., 9526., 7000.),
    "HR_BLUE": (3918., 4361., 19000.), "HR_GREEN": (5152., 5736., 19000.), "HR_RED": (6095., 6790., 19000.),
}

# Raw layout of one quadrant: 32 prescan, 3072 (x) or 3080 (y) data and 32 overscan pixels from the corner
# of its amplifier. The overscan columns next to the detector center give the bias level of each row.
_ROWS = ((32, 3112), (3176, 6256))
_COLS = (((32, 3104), (3104, 3136)), ((3168, 6240), (3136, 3168)))  # (data, overscan) of the left and right half

# Gain (e-/DU) and read noise (DU) of the four amplifiers of each arm, in the order lower left, lower right,
# upper left, upper right of the raw image. Measured with scripts/measure_fiber_gain.py on the five lamp flats of
# 2026-11-27 (10 pairs, fiber centers only). The gain is the median over the level bins above 2500 DU: the bins
# agree to a few percent, and the extrapolation to zero level is not stable (the faintest bin differs by up to
# 30% in some quadrants). The header values are 0.95 e-/DU and 2.5 e- for every amplifier: they are 10 to 20%
# too low. The read noise is the scatter of the difference of the overscan regions of two flats.
GAIN = {
    "LRA_BLUE": (1.110, 1.065, 1.160, 1.082), "LRA_GREEN": (1.101, 1.110, 1.137, 1.123),
    "LRA_RED": (1.125, 1.159, 1.174, 1.128), "LRB_BLUE": (1.082, 1.070, 1.084, 1.076),
    "LRB_GREEN": (1.077, 1.038, 1.111, 1.085), "LRB_RED": (1.069, 1.088, 1.127, 1.124),
    "HR_BLUE": (1.108, 1.060, 1.141, 1.089), "HR_GREEN": (1.116, 1.055, 1.166, 1.099),
    "HR_RED": (1.096, 1.088, 1.109, 1.106),
}
READ_NOISE_DU = {
    "LRA_BLUE": (2.63, 2.60, 2.60, 2.67), "LRA_GREEN": (2.76, 2.77, 2.93, 2.94), "LRA_RED": (2.55, 2.44, 2.58, 2.52),
    "LRB_BLUE": (2.38, 2.42, 2.61, 2.61), "LRB_GREEN": (2.52, 2.57, 2.70, 2.54), "LRB_RED": (3.23, 3.13, 3.11, 3.27),
    "HR_BLUE": (2.42, 2.41, 2.37, 2.45), "HR_GREEN": (2.71, 2.78, 2.71, 2.75), "HR_RED": (2.46, 2.49, 2.51, 2.53),
}


def _detector(name):
    """The detector of an arm: four amplifiers with their measured gain and read noise (electrons)."""
    amps = tuple(Amplifier(rows, cols, over, g, rn * g)
                 for (rows, (cols, over)), g, rn in zip(((r, c) for r in _ROWS for c in _COLS), GAIN[name],
                                                        READ_NOISE_DU[name]))
    gain, read_noise = (float(np.mean([getattr(a, key) for a in amps])) for key in ("gain", "read_noise"))
    return Detector(amplifiers=amps, gain=gain, read_noise=read_noise, saturation=65000.0, transpose=True,
                    flip=name in FLIPPED, traps=TRAPS.get(name, ()))


# Bad rows of the detectors: (row, first column, end column) of the processed image
# (scripts/measure_detector_traps.py on the four nights of 2026-11-26 to 29). HR green row 143, LRS-B blue rows 1835
# and 1836 and LRS-B green row 5299 are dead runs: the lamp flat falls from 570 to 2000 electrons to about 0 (these
# rows were also without a value through the flat response). The other rows are charge traps: they lose a few to 60
# electrons per pixel, the flat field does not remove this, and they show in the science frames only (mean z -0.8
# to -2 of 16 frames at the level of the sky; the rows next to them have none). In LRS-A blue row 4192 the trap took
# 20 to 60 electrons per fiber pixel (0.1 to 0.3 times the continuum of a faint star), and its run reached 100 to 210
# fibers from the slit end, different in each exposure: the mask covers the longest run.
TRAPS = {"HR_BLUE": ((5787, 3600, 4100),),
         "HR_GREEN": ((143, 3039, 3999),),
         "LRA_BLUE": ((4192, 0, 1850), (4786, 1100, 1430)),
         "LRB_BLUE": ((291, 4990, 6020), (1525, 3040, 3950), (1526, 3040, 3950), (1835, 3034, 5763),
                      (1836, 3034, 5763)),
         "LRB_GREEN": ((5299, 0, 3120),)}


# Arms whose wavelength decreases with the raw x axis, from the arc solutions of 2026-11-27. LRS-A: green
# decreases (7228 to 5236 A); blue and red increase. LRS-B is the mirror image: blue and red decrease, green
# increases. HRS: red decreases; blue and green increase. The pipeline refuses an arm whose solution decreases
# with the row, so a wrong entry cannot give products.
FLIPPED = ("LRA_GREEN", "LRB_BLUE", "LRB_RED", "HR_RED")
# Header keywords of the detector configuration. Calibrations must match the science frame in all of them.
DETECTOR_KEYS = ("ESO DET CHIP ID", "ESO DET READ CURNAME", "ESO DET BINX", "ESO DET BINY")
READ_MODE = ("science mode", 1, 1)  # the only readout mode in the public data of 2026-11

# The noise of bright spectra beyond the photon noise, as a fraction of the flux per pixel, per spectrograph. HRS:
# validation/measure_noise_floor.py on the products of 2026-11-26 to 29 (one target in the same fiber in two
# consecutive exposures, S/N above 60 in both): 0.0020 from 203 pairs (green) and 0.0021 from 346 pairs (red), 0.0016
# to 0.0026 for one night and arm. The blue arm has no such pair and takes this value. LRS: at most 3 pairs per arm in
# four nights, too few for a measurement: the value of another fiber spectrograph.
NOISE_FLOOR = {"HR": 0.0020, "LRA": 0.0014, "LRB": 0.0014}
# Halo of a fiber in its neighbors (scripts/measure_halo_regression.py), in two profiles: the light from a neighbor
# at 1, 2, ... fiber pitches relative to one pitch (the best sequence that does not increase).
#
# HALO_IMAGE: the halo image that the second extraction takes out before its scattered-light fit, and the first
# coefficient at one pitch. From the first extraction of 65 exposures per arm (2026-11-26 to 28): 12 pitches.
#
# HALO: the halo that is taken from each fiber, with the relative error of the halo that the model predicts. From
# the second extraction of 57 exposures per arm of the same nights (--extraction second: the two extractions of
# the pipeline). The scattered-light fit of the first extraction takes a part of the far halo for itself, so this
# profile reaches farther (22 to 34 pitches). With the 12-pitch profile for both steps, the light that stayed in
# the sky fibers followed the light of the fibers at 6 to 20 pitches in all arms. The night 2026-11-29, which was
# not used, gives the same profiles in HRS within 10%. The coefficient at one pitch comes from the sky fibers of
# each night (fiber.pipeline.fit_crosstalk); the regression gave 1.7e-3 (LRA green) to 4.3e-3 (LRA red) and
# 5.3e-3 to 8.3e-3 in the HRS arms.
HALO_IMAGE = {
    "LRA_BLUE": (1.0, 0.314, 0.0758, 0.0647, 0.0647, 0.0647, 0.0529, 0.0433, 0.0433, 0.0433, 0.0433, 0.0139),
    "LRA_GREEN": (1.0, 0.225, 0.0553, 0.0553, 0.0553, 0.0553, 0.0454, 0.0454, 0.044, 0.041, 0.041, 0.001),
    "LRA_RED": (1.0, 0.178, 0.0673, 0.0524, 0.0524, 0.0524, 0.0389, 0.0342, 0.0342, 0.0182, 0.0182, 0.00531),
    "LRB_BLUE": (1.0, 0.237, 0.125, 0.0836, 0.0836, 0.0836, 0.0836, 0.0836, 0.0836, 0.0836, 0.0418, 0.0243),
    "LRB_GREEN": (1.0, 0.155, 0.0568, 0.0282, 0.0282, 0.0282, 0.0282, 0.0282, 0.0282, 0.0282, 0.0282, 0.0049),
    "LRB_RED": (1.0, 0.171, 0.0884, 0.0683, 0.0683, 0.0552, 0.0456, 0.0442, 0.0425, 0.0348, 0.0306, 0.0178),
    "HR_BLUE": (1.0, 0.174, 0.0783, 0.0538, 0.0416, 0.038, 0.0248, 0.0229, 0.014, 0.00963, 0.00854, 0.00756),
    "HR_GREEN": (1.0, 0.2, 0.0986, 0.0579, 0.0444, 0.0365, 0.0248, 0.0211, 0.0119, 0.00789, 0.00776, 0.00483),
    "HR_RED": (1.0, 0.197, 0.1, 0.0632, 0.046, 0.0356, 0.0247, 0.0171, 0.0126, 0.00777, 0.00739, 0.00381),
}
HALO = {
    "LRA_BLUE": ((1, 0.316, 0.0888, 0.0888, 0.0888, 0.0888, 0.0497, 0.0497, 0.0466, 0.0428, 0.0428, 0.00742, 0.00703,
                  0.00703, 0.00703, 0.00703, 0.00703, 0.00703, 0.00703, 0.00703, 0.00703, 0.00703, 0.00703, 0.00703,
                  0.00703), 0.35),
    "LRA_GREEN": ((1, 0.233, 0.0738, 0.0738, 0.0738, 0.0738, 0.0496, 0.0496, 0.0496, 0.0441, 0.0441, 0.00122, 0.00122,
                   0.00122, 0.00122, 0.00122, 0.00122, 0.00122, 0.00122, 0.00122, 0.00122, 0.00122), 0.22),
    "LRA_RED": ((1, 0.177, 0.0715, 0.0604, 0.0604, 0.0604, 0.0369, 0.0369, 0.0369, 0.0236, 0.0236, 0.00992, 0.00992,
                 0.00931, 0.00931, 0.00931, 0.00931, 0.00931, 0.00931, 0.00931, 0.00931, 0.00931, 0.00931, 0.00931,
                 0.00931, 0.00931, 0.00332, 0.00332, 0.00332, 0.000522, 0.000522, 0.000522, 0.000522, 0.000522), 0.10),
    "LRB_BLUE": ((1, 0.272, 0.13, 0.0962, 0.0962, 0.0962, 0.0962, 0.0962, 0.0962, 0.0962, 0.0333, 0.0333, 0.0117,
                  0.00966, 0.00966, 0.00966, 0.00966, 0.00966, 0.00966, 0.00966, 0.00966, 0.00966, 0.00966, 0.00966,
                  0.00966, 0.00966, 0.00966), 0.48),
    "LRB_GREEN": ((1, 0.157, 0.058, 0.034, 0.034, 0.034, 0.034, 0.034, 0.031, 0.031, 0.031, 0.0184, 0.00749, 0.00399,
                   0.00399, 0.00399, 0.00399, 0.00399, 0.00399, 0.00399, 0.00399, 0.00399, 0.00399, 0.00399, 0.00399,
                   0.00399, 0.00399), 0.16),
    "LRB_RED": ((1, 0.175, 0.0948, 0.0794, 0.0794, 0.0614, 0.0535, 0.0485, 0.0477, 0.0442, 0.0377, 0.0249, 0.0249,
                 0.0226, 0.0226, 0.0226, 0.0179, 0.0179, 0.0172, 0.0139, 0.0139, 0.0109, 0.0109, 0.0109, 0.0075,
                 0.0075), 0.11),
    "HR_BLUE": ((1, 0.179, 0.0869, 0.0596, 0.0452, 0.0416, 0.0283, 0.0283, 0.0189, 0.0189, 0.0149, 0.0149, 0.0123,
                 0.0123, 0.0106, 0.00998, 0.00721, 0.00721, 0.00721, 0.0058, 0.0058, 0.00355, 0.00355, 0.00355, 0.00355,
                 0.00327, 0.00327), 0.04),
    "HR_GREEN": ((1, 0.208, 0.106, 0.065, 0.0482, 0.0421, 0.0301, 0.0258, 0.0188, 0.0164, 0.0152, 0.011, 0.0102,
                  0.00855, 0.00731, 0.00731, 0.0064, 0.00454, 0.00454, 0.00428, 0.00428, 0.00314, 0.00303, 0.00303,
                  0.00303, 0.00247, 0.00247), 0.04),
    "HR_RED": ((1, 0.201, 0.105, 0.0694, 0.0506, 0.041, 0.0302, 0.0243, 0.019, 0.016, 0.0134, 0.00912, 0.00888,
                0.00862, 0.00674, 0.00674, 0.00674, 0.00334, 0.00334, 0.00334, 0.00334, 0.00334, 0.0016, 0.0016, 0.0016,
                0.0016, 0.0016), 0.04),
}


def _profile(values):
    """A halo profile for ``FiberArm``: the distances 1, 2, ... pitches and the values."""
    return tuple(float(d) for d in range(1, len(values) + 1)), tuple(float(v) for v in values)


def _halo_rows():
    """The row terms of the near halo of each arm (``halo_rows.json``, built by ``scripts/build_halo_rows.py``).

    The halo of the fibers at 1 to 5 pitches changes along the dispersion and is not the same on the two sides of
    a fiber: by +14 to -15% of the halo coefficient along an HRS arm; a rise to 2.5 to 2.9 times the coefficient
    above 9000 A in the LRS red arms; 6.5 to 41 times the coefficient in the last 8% of the rows of the LRS blue and
    green arms, where the dichroic cuts the light.
    """
    import json

    path = Path(__file__).with_name("halo_rows.json")
    table = json.loads(path.read_text())  # a missing table raises: the near halo has no other model
    missing = sorted(set(ARMS) - set(table))
    if missing:
        raise ValueError(f"{path.name} has no row terms for {', '.join(missing)}: build it for all arms")
    return {arm: (tuple((tuple(float(v) for v in entry[name][0]), tuple(float(v) for v in entry[name][1]))
                        for name in ("below", "above", "second", "third")), float(entry["halo_coefficient"]))
            for arm, entry in table.items()}


# Per arm: the four curves, and the halo coefficient of the reduction that they were measured on. The halo of the
# fibers within 5 pitches has this strength on all nights: with the coefficient that each night fits (it differs
# by 1 to 15% from night to night, and more in a short block), the light that stayed in the sky fibers at one
# pitch followed that difference one to one. The fitted coefficient of a night sets the far halo only.
HALO_ROWS = _halo_rows()
# The halo of a fiber image is the same in all directions: the light that a fiber gets from a neighbor is the
# spectrum of the neighbor smoothed along the dispersion, with a kernel as wide as the distance of the two fibers
# (FiberArm.halo_along). Measured with the sky fibers next to bright stars: the best scale is 6 to 8 pixels at one
# pitch, 12 at two and 18 at three pitches, with the applied halo coefficient as the amplitude.
HALO_ALONG = 1.0


# Sky zero point minus the comb drift of the calibration fibers: mean and scatter (km/s) per arm, from the 68
# exposures of 2026-11-26 to 28 with the arc seed and the joint comb fit of the three arms
# (docs/validation_4most.md). The value depends on the arc lines that set the comb wavelengths: measure it again
# after a change of the calibration. The green and red arms measure the offset in every exposure, so their values
# only start the fit. An LRS blue arm has a sky zero point in one exposure of five: its value is the mean of its
# own exposures (-1.17 and -1.86) and the green arm of its spectrograph. The HRS blue arm has no sky line: its
# value makes the velocities of the stars in the blue arm equal to those in the green arm of the same exposures
# (validation/measure_velocities.py, "arm differences"; no reference catalog enters). The mean of green and red
# (+2.0) gave velocities 0.66 km/s above the green arm. An arm without a value gets an offset of zero with an
# error of 1 km/s.
COMB_SKY_OFFSET_KMS = {"LRA_BLUE": (-0.90, 0.3), "LRA_GREEN": (-0.63, 0.2), "LRA_RED": (-0.12, 0.3),
                       "LRB_BLUE": (-2.03, 0.3), "LRB_GREEN": (-2.19, 0.3), "LRB_RED": (-1.93, 0.3),
                       "HR_BLUE": (2.65, 0.3), "HR_GREEN": (2.12, 0.3), "HR_RED": (1.88, 0.3)}
TRACE_MIN_SEP = 3  # pixels: the fiber pitch is 6 to 7 pixels; the tracing looks for each peak within +-2 pixels

_VIRTUAL = re.compile(r"^(?P<file>.+)\[(?P<ext>[A-Z_]+)\]$")


def split_path(path):
    """Return ``(file path, extension name or None)`` of a frame path ``<file>[<EXTNAME>]``."""
    m = _VIRTUAL.match(str(path))
    return (Path(m["file"]), m["ext"]) if m else (Path(path), None)


# The sky throughput of a fiber against the lamp flat (7 to 10% scatter over the fibers) is the same in the arms
# of a spectrograph within 1 to 3%. A blue arm has few (LRS) or no (HRS) sky lines: it uses the values of the green
# and red arms of the same exposure.
SKY_THROUGHPUT_FROM = {f"{spec}_BLUE": (f"{spec}_GREEN", f"{spec}_RED") for spec in ("LRA", "LRB", "HR")}
# The sky-line shift of a fiber (its place on the slit) is the same velocity in the arms of a spectrograph. The
# blue arms cannot measure it: HRS blue has no sky line, and the few lines of the LRS blue arms give a value that
# the shrinkage moves to zero (scatter 0.09 km/s against 0.39 km/s in the green arms). The velocities of stars in
# the blue and green arms of one exposure show the shift of the green arm in the blue arm: slopes of 0.99 +- 0.01
# (HRS), 0.91 +- 0.03 (LRS-A) and 0.81 +- 0.03 (LRS-B) without a shift in the blue arm (docs/validation_4most.md).
# The green arm is the neighbor in wavelength and the reference.
SKY_SHIFT_FROM = {f"{spec}_BLUE": f"{spec}_GREEN" for spec in ("LRA", "LRB", "HR")}


# Arms whose tilt of the wavelength scale against the sky lines is removed in every exposure (the sky slope of one
# exposure has an error of 0.11 to 0.14 km/s per 1000 A): the green and red arms of LRS. The blue arms have no sky
# lines for it. The sky lines of the HRS arms cover 600 to 700 A, with an error of 0.4 to 1.2 km/s per 1000 A.
# These arms also remove the shape of the sky-line offsets that a straight line does not describe, one curve for
# the exposures of a night. In the green arms of LRS the offsets are an arch (the line at 5577 A and the red end
# are low, 5900 to 6200 A is high by 0.5 to 1.2 km/s), the same on every night; a straight line alone removed half
# of it in LRS-A and none in LRS-B. In the red arm of LRS-B they are a step of 1.2 km/s near 8250 A.
SKY_TILT_ARMS = ("LRA_GREEN", "LRA_RED", "LRB_GREEN", "LRB_RED")


# The flux scale of the spectra of a fiber: its sky throughput in the red arm, which has the most sky lines. With
# the throughput of each arm, the spectrum of a bright star had steps of 6% between the arms (the error of the
# throughputs; 64% of the variance of the flux calibration test). The twilight frames give the same throughput in
# the three arms within 0.5 to 1.6%.
FLUX_SCALE_FROM = {f"{spec}_{color}": f"{spec}_RED" for spec in ("LRA", "LRB", "HR") for color in ("BLUE", "GREEN")}


def _arm(name):
    lo, hi, res = ARMS[name]
    d_nom = (hi - lo) / 6144.0
    halo, halo_rel_err = HALO[name]
    rows, near = HALO_ROWS[name]
    return FiberArm(name=name, detector=_detector(name), wave_range=(lo - 60.0, hi + 60.0),
                    resolution=res, central_wavelength=0.5 * (lo + hi), dispersion_range=(0.75 * d_nom, 1.3 * d_nom),
                    noise_floor=NOISE_FLOOR[name.split("_")[0]], halo_profile=_profile(halo),
                    halo_image_profile=_profile(HALO_IMAGE[name]), halo_rows=rows, halo_along=HALO_ALONG,
                    halo_near=near, crosstalk_rel_err=halo_rel_err,
                    trace_min_sep=TRACE_MIN_SEP, comb_group=name.split("_")[0],
                    comb_sky_offset=COMB_SKY_OFFSET_KMS.get(name),
                    sky_throughput_from=SKY_THROUGHPUT_FROM.get(name, ()), sky_shift_from=SKY_SHIFT_FROM.get(name),
                    sky_tilt=name in SKY_TILT_ARMS,
                    flux_scale_from=FLUX_SCALE_FROM.get(name))


class QMOST(Instrument):
    """4MOST: the spectrograph comes from ``INS PATH``, the arm from the image extension."""

    def __init__(self):
        super().__init__(name="QMOST", arms={name: _arm(name) for name in ARMS}, instrume="QMOST")

    # ---- frames ------------------------------------------------------------------
    def frame_paths(self, path):
        """Return one frame path per image extension of the file: ``<file>[BLUE_DATA]``, ..."""
        with fits.open(path) as hdul:
            return [f"{path}[{hdu.name}]" for hdu in hdul[1:] if hdu.name in COLORS]

    def read_header(self, path):
        """Return the primary header, with the cards of the image extension of a frame path."""
        file, ext = split_path(path)
        with fits.open(file) as hdul:
            header = hdul[0].header.copy()
            if ext is not None:
                _merge(header, hdul[ext].header)
        return header

    def read_raw(self, path):
        """Return the raw image (float32, 6288 x 6272) of a frame path and its merged header."""
        file, ext = split_path(path)
        if ext is None:
            raise ValueError(f"{path}: a 4MOST frame path needs its image extension, for example [GREEN_DATA]")
        with fits.open(file, memmap=False) as hdul:
            header = hdul[0].header.copy()
            _merge(header, hdul[ext].header)
            return np.asarray(hdul[ext].data, dtype=np.float32), header

    def frame_id(self, header, path):
        """The start time of the exposure to the second, for example ``20261127T051215``."""
        return re.sub(r"[-:]", "", str(header["DATE-OBS"]))[:15]

    def arm_of(self, header):
        spec = SPECTROGRAPHS.get(str(header.get("HIERARCH ESO INS PATH", "")).strip())
        color = COLORS.get(str(header.get("EXTNAME", "")).strip())
        return f"{spec}_{color}" if spec and color else "unknown"

    def setup_status(self, arm_name):
        """All arms are PROVISIONAL until ``docs/validation_4most.md`` reports their criteria."""
        return "PROVISIONAL"

    def detector_configuration(self, header):
        """The CCD, readout mode and binning that must agree between science and calibrations."""
        missing = [k for k in DETECTOR_KEYS if k not in header]
        if missing:
            raise ValueError(f"4MOST frame without the detector keywords {missing}")
        chip, mode, binx, biny = (header[k] for k in DETECTOR_KEYS)
        return str(chip).strip(), str(mode).strip().lower(), int(binx), int(biny)

    def arm(self, header):
        """Return the arm of a frame; other readout modes are refused (their gain is not measured)."""
        if self.detector_configuration(header)[1:] != READ_MODE:
            raise ValueError(f"4MOST detector configuration {self.detector_configuration(header)} is not "
                             "calibrated; measure its gain and read noise before reduction")
        return self.arms[self.arm_of(header)]

    def classify(self, header):
        t = str(header.get("HIERARCH ESO DPR TYPE", "")).upper().strip()
        return {"BIAS": BIAS, "DARK": DARK, "FLAT,DAY": TRACEFLAT, "FLAT,SKY": TWILIGHT, "WAVE,DAY": ARC,
                "WAVE,DAY,SIMUARC": SIMARC, "WAVE,DAY,SIMUFPE": SIMCOMB, "OBJECT": SCIENCE}.get(t, UNKNOWN)

    def mjd_start(self, header):
        return float(header["MJD-OBS"])

    def sky_coord(self, header):
        if "RA" in header and "DEC" in header:
            return float(header["RA"]), float(header["DEC"])
        return None

    def location(self):
        """VISTA, Cerro Paranal (the NTT peak)."""
        return EarthLocation.from_geodetic(lon=-70.3975 * u.deg, lat=-24.6157 * u.deg, height=2518 * u.m)

    # ---- fibers ------------------------------------------------------------------
    def slit_layout(self, path):
        """Return the 824 slit positions and their slitlet numbers, in the order of the detector columns."""
        return SLIT_POSITIONS.copy(), SLITLETS.copy()

    def fiber_table(self, path) -> dict:
        """Return, per slit position, the target name, type, coordinates and magnitude of the frame's fibers.

        The type is OBJECT, SKY, SIMCAL or UNUSED. A fiber that is not healthy
        (``FIB_ST`` below 2) or whose positioner did not move (``METROLOGY``:
        ``FIB_SUCCESS`` 0 and ``FIB_ITER`` 0) is UNUSED: the catalog entry
        does not describe its light. ``assigned`` keeps its type in the
        observation plan. A positioner that moved but did not converge
        (``FIB_SUCCESS`` 0 after its iterations) gives ``converged`` False and
        keeps its type: most of these fibers have the light of their target,
        with a lower flux (``docs/validation_4most.md``). Without the column
        ``FIB_ITER``, every fiber with ``FIB_SUCCESS`` 0 is UNUSED. The
        calibration fibers are not in ``FIBINFO``; their slit positions are
        fixed. A calibration frame has no targets: all its science positions
        are UNUSED.
        """
        file, _ = split_path(path)
        header = self.read_header(path)
        spec, color = (self.arm_of(header).split("_") + [None])[:2]
        if spec not in FIB_ROOT:
            raise ValueError(f"{path}: no 4MOST spectrograph in the header (INS PATH)")
        out = {int(p): dict(fps=int(p), name="", type="UNUSED", ra=np.nan, dec=np.nan, mag=np.nan)
               for p in SLIT_POSITIONS}
        for p in SLIT_POSITIONS[(SLITLETS == SLITLETS[0]) | (SLITLETS == SLITLETS[-1])].tolist():
            out[p].update(name="SIMCAL", type="SIMCAL")
        if self.classify(header) != SCIENCE:
            return out
        with fits.open(file) as hdul:
            fib = hdul["FIBINFO"].data
            met = hdul["METROLOGY"].data if "METROLOGY" in hdul else None
        on_target = dict(zip(met["FIB_ID"].tolist(), met["FIB_SUCCESS"].tolist())) if met is not None else {}
        moves = (dict(zip(met["FIB_ID"].tolist(), met["FIB_ITER"].tolist()))
                 if met is not None and "FIB_ITER" in met.names else {})
        mag_column = MAG_COLUMN.get(color, "OBJ_GR")
        for r in fib[fib["FIB_ROOT"] == FIB_ROOT[spec]]:
            p = int(r["SLIT_POS"])
            if p not in out:
                continue
            kind = assigned = FIB_USE.get(int(r["FIB_USE"]), "UNUSED")
            converged = bool(on_target.get(int(r["FIB_ID"]), 1))
            if int(r["FIB_ST"]) < 2 or (not converged and not moves.get(int(r["FIB_ID"]), 0)):
                kind = "UNUSED"
            mag = float(r[mag_column])
            out[p].update(name=str(r["OBJECT"]).strip(), type=kind, assigned=assigned, ra=float(r["OBJ_RA"]),
                          dec=float(r["OBJ_DEC"]), mag=mag if 0.0 < mag < 30.0 else np.nan, converged=converged)
        return out


def _merge(header, ext_header):
    """Add the cards of an image extension to the primary header (structural and checksum cards excluded)."""
    skip = ("XTENSION", "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "PCOUNT", "GCOUNT", "TFIELDS", "INHERIT",
            "CHECKSUM", "DATASUM", "BZERO", "BSCALE")
    for card in ext_header.cards:  # cards keep HIERARCH keywords as they are
        k = card.keyword
        if not k or k in skip or k.startswith(("ZTILE", "ZNAXIS", "ZBITPIX", "ZCMPTYPE", "ZNAME", "ZVAL", "ZIMAGE",
                                               "ZQUANTIZ", "ZHECKSUM", "ZDATASUM", "TTYPE", "TFORM")):
            continue
        if k in header:
            header[k] = card.value
        else:
            header.append(card)
