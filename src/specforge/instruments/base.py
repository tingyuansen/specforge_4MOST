"""Instrument descriptions: the base classes.

An :class:`Instrument` does three things:

1. It reads its raw files.
2. It classifies frames from their headers (arc, lamp flat, science, ...).
3. It gives the priors and the measured properties that the generic
   algorithms need (detector layout, gain, slit-image width, wavelength
   range, halo profile, ...): :class:`FiberArm`.

The modules in ``core`` and ``fiber`` take all instrument values
from these classes.

Orientation convention: images are ``[spectral, spatial]``. The dispersion
runs along axis 0 (rows). The slit or fiber direction runs along axis 1
(columns). An instrument with the dispersion along the raw x axis sets
``Detector.transpose``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from importlib import resources

import numpy as np
from astropy.io import fits

# Frame types. The fiber pipeline uses TRACEFLAT (lamp flat), ARC (the comb in all fibers), SIMARC and SIMCOMB
# (the arc lamp and the comb in the simultaneous-calibration fibers only) and SCIENCE. The other types are only
# reported.
BIAS, DARK, ARC, TRACEFLAT, SCIENCE, UNKNOWN = "bias", "dark", "arc", "traceflat", "science", "unknown"
SIMARC, SIMCOMB, TWILIGHT = "simarc", "simcomb", "twilight"


@dataclass(frozen=True)
class Amplifier:
    """One readout amplifier of a detector (ranges are raw numpy indices [start, stop))."""

    data_rows: tuple[int, int]
    data_cols: tuple[int, int]
    overscan_cols: tuple[int, int]  # columns, in the rows of the data, that give the bias level of each row
    gain: float  # e-/DU
    read_noise: float  # e-


@dataclass(frozen=True)
class Detector:
    """Raw-frame layout of one detector (ranges are raw numpy indices [start, stop)).

    The processed image is the mosaic of the data regions of the
    ``amplifiers``, in raw order. ``gain`` and ``read_noise`` are typical
    values for the product headers and the extraction.
    """

    amplifiers: tuple[Amplifier, ...]
    gain: float  # e-/DU
    read_noise: float  # e-
    saturation: float = 65000.0  # DU (raw, before bias subtraction)
    overscan_smooth: int = 51  # running-median window (rows) for the bias vector
    transpose: bool = False  # True if the raw dispersion axis is axis 1
    flip: bool = False  # True: reverse the rows of the processed image (the fiber steps need wavelengths that increase)
    traps: tuple = ()  # bad rows (dead runs, charge traps): (row, first column, end column); MASK_BAD


@dataclass(frozen=True)
class FiberArm:
    """Priors and measured properties of one setup of a fiber spectrograph (one grating setting on one fiber slit)."""

    name: str
    detector: Detector
    wave_range: tuple[float, float]  # vacuum Angstrom, padded; selects the arc lines
    resolution: float  # nominal resolving power
    central_wavelength: float  # vacuum Angstrom at the center of the detector (grating setting)
    # Angstrom per pixel: 0.75 to 1.3 times the nominal dispersion (ops.l1 takes the nominal one for its grid)
    dispersion_range: tuple[float, float]
    noise_floor: float  # noise of bright spectra beyond the photon noise, per pixel, as a fraction of the flux
    halo_profile: tuple  # (distances in fiber pitches, light relative to one pitch); see fiber.extract.halo_weight
    # The halo profile of the image that is taken out before the scattered-light fit of the second extraction
    # (fiber.pipeline.extract_exposure): the profile of a first extraction. The scattered-light fit takes a part
    # of the far halo for itself, so the halo that stays in the fibers (halo_profile, measured on the second
    # extraction) reaches farther.
    halo_image_profile: tuple
    # The row terms of the near halo (fiber.extract.halo_row_terms): four curves (positions, values) for the light
    # of the fiber one pitch below, one pitch above, a fiber at 2 pitches and a fiber at 3 to 5 pitches. The
    # positions are fractions of the rows (0 to 1, in the direction of the wavelength); the values are the change
    # of the halo coefficient, relative to it.
    halo_rows: tuple
    # The width of the halo along the dispersion over its width across the slit (fiber.extract.neighbor_light):
    # the halo light that a fiber gets from a neighbor at the distance D (pixels) is the spectrum of the neighbor,
    # smoothed along the rows with a kernel of the scale halo_along * D. 1: the same halo in all directions.
    halo_along: float
    # The coefficient of the halo of the fibers within 5 pitches: the fraction of the light of a fiber that its
    # next neighbor receives, the same on all nights (fiber.extract.neighbor_light, parts). The coefficient that
    # the pipeline fits for a calibration block then sets the far halo only. The row terms (halo_rows) are
    # relative to this value.
    halo_near: float
    crosstalk_rel_err: float  # relative error of the halo correction of one fiber
    trace_min_sep: int  # smallest distance of two fiber traces (pixels), for the peak search of the tracing
    # Arms with the same comb group see the same etalon: their comb lines are the same lines, and the arc lines of
    # all these arms give their wavelengths (fiber.pipeline.group_comb_points).
    comb_group: str
    # Sky zero point minus the comb drift of the calibration fibers: measured mean and scatter (km/s). It gives the
    # zero point of an exposure without sky lines (fiber.pipeline.comb_zero_points). None: not measured.
    comb_sky_offset: tuple[float, float] | None = None
    # Arms of the same spectrograph whose sky-line throughputs of the fibers this arm also uses
    # (fiber.pipeline.partner_throughputs): for an arm with few or no sky lines. Reduce those arms first.
    sky_throughput_from: tuple = ()
    # The arm of the same spectrograph whose sky-line shifts of the fibers this arm applies, as velocities, in place
    # of its own (fiber.pipeline.partner_shifts): for an arm with few or no sky lines. The shift of a fiber is its
    # place on the slit, the same velocity in the arms. Reduce that arm first. None: the shifts of this arm.
    sky_shift_from: str | None = None
    # The arm of the same spectrograph whose sky throughput of a fiber is the flux scale of this arm's spectra
    # (fiber.pipeline.reference_throughputs). The arms measure the throughput of a fiber from their own sky lines,
    # with an error of several percent for a bright star; a common value keeps the spectrum of a star free of steps
    # between the arms. Reduce that arm first. None: the flux scale is the throughput of this arm.
    flux_scale_from: str | None = None
    # True: the tilt of the wavelength scale along the arm against the sky lines is measured in each exposure and
    # removed (fiber.pipeline.wavelength_tilts), and so is the shape of the sky-line offsets along the arm that a
    # straight line does not describe, from all exposures of a calibration block (fiber.pipeline.scale_curve). For
    # an arm whose sky lines cover its range.
    sky_tilt: bool = False


def reduction_rank(arms, name, _depth=0):
    """Return the place of the arm ``name`` in the order of the reduction: 0 for an arm that needs no other arm.

    ``arms`` maps arm names to :class:`FiberArm`. An arm comes after the arms
    whose products it reads: its partner arms (``sky_throughput_from``), the
    arm of its fiber shifts (``sky_shift_from``) and the arm of its flux
    scale (``flux_scale_from``). Arms with the same rank can run at the same
    time.
    """
    arm = arms.get(name)
    needs = set(getattr(arm, "sky_throughput_from", ()) or ())
    for other in (getattr(arm, "flux_scale_from", None), getattr(arm, "sky_shift_from", None)):
        if other:
            needs.add(other)
    needs = {n for n in needs if n in arms and n != name}
    if not needs or _depth > 8:
        return 0
    return 1 + max(reduction_rank(arms, n, _depth + 1) for n in needs)


@dataclass
class Instrument:
    """Base class. A subclass defines ``arms`` and the header methods."""

    name: str = "generic"
    arms: dict[str, FiberArm] = field(default_factory=dict)
    instrume: str = ""  # start of the header keyword INSTRUME of the frames (detection of the instrument)

    def matches(self, header: fits.Header) -> bool:
        """True if the frame with this header comes from the instrument (keyword ``INSTRUME``)."""
        return bool(self.instrume) and str(header.get("INSTRUME", "")).upper().startswith(self.instrume.upper())

    # ---- header interpretation -------------------------------------------------
    def arm_of(self, header: fits.Header) -> str:
        """Name of the arm (camera or setup) that took the frame."""
        raise NotImplementedError

    def arm(self, header: fits.Header):
        """Arm description for the frame with this header."""
        return self.arms[self.arm_of(header)]

    def detector_configuration(self, header: fits.Header):
        """Hashable key for frames that can share detector calibrations.

        Instruments with several readout modes must include their header
        settings, even for modes whose detector values are not measured yet.
        """
        raise NotImplementedError

    def classify(self, header: fits.Header) -> str:
        """Frame type (one of the constants above)."""
        raise NotImplementedError

    def frame_paths(self, path) -> list:
        """Return the frame paths of one raw file (default: the file itself).

        An instrument whose files hold several detectors returns one path per
        detector, and reads it in ``read_header`` and ``read_raw``.
        """
        return [path]

    def frame_id(self, header: fits.Header, path) -> str:
        """Short frame identifier for product names."""
        raise NotImplementedError

    def object_name(self, header: fits.Header) -> str:
        return str(header.get("OBJECT", "unknown")).strip()

    def exptime(self, header: fits.Header) -> float:
        """Exposure time (s)."""
        return float(header.get("EXPTIME", 0.0))

    def mjd_start(self, header: fits.Header) -> float:
        """MJD (UTC) at the start of the exposure."""
        raise NotImplementedError

    def mjd_mid(self, header: fits.Header) -> float:
        """MJD (UTC) at the middle of the exposure."""
        return self.mjd_start(header) + 0.5 * self.exptime(header) / 86400.0

    def sky_coord(self, header: fits.Header):
        """Return (ra_deg, dec_deg) of the target, or None."""
        raise NotImplementedError

    def location(self):
        """Return the astropy EarthLocation of the observatory (for barycentric corrections)."""
        raise NotImplementedError

    def data_path(self, name):
        """Path of a data file shipped with the instrument (``instruments/<name>/<file>``)."""
        return resources.files(type(self).__module__) / name

    def arc_seed(self, arm, fps, ny):
        """Return seed wavelengths ``(len(fps), ny)`` for the fibers with the slit positions ``fps``.

        The instrument data file ``arc_seed_<arm>.npz`` holds, for some slit
        positions, the Chebyshev coefficients of the wavelength against the
        row (``scripts/build_arc_seed.py``). A fiber without an entry gets
        NaN. A missing file, or a file for another number of rows, raises a
        ``RuntimeError``: the arc solution has no safe start without a seed.
        """
        path = self.data_path(f"arc_seed_{arm.name}.npz")
        if not path.is_file():
            raise RuntimeError(f"{arm.name}: no arc seed {path}; build it with scripts/build_arc_seed.py")
        with path.open("rb") as handle, np.load(handle, allow_pickle=False) as data:
            positions, coef, ny_seed = data["positions"], data["coefficients"], int(data["ny"])
        if ny_seed != ny:
            raise RuntimeError(f"{arm.name}: the arc seed {path.name} has {ny_seed} rows, the frames have {ny}")
        x = 2.0 * np.arange(ny) / (ny - 1) - 1.0
        seed = np.full((len(fps), ny), np.nan)
        lookup = {int(p): c for p, c in zip(positions, coef)}
        for i, p in enumerate(fps):
            if int(p) in lookup:
                seed[i] = np.polynomial.chebyshev.chebval(x, lookup[int(p)])
        return seed

    # ---- fiber instruments ---------------------------------------------------------
    def fiber_table(self, path) -> dict:
        """Return {fiber number: dict(name, type, ra, dec, mag)} for a frame; type is OBJECT, SKY,
        SIMCAL or UNUSED."""
        raise NotImplementedError

    def setup_status(self, arm_name):
        """Validation status of an arm for the product header."""
        raise NotImplementedError

    def slit_layout(self, path):
        """Return the slit layout of a fiber frame: (fiber numbers, slitlet numbers), in slit order.

        The fiber pipeline matches the traces to this layout.
        """
        raise NotImplementedError

    # ---- raw data ----------------------------------------------------------------
    def read_header(self, path) -> fits.Header:
        """Return the header of a frame."""
        raise NotImplementedError

    def read_raw(self, path) -> tuple[np.ndarray, fits.Header]:
        """Return the raw image (float32) and the header of a frame."""
        raise NotImplementedError
