"""Observing log: classify the raw frames of a directory, and per-frame metadata.

``scan(raw_dir, "qmost")`` reads the header of every FITS file in the directory
and returns one :class:`Frame` per file: its arm, type, object, exposure time
and mid-exposure time. The pipelines select their input frames from this list.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astropy.utils import iers

from ..instruments import get_instrument


@dataclass
class Frame:
    """One raw frame."""

    path: str  # file path
    name: str  # frame identifier, used in product names (e.g. "20261127T051215")
    arm: str  # arm or setup name
    kind: str  # frame type: "arc", "traceflat", "science", ...
    object: str  # OBJECT header value
    exptime: float  # s
    mjd: float  # mid-exposure MJD (UTC)


def safe_name(name):
    """Return a name as a file-name part: letters, digits, '-' and '+'; other characters become '_'."""
    return "".join(c if c.isalnum() or c in "-+" else "_" for c in str(name)).strip("_")


def scan(raw_dir, instrument) -> list[Frame]:
    """Classify every FITS file (``*.fits*``) in ``raw_dir``; returns a list sorted by file name.

    A file with several detectors gives one frame per detector
    (:meth:`~specforge.instruments.base.Instrument.frame_paths`). The
    unfinished files of a running download (``*.part``) are not frames.
    """
    inst = get_instrument(instrument)
    frames = []
    for file in sorted(Path(raw_dir).glob("*.fits*")):
        if file.name.endswith(".part"):
            continue
        for p in inst.frame_paths(file):
            h = inst.read_header(p)
            frames.append(Frame(str(p), inst.frame_id(h, p), inst.arm_of(h), inst.classify(h),
                                inst.object_name(h), inst.exptime(h), inst.mjd_mid(h)))
    return frames


def barycentric_correction(instrument, header, mjd, coord=None):
    """Return the barycentric velocity correction (km/s) at time ``mjd``.

    Add it to a measured radial velocity. ``coord`` is an optional (RA, Dec)
    pair in degrees (scalars or arrays, for example one value per fiber). Without
    it, the function uses the target coordinates of the header. Returns NaN if
    there are no coordinates or the instrument has no observatory location. The
    function does not download IERS tables: the table bundled with astropy is
    accurate to much better than 1 m/s here, and the pipeline must work offline.
    For a date after the end of the bundled table, astropy extrapolates the
    Earth rotation; the function accepts this (the error of the correction
    stays below 1 cm/s for an error of 1 arcsec).
    """
    inst = get_instrument(instrument)
    coord = inst.sky_coord(header) if coord is None else coord
    loc = inst.location()
    if coord is None or loc is None:
        return np.nan
    sc = SkyCoord(np.asarray(coord[0], float) * u.deg, np.asarray(coord[1], float) * u.deg)
    with iers.conf.set_temp("auto_download", False), iers.conf.set_temp("auto_max_age", None):
        v = sc.radial_velocity_correction("barycentric", obstime=Time(mjd, format="mjd"), location=loc)
    v = v.to(u.km / u.s).value
    return float(v) if np.ndim(v) == 0 else np.asarray(v, float)
