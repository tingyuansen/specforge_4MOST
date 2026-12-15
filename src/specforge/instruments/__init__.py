"""Instrument registry: ``get_instrument("qmost")`` returns an :class:`Instrument`;
``detect_instrument(raw_dir)`` finds the instrument of a directory of frames."""

from pathlib import Path

from .base import (
    ARC, BIAS, DARK, SCIENCE, SIMARC, SIMCOMB, TRACEFLAT, TWILIGHT, UNKNOWN,
    Amplifier, Detector, FiberArm, Instrument,
)
from .qmost import QMOST

__all__ = [
    "ARC", "BIAS", "DARK", "SCIENCE", "SIMARC", "SIMCOMB", "TRACEFLAT", "TWILIGHT", "UNKNOWN",
    "Amplifier", "Detector", "FiberArm", "Instrument", "QMOST", "detect_instrument", "get_instrument",
    "instrument_of",
]

# "4most" is the name of the instrument; "qmost" is its name in the ESO archive and in the headers.
_REGISTRY = {"qmost": QMOST, "4most": QMOST}


def get_instrument(name) -> Instrument:
    """Return an instrument by name (case-insensitive); an :class:`Instrument` passes through."""
    if isinstance(name, Instrument):
        return name
    try:
        return _REGISTRY[name.lower()]()
    except KeyError:
        raise ValueError(f"unknown instrument {name!r}; available: {sorted(_REGISTRY)}") from None


def instrument_of(header):
    """Return the instrument of a frame or product header (``INSTRUME``), or None."""
    for cls in dict.fromkeys(_REGISTRY.values()):
        inst = cls()
        if inst.matches(header):
            return inst
    return None


def detect_instrument(raw_dir) -> str:
    """Return the registry name of the instrument of the FITS frames in ``raw_dir`` (header ``INSTRUME``)."""
    files = sorted(p for p in Path(raw_dir).iterdir() if p.name.endswith((".fits", ".fits.fz", ".fits.gz")))
    for path in files:
        for name, cls in _REGISTRY.items():
            inst = cls()
            if inst.matches(inst.read_header(path)):
                return name
    raise ValueError(f"no frame in {raw_dir} matches an instrument; available: {sorted(_REGISTRY)}")
