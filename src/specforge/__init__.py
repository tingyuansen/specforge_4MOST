"""specforge: reduction of 4MOST raw frames to Level 1 spectra, and the measurement of their quality.

Main entry points::

    import specforge
    frames = specforge.scan("raw/20261126", "qmost")                  # observing log: one frame per arm
    specforge.reduce_night_fiber("raw/20261126", "reduced/20261126")  # one night
    sp = specforge.EchelleSpectrum.read("reduced/20261126/LRA_GREEN_20261127T051215_fibers.fits")

The instrument comes from the header keyword ``INSTRUME`` if it is not given.

Package layout:

* ``core``: detector, observing log, line lists and wavelength fits,
  scattered light, spectrum container, QC metrics.
* ``fiber``: fiber tracing, crosstalk-aware extraction, halo of the fibers,
  wavelengths from the arc lamp and the Fabry-Perot comb, sky fibers, the
  night pipeline.
* ``instruments``: the description of 4MOST (header logic, detector values,
  slit layout).
* ``ops``: archive ingest with a ledger, QC pages, the spectra database, the
  comparison of two reductions.
"""

__version__ = "0.2.0"

from .core.obslog import Frame, scan  # noqa: E402
from .core.spectrum import EchelleSpectrum  # noqa: E402
from .fiber.pipeline import reduce_night_fiber  # noqa: E402

__all__ = ["__version__", "Frame", "scan", "reduce_night_fiber", "EchelleSpectrum"]
