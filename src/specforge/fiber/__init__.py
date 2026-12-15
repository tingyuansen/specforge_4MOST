"""Fiber multi-object spectra (4MOST).

* ``trace``: fiber tracing and the fiber profile.
* ``extract``: crosstalk-aware extraction, the background between fibers, and
  the halo of the fibers.
* ``sky``: the master sky from the sky fibers, the per-fiber sky-line
  corrections, and the sky-line zero point.
* ``wavecal``: template-free wavelength calibration of single-order spectra.
* ``comb``: wavelengths of all fibers from a Fabry-Perot comb and the arc lamp
  in the calibration fibers.
* ``pipeline``: calibrations, science frames, night driver.
"""
