"""Container for extracted spectra and their file format.

Native format (``<arm>_<frame>_fibers.fits``): one image extension per
quantity, each of shape ``(nfiber, npix)``. One row is one fiber, and masked
pixels are NaN. The names "order" and ``ORDERS`` are those of the container:
the order number of a row is the slit position of its fiber.

==========  ==============================================================
WAVE        vacuum wavelength (Angstrom), topocentric (see ``BARYCORR``)
FLUX        object counts per detector pixel (e-), divided by the relative
            fiber throughput of the lamp flat and by the flux scale of the
            fiber (``docs/algorithms.md``)
ERR         reported 1-sigma uncertainty of FLUX
FLATERR     shared contribution to ERR: the sky model error and the
            crosstalk correction. Stacks add it linearly. The products
            leave out the noise of the fiber flat (``docs/algorithms.md``).
SKY         sky counts in the fiber (e-)
BLAZE       response of the fiber: its lamp flat times its flux scale
ORDERS      table: slit position and the values of each fiber
==========  ==============================================================
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field

import numpy as np
from astropy.io import fits

from .. import __version__

_EXT = ("WAVE", "FLUX", "ERR", "SKY", "BLAZE")


@dataclass
class EchelleSpectrum:
    """Extracted spectrum of one exposure (or a stack); see the module docstring for the arrays."""

    wave: np.ndarray
    flux: np.ndarray
    err: np.ndarray
    sky: np.ndarray
    blaze: np.ndarray
    orders: np.ndarray
    header: fits.Header = field(default_factory=fits.Header)
    order_table: dict = field(default_factory=dict)  # name -> array (norder,), or (norder, n): a vector per order
    flaterr: np.ndarray = None  # part of err common to the exposures (sky model, crosstalk; None: not known)

    @property
    def norder(self):
        """Number of rows (fibers)."""
        return len(self.orders)

    @property
    def snr(self):
        """Signal-to-noise ratio per pixel."""
        with np.errstate(invalid="ignore", divide="ignore"):
            return self.flux / self.err

    def order(self, m):
        """(wave, flux, err) of the fiber with the slit position ``m`` (valid pixels only)."""
        i = int(np.nonzero(self.orders == m)[0][0])
        ok = np.isfinite(self.flux[i]) & np.isfinite(self.wave[i])
        return self.wave[i, ok], self.flux[i, ok], self.err[i, ok]

    def single(self, i):
        """Return row ``i`` (one fiber) as a spectrum of its own.

        Each fiber has its own barycentric correction (column ``barycorr`` of
        the order table). The header of the result has
        it as ``BARYCORR``.
        """
        i = range(self.norder)[i]  # also for negative indices
        h = self.header.copy()
        if "barycorr" in self.order_table:
            h["BARYCORR"] = float(self.order_table["barycorr"][i])
        rows = slice(i, i + 1)
        return EchelleSpectrum(wave=self.wave[rows], flux=self.flux[rows], err=self.err[rows], sky=self.sky[rows],
                               blaze=self.blaze[rows], orders=self.orders[rows], header=h,
                               order_table={k: np.asarray(v)[rows] for k, v in self.order_table.items()},
                               flaterr=None if self.flaterr is None else self.flaterr[rows])

    # ---- native I/O --------------------------------------------------------------
    def write(self, path):
        """Write the native format."""
        h = self.header.copy()
        h["SFVERS"] = (__version__, "specforge version")
        hdus = [fits.PrimaryHDU(header=h)]
        for name in _EXT + (("FLATERR",) if self.flaterr is not None else ()):
            arr = getattr(self, name.lower())
            dtype = np.float64 if name == "WAVE" else np.float32
            hdus.append(fits.ImageHDU(np.asarray(arr, dtype), name=name))
        cols = [fits.Column("ORDER", "J", array=self.orders)]
        for k, v in self.order_table.items():
            v = np.asarray(v)
            if v.dtype.kind in "US":
                fmt = f"{max(v.astype(str).dtype.itemsize // 4, 1)}A"
            else:
                fmt = "J" if np.issubdtype(v.dtype, np.integer) else "D"
                if v.ndim == 2:  # a vector for each order
                    fmt = f"{v.shape[1]}{fmt}"
            cols.append(fits.Column(k.upper(), fmt, array=v))
        hdus.append(fits.BinTableHDU.from_columns(cols, name="ORDERS"))
        fits.HDUList(hdus).writeto(path, overwrite=True, checksum=True)

    @classmethod
    def read(cls, path):
        """Read a native product file."""
        with fits.open(path) as h:
            arrs = {n.lower(): np.array(h[n].data, dtype=float) for n in _EXT + ("FLATERR",) if n in h}
            tab = h["ORDERS"].data
            table = {n.lower(): np.array(tab[n]) for n in tab.columns.names if n != "ORDER"}
            return cls(orders=np.array(tab["ORDER"]), header=h[0].header.copy(), order_table=table, **arrs)


def pixel_width(wave):
    """Return the native pixel widths of a complete wavelength array (masked pixels included)."""
    return np.abs(np.gradient(wave))


def resample_counts(wave_out, wave, counts, var, flat_var=None, *, width=None):
    """Interpolate counts per pixel onto the pixels ``wave_out``, as a flux density.

    Counts per pixel are converted to counts per Angstrom, interpolated
    linearly, and converted back with the pixel widths of ``wave_out``. Thus a
    shift of the wavelength scale does not change the total counts. For an
    output pixel between input pixels j and j+1 (weight t), the variance is
    ``(1 - t)^2 v_j + t^2 v_j+1``. Non-finite input pixels are skipped. Outside
    the input range the result is NaN. Returns ``(counts, var, flat_var)``;
    ``flat_var`` is None if not given.
    ``width`` gives the native pixel widths of ``wave``. Pass it
    (:func:`pixel_width` of the complete array) when ``wave`` leaves out masked
    pixels: widths from the shortened array are too large next to a gap.
    """
    d = pixel_width(wave) if width is None else np.asarray(width, float)
    ok = np.isfinite(wave) & np.isfinite(counts) & np.isfinite(var) & (d > 0)
    o = np.argsort(wave[ok])
    w = wave[ok][o]
    dens, vd = (counts / d)[ok][o], (var / d**2)[ok][o]
    d0 = np.abs(np.gradient(wave_out))
    j = np.clip(np.searchsorted(w, wave_out) - 1, 0, len(w) - 2)
    t = (wave_out - w[j]) / (w[j + 1] - w[j])
    inside = (wave_out >= w[0]) & (wave_out <= w[-1])
    out = np.where(inside, ((1 - t) * dens[j] + t * dens[j + 1]) * d0, np.nan)
    vout = np.where(inside, ((1 - t) ** 2 * vd[j] + t**2 * vd[j + 1]) * d0**2, np.nan)
    fout = None
    if flat_var is not None:
        fd = (flat_var / d**2)[ok][o]
        fout = np.where(inside, ((1 - t) ** 2 * fd[j] + t**2 * fd[j + 1]) * d0**2, np.nan)
    return out, vout, fout


def stack(spectra: list[EchelleSpectrum], nsigma=5.0) -> EchelleSpectrum:
    """Sum the exposures of one object (one night, one arm or fiber setup) on the wavelength grid of the first.

    1. Each exposure is interpolated onto the reference grid as a flux density
       (:func:`~specforge.core.spectrum.resample_counts`), so arc drifts between
       exposures do not change the counts.
    2. Outliers (cosmic rays left in one exposure) are rejected. Each exposure is
       scaled to the median level ``s_k`` of its order. With three or more
       exposures, a value more than ``nsigma`` from the median of the scaled
       values is rejected. With two exposures, the higher of two values that
       differ by more than ``nsigma`` is rejected. For a faint object, the
       exposure times give the levels.
    3. The result is the sum of the accepted counts, multiplied by
       ``sum(s_all) / sum(s_accepted)`` at pixels with a rejection. For counts,
       the sum is the unbiased estimate also when the exposures differ in level
       (seeing, exposure time).
    4. Errors: the independent parts add in quadrature. The flat part
       (``FLATERR``) is the same in all exposures of the night, so it adds
       linearly.
    5. Times and barycentric corrections are weighted means: the values at the
       mean time of the photons. The header values (``MJD-MID``, ``BARYCORR``)
       use the counts of each exposure (the sum of its order medians), or the
       exposure times if there are no counts. The column ``barycorr`` of a
       fiber table uses the level of each fiber (step 2).

    The orders (or fibers) of the exposures match by their numbers
    (``orders``). If the numbers are not unique (unidentified fibers), they
    match by their index.
    """
    ref = spectra[0]
    if len(spectra) == 1:
        return ref
    no, ny = ref.flux.shape
    by_index = len(np.unique(ref.orders)) < no
    if by_index and any(sp.flux.shape != ref.flux.shape for sp in spectra):
        raise ValueError("stack: the order numbers are not unique and the exposures differ in shape")
    out ={k: np.full((no, ny), np.nan) for k in ("flux", "err", "flaterr", "sky")}
    has_bary = all("barycorr" in sp.order_table for sp in spectra)
    bary = np.array(ref.order_table["barycorr"], float) if has_bary else None
    for i in range(no):
        w0 = ref.wave[i]
        if np.isfinite(w0).sum() < 10:
            continue
        F, V, Vf, S, lev, bc = [], [], [], [], [], []
        for sp in spectra:
            j = [i] if by_index else np.nonzero(sp.orders == ref.orders[i])[0]
            if len(j) == 0:
                continue
            j = j[0]
            ferr = sp.flaterr[j] if sp.flaterr is not None else np.zeros(ny)
            ok = np.isfinite(sp.wave[j]) & np.isfinite(sp.flux[j]) & np.isfinite(sp.err[j]) & (sp.err[j] > 0)
            if ok.sum() < 10:
                continue
            dw = pixel_width(sp.wave[j])[ok]
            f, v, vf = resample_counts(w0, sp.wave[j][ok], sp.flux[j][ok], sp.err[j][ok] ** 2, ferr[ok] ** 2, width=dw)
            s, _, _ = resample_counts(w0, sp.wave[j][ok], sp.sky[j][ok], np.ones(ok.sum()), width=dw)
            F.append(f), V.append(v), Vf.append(vf), S.append(s)
            lev.append((np.nanmedian(f), np.nanmedian(np.sqrt(v)), float(sp.header.get("EXPTIME", 1.0))))
            bc.append(float(sp.order_table["barycorr"][j]) if has_bary else np.nan)
        if len(F) == 0:
            continue
        F, V, Vf, S = np.array(F), np.array(V), np.array(Vf), np.array(S)
        lev = np.array(lev)
        # Level of each exposure: its median counts, or its exposure time if the object is too faint.
        lev = (lev[:, 0] if np.all(lev[:, 0] > 3 * lev[:, 1]) else lev[:, 2])[:, None]
        if has_bary and np.all(np.isfinite(bc)):
            bary[i] = float(np.sum(lev[:, 0] * np.array(bc)) / lev.sum())
        Vi = np.maximum(V - Vf, 0.0)  # independent part
        good = np.isfinite(F) & np.isfinite(V) & (V > 0)
        with warnings.catch_warnings(), np.errstate(invalid="ignore", divide="ignore"):
            warnings.simplefilter("ignore", RuntimeWarning)
            if len(F) >= 3:
                med = np.nanmedian(np.where(good, F / lev, np.nan), axis=0)
                good &= np.abs(F / lev - med) < nsigma * np.sqrt(Vi) / lev
            elif len(F) == 2:
                r = lev[0, 0] / lev[1, 0]
                d = F[0] - r * F[1]
                bad = np.abs(d) > nsigma * np.sqrt(Vi[0] + r * r * Vi[1])
                good[0] &= ~(bad & (d > 0))
                good[1] &= ~(bad & (d < 0))
            scale = np.where(good.any(axis=0), lev.sum() / np.sum(np.where(good, lev, 0.0), axis=0), np.nan)
            out["flux"][i] = np.where(good, F, 0.0).sum(axis=0) * scale
            out["flaterr"][i] = np.where(good, np.sqrt(Vf), 0.0).sum(axis=0) * scale
            var = np.where(good, Vi, 0.0).sum(axis=0) * scale**2 + out["flaterr"][i] ** 2
            out["err"][i] = np.sqrt(var)
            out["sky"][i] = np.where(good, S, 0.0).sum(axis=0) * scale
    h = ref.header.copy()
    h["NCOMBINE"] = (len(spectra), "number of stacked exposures")
    for j, sp in enumerate(spectra):
        h[f"EXP{j + 1:02d}"] = sp.header.get("SFFRAME", "")
    h["EXPTIME"] = sum(float(sp.header.get("EXPTIME", 0)) for sp in spectra)
    # Weights of the exposures for the times: their counts (sum of the order medians), else their exposure times.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        wt = np.array([np.nansum(np.clip(np.nanmedian(sp.flux, axis=1), 0, None)) for sp in spectra])
    if not np.all(np.isfinite(wt)) or wt.sum() <= 0:
        wt = np.array([float(sp.header.get("EXPTIME", 1.0)) for sp in spectra])
    for key, note in (("MJD-MID", "count-weighted mean of the exposures"),
                      ("BARYCORR", "km/s, count-weighted mean of the exposures")):
        if all(key in sp.header for sp in spectra):
            h[key] = (float(np.sum(wt * [float(sp.header[key]) for sp in spectra]) / wt.sum()), note)
    table = dict(ref.order_table)
    if has_bary:
        table["barycorr"] = bary
    return EchelleSpectrum(wave=ref.wave, blaze=ref.blaze, orders=ref.orders, header=h, order_table=table, **out)
