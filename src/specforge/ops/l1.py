"""Level 1 container: the three arms of one exposure of one spectrograph in the layout of the 4MOST User Manual.

The public 4MOST User Manual (VIS-MAN-4MOST-47110-9800-0001, issue 2.00,
table 2) gives the outline of the official L1 science spectral file: for
each arm one image with the sky-subtracted spectra (one row per fiber), its
inverse variance, the same two images without the sky subtraction, and the
sensitivity function; then the fiber table ``FIBINFO`` (table 3). This
module writes that container from the native products of the three arms
(``<arm>_<frame>_fibers.fits``).

Choices that the manual leaves open:

* **Wavelengths.** One image row per spectrum needs one wavelength grid for
  all fibers of an arm. The grid is linear in vacuum wavelength, with the
  nominal dispersion of the arm, and the same for every exposure
  (:func:`wavelength_grid`; header ``CRVAL1``, ``CDELT1``). The spectra move
  to the barycenter with the correction of each fiber (``HELIO_COR``) and
  are resampled as a flux density, so the counts are conserved
  (:func:`~specforge.core.spectrum.resample_counts`). Resampling makes
  adjacent pixels correlated; the inverse variance has no covariance. The
  native products stay the reference for all quality measurements.
* **Units.** Counts in DU (``BUNIT = 'adu'``): the native electrons divided
  by the mean gain of the arm, on the flux system of the fiber flat.
* **Bad pixels.** An output pixel between a valid and a masked native pixel
  has no value: the inverse variance is 0 and the flux is 0.
* **Without sky subtraction.** The spectrum plus the subtracted sky model.
  Its inverse variance is that of the sky-subtracted spectrum: the error of
  the sky model is in both.
* **Sensitivity function.** The relative sensitivity of the arm in this
  exposure from the Gaia XP spectra of its stars
  (``specforge flux-calibrate`` writes
  ``sensitivity_<spectrograph>_<frame>.npz``): the flux density of a star
  over its count rate in one pixel of this file, the same in all rows
  (:func:`sensitivity_function`; ``FLUXCAL = 'GAIAXP'``). Its level is that
  of the median star of the exposure: the light that a fiber loses differs
  from star to star, so the result is a relative flux calibration. Without
  that file the extension is NaN (``FLUXCAL = 'NONE'``).
* **RMS_ARC.** The rms of the wavelength solution of each fiber against its
  calibration lines, from ``calib/calib_<arm>.fits`` of the reduction.
* **RESOLUTION.** The FWHM of the line spread function of each fiber at the
  center of the arm (Angstrom), from the widths of its comb lines in the
  same calibration files (:func:`specforge.fiber.comb.lsf_fwhm`).

The fiber table has one row per slit position that is in at least one arm.
Columns with three values are in the order blue, green, red. Values that the
package does not have are NaN or -1.
"""

from __future__ import annotations

import re
from datetime import datetime
from pathlib import Path

import numpy as np
from astropy.io import fits

from .. import __version__
from ..core.spectrum import EchelleSpectrum, pixel_width, resample_counts
from ..core.wavecal import C_KMS
from ..instruments import instrument_of

COLORS = ("BLUE", "GREEN", "RED")
PAD_A = 20.0  # the grid starts and ends this far beyond the nominal range of the arm (Angstrom)
FIBRE_USE = {"OBJECT": "O", "SKY": "S", "SIMCAL": "C", "UNUSED": "I"}  # table 3; R (reference) needs the raw table
PRODUCT = re.compile(r"^(?P<spec>[A-Z]+)_(?P<color>BLUE|GREEN|RED)_(?P<frame>\w+)_fibers\.fits$")


def wavelength_grid(arm):
    """Return the linear vacuum wavelength grid of an arm (Angstrom): the same for every exposure.

    The step is the nominal dispersion of the arm, rounded down to two
    significant digits. The range is the nominal range of the arm with
    ``PAD_A`` on both sides.
    """
    lo, hi = arm.wave_range[0] + 60.0 - PAD_A, arm.wave_range[1] - 60.0 + PAD_A  # the arm range has a margin of 60 A
    nominal = arm.dispersion_range[0] / 0.75
    digits = int(np.floor(np.log10(nominal)))
    step = np.floor(nominal / 10.0 ** (digits - 1)) * 10.0 ** (digits - 1)
    return np.round(lo) + step * np.arange(int(np.ceil((hi - np.round(lo)) / step)) + 1)


def resample_arm(sp: EchelleSpectrum, grid, gain):
    """Return the spectra of one arm on ``grid`` in DU: ``(flux, ivar, flux_nosky, valid_fraction)``.

    Each array has one row per fiber of ``sp``. The wavelengths move to the
    barycenter first (column ``barycorr`` of the fiber table).
    """
    nf = sp.norder
    flux, ivar, nosky = (np.zeros((nf, len(grid)), np.float32) for _ in range(3))
    bary = np.nan_to_num(np.asarray(sp.order_table.get("barycorr", np.zeros(nf)), float))
    for i in range(nf):
        w = sp.wave[i] * (1.0 + bary[i] / C_KMS)
        ok = np.isfinite(w) & np.isfinite(sp.flux[i]) & np.isfinite(sp.err[i]) & (sp.err[i] > 0)
        if ok.sum() < 10:
            continue
        width = pixel_width(np.where(np.isfinite(w), w, np.nanmedian(w)))
        f, v, _ = resample_counts(grid, w[ok], sp.flux[i][ok], sp.err[i][ok] ** 2, width=width[ok])
        s, _, _ = resample_counts(grid, w[ok], np.nan_to_num(sp.sky[i][ok]), sp.err[i][ok] ** 2, width=width[ok])
        # An output pixel is valid if both native pixels around it are valid: interpolate the mask on all pixels.
        finite = np.isfinite(w)
        order = np.argsort(w[finite])
        good = np.interp(grid, w[finite][order], ok[finite][order].astype(float), left=0.0, right=0.0) > 0.999
        good &= np.isfinite(f) & np.isfinite(v) & (v > 0)
        flux[i, good] = f[good] / gain
        nosky[i, good] = (f[good] + s[good]) / gain
        ivar[i, good] = gain**2 / v[good]
    return flux, ivar, nosky


def sensitivity_function(grid, sensitivity, color, gain):
    """Return the sensitivity function of one arm on the wavelength grid of the container, or NaN.

    ``sensitivity`` has ``wavelength`` (the samples, Angstrom), ``arms`` and
    ``log_sensitivity`` (arm x sample): the natural logarithm of the observed
    count rate (electrons per second and Angstrom) over the Gaia XP flux
    density (erg s-1 cm-2 Angstrom-1, as returned by :mod:`specforge.ops.gaiaxp`),
    for the median star of the exposure. The result is
    the flux density (erg s-1 cm-2 Angstrom-1) of one count per second in one
    pixel of the container (DU; ``gain`` in electrons per DU). The function
    is linear in the logarithm between the samples; a pixel beyond the first
    or last sample of the arm has no value. The samples include the windows
    at the ends of the arm (:func:`specforge.ops.fluxcal.arm_curve`).
    """
    from .fluxcal import arm_curve

    grid = np.asarray(grid, float)
    out = np.full(len(grid), np.nan, np.float32)
    if sensitivity is None:
        return out
    wave, log_s = arm_curve(sensitivity, color)
    if len(wave) < 2:
        return out
    inside = (grid >= wave.min()) & (grid <= wave.max())
    rate = np.exp(np.interp(grid[inside], wave, log_s))  # e- s-1 A-1 per (erg s-1 cm-2 A-1)
    step = float(grid[1] - grid[0])
    out[inside] = gain / (rate * step)
    return out


def calibration_values(calib_dir, spec, arms, column):
    """Return ``{color: {slit position: value in Angstrom}}`` of a column of the calibration files (pixels).

    ``column`` is ``ARC_RMS_PIX`` (the rms of the wavelength solution) or
    ``LSF_FWHM_PIX`` (the FWHM of the line spread function). The dispersion
    of each fiber at the center of the arm converts pixels to Angstrom.
    """
    out = {}
    for color, arm in arms.items():
        path = Path(calib_dir) / f"calib_{spec}_{color}.fits" if calib_dir is not None else None
        if path is None or not path.exists():
            continue
        with fits.open(path) as hdul:
            table = hdul["FIBERS"].data
            wave = hdul["WAVE"].data
            mid = wave.shape[1] // 2
            with np.errstate(invalid="ignore"):
                dispersion = np.abs(np.nanmedian(np.diff(wave[:, mid - 100:mid + 100], axis=1), axis=1))
            out[color] = {int(p): float(r * d) for p, r, d in zip(table["FPS"], table[column], dispersion)
                          if p > 0 and np.isfinite(r) and np.isfinite(d)}
    return out


def target_uid(ra, dec):
    """The identifier of table 3 from the coordinates (degrees): ``03402177-3120327`` for 3h40m21.77s, -31d20'32.7"."""
    if not (np.isfinite(ra) and np.isfinite(dec)):
        return ""
    h = (ra % 360.0) / 15.0
    hh, mm = int(h), int((h - int(h)) * 60)
    ss = int(round(((h - hh) * 60 - mm) * 60 * 100))
    a = abs(dec)
    dd, dm = int(a), int((a - int(a)) * 60)
    ds = int(round(((a - dd) * 60 - dm) * 60 * 10))
    if ss >= 6000:
        ss, mm = ss - 6000, mm + 1
    if mm >= 60:
        mm, hh = mm - 60, (hh + 1) % 24
    if ds >= 600:
        ds, dm = ds - 600, dm + 1
    if dm >= 60:
        dm, dd = dm - 60, dd + 1
    return f"{hh:02d}{mm:02d}{ss:04d}{'-' if dec < 0 else '+'}{dd:02d}{dm:02d}{ds:03d}"


def _raw_fibinfo(raw_file, root):
    """Rows of the raw ``FIBINFO`` table of one spectrograph (``FIB_ROOT``), by slit position; ``{}`` without a file."""
    if raw_file is None or not Path(raw_file).exists():
        return {}
    with fits.open(raw_file) as h:
        t = h["FIBINFO"].data
        return {int(r["SLIT_POS"]): r for r in t[t["FIB_ROOT"] == root]}


def write_l1(products, out_path, raw_file=None, sensitivity=None, calib_dir=None, sensitivity_frame=None):
    """Write the L1 container of one exposure of one spectrograph; return the path.

    ``products`` maps ``"BLUE"``, ``"GREEN"`` and ``"RED"`` to the native
    products of the same exposure (paths or spectra). An arm that is missing
    gives extensions without valid pixels. ``raw_file`` is the raw frame of
    the exposure: its ``FIBINFO`` table gives the fiber number, the survey
    bits and the magnitudes. Without it these columns are empty.
    ``sensitivity`` is the sensitivity file of the exposure
    (``sensitivity_<spectrograph>_<frame>.npz``, a path or its content) for
    the extensions ``SENSFUNC_<arm>`` (:func:`sensitivity_function`), and
    ``calib_dir`` the directory with the calibration files of the reduction
    for the column ``RMS_ARC``. ``sensitivity_frame`` names the exposure of
    the sensitivity file if it is another exposure (header ``FLUXFRAM``).
    """
    spectra = {c: (p if isinstance(p, EchelleSpectrum) else EchelleSpectrum.read(p)) for c, p in products.items()}
    if not spectra or set(spectra) - set(COLORS):
        raise ValueError("write_l1 needs the native products of the arms BLUE, GREEN and RED")
    first = next(iter(spectra.values()))
    inst = instrument_of(first.header)
    if inst is None:
        raise ValueError("the native products have no known instrument (INSTRUME)")
    spec = inst.arm_of(first.header).split("_")[0]
    arms = {c: inst.arms[f"{spec}_{c}"] for c in COLORS}
    slit = np.array(sorted({int(v) for sp in spectra.values() for v in sp.orders if v > 0}))
    row_of = {v: i for i, v in enumerate(slit)}
    n = len(slit)
    primary = fits.PrimaryHDU()
    skip = ("EXTNAME", "BUNIT", "CTYPE", "CRPIX", "CRVAL", "CD1_", "CD2_", "CHECKSUM", "DATASUM", "SFFRAME", "MJD-MID",
            "WAVEREF", "GAIN", "RDNOISE", "BARYCORR")
    for card in first.header.cards:
        k = card.keyword
        if k and not k.startswith(skip) and not k.startswith(("ESO DET CHIP", "ESO DET OUT", "ESO DET CLDC", "SF ")):
            try:
                primary.header.append(card)
            except ValueError:
                pass
    h = primary.header
    h["SFVERS"] = (__version__, "specforge version")
    h["L1LAYOUT"] = ("VIS-MAN-4MOST-47110-9800-0001 2.00", "4MOST User Manual, table 2")
    h["SPECSYS"] = ("BARYCENT", "wavelengths are barycentric")
    h["WAVEREF"] = ("vacuum", "wavelength reference")
    if sensitivity is not None and not isinstance(sensitivity, dict):
        with np.load(sensitivity) as data:
            sensitivity = {key: data[key] for key in data.files}
    if sensitivity is None:
        h["FLUXCAL"] = ("NONE", "no flux calibration: SENSFUNC is NaN")
    else:
        if sensitivity_frame is None:
            h["FLUXCAL"] = ("GAIAXP", "relative: Gaia XP stars of this exposure")
        else:
            h["FLUXCAL"] = ("GAIAXP", "relative: Gaia XP stars of another exposure")
            h["FLUXFRAM"] = (str(sensitivity_frame), "exposure of the sensitivity function")
        h["FLUXNSTR"] = (int(sensitivity.get("stars", 0)), "stars of the sensitivity function")
    h["MJD-MID"] = (float(first.header.get("MJD-MID", np.nan)), "mid-exposure MJD (UTC)")
    hdus, per_arm = [primary], {}
    images = {}
    for color in COLORS:
        grid = wavelength_grid(arms[color])
        gain = arms[color].detector.gain
        shape = (n, len(grid))
        flux, ivar, nosky = (np.zeros(shape, np.float32) for _ in range(3))
        if color in spectra:
            sp = spectra[color]
            f, v, s = resample_arm(sp, grid, gain)
            rows = np.array([row_of.get(int(o), -1) for o in sp.orders])
            keep = rows >= 0
            flux[rows[keep]], ivar[rows[keep]], nosky[rows[keep]] = f[keep], v[keep], s[keep]
            per_arm[color] = (sp, rows)
        images[color] = (grid, flux, ivar, nosky)

    def image(name, data, color, unit, comment):
        grid = images[color][0]
        hdu = fits.ImageHDU(data, name=name)
        hh = hdu.header
        hh["CTYPE1"], hh["CUNIT1"] = ("WAVE", "vacuum wavelength, linear"), "Angstrom"
        hh["CRPIX1"], hh["CRVAL1"], hh["CDELT1"] = 1.0, float(grid[0]), float(grid[1] - grid[0])
        hh["CTYPE2"] = ("FIBRE", "row = NSPEC - 1 of FIBINFO")
        hh["BUNIT"] = (unit, comment)
        if color in spectra:
            for card in spectra[color].header.cards:
                if card.keyword.startswith("SF "):
                    hh[f"HIERARCH {card.keyword}"] = card.value  # the native product has the comment
            hh["GAIN"] = (arms[color].detector.gain, "mean gain of the arm (e-/DU)")
        return hdu

    for suffix, index in (("", 1), ("_NOSS", 3)):
        for color in COLORS:
            grid, flux, ivar, nosky = images[color]
            hdus.append(image(f"SPECTRA_{color}{suffix}", flux if index == 1 else nosky, color, "adu",
                              "sky subtracted" if index == 1 else "not sky subtracted"))
            hdus.append(image(f"IVAR_{color}{suffix}", ivar, color, "adu-2", "inverse variance; 0: no value"))
    for color in COLORS:
        grid, flux, _, _ = images[color]
        row = sensitivity_function(grid, sensitivity, color, arms[color].detector.gain)
        hdus.append(image(f"SENSFUNC_{color}", np.tile(row, (flux.shape[0], 1)), color,
                          "erg s-1 cm-2 Angstrom-1 / (adu s-1)", "flux density of 1 adu/s/pix"))
    hdus.append(_fibinfo(slit, per_arm, images, arms, first.header, _raw_fibinfo(raw_file, _root(spec)),
                         calibration_values(calib_dir, spec, arms, "ARC_RMS_PIX"),
                         calibration_values(calib_dir, spec, arms, "LSF_FWHM_PIX")))
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fits.HDUList(hdus).writeto(out_path, overwrite=True, checksum=True)
    return out_path


def _root(spec):
    from ..instruments.qmost import FIB_ROOT

    return FIB_ROOT[spec]


def _fibinfo(slit, per_arm, images, arms, header, raw, rms=None, fwhm=None):
    """The fiber table of table 3 of the User Manual, with the quality flags of the package."""
    n = len(slit)

    def three(fill=np.nan, dtype=float):
        return np.full((n, 3), fill, dtype)

    rms_arc, resolution = three(), three()
    for table, source in ((rms_arc, rms), (resolution, fwhm)):
        for j, color in enumerate(COLORS):
            values = (source or {}).get(color, {})
            table[:, j] = [values.get(int(p), np.nan) for p in slit]

    name, kind = np.full(n, "", "U40"), np.full(n, "UNUSED", "U8")
    ra, dec, helio = (np.full(n, np.nan) for _ in range(3))
    snr, total, mean, wave_cor, wave_rms, exptime = (three() for _ in range(6))
    quality = three(-1, int)
    for j, color in enumerate(COLORS):
        if color not in per_arm:
            continue
        sp, rows = per_arm[color]
        ok = rows >= 0
        t = sp.order_table
        name[rows[ok]], kind[rows[ok]] = np.asarray(t["name"]).astype(str)[ok], np.asarray(t["type"]).astype(str)[ok]
        ra[rows[ok]], dec[rows[ok]] = np.asarray(t["ra"], float)[ok], np.asarray(t["dec"], float)[ok]
        helio[rows[ok]] = np.asarray(t.get("barycorr", np.full(len(rows), np.nan)), float)[ok]
        if "quality" in t:
            quality[rows[ok], j] = np.asarray(t["quality"], int)[ok]
        _, flux, ivar, _ = images[color]
        valid = ivar > 0
        with np.errstate(invalid="ignore", divide="ignore"):
            nvalid = valid.sum(axis=1)
            snr[:, j] = np.where(nvalid > 0, np.sum(flux * np.sqrt(ivar), axis=1) / np.maximum(nvalid, 1), np.nan)
            total[:, j] = np.where(nvalid > 0, flux.sum(axis=1), np.nan)
            mean[:, j] = np.where(nvalid > 0, total[:, j] / np.maximum(nvalid, 1), np.nan)
        center = arms[color].central_wavelength
        drift = sp.header.get("HIERARCH SF DRIFT_APPLIED_KMS")
        drift_err = sp.header.get("HIERARCH SF DRIFT_APPLIED_ERR_KMS")
        if drift is not None:
            wave_cor[:, j] = -float(drift) / C_KMS * center  # the pipeline divides the wavelengths by 1 + drift / c
        if drift_err is not None:
            wave_rms[:, j] = float(drift_err) / C_KMS * center
        exptime[:, j] = float(sp.header.get("EXPTIME", np.nan))

    def raw_column(key, default, dtype=float):
        return np.array([raw[p][key] if p in raw else default for p in slit], dtype)

    use = np.array([FIBRE_USE.get(k, "I") for k in kind])
    if raw:
        reference = raw_column("FIB_USE", -1, int) == 2
        use[reference & (kind == "OBJECT")] = "R"
    uid = np.array([target_uid(a, d) for a, d in zip(ra, dec)])
    status = np.where(np.isin(kind, ("OBJECT", "SKY", "SIMCAL")), "A", "D")
    cols = [
        fits.Column("NSPEC", "J", array=np.arange(1, n + 1)),
        fits.Column("FIBRE_ID", "J", array=raw_column("FIB_ID", -1, int)),
        fits.Column("SLIT_POS", "J", array=slit),
        fits.Column("TARGET_NAME", "40A", array=name),
        fits.Column("TARGET_UID", "16A", array=uid),
        fits.Column("TARGET_RA", "D", unit="deg", array=ra),
        fits.Column("TARGET_DEC", "D", unit="deg", array=dec),
        fits.Column("FIBRE_USE", "1A", array=use),
        fits.Column("FIBRE_STATUS", "1A", array=status),
        fits.Column("TARGET_PRIORITY", "E", array=np.full(n, np.nan)),
        fits.Column("RMS_ARC", "3E", unit="Angstrom", array=rms_arc),
        fits.Column("HELIO_COR", "E", unit="km/s", array=helio),
        fits.Column("WAVE_COR", "3E", unit="Angstrom", array=wave_cor),
        fits.Column("WAVE_CORRMS", "3E", unit="Angstrom", array=wave_rms),
        fits.Column("EXPTIME", "3E", unit="s", array=exptime),
        fits.Column("SNR", "3E", array=snr),
        fits.Column("RESOLUTION", "3E", unit="Angstrom", array=resolution),
        fits.Column("TOTAL_FLUX", "3E", unit="adu", array=total),
        fits.Column("FLUX_PIXEL", "3E", unit="adu", array=mean),
    ]
    for color, key in (("BLUE", "OBJ_BL"), ("GREEN", "OBJ_GR"), ("RED", "OBJ_RD")):
        cols.append(fits.Column(f"TARGET_MAG_{color}", "E", unit="mag", array=raw_column(key, np.nan)))
        cols.append(fits.Column(f"TARGET_MAG_{color}_ERR", "E", unit="mag", array=raw_column(key + "ER", np.nan)))
    cols.append(fits.Column("TYPE", "8A", array=kind))
    cols.append(fits.Column("QUALITY", "3J", array=quality))
    hdu = fits.BinTableHDU.from_columns(cols, name="FIBINFO")
    hdu.header["COMMENT"] = "Columns of the 4MOST User Manual, table 3; TARGET_BIT is not written."
    hdu.header["COMMENT"] = "Three values: blue, green, red. NaN or -1: not available. QUALITY 0: valid."
    hdu.header["COMMENT"] = "TYPE and QUALITY are columns of specforge."
    return hdu


def nearest_sensitivity(sensitivity_dir, spec, frame):
    """Return ``(path, frame)`` of the sensitivity file for one exposure, or ``(None, None)``.

    The file of the exposure itself (``sensitivity_<spectrograph>_<frame>.npz``)
    comes first. An exposure with too few Gaia XP stars has no file: it gets
    the file of the same spectrograph in ``sensitivity_dir`` that is nearest
    in time (the frame identifier is the start time of the exposure).
    """
    if sensitivity_dir is None:
        return None, None
    own = Path(sensitivity_dir) / f"sensitivity_{spec}_{frame}.npz"
    if own.exists():
        return own, frame

    def seconds(name):
        try:
            return datetime.strptime(name, "%Y%m%dT%H%M%S").timestamp()
        except ValueError:
            return None

    t0 = seconds(frame)
    best = (None, None, np.inf)
    for path in sorted(Path(sensitivity_dir).glob(f"sensitivity_{spec}_*.npz")):
        other = path.stem[len(f"sensitivity_{spec}_"):]
        t = seconds(other)
        if t0 is not None and t is not None and abs(t - t0) < best[2]:
            best = (path, other, abs(t - t0))
    return best[0], best[1]


def export_night(reduced_dir, out_dir, raw_dir=None, sensitivity_dir=None):
    """Write the L1 containers of all single exposures of a reduction directory; return their paths.

    The native products ``<spectrograph>_<color>_<frame>_fibers.fits`` of one
    spectrograph and exposure give one file
    ``<spectrograph>_<frame>_L1.fits``. ``raw_dir`` is the directory of the
    raw frames of the night (for the raw fiber table). ``sensitivity_dir``
    has the sensitivity files of the exposures
    (``sensitivity_<spectrograph>_<frame>.npz``); an exposure without a file
    gets the sensitivity function of the nearest exposure of the directory
    (:func:`nearest_sensitivity`; header ``FLUXFRAM``), and none if the
    directory has no file of its spectrograph. The calibration files in
    ``reduced_dir/calib`` give the column ``RMS_ARC``.
    """
    groups = {}
    for path in sorted(Path(reduced_dir).glob("*_fibers.fits")):
        m = PRODUCT.match(path.name)
        if m and "_stack_" not in path.name:
            groups.setdefault((m["spec"], m["frame"]), {})[m["color"]] = path
    out = []
    for (spec, frame), products in sorted(groups.items()):
        raw_file = None
        if raw_dir is not None:
            arcfile = fits.getheader(next(iter(products.values())), 0).get("ARCFILE")
            raw_file = Path(raw_dir) / str(arcfile) if arcfile else None
        sensitivity, source = nearest_sensitivity(sensitivity_dir, spec, frame)
        out.append(write_l1(products, Path(out_dir) / f"{spec}_{frame}_L1.fits", raw_file, sensitivity,
                            Path(reduced_dir) / "calib", sensitivity_frame=None if source == frame else source))
    return out
