"""Differential comparison of two reductions of the same fiber exposures.

``compare(dir_a, dir_b)`` matches the spectra of two reductions by exposure
(:func:`exposure_key`: the ESO archive name of the raw frame) and by fiber
number. If one reduction has no fiber numbers, a spectrum matches the
spectrum of the same exposure within 1.5 arcsec. A spectrum of B can be the
sum of several exposures (``frames``); then the spectra of A of all these
exposures are summed first (as flux densities, on the wavelength grid of the
first one). For each matched pair the function measures:

* the wavelength difference (km/s and pixels): the cross-correlation of the
  two continuum-normalized spectra; ``v > 0`` means that the features of B are
  redder than those of A at the same wavelength;
* the flux scale (median of B / A) and the structure of the ratio: the rms of
  the ratio divided by its running median over ``smooth_a`` Angstrom, against
  the rms that the errors of both give;
* the S/N ratio: the median S/N per Angstrom of B over that of A (the pixel
  grids can differ);
* the sky difference: the median of |sky_B - sky_A| / error_A (if both give
  the sky);
* the agreement of the valid pixels (the fraction of pixels valid in one
  reduction but not in the other).

A pair with a value beyond ``TOLERANCES`` is a disagreement. The flux scale
is a test only if both reductions give the flux in the same unit. Both
reductions use the same photons, so much of the noise is common, and the
expected rms of the ratio is an upper limit.

A reader returns a list of dicts with ``frame``, ``frames`` (the exposures
of a sum; optional), ``fiber`` (``None`` if not known), ``ra`` and ``dec``
(degrees, ``None`` if not known), ``type``, ``wave`` (vacuum Angstrom,
barycentric), ``flux``, ``err``, ``sky`` (``None`` if not given) and ``unit``
(of the flux). :func:`read_specforge` reads the single-exposure specforge
products. :func:`read_l1` reads Level 1 containers in the layout of the
4MOST User Manual: the containers of this package (``specforge export-l1``)
and, when they are public, the official products.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.ndimage import maximum_filter1d, median_filter

from ..core.qc import C_KMS, ccf_shift, continuum_normalize

TOLERANCES = dict(velocity_kms=0.5, scale_dev=0.2, structure_excess=1.5, snr_ratio_dev=0.3, valid_disagree=0.05)
MATCH_ARCSEC = 1.5


def exposure_key(header, path=None):
    """The identifier of an exposure that does not depend on file names: the ESO archive name (``ARCFILE``),
    else the start time (``DATE-OBS``), else the frame name of the product."""
    for k in ("ARCFILE", "DATE-OBS"):
        if header.get(k):
            return str(header[k]).removesuffix(".fits")
    return str(header.get("SFFRAME", "" if path is None else Path(path).name))


def read_specforge(directory):
    """Return the fibers of all single-exposure specforge products of ``directory`` (see the module docstring)."""
    from ..core.spectrum import EchelleSpectrum
    from ..instruments import instrument_of

    out = []
    root = Path(directory)
    paths = [root] if root.is_file() else sorted(root.glob("*_fibers.fits"))
    for path in paths:
        if path.name.endswith("_stack_fibers.fits"):
            continue
        sp = EchelleSpectrum.read(path)
        if sp.header.get("NCOMBINE", 1) > 1:
            continue
        t = sp.order_table
        n = len(sp.orders)
        kind = np.asarray(t.get("type", np.full(n, "OBJECT")))
        bary = np.asarray(t.get("barycorr", np.full(n, float(sp.header.get("BARYCORR", 0.0)))), float)
        ra, dec = (np.asarray(t[k], float) if k in t else np.full(n, np.nan) for k in ("ra", "dec"))
        for i in range(n):
            flux, error = sp.flux[i], sp.err[i]
            sky = None if sp.sky is None else sp.sky[i]
            unit = str(sp.header.get("BUNIT", ""))
            inst = instrument_of(sp.header)
            arm = inst.arm_of(sp.header) if inst is not None else None
            out.append(dict(frame=exposure_key(sp.header, path), fiber=int(sp.orders[i]), type=str(kind[i]), arm=arm,
                            ra=float(ra[i]) if np.isfinite(ra[i]) else None,
                            dec=float(dec[i]) if np.isfinite(dec[i]) else None,
                            wave=sp.wave[i] * (1 + np.nan_to_num(bary[i]) / C_KMS), flux=flux, err=error,
                            sky=sky, unit=unit, density=False))
    return out


L1_USE = {"O": "OBJECT", "R": "OBJECT", "S": "SKY", "C": "SIMCAL"}  # FIBRE_USE of the User Manual; else UNUSED
L1_SPECTROGRAPHS = {"CCDLRA": "LRA", "CCDLRB": "LRB", "CCDHR": "HR"}


def read_l1(directory):
    """Return the fibers of all Level 1 containers of ``directory`` (``*_L1.fits``; see the module docstring).

    The layout is that of the 4MOST User Manual (issue 2.00, tables 2 and
    3). Each arm with the image extensions ``SPECTRA_<ARM>`` and
    ``IVAR_<ARM>`` gives one entry per row with a value:

    * the wavelengths from ``CRVAL1``, ``CDELT1`` and ``CRPIX1`` of the
      image (vacuum, barycentric);
    * the sky-subtracted counts, and the error ``1 / sqrt(IVAR)``; a pixel
      with an inverse variance of 0 has no value;
    * the sky as ``SPECTRA_<ARM>_NOSS`` minus ``SPECTRA_<ARM>``, if the file
      has the spectra without the sky subtraction;
    * from ``FIBINFO``: the slit position (``SLIT_POS``) as the fiber
      number, the coordinates, and the type (``TYPE`` if the table has it,
      else from ``FIBRE_USE``).

    The arm name (for example ``LRA_GREEN``) needs the spectrograph in the
    primary header (``ESO INS PATH``); without it the entries have no arm
    name, and the match uses the wavelength overlap.
    """
    from astropy.io import fits

    out = []
    root = Path(directory)
    for path in ([root] if root.is_file() else sorted(root.glob("*_L1.fits"))):
        with fits.open(path) as hdul:
            head = hdul[0].header
            frame = exposure_key(head, path)
            spec = L1_SPECTROGRAPHS.get(str(head.get("HIERARCH ESO INS PATH", "")).strip())
            info = hdul["FIBINFO"].data
            names = info.columns.names
            n = len(info)
            if "TYPE" in names:
                kind = [str(k).strip() for k in info["TYPE"]]
            else:
                kind = [L1_USE.get(str(k).strip(), "UNUSED") for k in info["FIBRE_USE"]]
            ra, dec = (np.asarray(info[k], float) if k in names else np.full(n, np.nan)
                       for k in ("TARGET_RA", "TARGET_DEC"))
            slit = np.asarray(info["SLIT_POS"], int) if "SLIT_POS" in names else None
            for hdu in hdul[1:]:
                color = hdu.name[len("SPECTRA_"):]
                if not hdu.name.startswith("SPECTRA_") or color.endswith("_NOSS") or f"IVAR_{color}" not in hdul:
                    continue
                h = hdu.header
                step = float(h.get("CDELT1", h.get("CD1_1", 1.0)))
                wave = float(h["CRVAL1"]) + (np.arange(hdu.data.shape[1]) + 1.0 - float(h.get("CRPIX1", 1.0))) * step
                flux, ivar = np.asarray(hdu.data, float), np.asarray(hdul[f"IVAR_{color}"].data, float)
                nosky = (np.asarray(hdul[f"SPECTRA_{color}_NOSS"].data, float)
                         if f"SPECTRA_{color}_NOSS" in hdul else None)
                valid = np.isfinite(ivar) & (ivar > 0) & np.isfinite(flux)
                for i in np.nonzero(valid.any(axis=1))[0]:
                    with np.errstate(divide="ignore", invalid="ignore"):
                        error = np.where(valid[i], 1.0 / np.sqrt(np.where(valid[i], ivar[i], 1.0)), np.nan)
                    out.append(dict(frame=frame, fiber=None if slit is None else int(slit[i]), type=kind[i],
                                    arm=f"{spec}_{color}" if spec else None,
                                    ra=float(ra[i]) if np.isfinite(ra[i]) else None,
                                    dec=float(dec[i]) if np.isfinite(dec[i]) else None, wave=wave,
                                    flux=np.where(valid[i], flux[i], np.nan), err=error,
                                    sky=None if nosky is None else np.where(valid[i], nosky[i] - flux[i], np.nan),
                                    unit=str(h.get("BUNIT", "")), density=False))
    return out


READERS = {"specforge": read_specforge, "l1": read_l1}


def _snr_per_angstrom(w, f, e):
    dw = np.abs(np.gradient(w))
    with np.errstate(invalid="ignore", divide="ignore"):
        return float(np.nanmedian(f / e / np.sqrt(dw)))


def compare_fiber(a, b, smooth_a=10.0):
    """Return the comparison values of one pair of spectra (two dicts as from a reader)."""
    w = np.asarray(a["wave"], float)
    fa, ea = np.asarray(a["flux"], float), np.asarray(a["err"], float)
    okb = np.isfinite(b["wave"])
    o = np.argsort(np.asarray(b["wave"])[okb])
    wb = np.asarray(b["wave"])[okb][o]
    valid_b = np.isfinite(b["flux"]) & np.isfinite(b["err"]) & (np.asarray(b["err"]) > 0)
    fb_raw = np.where(valid_b, b["flux"], np.nan)[okb][o]
    eb_raw = np.where(valid_b, b["err"], np.nan)[okb][o]
    if len(wb) < 2:
        return dict(frame=a["frame"], fiber=a["fiber"], type=a["type"], n=0,
                    valid_disagree=1., status="insufficient_overlap")
    if np.any(np.diff(wb) <= 0):
        raise ValueError("Reference wavelengths must be distinct.")
    same_grid = np.array_equal(w, np.asarray(b["wave"]), equal_nan=True)
    # Direct samples retain shared masked gaps. Interpolation would fill them.
    fb = np.asarray(b["flux"], float) if same_grid else np.interp(w, wb, fb_raw, left=np.nan, right=np.nan)
    eb = np.asarray(b["err"], float) if same_grid else np.interp(
        w, wb, eb_raw, left=np.nan, right=np.nan)
    va, vb = np.isfinite(fa) & np.isfinite(ea) & (ea > 0), np.isfinite(fb) & np.isfinite(eb) & (eb > 0)
    inside = np.isfinite(w) & (w > wb[0]) & (w < wb[-1]) if len(wb) else np.zeros(len(w), bool)
    both = va & vb & inside
    out = dict(frame=a["frame"], fiber=a["fiber"], type=a["type"], arm=a.get("arm"),
               n=int(both.sum()), status="measured" if both.sum() >= 200 else "insufficient_overlap",
               valid_disagree=float(np.mean((va ^ vb)[inside])) if inside.any() else 1.0)
    if both.sum() < 200:
        return out
    with np.errstate(invalid="ignore", divide="ignore"):
        bw, bf, be = (np.asarray(b[k], float)[okb][o] for k in ("wave", "flux", "err"))
        sel = (bw > w[both].min()) & (bw < w[both].max())
        out["snr_a"] = _snr_per_angstrom(w[both], fa[both], ea[both])
        snr_b = _snr_per_angstrom(w[both], fb[both], eb[both]) if same_grid else _snr_per_angstrom(
            bw[sel], bf[sel], be[sel])
        out["snr_ratio"] = snr_b / out["snr_a"] if out["snr_a"] > 0 else np.nan
        out["scale"] = float(np.median(fb[both]) / np.median(fa[both])) if np.median(fa[both]) > 0 else np.nan
        disp = np.median(np.abs(np.diff(w[both])))
        n = max(int(round(smooth_a / disp)) | 1, 5)
        ratio = fb[both] / fa[both]
        smooth = median_filter(ratio, n, mode="nearest")
        rel = ratio / smooth - 1
        expected = np.sqrt((ea[both] / fa[both]) ** 2 + (eb[both] / fb[both]) ** 2)
        good = np.isfinite(rel) & np.isfinite(expected) & (fa[both] > 3 * ea[both])
        if good.sum() > 100:
            out["ratio_rms"] = float(1.4826 * np.median(np.abs(rel[good])))
            out["ratio_rms_expected"] = float(np.median(expected[good]))
    if a["type"] == "OBJECT" and out.get("snr_a", 0) > 10:
        na, nb = continuum_normalize(np.where(both, fa, np.nan)), continuum_normalize(np.where(both, fb, np.nan))
        ok = np.isfinite(na) & np.isfinite(nb)
        if ok.sum() > 500:
            # Keep empty bands on the native grid with zero weight. Guard their
            # edges over the full velocity search so shifted template gaps cannot
            # enter a measured sample.
            positive_steps = np.abs(np.diff(w[np.isfinite(w)]))
            positive_steps = positive_steps[positive_steps > 0]
            margin = int(np.ceil(10. / C_KMS * np.nanmax(w) / np.min(positive_steps))) + 2
            clean = ~maximum_filter1d(~ok, size=2*margin+1, mode="constant", cval=True)
            # The step of the correlation is 1/40 of a pixel (0.02 km/s at least); a parabola gives its peak. A
            # step of 0.02 km/s for all spectra needs 0.7 s for one spectrum of 6000 pixels.
            pixel = C_KMS * np.median(np.abs(np.diff(w[ok]))) / np.median(w[ok])
            v = 0. if np.array_equal(na[ok], nb[ok]) else ccf_shift(
                w, np.where(ok, np.clip(nb, 0, 1.2), 1.),
                w, np.where(ok, np.clip(na, 0, 1.2), 1.),
                vmax=10.0, dv=max(0.02, pixel / 40.0), weights=clean.astype(float))[0]
            if np.isfinite(v):
                out["velocity_kms"] = float(v)
                out["velocity_px"] = float(v / pixel)
    if a.get("sky") is not None and b.get("sky") is not None:
        sb = np.asarray(b["sky"], float) if same_grid else np.interp(
            w, wb, np.asarray(b["sky"])[okb][o], left=np.nan, right=np.nan)
        d = np.abs(sb - np.asarray(a["sky"], float)) / ea
        d = d[both & np.isfinite(d)]
        if len(d):
            out["sky_diff_sigma"] = float(np.median(d))
    return out


def disagreements(row, tol=TOLERANCES, same_unit=True):
    """Return the list of the tolerances that one pair exceeds (the flux scale only if ``same_unit``)."""
    bad = []
    if row.get("status") == "insufficient_overlap":
        bad.append("insufficient overlap")
    if abs(row.get("velocity_kms", 0.0)) > tol["velocity_kms"]:
        bad.append("velocity")
    if same_unit and np.isfinite(row.get("scale", 1.0)) and abs(row.get("scale", 1.0) - 1) > tol["scale_dev"]:
        bad.append("flux scale")
    if row.get("ratio_rms", 0.0) > tol["structure_excess"] * row.get("ratio_rms_expected", np.inf):
        bad.append("flux structure")
    if np.isfinite(row.get("snr_ratio", 1.0)) and abs(row.get("snr_ratio", 1.0) - 1) > tol["snr_ratio_dev"]:
        bad.append("S/N")
    if row.get("valid_disagree", 0.0) > tol["valid_disagree"]:
        bad.append("valid pixels")
    return bad


def _span(s):
    """Smallest and largest wavelength of a spectrum; None with fewer than two values."""
    w = np.asarray(s["wave"], float)
    w = w[np.isfinite(w)]
    return (float(w.min()), float(w.max())) if len(w) >= 2 else None


def _overlap(a, b):
    """Fraction of the shorter wavelength interval shared by two spectra (their intervals of :func:`_span`)."""
    if a is None or b is None:
        return 0.
    span = min(a[1] - a[0], b[1] - b[0])
    return max(0., min(a[1], b[1]) - max(a[0], b[0])) / span if span > 0 else 0.


def _frame_index(spectra):
    """The spectra of one exposure for the match: their wavelength intervals, positions, and rows by fiber number.

    The match of a spectrum then needs the spectra with its fiber number,
    not all spectra of the exposure: an exposure of one spectrograph has
    2500 spectra, and a test of each pair needs 20 minutes.
    """
    by_fiber = {}
    for i, s in enumerate(spectra):
        by_fiber.setdefault(s["fiber"], []).append(i)
    ra, dec = (np.radians([np.nan if s.get(k) is None else s[k] for s in spectra]) for k in ("ra", "dec"))
    return dict(spectra=spectra, spans=[_span(s) for s in spectra], by_fiber=by_fiber, ra=ra, dec=dec)


def _near(index, rows, b):
    """The rows of ``rows`` whose position is within ``MATCH_ARCSEC`` of the spectrum ``b``."""
    rows = np.asarray(rows, int)
    if not len(rows) or b.get("ra") is None or b.get("dec") is None:
        return []
    ra, dec = np.radians([b["ra"], b["dec"]])
    with np.errstate(invalid="ignore"):
        h = np.sin((index["dec"][rows] - dec) / 2) ** 2 + np.cos(index["dec"][rows]) * np.cos(dec) * np.sin(
            (index["ra"][rows] - ra) / 2) ** 2
        sep = 2 * np.degrees(np.arcsin(np.sqrt(np.clip(h, 0, 1)))) * 3600.
        return [int(i) for i in rows[sep < MATCH_ARCSEC]]  # a spectrum without a position is not near


_AMBIGUOUS = object()  # several candidates at the position of one target


def _pick(b, index):
    """Match one exposure, arm and target; return None if there is no match.

    ``index`` is the :func:`_frame_index` of the exposure in the other
    reduction (None: the exposure is not there). A candidate has the arm of
    ``b`` (if both have an arm name) and wavelengths in common with it. Two
    candidates with the fiber number of ``b`` are an error. Without such a
    candidate, the position decides, for a spectrum without a fiber number
    on one side: several candidates within ``MATCH_ARCSEC`` (a close pair)
    return ``_AMBIGUOUS``, and that target stays unmatched.
    """
    if index is None:
        return None
    span = _span(b)

    def fits(i):
        a = index["spectra"][i]
        return (not a.get("arm") or not b.get("arm") or a["arm"] == b["arm"]) and _overlap(index["spans"][i], span) > 0

    same = [i for i in index["by_fiber"].get(b["fiber"], ()) if fits(i)] if b["fiber"] is not None else []
    if len(same) > 1:
        raise ValueError(f"Ambiguous comparison match: {b['frame']} fiber {b['fiber']}")
    if not same:
        rows = index["by_fiber"].get(None, ()) if b["fiber"] is not None else range(len(index["spectra"]))
        same = [i for i in _near(index, list(rows), b) if fits(i)]
        if len(same) > 1:
            return _AMBIGUOUS
    return index["spectra"][same[0]] if same else None


def _density(s, w0):
    """Flux, error and sky of spectrum ``s`` per Angstrom, interpolated onto the wavelengths ``w0``."""
    w = np.asarray(s["wave"], float)
    dw = np.abs(np.gradient(w))
    o = np.argsort(w)
    out = []
    for k in ("flux", "err", "sky"):
        if s.get(k) is None:
            out.append(None)
            continue
        v = np.asarray(s[k], float) / dw
        out.append(np.interp(w0, w[o], v[o], left=np.nan, right=np.nan))
    return out


def _sum(parts):
    """The sum of the spectra of several exposures of one target, on the grid of the first one (counts per pixel)."""
    if any(p.get("density", False) for p in parts):
        raise ValueError("Cannot combine calibrated flux densities without a weighting and shared-error model.")
    w0 = np.asarray(parts[0]["wave"], float)
    dw0 = np.abs(np.gradient(w0))
    d = [_density(p, w0) for p in parts]
    flux = np.sum([x[0] for x in d], axis=0) * dw0
    err = np.sqrt(np.sum([x[1] ** 2 for x in d], axis=0)) * dw0
    sky = np.sum([x[2] for x in d], axis=0) * dw0 if all(x[2] is not None for x in d) else None
    return dict(parts[0], frame="+".join(p["frame"] for p in parts), wave=w0, flux=flux, err=err, sky=sky)


def match(spectra_a, spectra_b, ambiguous=None, used=None):
    """Return the matched pairs ``[(a, b)]`` (see the module docstring); ``a`` is a sum if ``b`` is.

    A target of B with several candidates at its position is not matched; it
    is appended to the list ``ambiguous`` if one is given. The spectra of A
    in the pairs (the parts of a sum one by one) are appended to the list
    ``used`` if one is given.
    """
    by_frame = {}
    for s in spectra_a:
        by_frame.setdefault(s["frame"], []).append(s)
    index = {frame: _frame_index(group) for frame, group in by_frame.items()}
    pairs = []
    for b in spectra_b:
        parts = [_pick(b, index.get(fr)) for fr in (b.get("frames") or [b["frame"]])]
        if any(p is _AMBIGUOUS for p in parts):
            if ambiguous is not None:
                ambiguous.append(b)
        elif parts and all(p is not None for p in parts):
            pairs.append((parts[0] if len(parts) == 1 else _sum(parts), b))
            if used is not None:
                used.extend(parts)
    return pairs


def compare(dir_a, dir_b, reader_a=read_specforge, reader_b=read_specforge, out_json=None):
    """Compare two reductions; return ``(summary, rows)`` and write them to ``out_json`` if given."""
    sa, sb = reader_a(dir_a), reader_b(dir_b)
    ambiguous, used = [], []
    pairs = match(sa, sb, ambiguous, used)
    rows = []
    for a, b in pairs:
        row = compare_fiber(a, b)
        row["disagreements"] = disagreements(row, same_unit=a.get("unit") == b.get("unit"))
        rows.append(row)

    def med(k, kind=None):
        v = [r[k] for r in rows if k in r and np.isfinite(r[k]) and (kind is None or r["type"] == kind)]
        return (float(np.median(v)), float(1.4826 * np.median(np.abs(np.array(v) - np.median(v)))), len(v)) if v \
            else (np.nan, np.nan, 0)

    used_a = {id(a) for a in used}
    summary = dict(spectra_a=len(sa), spectra_b=len(sb), matched=len(rows),
                   unmatched_a=len(sa)-len(used_a), unmatched_b=len(sb)-len(pairs), ambiguous_b=len(ambiguous),
                   untested=sum(r["status"] != "measured" for r in rows),
                   frames=len({f for _, b in pairs for f in (b.get("frames") or [b["frame"]])}),
                   velocity_kms=med("velocity_kms", "OBJECT"), velocity_px=med("velocity_px", "OBJECT"),
                   scale=med("scale", "OBJECT"), snr_ratio=med("snr_ratio", "OBJECT"),
                   ratio_rms=med("ratio_rms", "OBJECT"), ratio_rms_expected=med("ratio_rms_expected", "OBJECT"),
                   sky_diff_sigma=med("sky_diff_sigma"),
                   disagreeing=sum(bool(r["disagreements"]) for r in rows),
                   by_reason={k: sum(k in r["disagreements"] for r in rows)
                              for k in ("velocity", "flux scale", "flux structure", "S/N",
                                        "valid pixels", "insufficient overlap")})
    if out_json is not None:
        json.dump(dict(summary=summary, tolerances=TOLERANCES, rows=rows), open(out_json, "w"), indent=1,
                  default=float)
    return summary, rows
