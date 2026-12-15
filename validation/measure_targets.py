"""Measure the targets of ``README.md`` that the products of a reduction give directly.

Usage::

    python validation/measure_targets.py REDUCED_DIR [REDUCED_DIR ...] --out targets.json

Each ``REDUCED_DIR`` holds the native products of one night
(``<arm>_<frame>_fibers.fits``). The script reads every single-exposure
product and reports, per arm:

* **Sky residuals**: the leave-one-out chi^2 of the sky fibers, without and
  with the cross-validated model error (header ``SF SKY_CHI2``,
  ``SF SKY_CHI2_CV``).
* **Wavelength zero point**: the sky-line zero point of each exposure and the
  comb drift of its calibration fibers (km/s), their difference, and the
  scatter of the sky-line shifts of the single sky fibers (pixels).
* **Valid spectra**: target fibers of the observation plan without a fatal
  flag (``specforge.fiber.pipeline.FATAL``), and those with ``QUALITY`` 0
  (no warning either), as fractions of all planned target fibers, and the
  number of fibers with each flag.
* **S/N**: the median S/N per pixel of the targets.
* **Error model**: for two consecutive exposures of one field, the difference
  of the two spectra of a target (matched by name; the fiber can differ),
  divided by the combined reported error. The second spectrum is
  interpolated linearly to the wavelengths of the first, and its variance is
  the variance of that interpolation. A running median of the flux ratio
  (201 pixels) removes changes of throughput and seeing first. The value of
  a fiber pair is the robust standard deviation over its pixels. The target
  is a robust standard deviation of 0.8 to 1.25.
* **Zero point along the slit**: a parabola through the sky-line shifts of
  the sky fibers against their slit position gives the difference between
  the two slit ends and between the center and the ends (pixels).

The values are distributions over the exposures (or fiber pairs): median,
the 16th and 84th percentiles, and the smallest and largest value. The
script does not measure radial velocities or the flux calibration.
"""

import argparse
import json
import re
import warnings
from pathlib import Path

import numpy as np
from scipy.ndimage import median_filter

from specforge.core.spectrum import EchelleSpectrum
from specforge.fiber.pipeline import FATAL, QUALITY

PRODUCT = re.compile(r"^(?P<arm>[A-Z]+_(BLUE|GREEN|RED))_(?P<frame>\w+)_fibers\.fits$")
SNR_BINS = ((3, 10), (10, 30), (30, 100), (100, np.inf))


def spread(values):
    """Median, 16th and 84th percentile and number of the finite values."""
    v = np.asarray([x for x in values if x is not None and np.isfinite(x)], float)
    if not len(v):
        return dict(n=0)
    lo, med, hi = np.percentile(v, [16, 50, 84])
    return dict(n=int(len(v)), median=round(float(med), 4), p16=round(float(lo), 4), p84=round(float(hi), 4),
                min=round(float(v.min()), 4), max=round(float(v.max()), 4))


def interpolate(x, xp, fp, ep):
    """Linear interpolation of ``fp`` (errors ``ep``) at ``x``; returns the values and their errors (NaN outside)."""
    j = np.clip(np.searchsorted(xp, x) - 1, 0, len(xp) - 2)
    with np.errstate(invalid="ignore", divide="ignore"):
        f = (x - xp[j]) / (xp[j + 1] - xp[j])
    inside = (f >= 0) & (f <= 1)
    value = np.where(inside, (1 - f) * fp[j] + f * fp[j + 1], np.nan)
    error = np.where(inside, np.sqrt(((1 - f) * ep[j]) ** 2 + (f * ep[j + 1]) ** 2), np.nan)
    return value, error


def slit_trend(position, shift):
    """Parabola of the sky-line shifts along the slit: (end minus end, center minus mean of the ends), or Nones."""
    ok = np.isfinite(position) & np.isfinite(shift)
    if ok.sum() < 20 or np.ptp(position[ok]) <= 0:
        return None, None
    x = 2.0 * (position[ok] - position[ok].min()) / np.ptp(position[ok]) - 1.0  # -1 to 1 along the slit
    y = shift[ok]
    keep = np.abs(y - np.median(y)) < 5 * max(robust_sigma(y) if len(y) > 50 else np.std(y), 1e-6)
    c2, c1, _ = np.polyfit(x[keep], y[keep], 2)
    return float(2 * c1), float(-c2)


def robust_sigma(x):
    x = x[np.isfinite(x)]
    return 1.4826 * float(np.median(np.abs(x - np.median(x)))) if len(x) > 50 else np.nan


def pair_sigmas(a, b, smooth=201):
    """Robust sigma of the normalized difference of every target that two exposures share.

    A target is matched by its name; its fiber can differ between the two
    exposures. Returns a list of ``(median S/N of the fainter spectrum, sigma)``.
    """
    def targets(sp):
        t = sp.order_table
        ok = np.asarray(t["type"]).astype(str) == "OBJECT"
        if "quality" in t:
            ok &= np.asarray(t["quality"]) == 0
        names = np.char.strip(np.asarray(t["name"]).astype(str))
        return {n: k for k, (n, good) in enumerate(zip(names, ok)) if good and n}

    ta, tb = targets(a), targets(b)
    out = []
    for name in sorted(set(ta) & set(tb)):
        ka, kb = ta[name], tb[name]
        fa, ea = a.flux[ka], a.err[ka]
        # The second spectrum on the wavelengths of the first (the two fibers have different wavelength scales).
        wb = b.wave[kb]
        fin = np.isfinite(wb) & np.isfinite(b.flux[kb]) & np.isfinite(b.err[kb]) & (b.err[kb] > 0)
        if fin.sum() < 5 * smooth or not np.isfinite(a.wave[ka]).all():
            continue
        order = np.argsort(wb[fin])
        fb, eb = interpolate(a.wave[ka], wb[fin][order], b.flux[kb][fin][order], b.err[kb][fin][order])
        ok = np.isfinite(fa) & np.isfinite(fb) & np.isfinite(ea) & np.isfinite(eb) & (ea > 0) & (eb > 0)
        if ok.sum() < 5 * smooth:
            continue
        snr = min(np.median(fa[ok] / ea[ok]), np.median(fb[ok] / eb[ok]))
        if snr < SNR_BINS[0][0]:
            continue
        # Scale of exposure b to exposure a: a running median of both spectra (a ratio of medians is stable at low S/N).
        ma = median_filter(np.where(ok, fa, np.nanmedian(fa[ok])), smooth, mode="nearest")
        mb = median_filter(np.where(ok, fb, np.nanmedian(fb[ok])), smooth, mode="nearest")
        with np.errstate(invalid="ignore", divide="ignore"):
            scale = np.where(mb > 0, ma / mb, np.nan)
            z = (fa - scale * fb) / np.sqrt(ea**2 + (scale * eb) ** 2)
        out.append((float(snr), robust_sigma(z[ok][100:-100])))
    return out


def measure(directories):
    by_arm = {}
    for d in directories:
        for path in sorted(Path(d).glob("*_fibers.fits")):
            m = PRODUCT.match(path.name)
            if m and "_stack_" not in path.name:
                by_arm.setdefault(m["arm"], []).append(path)
    report = {}
    for arm, paths in sorted(by_arm.items()):
        rows, pairs, previous = [], [], None
        for path in paths:
            sp = EchelleSpectrum.read(path)
            h, t = sp.header, sp.order_table
            kind = np.asarray(t["type"]).astype(str)
            disp = float(np.nanmedian(np.abs(np.diff(sp.wave, axis=1))))
            with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                snr = np.nanmedian(sp.flux / sp.err, axis=1)
            sky = kind == "SKY"
            shift = np.asarray(t["sky_shift"], float)[sky] / disp
            slope, curve = slit_trend(np.asarray(sp.orders, float)[sky], shift)
            # After the correction of each fiber: the measured shift minus the applied one (with the noise of the
            # measurement of this exposure, so an upper limit of the error that stays).
            resid = (shift - np.asarray(t["sky_shift_applied"], float)[sky] / disp
                     if "sky_shift_applied" in t else None)
            get = lambda key: h.get(f"HIERARCH SF {key}", h.get(f"SF {key}"))  # noqa: E731
            zero, comb = get("SKY_ZERO_KMS"), get("SIMCAL_DRIFT_KMS")
            low, high = get("SIMCAL_DRIFT_LOW_KMS"), get("SIMCAL_DRIFT_HIGH_KMS")
            n_obj, valid = get("N_OBJECT"), get("VALID_OBJECT")
            flags = {}
            if "quality" in t and "assigned" in t:
                planned = np.asarray(t["assigned"]).astype(str) == "OBJECT"
                quality = np.asarray(t["quality"]).astype(int)[planned]
                flags = {name.lower(): int(np.sum(quality & bit != 0)) for name, bit in QUALITY.items()}
                on_target = quality & QUALITY["OFF_TARGET"] == 0
                flags["valid_fraction_on_target"] = (float(np.mean(quality[on_target] & FATAL == 0))
                                                     if on_target.any() else None)
                flags["valid_fraction"] = float(np.mean(quality & FATAL == 0)) if len(quality) else None
                flags["clean_fraction"] = float(np.mean(quality == 0)) if len(quality) else None
            rows.append(dict(
                frame=path.name, exptime=float(h.get("EXPTIME", np.nan)), sky_chi2=get("SKY_CHI2"),
                sky_chi2_cv=get("SKY_CHI2_CV"), n_sky=get("N_SKY"), sky_zero_kms=zero,
                sky_zero_err_kms=get("SKY_ZERO_ERR_KMS"),
                comb_drift_kms=comb, comb_drift_err_kms=get("SIMCAL_DRIFT_ERR_KMS"),
                sky_minus_comb_kms=None if zero is None or comb is None else float(zero) - float(comb),
                comb_high_minus_low_kms=None if low is None or high is None else float(high) - float(low),
                drift_source=get("DRIFT_SOURCE"), drift_applied_kms=get("DRIFT_APPLIED_KMS"),
                drift_applied_err_kms=get("DRIFT_APPLIED_ERR_KMS"), lamp_sky_offset_kms=get("LAMP_SKY_OFFSET_KMS"),
                sky_line_err=get("SKY_LINE_ERR"), sky_cont_err=get("SKY_CONT_ERR"), sky_add_err=get("SKY_ADD_ERR"),
                noise_floor=get("NOISE_FLOOR"),
                saturated_rows=get("SATURATED_ROWS"), km_s_per_px=299792.458 * disp / float(np.nanmedian(sp.wave)),
                sky_shift_tau_px=get("SKY_SHIFT_TAU_PX"),
                sky_shift_rms_px=robust_sigma(shift) if np.isfinite(shift).sum() > 10 else None,
                sky_shift_end_to_end_px=slope, sky_shift_center_px=curve,
                sky_shift_resid_px=(robust_sigma(resid) if resid is not None and np.isfinite(resid).sum() > 10
                                    else None),
                sky_shift_err_px=(float(np.nanmedian(np.asarray(t["sky_shift_err"], float)[sky])) / disp
                                  if np.isfinite(shift).sum() > 10 else None),
                sky_scale_partners=get("SKY_SCALE_PARTNERS"), sky_gradient=get("SKY_GRADIENT"),
                sky_gradient_applied=get("SKY_GRADIENT_APPLIED"),
                sky_width_tau_px2=get("SKY_WIDTH_TAU_PX2"), sky_scale_tau=get("SKY_SCALE_TAU"),
                **dict(dict(valid_fraction=None if not n_obj else float(valid) / float(n_obj)), **flags),
                n_object=n_obj,
                snr_median_targets=float(np.nanmedian(snr[kind == "OBJECT"])), crosstalk=get("CROSSTALK_APPLIED"),
                halo_near=get("HALO_NEAR"),
                trace_shift_px=get("TRACE_SHIFT_PX")))
            key = (path.parent.name, str(h.get("OBJECT", "")))  # the night and the field
            if previous is not None and previous[0] == key:
                pairs += pair_sigmas(previous[1], sp)
            previous = (key, sp)
        pair = np.array(pairs) if pairs else np.zeros((0, 2))
        summary = {k: spread([r.get(k) for r in rows]) for k in (
            "sky_chi2", "sky_chi2_cv", "sky_line_err", "sky_cont_err", "sky_add_err", "sky_zero_kms",
            "sky_zero_err_kms",
            "comb_drift_kms", "comb_drift_err_kms", "sky_minus_comb_kms", "comb_high_minus_low_kms",
            "drift_applied_kms", "drift_applied_err_kms", "lamp_sky_offset_kms", "km_s_per_px", "sky_shift_tau_px",
            "sky_shift_rms_px", "sky_shift_end_to_end_px", "sky_shift_center_px", "sky_width_tau_px2", "sky_scale_tau",
            "sky_shift_resid_px", "sky_shift_err_px", "sky_scale_partners", "sky_gradient",
            "valid_fraction", "clean_fraction", "valid_fraction_on_target", "n_object",
            *(name.lower() for name in QUALITY),
            "snr_median_targets", "crosstalk", "halo_near", "noise_floor",
            "trace_shift_px")}
        for key in ("valid_fraction", "clean_fraction", "valid_fraction_on_target"):
            values = [r.get(key) for r in rows if r.get(key) is not None]
            summary[f"{key}_above_0.97"] = float(np.mean([v > 0.97 for v in values])) if values else None
        summary["exposures"] = len(rows)
        applied = [r["sky_gradient_applied"] for r in rows if r.get("sky_gradient_applied") is not None]
        summary["sky_gradient_applied_fraction"] = float(np.mean(applied)) if applied else None
        for key in ("sky_chi2", "sky_chi2_cv"):
            values = [r[key] for r in rows if r[key] is not None and np.isfinite(r[key])]
            summary[f"{key}_in_0.8_1.2"] = float(np.mean([0.8 <= v <= 1.2 for v in values])) if values else None
        summary["drift_sources"] = {str(k): int(n) for k, n in
                                    zip(*np.unique([str(r["drift_source"]) for r in rows], return_counts=True))}
        summary["error_model_flux"] = {f"snr_{lo:g}_{hi:g}": spread(pair[(pair[:, 0] >= lo) & (pair[:, 0] < hi), 1])
                                       for lo, hi in SNR_BINS}
        summary["error_model_flux"]["all"] = spread(pair[:, 1])
        report[arm] = dict(summary=summary, exposures=rows)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("directories", nargs="+")
    parser.add_argument("--out", required=True)
    a = parser.parse_args()
    report = measure(a.directories)
    Path(a.out).write_text(json.dumps(report, indent=1, default=float))
    for arm, r in report.items():
        s = r["summary"]
        print(f"== {arm}: {s['exposures']} exposures")
        for k, v in s.items():
            if k != "exposures":
                print(f"   {k}: {json.dumps(v)}")


if __name__ == "__main__":
    main()
