"""Test the fiber flat of a night on its twilight frames: all fibers see the same spectrum of the sky.

Usage::

    python validation/check_twilight_flat.py RAW_DIR CALIB_DIR SPECTROGRAPH [--out twilight.npz]

``RAW_DIR`` holds the raw frames of one night with twilight frames
(``FLAT,SKY``), ``CALIB_DIR`` the calibration files of that night
(``calib_<arm>.fits`` of ``specforge reduce-fiber``) and ``SPECTROGRAPH`` is
``LRA``, ``LRB`` or ``HR``.

The twilight sky is the same in all fibers of a field, apart from a gradient
of a few percent. The script extracts each twilight frame with the pipeline
(``fiber.pipeline.extract_exposure``), divides by the fiber flat, and takes
the mean flux of each fiber in samples of 40 A. The logarithm of the ratio
of a fiber to the median of the science fibers at the same wavelength is its
residual. A frame with more than 5% of its pixels without a value
(saturation) is not used. The median over the frames gives one residual per
fiber and sample.

Output, for the fiber flat of the calibration file and for a flat that is
normalized at each detector row (the first method of this package):

* the scatter over the fibers at each sample, after the gray term of each
  fiber (the median of its residuals in the inner half of the arm): an
  error of the flat that changes along the arm;
* the gray term of the fibers (the throughput for the twilight sky against
  the lamp flat), its difference between the arms of one fiber, and the
  color term of a fiber over 4000 to 9000 A (the slope of its residuals of
  the three arms against the wavelength, times 5000 A).

These values do not use science frames, sky lines or reference catalogs.
"""

import argparse
import warnings

import numpy as np

from specforge.core.obslog import scan
from specforge.fiber.pipeline import FiberCalibration, extract_exposure
from specforge.instruments import TWILIGHT

SAMPLING = np.arange(3800.0, 9400.0 + 1e-6, 40.0)
COLORS = ("BLUE", "GREEN", "RED")
MAX_LOST = 0.05  # largest fraction of pixels without a value in a twilight frame
MIN_COUNTS = 300.0  # smallest median counts per pixel (electrons)


def robust_sigma(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return float(1.4826 * np.median(np.abs(x - np.median(x)))) if len(x) > 4 else np.nan


def binned(wave, flux, sampling=SAMPLING):
    """Mean flux of each fiber in each sample (NaN for a sample that the fiber does not cover completely)."""
    step = sampling[1] - sampling[0]
    out = np.full((len(wave), len(sampling)), np.nan)
    for k in range(len(wave)):
        ok = np.isfinite(wave[k]) & np.isfinite(flux[k])
        if ok.sum() < 100:
            continue
        j = np.round((wave[k][ok] - sampling[0]) / step).astype(int)
        good = (j >= 0) & (j < len(sampling))
        n = np.bincount(j[good], minlength=len(sampling))
        s = np.bincount(j[good], weights=flux[k][ok][good], minlength=len(sampling))
        full = n >= 0.9 * np.max(n)
        out[k, full] = s[full] / n[full]
    return out


def row_response(cal):
    """The fiber flat normalized at each detector row: the lamp flat over the median of the fibers at that row."""
    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return cal.flat_flux / np.nanmedian(cal.flat_flux, axis=0)[None, :]


def fiber_terms(residuals, sampling=SAMPLING, test_range=(4000.0, 9000.0)):
    """Gray and color term of each fiber from its residuals in the arms: ``(gray, color)``.

    ``residuals`` is a list of arrays (fibers x samples), one per arm. The
    gray term is the median over all samples of the test range and the color
    term the slope against ``(wavelength - 6500) / 5000``.
    """
    stack = np.array(residuals)
    x = (sampling - np.mean(test_range)) / (test_range[1] - test_range[0])
    test = (sampling >= test_range[0]) & (sampling <= test_range[1])
    gray, color = np.full(stack.shape[1], np.nan), np.full(stack.shape[1], np.nan)
    for k in range(stack.shape[1]):
        ok = test[None, :] & np.isfinite(stack[:, k])
        if ok.sum() > 40:
            xs, ys = np.broadcast_to(x, ok.shape)[ok], stack[:, k][ok]
            gray[k] = np.median(ys)
            color[k] = np.polyfit(xs, ys - gray[k], 1)[0]
    return gray, color


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("raw_dir")
    parser.add_argument("calib_dir")
    parser.add_argument("spectrograph")
    parser.add_argument("--out", default=None)
    a = parser.parse_args()
    frames = scan(a.raw_dir, "qmost")
    result, fps = {}, None
    for color in COLORS:
        arm = f"{a.spectrograph}_{color}"
        cal = FiberCalibration.load(f"{a.calib_dir}/calib_{arm}.fits")
        fps = cal.fps
        science = (cal.fps > 6) & (cal.fps < 819)
        flats = {"calibration file": cal.response, "normalized at each row": row_response(cal)}
        residuals = {label: [] for label in flats}
        for frame in (f for f in frames if f.kind == TWILIGHT and f.arm == arm):
            ex = extract_exposure(frame, cal, "qmost")
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                level = float(np.nanmedian(ex.flux * cal.response))
            lost = float(np.mean(~np.isfinite(ex.flux)))
            used = lost <= MAX_LOST and level >= MIN_COUNTS
            print(f"{arm} {frame.name}: {frame.exptime:.1f} s, median {level:.0f} e- per pixel, "
                  f"{100 * lost:.1f}% of the pixels without a value{'' if used else ' (not used)'}", flush=True)
            if not used:
                continue
            for label, response in flats.items():
                with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    b = binned(ex.wave, ex.flux * cal.response / response)
                    residuals[label].append(np.log(b / np.nanmedian(b[science], axis=0)[None, :]))
        if not residuals["calibration file"]:
            print(f"{arm}: no usable twilight frame")
            continue
        print(f"{arm}: {len(residuals['calibration file'])} frames. Scatter of the fibers at each sample after the "
              f"gray term (flat normalized at each row -> flat of the calibration file):")
        for label in flats:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                result[f"{color} {label}"] = np.nanmedian(np.array(residuals[label]), axis=0)
        new, old = (result[f"{color} {label}"][science] for label in flats)
        cols = np.nonzero(np.isfinite(new).sum(axis=0) > 0.3 * science.sum())[0]
        inner = cols[len(cols) // 4: 3 * len(cols) // 4]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            g_new, g_old = (np.nanmedian(r[:, inner], axis=1) for r in (new, old))
        print("   " + "; ".join(f"{SAMPLING[j]:.0f} A: {robust_sigma(old[:, j] - g_old):.4f} -> "
                                f"{robust_sigma(new[:, j] - g_new):.4f}" for j in cols[::2]))
        result[f"{color} gray"] = np.full(len(fps), np.nan)
        result[f"{color} gray"][science] = g_new
    if all(f"{c} calibration file" in result for c in COLORS):
        science = (fps > 6) & (fps < 819)
        for label in ("calibration file", "normalized at each row"):
            gray, color = fiber_terms([result[f"{c} {label}"] for c in COLORS])
            print(f"{a.spectrograph}, flat {label}: gray term of the fibers {robust_sigma(gray[science]):.4f} "
                  f"(robust rms; standard deviation {np.nanstd(gray[science]):.4f}); color term over 4000 to 9000 A "
                  f"{robust_sigma(color[science]):.4f}")
        blue, green, red = (result[f"{c} gray"][science] for c in COLORS)
        print(f"{a.spectrograph}: gray term of one fiber, difference between the arms (robust rms): blue minus "
              f"green {robust_sigma(blue - green):.4f}, red minus green {robust_sigma(red - green):.4f}")
    if a.out:
        np.savez(a.out, sampling=SAMPLING, fps=fps, **{k.replace(" ", "_"): v for k, v in result.items()})


if __name__ == "__main__":
    main()
