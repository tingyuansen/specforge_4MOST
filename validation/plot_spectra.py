"""Plot the normalized spectra of bright targets of reduced 4MOST products, one panel per arm.

Usage::

    python validation/plot_spectra.py PRODUCT [PRODUCT ...] --out spectra.png [--stars 3] [--names NAME ...]
        [--min-snr 30]

Each ``PRODUCT`` is one arm of one exposure (``<arm>_<frame>_fibers.fits``)
and gives one panel, in the order of the command line. Give the arms of one
exposure of one spectrograph to see the same stars in all panels.

The stars are the targets with ``QUALITY`` 0 and the highest median S/N per
pixel in the first product (``--stars``; at least ``--min-snr``), or the
targets ``--names``.

A product has the counts of a star over the fiber flat. It still has the
efficiency of the arm, which falls to zero within 150 A at a dichroic edge,
with ripples. A running continuum cannot follow such an edge. The lamp flat
has the same efficiency, so the script divides each spectrum by the edge
function of its fiber (:func:`edge_function`): the lamp spectrum of the fiber
(from ``calib/calib_<arm>.fits`` next to the product) over its plateau level,
from the end of the arm to the first pixel at the plateau, and 1 elsewhere.
Only an end that another arm of the spectrograph overlaps gets this
function: the lamp itself has broad features in the far red, and they must
not enter a spectrum. Then the script divides by the continuum (a running
90th percentile over 301 pixels, ``specforge.core.qc.continuum_normalize``)
and shifts the spectrum by 0.9 for each star below it: the brightest star
is at the top. A panel shows the pixels with an edge function above 0.25
and with an S/N of the stars above one quarter of its highest values. Dotted
lines mark known features (``specforge.ops.plotstyle.FEATURES``). The figure
uses the style of the package (``specforge.ops.plotstyle.STYLE``).
"""

import argparse
import re
import warnings
from pathlib import Path

import matplotlib
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from scipy.ndimage import median_filter

from specforge.core.qc import continuum_normalize
from specforge.core.spectrum import EchelleSpectrum
from specforge.fiber.pipeline import FiberCalibration
from specforge.instruments import get_instrument
from specforge.ops.plotstyle import COLORS, STYLE, label_features

OFFSET = 0.9
EDGE_MIN = 0.25  # a panel shows the pixels with an edge function above this value
PLATEAU = 0.9  # the plateau of the lamp spectrum of an arm: this fraction of its 95th percentile
PRODUCT = re.compile(r"^(?P<arm>[A-Z]+_(BLUE|GREEN|RED))_")


def dichroic_ends(arm_name, instrument="qmost"):
    """Return ``(low, high)``: True for an end of the arm that another arm of the same spectrograph overlaps."""
    arms = get_instrument(instrument).arms
    if arm_name not in arms:
        return False, False
    lo, hi = arms[arm_name].wave_range
    low = high = False
    for name, other in arms.items():
        if name == arm_name or name.split("_")[0] != arm_name.split("_")[0]:
            continue
        o_lo, o_hi = other.wave_range
        if o_lo < hi and o_hi > lo:  # the ranges overlap
            low |= o_lo + o_hi < lo + hi
            high |= o_lo + o_hi > lo + hi
    return low, high


def edge_function(lamp, low, high, smooth=51):
    """Return the efficiency of an arm at its dichroic edges relative to its plateau; 1 between the edges.

    ``lamp`` is the lamp spectrum of one fiber along the rows (the
    wavelength increases with the row). At an end with ``low`` or ``high``
    True, the function is the smoothed lamp spectrum over the plateau level
    (``PLATEAU`` times its 95th percentile), from the end of the arm to the
    first pixel that reaches the plateau. It is continuous there.
    """
    lamp = np.asarray(lamp, float)
    edge = np.ones(len(lamp))
    ok = np.isfinite(lamp)
    if ok.sum() < 3 * smooth or not (low or high):
        return edge
    level = median_filter(np.where(ok, lamp, 0.0), smooth, mode="nearest")
    plateau = PLATEAU * np.percentile(level[ok], 95)
    above = np.nonzero(level >= plateau)[0]
    if not len(above) or plateau <= 0:
        return edge
    if low:
        edge[:above[0]] = level[:above[0]] / plateau
    if high:
        edge[above[-1] + 1:] = level[above[-1] + 1:] / plateau
    return np.clip(edge, 1e-4, None)


def lamp_spectra(path, slit_positions):
    """Return the lamp spectrum at the pixels of each fiber of a product (nfiber, ny), or None without calibration.

    The calibration file of the arm is ``calib/calib_<arm>.fits`` in the
    directory of the product. The lamp flat of a fiber over its response is
    the lamp spectrum times the efficiency of the arm, in the counts of a
    typical fiber, at the wavelengths of the fiber.
    """
    m = PRODUCT.match(Path(path).name)
    calib = Path(path).parent / "calib" / f"calib_{m['arm']}.fits" if m else None
    if calib is None or not calib.exists():
        return None
    cal = FiberCalibration.load(calib)
    with np.errstate(invalid="ignore", divide="ignore"):
        lamp = cal.flat_flux / cal.response
    rows = {int(p): i for i, p in enumerate(cal.fps)}
    out = np.full((len(slit_positions), lamp.shape[1]), np.nan)
    for k, p in enumerate(slit_positions):
        if int(p) in rows:
            out[k] = lamp[rows[int(p)]]
    return out


def bright_targets(sp, n, min_snr):
    """Names of the ``n`` targets with ``QUALITY`` 0 and the highest median S/N (at least ``min_snr``)."""
    t = sp.order_table
    good = np.asarray(t["type"]).astype(str) == "OBJECT"
    if "quality" in t:
        good &= np.asarray(t["quality"]) == 0
    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        snr = np.nan_to_num(np.nanmedian(sp.flux / sp.err, axis=1))
    order = [k for k in np.argsort(-snr) if good[k] and snr[k] >= min_snr]
    names, seen = [], set()
    for k in order:
        name = str(t["name"][k]).strip()
        if name and name not in seen:
            names.append(name)
            seen.add(name)
        if len(names) == n:
            break
    return names


def good_range(wave, flux, err, fraction=0.25, smooth=201):
    """Wavelength range in which the smoothed S/N of a spectrum is above ``fraction`` of its 95th percentile."""
    ok = np.isfinite(wave) & np.isfinite(flux) & np.isfinite(err) & (err > 0)
    if ok.sum() < 3 * smooth:
        return None
    snr = median_filter(np.where(ok, flux / np.where(ok, err, 1.0), 0.0), smooth, mode="nearest")
    keep = ok & (snr > fraction * np.percentile(snr[ok], 95))
    if keep.sum() < smooth:
        return None
    return float(wave[keep].min()), float(wave[keep].max())


def panel(ax, sp, names, lamp=None, ends=(False, False), features=True):
    """Draw the normalized spectra of the targets ``names`` of one product; returns the wavelength range.

    ``lamp`` is the result of :func:`lamp_spectra` for the product, or None,
    and ``ends`` the result of :func:`dichroic_ends` for its arm.
    """
    t = sp.order_table
    table_names = np.array([str(x).strip() for x in t["name"]])
    spectra, ranges = [], []
    for name in names:
        k = np.nonzero(table_names == name)[0]
        if not len(k):
            continue
        k = int(k[0])
        flux, wave = sp.flux[k], sp.wave[k]
        r = good_range(wave, flux, sp.err[k])
        if r is None:
            continue
        if lamp is not None and np.isfinite(lamp[k]).sum() > 1000:
            edge = edge_function(lamp[k], *ends)
            flux = flux / edge
            shown = wave[np.isfinite(wave) & (edge > EDGE_MIN)]
            r = (max(r[0], float(shown.min())), min(r[1], float(shown.max())))
        with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            inside = np.isfinite(wave) & (wave >= r[0]) & (wave <= r[1])
            norm = np.full(len(flux), np.nan)
            norm[inside] = continuum_normalize(flux[inside])
        spectra.append((wave, norm))
        ranges.append(r)
    if not spectra:
        return None
    lo, hi = max(r[0] for r in ranges), min(r[1] for r in ranges)
    for i, (wave, norm) in enumerate(spectra):
        sel = np.isfinite(wave) & (wave >= lo) & (wave <= hi)
        ax.plot(wave[sel], norm[sel] + OFFSET * (len(spectra) - 1 - i), color=COLORS[i % len(COLORS)])
    ax.set_xlim(lo, hi)
    ax.set_ylim(-0.12, OFFSET * (len(spectra) - 1) + 1.42)
    ax.set_ylabel("flux + offset")
    if features:
        label_features(ax, (lo, hi))
    return lo, hi


def figure(products, names=None, stars=3, min_snr=30.0, lamps=None, ends=None):
    """Return the figure with one panel per product (a list of :class:`EchelleSpectrum`).

    ``lamps`` holds the lamp spectra of each product (:func:`lamp_spectra`)
    and ``ends`` its dichroic ends (:func:`dichroic_ends`), or None.
    """
    lamps = lamps or [None] * len(products)
    ends = ends or [(False, False)] * len(products)
    if not names:
        names = bright_targets(products[0], stars, min_snr)
    if not names:
        raise SystemExit(f"no target with QUALITY 0 and S/N above {min_snr:g} in the first product")
    with matplotlib.rc_context(STYLE):
        fig = Figure(figsize=(14, 3.5 * len(products) + 0.6))
        FigureCanvasAgg(fig)
        axes = fig.subplots(len(products), 1, squeeze=False)[:, 0]
        for ax, sp, lamp, end in zip(axes, products, lamps, ends):
            if panel(ax, sp, names, lamp, end) is None:
                ax.text(0.5, 0.5, "no spectrum", transform=ax.transAxes, ha="center")
        axes[-1].set_xlabel("vacuum wavelength [Å]")
        fig.tight_layout(h_pad=0.6)
    return fig, names


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("products", nargs="+")
    parser.add_argument("--out", required=True)
    parser.add_argument("--stars", type=int, default=3)
    parser.add_argument("--names", nargs="*", default=None)
    parser.add_argument("--min-snr", type=float, default=30.0)
    a = parser.parse_args()
    products = [EchelleSpectrum.read(p) for p in a.products]
    lamps = [lamp_spectra(p, sp.orders) for p, sp in zip(a.products, products)]
    ends = [dichroic_ends(m["arm"]) if (m := PRODUCT.match(Path(p).name)) else (False, False) for p in a.products]
    fig, names = figure(products, a.names, a.stars, a.min_snr, lamps, ends)
    fig.savefig(a.out, dpi=STYLE["savefig.dpi"])
    print(f"{a.out}: {', '.join(names)}")


if __name__ == "__main__":
    main()
