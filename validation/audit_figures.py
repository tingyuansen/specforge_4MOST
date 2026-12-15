"""Annotated figures of 4MOST raw frames for the raw-data audit (``docs/validation_4most.md``).

Usage::

    python validation/audit_figures.py RAW_DIR CALIB_DIR OUT_DIR [--spectrograph LRA]

``RAW_DIR`` holds the raw frames of one night and ``CALIB_DIR`` the
calibration files of a reduction of that night (``calib_<arm>.fits``). The
script writes two figures:

* ``audit_frames_<spectrograph>.png``: the green arm of a science frame with
  its amplifiers and directions, and cut-outs at the native pixel scale: the
  calibration fibers and the first slitlet, a slitlet gap with the traces,
  the brightest star and its neighbors, the comb frame at a slitlet
  boundary, and the arc-lamp frame of the calibration fibers.
* ``audit_arms_<spectrograph>.png``: the lamp-flat and science-sky spectra
  of the three arms against wavelength, with the arm overlaps.

The figures show processed images (bias subtracted, in electrons, with the
dispersion along the rows as in the pipeline).
"""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from specforge.core.detector import preprocess
from specforge.core.obslog import scan
from specforge.fiber.pipeline import FiberCalibration
from specforge.instruments import ARC, SCIENCE, SIMARC, TRACEFLAT, get_instrument


def image(inst, frame):
    """The processed image of a frame, in electrons, [spectral row, spatial column]."""
    raw, header = inst.read_raw(frame.path)
    return preprocess(raw, inst.arm(header).detector).data


def show(ax, data, rows, cols, title, lo=1.0, hi=99.5, log=True):
    """Show a cut-out with the slit along the horizontal axis and the dispersion along the vertical axis."""
    cut = data[rows[0]:rows[1], cols[0]:cols[1]]
    v0, v1 = np.percentile(cut, [lo, hi])
    scaled = np.arcsinh((cut - v0) / max(0.02 * (v1 - v0), 1.0)) if log else cut
    ax.imshow(scaled, origin="lower", cmap="gray", aspect="auto", interpolation="nearest",
              extent=(cols[0], cols[1], rows[0], rows[1]))
    ax.set_title(title, fontsize=9)
    ax.set_xlabel("slit direction (pixel)", fontsize=8)
    ax.set_ylabel("dispersion direction (pixel)", fontsize=8)
    ax.tick_params(labelsize=7)


def frames_figure(inst, frames, spec, calib_dir, out):
    arm = f"{spec}_GREEN"
    cal = FiberCalibration.load(Path(calib_dir) / f"calib_{arm}.fits")
    pick = {kind: [f for f in frames if f.arm == arm and f.kind == kind] for kind in (SCIENCE, ARC, SIMARC, TRACEFLAT)}
    sci = max(pick[SCIENCE], key=lambda f: f.exptime)
    data = image(inst, sci)
    ny, nx = data.shape
    mid = ny // 2
    centers = cal.traces.centers(np.array([mid]))[:, 0]
    order = np.argsort(centers)
    fps = cal.fps[order]
    centers = centers[order]
    fig = Figure(figsize=(15, 10))
    FigureCanvasAgg(fig)
    ax = fig.subplots(2, 3)
    # A: the whole frame, binned by 8.
    small = data[:ny // 8 * 8, :nx // 8 * 8].reshape(ny // 8, 8, nx // 8, 8).mean(axis=(1, 3))
    v0, v1 = np.percentile(small, [5, 99.7])
    ax[0, 0].imshow(np.arcsinh((small - v0) / max(0.02 * (v1 - v0), 1.0)), origin="lower", cmap="gray", aspect="auto",
                    extent=(0, nx, 0, ny))
    ax[0, 0].axhline(mid, color="tab:orange", lw=0.6)
    ax[0, 0].axvline(nx // 2, color="tab:orange", lw=0.6)
    ax[0, 0].text(0.02, 0.97, "four amplifiers (orange lines)", transform=ax[0, 0].transAxes, color="tab:orange",
                  va="top", fontsize=8)
    wave = cal.wave[order[len(order) // 2]]
    ax[0, 0].annotate(f"{wave[-1]:.0f} A", (nx * 0.5, ny * 0.93), color="cyan", fontsize=8, ha="center")
    ax[0, 0].annotate(f"{wave[0]:.0f} A", (nx * 0.5, ny * 0.03), color="cyan", fontsize=8, ha="center")
    for x, label in ((centers[2], "calibration\nfibers 1-6"), (centers[-3], "calibration\nfibers 819-824")):
        ax[0, 0].annotate(label, (x, ny * 0.5), color="yellow", fontsize=7, ha="center")
    ax[0, 0].set_title(f"A. {arm}, science frame {sci.name} ({sci.exptime:.0f} s), binned 8 x 8", fontsize=9)
    ax[0, 0].set_xlabel("slit direction (pixel): slit position increases", fontsize=8)
    ax[0, 0].set_ylabel("dispersion direction (pixel): wavelength increases", fontsize=8)
    ax[0, 0].tick_params(labelsize=7)
    # B: calibration fibers and the first slitlet.
    c0 = int(centers[0]) - 12
    show(ax[0, 1], data, (mid - 60, mid + 60), (c0, c0 + 130),
         "B. Calibration fibers (comb lines) and the first science slitlet")
    for x, p in zip(centers[:12], fps[:12]):
        ax[0, 1].text(x, mid + 62, str(p), color="tab:red" if p <= 6 else "tab:blue", fontsize=6, ha="center")
    # C: a slitlet gap with the traces of the calibration.
    gaps = np.nonzero(np.diff(centers) > 15)[0]
    g = gaps[len(gaps) // 2]
    cols = (int(centers[g]) - 40, int(centers[g + 1]) + 40)
    rows = (mid - 60, mid + 60)
    show(ax[0, 2], data, rows, cols, f"C. Slitlet gap ({centers[g + 1] - centers[g]:.0f} pixels) with the traces")
    yy = np.arange(*rows)
    for k in order[max(g - 6, 0):g + 8]:
        ax[0, 2].plot(cal.traces.center(k, yy) + 0.5, yy, color="tab:green", lw=0.5)
    ax[0, 2].set_xlim(*cols)
    # D: the brightest star and its neighbors.
    table = inst.fiber_table(sci.path)
    is_target = [table.get(int(p), {}).get("type") == "OBJECT" for p in fps]
    peak = np.array([np.median(data[mid - 200:mid + 200, int(round(x))]) if t else -np.inf
                     for x, t in zip(centers, is_target)])
    b = int(np.argmax(peak))
    show(ax[1, 0], data, (mid - 60, mid + 60), (int(centers[b]) - 45, int(centers[b]) + 45),
         f"D. Brightest target (slit position {fps[b]}): its light in the neighbor fibers", lo=5, hi=99.9)
    # E: the comb in all fibers at the same slitlet boundary.
    comb = image(inst, pick[ARC][0])
    show(ax[1, 1], comb, (mid - 60, mid + 60), cols,
         "E. Comb frame (WAVE,DAY): lines of all fibers; offset of the slitlets")
    # F: the arc lamp in the calibration fibers only.
    arc = image(inst, pick[SIMARC][0])
    show(ax[1, 2], arc, (mid - 150, mid + 150), (c0, c0 + 130),
         "F. Arc-lamp frame (SIMUARC): ThAr in the calibration fibers only")
    fig.tight_layout()
    fig.savefig(out, dpi=110)
    return out


def arms_figure(inst, frames, spec, calib_dir, out):
    fig = Figure(figsize=(12, 6))
    FigureCanvasAgg(fig)
    ax = fig.subplots(2, 1, sharex=True)
    colors = {"BLUE": "tab:blue", "GREEN": "tab:green", "RED": "tab:red"}
    for color, shade in colors.items():
        arm = f"{spec}_{color}"
        path = Path(calib_dir) / f"calib_{arm}.fits"
        if not path.exists():
            continue
        cal = FiberCalibration.load(path)
        mid = slice(cal.traces.nfiber // 2 - 100, cal.traces.nfiber // 2 + 100)
        wave = np.nanmedian(cal.wave[mid], axis=0)
        ax[0].plot(wave, np.nanmedian(cal.flat_flux[mid], axis=0), color=shade, lw=0.8, label=arm)
        if "lines" in cal.meta.get("boot", {}).get("comb", {}) or cal.comb_lines is not None:
            lines = np.asarray(cal.comb_lines)
            ax[0].plot(lines, np.full(len(lines), 12.0), "|", color=shade, ms=4)
        sci = [f for f in frames if f.arm == arm and f.kind == SCIENCE]
        if sci:
            data = image(inst, max(sci, key=lambda f: f.exptime))
            table = inst.fiber_table(sci[0].path)
            sky = [k for k in range(cal.traces.nfiber) if table.get(int(cal.fps[k]), {}).get("type") == "SKY"]
            rows = np.arange(cal.traces.ny)
            spectra = [data[rows, np.clip(np.round(cal.traces.center(k, rows)).astype(int), 0, data.shape[1] - 1)]
                       for k in sky[::4]]
            ax[1].plot(np.nanmedian(cal.wave[sky[::4]], axis=0), np.median(spectra, axis=0), color=shade, lw=0.5)
    ax[0].set_yscale("log")
    ax[0].set_ylim(10, None)
    ax[0].set_ylabel("lamp flat (e- per pixel)")
    ax[0].set_title(f"{spec}: lamp flat of the central fibers; the ticks at the bottom are the comb lines",
                    fontsize=10)
    ax[0].legend(fontsize=8)
    ax[1].set_yscale("log")
    ax[1].set_ylim(1, None)
    ax[1].set_ylabel("sky fibers, peak pixel (e-)")
    ax[1].set_xlabel("vacuum wavelength (Angstrom)")
    ax[1].set_title("Median of the sky fibers of one science frame (before the sky subtraction)", fontsize=10)
    fig.tight_layout()
    fig.savefig(out, dpi=110)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("raw_dir")
    parser.add_argument("calib_dir")
    parser.add_argument("out_dir")
    parser.add_argument("--spectrograph", default="LRA", choices=("LRA", "LRB", "HR"))
    a = parser.parse_args()
    inst = get_instrument("qmost")
    frames = scan(a.raw_dir, inst)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    print(frames_figure(inst, frames, a.spectrograph, a.calib_dir, out / f"audit_frames_{a.spectrograph}.png"))
    print(arms_figure(inst, frames, a.spectrograph, a.calib_dir, out / f"audit_arms_{a.spectrograph}.png"))


if __name__ == "__main__":
    main()
