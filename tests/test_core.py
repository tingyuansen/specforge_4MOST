"""Unit tests of the shared steps in specforge.core (synthetic data with known truth)."""

from astropy.io import fits
import numpy as np
import pytest
from specforge.core.background import scattered_light
from specforge.core.qc import (C_KMS, ccf_shift, continuum_normalize)
from specforge.core.qc import applied_drift
from specforge.core.spectrum import pixel_width, resample_counts
from specforge.core.wavecal import air_to_vac, vac_to_air
from specforge.fiber.pipeline import comb_zero_points


# test_core: Unit tests of the core tools (synthetic data; no observational data needed).

def test_air_vacuum_roundtrip():
    """Air-vacuum conversions are inverse to 0.2 mA and match a known line."""
    w = np.linspace(3200, 10000, 50)
    assert np.allclose(air_to_vac(vac_to_air(w)), w, atol=2e-4)
    # [O I] 5577.339 (air) is 5578.887 in vacuum
    assert abs(air_to_vac(5577.339) - 5578.887) < 0.01


def test_ccf_with_broad_lines_at_window_edges():
    """Edge lines, a continuum offset and a flux scale must not bias the velocity."""
    tw = np.linspace(4980, 5120, 30000)
    centers = np.array([4998, 5001, 5008, 5013, 5030, 5048, 5051, 5064, 5077, 5099, 5102])
    tf = 1 - 0.5 * np.exp(-0.5 * ((tw[:, None] - centers) / 0.6)**2).sum(1)
    w = np.linspace(5000, 5100, 2500)
    for v in (-17.3, 7.5):
        f = 0.35 + 0.6 * np.interp(w / (1 + v / C_KMS), tw, tf)
        for weights in (None, np.ones_like(w), np.linspace(0.5, 2, len(w))):
            found = ccf_shift(w, f, tw, tf, vmax=30, dv=0.05, weights=weights)[0]
            assert abs(found - v) < 0.03
    assert np.isnan(ccf_shift(w, np.ones_like(w), tw, tf)[0])
    assert np.isnan(ccf_shift(w, f, tw, np.ones_like(tw))[0])


def _object_spectrum(r):
    """Continuum of 2000 e- with two absorption lines, at rectified row ``r``."""
    return 2000 * (1 - 0.6 * np.exp(-0.5 * ((r - 200) / 1.5) ** 2) - 0.4 * np.exp(-0.5 * ((r - 420) / 2.0) ** 2))


def test_continuum_normalize_keeps_invalid_pixels_invalid():
    """Masked pixels stay NaN; a 0 would be a deep line at a fixed pixel."""
    f = np.full(1000, 100.0)
    f[500:505] = np.nan
    n = continuum_normalize(f)
    assert np.all(np.isnan(n[500:505])) and np.allclose(n[np.isfinite(f)], 1.0)


def test_resample_counts_keeps_flux_next_to_masked_pixel():
    """Pixel widths come from the complete wavelength array, so a masked pixel does not lower the flux next to it."""
    wave = np.arange(100.0, 110.0)
    counts = np.full(10, 100.0)
    ok = np.ones(10, bool)
    ok[5] = False
    flux, _, _ = resample_counts(wave, wave[ok], counts[ok], counts[ok], width=pixel_width(wave)[ok])
    assert np.allclose(flux, 100.0)


# test_background: The background must come from gaps, including sparsely sampled bands.

class Edges:
    def __init__(self, spans):
        self.spans = spans
        self.norder = len(spans)

    def left(self, i, y):
        return np.full_like(y, self.spans[i][0], dtype=float)

    def right(self, i, y):
        return np.full_like(y, self.spans[i][1], dtype=float)


def test_two_gaps_preserve_known_background_gradient():
    """Bright traces must not replace two measured background samples."""
    ny, nx = 32, 80
    truth = 20 + .2 * np.arange(nx)
    image = np.broadcast_to(truth, (ny, nx)).copy()
    spans = [(0, 20), (30, 45), (55, 79)]
    for lo, hi in spans:
        image[:, lo:hi + 1] += 10000
    result = scattered_light(image, Edges(spans), margin=0, step=8, smooth_rows=8, gap_median=1)
    # Wide-gap central medians sample a linear background at their centers.
    expected = np.interp(np.arange(nx), [25., 50.], truth[[25, 50]])
    np.testing.assert_allclose(result, np.broadcast_to(expected, image.shape), rtol=1e-7)
    assert np.median(image) > 10000


def test_gaps_use_only_measured_gap_pixels():
    image = np.full((32, 50), 37.)
    spans = [(0, 15), (25, 35), (45, 49)]
    for lo, hi in spans:
        image[:, lo:hi + 1] += 10000
    result = scattered_light(image, Edges(spans), margin=0, step=8, smooth_rows=8, gap_median=1)
    np.testing.assert_array_equal(result, 37.)


def test_band_without_two_gaps_takes_the_neighboring_bands():
    """Rows where a trace covers a gap and leaves one gap take the background of the rows around them."""
    class WideBand(Edges):
        def right(self, i, y):  # the first trace covers the first gap in rows 16-23 (band center 20)
            return np.where((i == 0) & (y >= 16) & (y < 24), 35., super().right(i, y))

    spans = [(0, 15), (25, 35), (45, 49)]
    image = np.full((48, 50), 37.)
    for lo, hi in spans:
        image[:, lo:hi + 1] += 10000
    image[16:24, 16:25] += 10000
    result = scattered_light(image, WideBand(spans), margin=0, step=8, smooth_rows=8, gap_median=1)
    np.testing.assert_allclose(result, 37.)


def test_no_gap_refuses_unconstrained_background():
    image = np.full((32, 50), 10000.)
    with pytest.raises(ValueError, match="No usable inter-trace background gaps"):
        scattered_light(image, Edges([(0, 49)]), margin=0, step=8, smooth_rows=8, gap_median=1)


def test_zero_point_fills_an_exposure_without_a_comb_drift():
    """An exposure without a comb drift gets the drift of the others at its time; without any comb, the sky decides."""
    times = 58000.0 + np.arange(5) * 0.02
    sky = np.array([[1.2, 0.05], [1.3, 0.05], [1.4, 0.05], [1.5, 0.05], [1.6, 0.05]])
    comb = np.array([[1.0, 0.01], [1.1, 0.01], [np.nan, np.nan], [1.3, 0.01], [1.4, 0.01]])
    applied, error, _, source = comb_zero_points(times, sky, comb, offset_prior=(0.2, 0.5))
    assert source == "COMB+SKY" and np.all(np.isfinite(applied)) and abs(applied[2] - 1.4) < 0.05
    blue = np.full((5, 2), np.nan)  # an arm without sky lines: the comb drift of the others plus the offset
    applied, error, _, source = comb_zero_points(times, blue, comb, offset_prior=(0.2, 0.5))
    assert source == "COMB" and abs(applied[2] - 1.4) < 0.05 and error[2] > error[1]
    sky[2] = np.nan  # no comb in the block: the sky zero points alone, interpolated in time
    applied, error, _, source = comb_zero_points(times, sky, np.full((5, 2), np.nan), offset_prior=(-0.6, 0.2))
    assert source == "SKY" and np.allclose(applied[[0, 1, 3, 4]], sky[[0, 1, 3, 4], 0], atol=0.05)
    assert abs(applied[2] - 1.4) < 0.1
    applied, error, _, source = comb_zero_points(times, np.full((5, 2), np.nan), np.full((5, 2), np.nan))
    assert source == "ARC" and np.allclose(applied, 0.0)


def test_applied_drift_gives_the_values_of_the_header_or_unknown():
    h = fits.Header()
    v, e, source = applied_drift(h)
    assert np.isnan(v) and np.isnan(e) and source == "UNKNOWN"
    h["HIERARCH SF DRIFT_APPLIED_KMS"], h["HIERARCH SF DRIFT_APPLIED_ERR_KMS"] = -0.6, 0.04
    h["HIERARCH SF DRIFT_SOURCE"] = "COMB+SKY"
    assert applied_drift(h) == (-0.6, 0.04, "COMB+SKY")
