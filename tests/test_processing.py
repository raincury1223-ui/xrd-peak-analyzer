"""Unit tests for SNIP baseline subtraction, adaptive peak spacing, and width quality flags."""

import unittest

import numpy as np

from examples.generate import PEAKS, synthetic
from xrd_core.processing import analyze, strict_match


class ProcessingTests(unittest.TestCase):
    def test_close_lines_on_fine_scan(self):
        x = np.linspace(7, 8, 1001)
        y = sum(np.exp(-4 * np.log(2) * ((x - c) / 0.009) ** 2) for c in (7.446, 7.514))
        result = analyze(x, y)
        np.testing.assert_allclose([p["two_theta_deg"] for p in result.peaks], [7.446, 7.514])
        self.assertLess(result.effective["distance"], 0.068)
        self.assertEqual(len(analyze(x, y, distance=0.3).peaks), 1)

    def test_snip_boundary_is_not_a_half_height_crossing(self):
        x = np.linspace(10, 30, 1001)
        for center in (10.1, 29.9):
            y = 100 + 1000 * np.exp(-4 * np.log(2) * ((x - center) / 0.5) ** 2)
            peak = analyze(x, y).peaks[0]
            self.assertEqual((peak["status"], peak["D_nm"], peak["fwhm_deg"]), ("edge", None, None))

    def test_narrow_crop_does_not_inflate_noise(self):
        narrow = analyze(*synthetic(), limits=(43.01, 43.35))
        full = analyze(*synthetic())
        self.assertEqual(narrow.effective["noise_sigma"], full.effective["noise_sigma"])
        self.assertEqual(narrow.peaks[0]["status"], "incomplete")

    def test_bad_arrays(self):
        cases = [
            ([], []),
            ([1, 2, 3], [1, 2]),
            ([1, 3, 2], [0, 3, 0]),
            ([1, 2, 3], [0, np.inf, 0]),
            ([-2, 0, 1], [0, 10, 0]),
        ]
        for x, y in cases:
            with self.subTest(x=x):
                self.assertRaises(ValueError, analyze, x, y)

    def test_strict_boundary(self):
        for delta, expected in [(0.049999, True), (0.05, False), (0.050001, False)]:
            for sign in (-1, 1):
                self.assertEqual(strict_match(40 + sign * delta - 40), expected)

    def test_spacing_includes_exact_minimum(self):
        result = analyze([10, 10.1, 10.2, 10.4, 10.5], [0, 7, 0, 9, 0], snip=0, distance=0.3)
        self.assertEqual(len(result.peaks), 2)

    def test_short_scan(self):
        result = analyze(np.arange(10.0, 15.0), np.array([0.0, 10.0, 100.0, 10.0, 0.0]))
        self.assertEqual((result.peaks[0]["two_theta_deg"], result.effective["snip"]), (12, 2))

    def test_noise_only(self):
        x = np.arange(10.0, 80.0, 0.02)
        noise = np.random.default_rng(7).normal(100, 2, len(x))
        self.assertRaisesRegex(ValueError, "No peaks detected", analyze, x, noise)

    def test_gaussian_truth(self):
        result = analyze(*synthetic())
        self.assertEqual((result.effective["distance"], len(result.peaks)), (0.3, 3))
        for row, (center, width, _) in zip(result.peaks, PEAKS, strict=True):
            self.assertLess(abs(row["two_theta_deg"] - center), 0.05)
            self.assertLess(abs(row["fwhm_deg"] / width - 1), 0.15)
            self.assertGreater(row["D_nm"], 0)
        self.assertEqual(max(p["relative_pct"] for p in result.peaks), 100)

    def test_crop_and_smooth(self):
        (peak,) = analyze(*synthetic(), limits=(40, 50), smooth=9).peaks
        self.assertAlmostEqual(peak["two_theta_deg"], 43.18, delta=0.05)

    def test_incomplete_half_height(self):
        peak = analyze(*synthetic(), limits=(43.08, 50), prominence=10).peaks[0]
        self.assertEqual((peak["D_nm"], peak["fwhm_deg"]), (None, None))

    def test_half_height_scan_gaps(self):
        x = np.r_[1000:3001, 6000:9001] / 100
        for center in (30, 60):
            y = 10 + 500 * np.exp(-4 * np.log(2) * ((x - center) / 0.2) ** 2)
            (peak,) = analyze(x, y).peaks
            self.assertEqual(
                [peak[key] for key in ("status", "fwhm_deg", "beta_rad", "D_nm")],
                ["incomplete", None, None, None],
            )

    def test_angular_spacing(self):
        x = [10, 10.1, 10.2, 10.3, 10.4, 11, 12, 13]
        y = [0, 5, 0, 9, 0, 4, 0, 0]
        result = analyze(x, y, snip=0, distance=0.5, height=2, prominence=1)
        self.assertEqual([p["two_theta_deg"] for p in result.peaks], [10.3, 11])
        self.assertAlmostEqual(result.peaks[1]["fwhm_deg"], 0.8)

    def test_overlap(self):
        result = analyze(np.arange(10.0, 19.0), [0, 1, 7, 10, 8, 9, 6, 1, 0],
                         snip=0, height=1, prominence=0.5)
        self.assertEqual([(p["status"], p["D_nm"]) for p in result.peaks], [("overlap", None)] * 2)

    def test_bad_options_and_no_peaks(self):
        x, y = synthetic()
        bad_kwargs = [
            dict(smooth=6),
            dict(snip=-3),
            dict(k=0),
            dict(wavelength=np.nan),
            dict(limits=(30, 20)),
            dict(prominence=10000),
            dict(distance=-1),
        ]
        for kw in bad_kwargs:
            with self.subTest(kw=kw):
                self.assertRaises(ValueError, analyze, x, y, **kw)
        for curve in (np.ones_like(x), x, np.zeros_like(x)):
            self.assertRaisesRegex(ValueError, "No peaks detected", analyze, x, curve)
