import numpy as np
import unittest
from examples.generate import PEAKS, synthetic
from xrd_core.processing import analyze, strict_match
class ProcessingTests(unittest.TestCase):
    def test_close_lines_on_fine_scan(self):
        x = np.linspace(7, 8, 1001)
        y = sum(np.exp(-4 * np.log(2) * ((x - c) / .009)**2) for c in (7.446, 7.514))
        r = analyze(x, y)
        np.testing.assert_allclose([p["two_theta_deg"] for p in r.peaks], [7.446, 7.514])
        self.assertLess(r.effective["distance"], .068)
        self.assertEqual(len(analyze(x, y, distance=.3).peaks), 1)
    def test_snip_boundary_is_not_a_half_height_crossing(self):
        x = np.linspace(10, 30, 1001)
        for center in (10.1, 29.9):
            y = 100 + 1000 * np.exp(-4 * np.log(2) * ((x - center) / 0.5)**2)
            peak = analyze(x, y).peaks[0]
            self.assertEqual((peak["status"], peak["D_nm"], peak["fwhm_deg"]), ("edge", None, None))
    def test_narrow_crop_does_not_inflate_noise(self):
        narrow = analyze(*synthetic(), limits=(43.01, 43.35))
        self.assertEqual(narrow.effective["noise_sigma"], analyze(*synthetic()).effective["noise_sigma"])
        self.assertEqual(narrow.peaks[0]["status"], "incomplete")
    def test_bad_arrays(self):
        for x, y in [([], []), ([1, 2, 3], [1, 2]), ([1, 3, 2], [0, 3, 0]),
                     ([1, 2, 3], [0, np.inf, 0]), ([-2, 0, 1], [0, 10, 0])]:
            self.assertRaises(ValueError, analyze, x, y)
    def test_strict_boundary(self):
        for delta, expected in [(.049999, True), (.05, False), (.050001, False)]:
            for sign in (-1, 1): self.assertEqual(strict_match(40 + sign * delta - 40), expected)
    def test_spacing_includes_exact_minimum(self):
        self.assertEqual(len(analyze([10, 10.1, 10.2, 10.4, 10.5], [0, 7, 0, 9, 0], snip=0, distance=.3).peaks), 2)
    def test_short_scan(self):
        r = analyze(np.arange(10., 15.), np.array([0., 10., 100., 10., 0.]))
        self.assertEqual((r.peaks[0]["two_theta_deg"], r.effective["snip"]), (12, 2))
    def test_noise_only(self):
        x = np.arange(10., 80., 0.02)
        self.assertRaisesRegex(ValueError, "No peaks detected", analyze, x, np.random.default_rng(7).normal(100, 2, len(x)))
    def test_gaussian_truth(self):
        result = analyze(*synthetic())
        self.assertEqual((result.effective["distance"], len(result.peaks)), (.3, 3))
        for row, (center, width, _) in zip(result.peaks, PEAKS, strict=True):
            self.assertLess(abs(row["two_theta_deg"] - center), 0.05)
            self.assertLess(abs(row["fwhm_deg"] / width - 1), 0.15)
            self.assertGreater(row["D_nm"], 0)
        self.assertEqual(max(p["relative_pct"] for p in result.peaks), 100)
    def test_crop_and_smooth(self):
        peak, = analyze(*synthetic(), limits=(40, 50), smooth=9).peaks
        self.assertAlmostEqual(peak["two_theta_deg"], 43.18, delta=0.05)
    def test_incomplete_half_height(self):
        p = analyze(*synthetic(), limits=(43.08, 50), prominence=10).peaks[0]
        self.assertEqual((p["D_nm"], p["fwhm_deg"]), (None, None))
    def test_half_height_scan_gaps(self):
        x = np.r_[1000:3001, 6000:9001] / 100
        for center in (30, 60):
            peak, = analyze(x, 10 + 500 * np.exp(-4 * np.log(2) * ((x - center) / .2)**2)).peaks
            self.assertEqual([peak[k] for k in ("status", "fwhm_deg", "beta_rad", "D_nm")], ["incomplete", None, None, None])
    def test_angular_spacing(self):
        r = analyze([10, 10.1, 10.2, 10.3, 10.4, 11, 12, 13], [0, 5, 0, 9, 0, 4, 0, 0], snip=0, distance=.5, height=2, prominence=1)
        self.assertEqual([p["two_theta_deg"] for p in r.peaks], [10.3, 11])
        self.assertAlmostEqual(r.peaks[1]["fwhm_deg"], 0.8)
    def test_overlap(self):
        r = analyze(np.arange(10., 19.), [0, 1, 7, 10, 8, 9, 6, 1, 0], snip=0, height=1, prominence=0.5)
        self.assertEqual([(p["status"], p["D_nm"]) for p in r.peaks], [("overlap", None)] * 2)
    def test_bad_options_and_no_peaks(self):
        x, y = synthetic()
        for kw in [dict(smooth=6), dict(snip=-3), dict(k=0), dict(wavelength=np.nan),
                   dict(limits=(30, 20)), dict(prominence=10000), dict(distance=-1)]:
            self.assertRaises(ValueError, analyze, x, y, **kw)
        for curve in (np.ones_like(x), x, np.zeros_like(x)): self.assertRaisesRegex(ValueError, "No peaks detected", analyze, x, curve)
    def test_result_tuple_compatibility(self):
        x, raw, background, corrected, peaks, effective = result = analyze(*synthetic())
        self.assertEqual(result._fields, ("x", "raw", "background", "corrected", "peaks", "effective"))
        self.assertEqual((x, raw, background, corrected, peaks, effective), tuple(result._asdict().values()))
        self.assertIs(result[4], result.peaks)
