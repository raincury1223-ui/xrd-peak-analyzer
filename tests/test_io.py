"""Unit tests for file parsing, CLI behavior, exports, and copper benchmark schemas."""

import csv
import hashlib
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

import reproduce
from xrd_core.io import read_reference, read_scan
from xrd_core.processing import compare_reference

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"
CASES = json.loads(Path(__file__).with_name("text_cases.json").read_text("utf-8"))


class IOTests(unittest.TestCase):
    def setUp(self):
        self.folder = Path(self.enterContext(tempfile.TemporaryDirectory()))

    def sample(self, name: str, text: str, encoding: str = "utf-8") -> Path:
        path = self.folder / name
        path.write_text(text, encoding=encoding)
        return path

    def cli(self, *args, error: str | None = None):
        cmd = [sys.executable, "-X", "utf8", str(ROOT / "xrd.py"), *map(str, args),
               "--out", str(self.folder / "out")]
        run = subprocess.run(cmd, capture_output=True, encoding="utf-8")
        expected_rc = int(error is not None)
        self.assertEqual((run.returncode, "Traceback" in run.stderr), (expected_rc, False),
                         run.stderr)
        if error:
            self.assertIn(error, run.stderr)
            return None
        return json.loads((self.folder / "out/params.json").read_text("utf-8"))

    def test_dialects(self):
        for case in CASES["dialects"]:
            with self.subTest(name=case[0]):
                got = read_scan(self.sample(*case))
                np.testing.assert_array_equal(got, [[10, 11, 12], [5, 6, 7]])

    def test_bad_data(self):
        for text in CASES["bad_data"]:
            with self.subTest(text=text):
                self.assertRaises(ValueError, read_scan, self.sample("bad.xy", text))
        self.assertRaisesRegex(ValueError, "raw", read_scan, self.folder / "a.raw")

    def test_cli_errors(self):
        for text, reason in CASES["cli_errors"]:
            with self.subTest(reason=reason):
                self.cli(self.sample("scan.csv", text), error=reason)
                self.assertFalse((self.folder / "out").exists())

    def test_profile_cannot_overwrite_reference(self):
        (self.folder / "out").mkdir()
        ref = self.sample("out/profile.csv", "24.37")
        self.cli(EX / "synthetic.xy", "--reference", ref, "--export-profile", error="overwrite")
        self.assertEqual(ref.read_bytes(), b"24.37")
        self.assertFalse((ref.parent / "annotated.png").exists())

    def test_ambiguous_doublet_and_shared_peak(self):
        report = compare_reference(
            [19.93, 20.04, 30.02, 40.05, 50.1, 60.3],
            [20, 30, 30.04, 40, 50, 60],
        )
        self.assertEqual(
            [row["status"] for row in report["rows"]],
            ["ambiguous"] * 3 + ["outside"] * 2 + ["missing"],
        )
        self.assertEqual((report["matched"], report["near_miss"], report["rows"][0]["delta_deg"]),
                         (0, 1, None))

    def test_cu_without_correction(self):
        lines = (ROOT / "validation/matches.csv").read_text("utf-8").splitlines()
        cu = [row for row in csv.DictReader(lines) if row["scan"] == "Cu"]
        report = compare_reference(
            [float(row["new_nearest_deg"]) for row in cu],
            [float(row["ref_2theta_deg"]) for row in cu],
        )
        self.assertEqual(
            (report["matched"], report["paired"], report["same_side"], report["offset_warning"]),
            (5, 20, True, True),
        )
        self.assertAlmostEqual(report["mean_delta_deg"], -0.05784, places=5)

    def test_large_offset_near_missing_warning(self):
        ref = self.sample("ref.csv", "24.5\n43.32\n65.22")
        meta = self.cli(EX / "synthetic.xy", "--reference", ref)
        self.assertRegex(str(meta["warnings"]), r"2 reference line.*0\.3 deg")
        self.assertEqual(meta["reference_check"]["paired"], 1)
        peaks = np.loadtxt(self.folder / "out/peaks.csv", delimiter=",", usecols=1, skiprows=1)
        np.testing.assert_allclose(peaks, [24.36, 43.2, 65.26])

    def test_exported_physics(self):
        for args, wave, k in [([], 1.5406, 0.9), (["--wavelength", "1.2", "--k", "0.7"], 1.2, 0.7)]:
            self.cli(EX / "synthetic.xy", *args)
            data = np.genfromtxt(
                self.folder / "out/peaks.csv",
                delimiter=",",
                names=True,
                encoding="utf-8-sig",
            )
            np.testing.assert_allclose(data["two_theta_deg"], [24.36, 43.2, 65.26])
            self.assertTrue(np.all(data["fwhm_deg"] > 0))
            theta = np.radians(data["two_theta_deg"] / 2)
            beta = np.radians(data["fwhm_deg"])
            np.testing.assert_allclose(data["d_A"], wave / (2 * np.sin(theta)))
            rel = 100 * data["intensity"] / max(data["intensity"])
            np.testing.assert_allclose(data["relative_pct"], rel)
            np.testing.assert_allclose(data["beta_rad"], beta)
            np.testing.assert_allclose(data["D_nm"], k * wave / (10 * beta * np.cos(theta)))

    def test_cli(self):
        self.assertEqual(len(read_reference(EX / "reference.csv")), 3)
        meta = self.cli(
            EX / "synthetic.xy",
            "--reference",
            EX / "reference.csv",
            "--export-profile",
        )
        check, params = meta["reference_check"], meta["parameters"]
        actual = (params["wavelength"], params["export_profile"], meta["effective"]["snip"])
        self.assertEqual(actual, (1.5406, True, 40))
        self.assertEqual((check["matched"], check["correction_applied"], check["near_miss"]),
                         (3, False, 0))
        profile = np.loadtxt(self.folder / "out/profile.csv", delimiter=",", skiprows=1).T
        self.assertEqual(profile.shape, (4, 3501))
        np.testing.assert_allclose(profile[1] - profile[2], profile[3], atol=1e-9)
        png = (self.folder / "out/annotated.png").read_bytes()
        self.assertTrue(png.startswith(b"\x89PNG"))
        dpi = int.from_bytes(png.split(b"pHYs", 1)[1][:4], "big") * 0.0254
        self.assertAlmostEqual(dpi, 300, places=1)

    def test_example_files_match_metadata(self):
        meta = json.loads((EX / "params.json").read_text("utf-8"))
        for entry in (meta["input"], meta["reference"]):
            self.assertNotIn("\\", entry["file"])
            digest = hashlib.sha256((ROOT / entry["file"]).read_bytes()).hexdigest()
            self.assertEqual(digest, entry["sha256"])

    def test_copper_inputs(self):
        for body in CASES["invalid_refs"]:
            with self.subTest(body=body):
                self.assertRaises(ValueError, reproduce.rows, self.sample("La-ref.csv", body))

    def test_copper_headers(self):
        for name in reproduce.FIELDS:
            header, *body = reproduce.baseline(ROOT / "validation/copper" / name)
            mutated = (
                header.replace("_deg", "_radians") if "_deg" in header else f"bad{header}",
                ",".join(reversed(header.split(","))),
                header.partition(",")[2],
                f"{header},extra",
                f"{header.partition(',')[0]},{header}",
                "",
            )
            for bad in mutated:
                with self.subTest(table=name, header=bad):
                    path = self.sample(name, "\n".join([bad, *body]) if bad else "")
                    self.assertRaisesRegex(ValueError, f"Invalid header in {name}",
                                           reproduce.baseline, path)
