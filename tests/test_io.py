import csv, hashlib, json
from pathlib import Path
import subprocess, sys, tempfile, unittest
import numpy as np
from xrd_core.io import read_scan, read_reference
from xrd_core.processing import compare_reference

ROOT = Path(__file__).resolve().parents[1]

class IOTests(unittest.TestCase):
    def setUp(self):
        self.folder = Path(self.enterContext(tempfile.TemporaryDirectory()))

    def cli(self, *args):
        return subprocess.run([sys.executable, "-X", "utf8", ROOT / "xrd.py", *args],
                              capture_output=True, encoding="utf-8")

    def test_dialects(self):
        for name, text, encoding in [
            ("space.xy", "Angle Count\n10,0 5\n11,0 6\n12,0 7", "utf-8"),
            ("scan.txt", "2 Theta [deg] Intensity\n10,0 5,0\n11,0 6,0\n12,0 7,0", "utf-8"),
            ("tab.txt", "2 theta\tcounts\n10\t\t5\n11\t\t6\n12\t\t7", "utf-8"),
            ("a.xy", "# scan\n2Theta Counts\n10 5\n11 6\n12 7", "utf-8-sig"),
            ("b.txt", "衍射角\t强度\n12\t7\n11\t6\n10\t5", "gb18030"),
            ("c.csv", "Angle;Counts\n10,0;5\n11,0;6\n12,0;7", "utf-16"),
            ("d.csv", '2Theta,Intensity\n"10",5\n11,6\n12,7', "utf-8")]:
            path = self.folder / name
            path.write_text(text, encoding=encoding)
            np.testing.assert_array_equal(read_scan(path), [[10, 11, 12], [5, 6, 7]])

    def test_bad_data(self):
        path = self.folder / "bad.xy"
        for text in ["", "nonsense", "10 1 2\n11 3 4", "10 1\n11 ?\n12 3",
                     "10 5\n10 6\n11 4", "10 3\n12 nan\n13 3", "11 4\n13 5\n12 6"]:
            path.write_text(text)
            with self.subTest(text=text), self.assertRaises(ValueError):
                read_scan(path)
        with self.assertRaisesRegex(ValueError, "raw"):
            read_scan(self.folder / "a.raw")

    def test_cli_errors(self):
        for text, reason in [("", "空文件"), ("10 4\n11 4\n12 4", "未检出峰"),
                             ("10 1\n11 bad\n12 3", "第 2 行")]:
            with self.subTest(text=text):
                path = self.folder / "scan.txt"
                path.write_text(text)
                run = self.cli(path, "--out", self.folder / "out")
                self.assertNotEqual(run.returncode, 0)
                self.assertNotIn("Traceback", run.stderr)
                self.assertIn(reason, run.stderr)
                self.assertFalse((self.folder / "out").exists())

    def test_profile_cannot_overwrite_reference(self):
        ref = self.folder / "profile.csv"
        original = b"two_theta_deg\n24.37\n"
        ref.write_bytes(original)
        run = self.cli(ROOT / "examples/synthetic.xy", "--export-profile", "--out", self.folder, "--reference", ref)
        self.assertNotEqual(run.returncode, 0)
        self.assertIn("覆盖输入", run.stderr)
        self.assertEqual(ref.read_bytes(), original)
        self.assertFalse((self.folder / "annotated.png").exists())

    def test_ambiguous_doublet_and_shared_peak(self):
        report = compare_reference([19.93, 20.04, 30.02, 40.05, 50.1], [20, 30, 30.04, 40, 50, 60])
        self.assertEqual([r["status"] for r in report["rows"]], ["ambiguous"]*3 + ["outside"]*2 + ["missing"])
        self.assertEqual(report["matched"], 0)
        self.assertIsNone(report["rows"][0]["delta_deg"])

    def test_cu_without_correction(self):
        with (ROOT / "validation/matches.csv").open(encoding="utf8") as f:
            cu = [r for r in csv.DictReader(f) if r["scan"] == "Cu"]
        report = compare_reference([float(r["new_nearest_deg"]) for r in cu], [float(r["ref_2theta_deg"]) for r in cu])
        self.assertEqual((report["matched"], report["paired"]), (5, 20))
        self.assertAlmostEqual(report["mean_delta_deg"], -.05784, places=5)
        self.assertTrue(report["same_side"])

    def test_large_offset_near_missing_warning(self):
        x = np.arange(20.0, 145.0, 0.02)
        refs = np.array([25.0, 45.0, 65.0, 85.0, 105.0, 125.0, 140.0])
        shifts = np.array([-0.14, -0.12, -0.08, -0.04, -0.02, 0.02, 0.02])
        y = 10 + sum(500 * np.exp(-4 * np.log(2) * ((x - (r + s)) / 0.12) ** 2) for r, s in zip(refs, shifts))
        scan, ref = self.folder / "shift.xy", self.folder / "ref.csv"
        np.savetxt(scan, np.c_[x, y], fmt="%.4f")
        np.savetxt(ref, refs, fmt="%.4f", header="two_theta_deg", comments="")
        run = self.cli(scan, "--reference", ref, "--out", self.folder / "out")
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertIn("可能存在较大角度偏移", run.stderr)
        meta = json.loads((self.folder / "out/params.json").read_text(encoding="utf-8"))
        self.assertEqual(meta["reference_check"]["paired"], 5)
        self.assertEqual(sum(r["status"] == "missing" for r in meta["reference_check"]["rows"]), 2)
        self.assertFalse(meta["reference_check"]["same_side"])
        self.assertTrue(any("2 条参考线" in w and "±0.3°" in w for w in meta["warnings"]))
        with (self.folder / "out/peaks.csv").open(encoding="utf-8-sig") as f:
            obs = np.array([float(r["two_theta_deg"]) for r in csv.DictReader(f)])
        np.testing.assert_allclose(obs, refs + shifts, atol=1e-9)

    def test_cli(self):
        ref = ROOT / "examples/reference.csv"
        self.assertEqual(len(read_reference(ref)), 3)
        run = self.cli(ROOT / "examples/synthetic.xy", "--out", self.folder, "--reference", ref, "--export-profile")
        self.assertEqual(run.returncode, 0, run.stderr)
        with (self.folder / "peaks.csv").open(encoding="utf-8-sig") as f:
            self.assertEqual(len(list(csv.DictReader(f))), 3)
        meta = json.loads((self.folder / "params.json").read_text(encoding="utf-8"))
        self.assertEqual(meta["parameters"]["wavelength"], 1.5406)
        self.assertEqual(meta["effective"]["snip"], 40)
        self.assertEqual(meta["reference_check"]["matched"], 3)
        self.assertFalse(meta["reference_check"]["correction_applied"])
        profile = np.loadtxt(self.folder / "profile.csv", delimiter=",", skiprows=1).T
        self.assertEqual(profile.shape, (4, 3501))
        np.testing.assert_allclose(profile[1] - profile[2], profile[3], atol=1e-9)
        self.assertTrue(meta["parameters"]["export_profile"])
        png = (self.folder / "annotated.png").read_bytes()
        self.assertTrue(png.startswith(b"\x89PNG"))
        i = png.index(b"pHYs") + 4
        self.assertAlmostEqual(int.from_bytes(png[i:i+4], "big") * 0.0254, 300, places=1)

    def test_example_files_match_metadata(self):
        meta = json.loads((ROOT / "examples/params.json").read_text(encoding="utf-8"))
        for entry in (meta["input"], meta["reference"]):
            self.assertNotIn("\\", entry["file"])
            data = (ROOT / entry["file"]).read_bytes()
            self.assertEqual(hashlib.sha256(data).hexdigest(), entry["sha256"])
