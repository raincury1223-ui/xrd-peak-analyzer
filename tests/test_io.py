import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import numpy as np
from xrd_core.io import read_scan, read_reference

ROOT = Path(__file__).resolve().parents[1]


class IOTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)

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
                run = subprocess.run([sys.executable, "-X", "utf8", str(ROOT / "xrd.py"),
                                      str(path), "--out", str(self.folder / "out")],
                                     capture_output=True, encoding="utf-8")
                self.assertNotEqual(run.returncode, 0)
                self.assertNotIn("Traceback", run.stderr)
                self.assertIn(reason, run.stderr)
                self.assertFalse((self.folder / "out").exists())

    def test_profile_cannot_overwrite_reference(self):
        ref = self.folder / "profile.csv"
        original = b"two_theta_deg\n24.37\n"
        ref.write_bytes(original)
        run = subprocess.run([sys.executable, "-X", "utf8", str(ROOT / "xrd.py"),
                              str(ROOT / "examples/synthetic.xy"), "--export-profile",
                              "--out", str(self.folder), "--reference", str(ref)],
                             capture_output=True, encoding="utf-8")
        self.assertNotEqual(run.returncode, 0)
        self.assertIn("覆盖输入", run.stderr)
        self.assertEqual(ref.read_bytes(), original)
        self.assertFalse((self.folder / "annotated.png").exists())

    def test_cli(self):
        ref = ROOT / "examples/reference.csv"
        self.assertEqual(len(read_reference(ref)), 3)
        cmd = [sys.executable, str(ROOT / "xrd.py"), str(ROOT / "examples/synthetic.xy"),
               "--out", str(self.folder), "--reference", str(ref), "--export-profile"]
        subprocess.run(cmd, check=True, capture_output=True)
        with (self.folder / "peaks.csv").open(encoding="utf-8-sig") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 3)
        meta = json.loads((self.folder / "params.json").read_text(encoding="utf-8"))
        self.assertEqual(meta["parameters"]["wavelength"], 1.5406)
        self.assertEqual(meta["effective"]["snip"], 40)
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
