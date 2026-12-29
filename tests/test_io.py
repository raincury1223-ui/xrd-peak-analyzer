import csv, hashlib, json, subprocess, sys, tempfile, unittest
from pathlib import Path
import numpy as np
import reproduce
from xrd_core.io import read_scan, read_reference
from xrd_core.processing import compare_reference
ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"
CASES = json.loads(Path(__file__).with_name("text_cases.json").read_text("utf8"))
class IOTests(unittest.TestCase):
    def setUp(self): self.folder = Path(self.enterContext(tempfile.TemporaryDirectory()))
    def sample(self, name, text, encoding="utf8"):
        (path := self.folder / name).write_text(text, encoding=encoding)
        return path
    def cli(self, *args, error=None):
        cmd = [sys.executable, "-X", "utf8", ROOT / "xrd.py", *args, "--out", self.folder / "out"]
        run = subprocess.run(cmd, capture_output=True, encoding="utf8")
        self.assertEqual((run.returncode, "Traceback" in run.stderr), (int(error is not None), False), run.stderr)
        if error: return self.assertIn(error, run.stderr)
        return json.loads((self.folder / "out/params.json").read_text("utf8"))
    def test_dialects(self):
        for case in CASES["dialects"]: np.testing.assert_array_equal(read_scan(self.sample(*case)), [[10, 11, 12], [5, 6, 7]])
    def test_bad_data(self):
        for text in CASES["bad_data"]: self.assertRaises(ValueError, read_scan, self.sample("bad.xy", text))
        self.assertRaisesRegex(ValueError, "raw", read_scan, self.folder / "a.raw")
    def test_cli_errors(self):
        for text, reason in CASES["cli_errors"]:
            self.cli(self.sample("scan.csv", text), error=reason)
            self.assertFalse((self.folder / "out").exists())
    def test_profile_cannot_overwrite_reference(self):
        (self.folder / "out").mkdir()
        ref = self.sample("out/profile.csv", "24.37")
        self.cli(EX / "synthetic.xy", "--reference", ref, "--export-profile", error="overwrite")
        self.assertEqual(ref.read_bytes(), b"24.37")
        self.assertFalse((ref.parent / "annotated.png").exists())
    def test_ambiguous_doublet_and_shared_peak(self):
        r = compare_reference([19.93, 20.04, 30.02, 40.05, 50.1, 60.3], [20, 30, 30.04, 40, 50, 60])
        self.assertEqual([p["status"] for p in r["rows"]], ["ambiguous"] * 3 + ["outside"] * 2 + ["missing"])
        self.assertEqual((r["matched"], r["near_miss"], r["rows"][0]["delta_deg"]), (0, 1, None))
    def test_cu_without_correction(self):
        cu = [r for r in csv.DictReader((ROOT / "validation/matches.csv").read_text("utf8").splitlines()) if r["scan"] == "Cu"]
        r = compare_reference([float(t["new_nearest_deg"]) for t in cu], [float(t["ref_2theta_deg"]) for t in cu])
        self.assertEqual((r["matched"], r["paired"], r["same_side"], r["offset_warning"]), (5, 20, True, True))
        self.assertAlmostEqual(r["mean_delta_deg"], -.05784, places=5)
    def test_large_offset_near_missing_warning(self):
        meta = self.cli(EX / "synthetic.xy", "--reference", self.sample("ref.csv", "24.5\n43.32\n65.22"))
        self.assertRegex(str(meta["warnings"]), r"2 reference line.*0\.3 deg")
        self.assertEqual(meta["reference_check"]["paired"], 1)
        np.testing.assert_equal(np.loadtxt(self.folder / "out/peaks.csv", delimiter=",", usecols=1, skiprows=1), [24.36, 43.2, 65.26])
    def test_exported_physics(self):
        for args, wave, k in [([], 1.5406, .9), (["--wavelength", "1.2", "--k", "0.7"], 1.2, .7)]:
            self.cli(EX / "synthetic.xy", *args)
            data = np.genfromtxt(self.folder / "out/peaks.csv", delimiter=",", names=True, encoding="utf-8-sig")
            np.testing.assert_allclose(data["two_theta_deg"], [24.36, 43.2, 65.26])
            self.assertTrue(np.all(data["fwhm_deg"] > 0))
            theta, beta = np.radians(data["two_theta_deg"] / 2), np.radians(data["fwhm_deg"])
            np.testing.assert_allclose(data["d_A"], wave / (2 * np.sin(theta)))
            np.testing.assert_allclose(data["relative_pct"], 100 * data["intensity"] / max(data["intensity"]))
            np.testing.assert_allclose(data["beta_rad"], beta)
            np.testing.assert_allclose(data["D_nm"], k * wave / (10 * beta * np.cos(theta)))
    def test_cli(self):
        self.assertEqual(len(read_reference(EX / "reference.csv")), 3)
        meta = self.cli(EX / "synthetic.xy", "--reference", EX / "reference.csv", "--export-profile")
        check, params = meta["reference_check"], meta["parameters"]
        self.assertEqual((params["wavelength"], params["export_profile"], meta["effective"]["snip"]), (1.5406, True, 40))
        self.assertEqual((check["matched"], check["correction_applied"], check["near_miss"]), (3, False, 0))
        profile = np.loadtxt(self.folder / "out/profile.csv", delimiter=",", skiprows=1).T
        self.assertEqual(profile.shape, (4, 3501))
        np.testing.assert_allclose(profile[1] - profile[2], profile[3], atol=1e-9)
        png = (self.folder / "out/annotated.png").read_bytes()
        self.assertTrue(png.startswith(b"\x89PNG"))
        self.assertAlmostEqual(int.from_bytes(png.split(b"pHYs", 1)[1][:4], "big") * .0254, 300, places=1)
    def test_example_files_match_metadata(self):
        meta = json.loads((EX / "params.json").read_text("utf8"))
        for entry in (meta["input"], meta["reference"]):
            self.assertNotIn("\\", entry["file"])
            self.assertEqual(hashlib.sha256((ROOT / entry["file"]).read_bytes()).hexdigest(), entry["sha256"])
    def test_copper_inputs(self):
        for body in CASES["invalid_refs"]: self.assertRaises(ValueError, reproduce.rows, self.sample("La-ref.csv", body))
    def test_copper_headers(self):
        for name in reproduce.FIELDS:
            header, *body = reproduce.baseline(ROOT / "validation/copper" / name)
            for bad in (header.replace("_deg", "_rad") if "_deg" in header else "bad" + header, ",".join(reversed(header.split(","))),
                        header.partition(",")[2], header + ",extra", header.partition(",")[0] + "," + header, ""):
                with self.subTest(table=name, header=bad):
                    path = self.sample(name, "\n".join([bad, *body]) if bad else "")
                    self.assertRaisesRegex(ValueError, f"Invalid header in {name}", reproduce.baseline, path)
    def test_mid_publish_rollback(self):
        stage = Path(self.enterContext(tempfile.TemporaryDirectory(dir=self.folder)))
        self.sample("a.csv", "original")
        for name in ("a.csv", "b.xy", "c.csv"): self.sample(stage / name, "new")
        (self.folder / "c.csv").mkdir()
        with self.assertRaises(IsADirectoryError): reproduce.publish(stage, self.folder)
        self.assertEqual((self.folder / "a.csv").read_text(), "original")
        self.assertFalse(any(p.exists() for p in (self.folder / "b.xy", stage / "a.csv", stage / "b.xy")))
