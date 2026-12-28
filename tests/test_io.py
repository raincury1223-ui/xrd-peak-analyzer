import hashlib, json, subprocess, sys, tempfile, unittest
from pathlib import Path
import numpy as np
from xrd_core.io import read_scan, read_reference
from xrd_core.processing import compare_reference

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"
CASES = json.loads(Path(__file__).with_name("text_cases.json").read_text("utf8"))

class IOTests(unittest.TestCase):
    def setUp(self):
        self.folder = Path(self.enterContext(tempfile.TemporaryDirectory()))
    def cli(self, *args):
        cmd = [sys.executable, "-X", "utf8", ROOT/"xrd.py", *args, "--out", self.folder/"out"]
        return subprocess.run(cmd, capture_output=True, encoding="utf8")
    def success(self, *args):
        run = self.cli(*args)
        self.assertEqual(run.returncode, 0, run.stderr)
        return json.loads((self.folder/"out/params.json").read_text("utf8"))
    def test_dialects(self):
        for name, text, encoding in CASES["dialects"]:
            path = self.folder/name
            path.write_text(text, encoding=encoding)
            np.testing.assert_array_equal(read_scan(path), [[10,11,12],[5,6,7]])
    def test_bad_data(self):
        path = self.folder/"bad.xy"
        for text in CASES["bad_data"]:
            path.write_text(text)
            self.assertRaises(ValueError, read_scan, path)
        self.assertRaisesRegex(ValueError, "raw", read_scan, self.folder/"a.raw")
    def test_cli_errors(self):
        for text, reason in CASES["cli_errors"]:
            path = self.folder/"scan.txt"
            path.write_text(text)
            run = self.cli(path)
            self.assertNotEqual(run.returncode, 0)
            self.assertNotIn("Traceback", run.stderr)
            self.assertIn(reason, run.stderr)
            self.assertFalse((self.folder/"out").exists())
    def test_profile_cannot_overwrite_reference(self):
        ref = self.folder/"out/profile.csv"
        ref.parent.mkdir()
        ref.write_bytes(b"24.37\n")
        run = self.cli(EX/"synthetic.xy", "--reference", ref, "--export-profile")
        self.assertNotEqual(run.returncode, 0)
        self.assertIn("覆盖输入", run.stderr)
        self.assertEqual(ref.read_bytes(), b"24.37\n")
        self.assertFalse((ref.parent/"annotated.png").exists())
    def test_ambiguous_doublet_and_shared_peak(self):
        r = compare_reference([19.93,20.04,30.02,40.05,50.1,60.3], [20,30,30.04,40,50,60])
        self.assertEqual([p["status"] for p in r["rows"]], ["ambiguous"]*3 + ["outside"]*2 + ["missing"])
        self.assertEqual((r["matched"],r["near_miss"],r["rows"][0]["delta_deg"]), (0,1,None))
    def test_cu_without_correction(self):
        table = np.genfromtxt(ROOT/"validation/matches.csv", delimiter=",", dtype=str, skip_header=1)
        cu = table[table[:,0]=="Cu"]
        r = compare_reference(cu[:,7].astype(float),cu[:,3].astype(float))
        self.assertEqual((r["matched"],r["paired"],r["same_side"],r["offset_warning"]), (5,20,True,True))
        self.assertAlmostEqual(r["mean_delta_deg"], -.05784, places=5)
    def test_large_offset_near_missing_warning(self):
        ref = self.folder/"ref.csv"
        np.savetxt(ref,[24.5,43.32,65.22])
        meta = self.success(EX/"synthetic.xy","--reference",ref)
        self.assertIn("2 条参考线",str(meta["warnings"]))
        self.assertIn("±0.3°",str(meta["warnings"]))
        self.assertEqual(meta["reference_check"]["paired"],1)
        obs = np.loadtxt(self.folder/"out/peaks.csv", delimiter=",",usecols=1,skiprows=1)
        np.testing.assert_allclose(obs,[24.36,43.2,65.26])
    def test_cli(self):
        self.assertEqual(len(read_reference(EX/"reference.csv")),3)
        meta = self.success(EX/"synthetic.xy","--reference",EX/"reference.csv","--export-profile")
        check, params = meta["reference_check"],meta["parameters"]
        self.assertEqual((params["wavelength"],params["export_profile"],meta["effective"]["snip"]),(1.5406,True,40))
        self.assertEqual((check["matched"],check["correction_applied"],check["near_miss"]),(3,False,0))
        profile = np.loadtxt(self.folder/"out/profile.csv",delimiter=",",skiprows=1).T
        self.assertEqual(profile.shape,(4,3501))
        np.testing.assert_allclose(profile[1]-profile[2],profile[3],atol=1e-9)
        png = (self.folder/"out/annotated.png").read_bytes()
        self.assertTrue(png.startswith(b"\x89PNG"))
        i = png.index(b"pHYs")+4
        self.assertAlmostEqual(int.from_bytes(png[i:i+4],"big")*.0254,300,places=1)
    def test_example_files_match_metadata(self):
        meta = json.loads((EX/"params.json").read_text("utf8"))
        for entry in (meta["input"],meta["reference"]):
            self.assertNotIn("\\",entry["file"])
            self.assertEqual(hashlib.sha256((ROOT/entry["file"]).read_bytes()).hexdigest(),entry["sha256"])
