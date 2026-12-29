"""Rebuild the copper benchmark from verified public data. Run from the repository root."""
import csv, difflib, hashlib, io, json, re, tempfile, urllib.request, zipfile
from contextlib import ExitStack
from itertools import islice
from pathlib import Path
import numpy as np
from xrd_core.io import read_scan, read_reference
from xrd_core.processing import analyze, compare_reference, strict_match
DATA, OUT = Path("validation/copper"), Path("out/cross")
CU_KA1_ANGSTROM = 1.5405929
FIELDS = json.loads((Path(__file__).parent / DATA / "fields.json").read_text("utf8"))
def baseline(path):
    lines, header = path.read_text("utf8").splitlines(), ",".join(FIELDS[path.name])
    if lines[:1] != [header]: raise ValueError(f"Invalid header in {path.name}. Expected {header}")
    return lines
def rows(path):
    records = list(csv.DictReader(baseline(path), strict=True))
    if not records or any(None in r or not all(v and v.strip() for v in r.values()) for r in records):
        raise ValueError(f"Invalid fields in {path}")
    if path.name == "sources.csv":
        if len(records) != 9 or any(len({r[k] for r in records}) != 9 for k in ("scan", "local_name", "sha256")):
            raise ValueError(f"Expected 9 distinct sources in {path}")
        for r in records:
            if not (re.fullmatch(r"[\w-]+", r["scan"]) and re.fullmatch(r"[\w.-]+\.(gsas|zip|txt|bz2)", r["local_name"])
                    and re.fullmatch("[a-f0-9]{64}", r["sha256"]) and r["url"].startswith("https://")
                    and r["url"].split("/")[-1] == r["file"] and r["reference"] in FIELDS and r["reference"].endswith("-ref.csv")):
                raise ValueError(f"Invalid source {r['scan']}")
    else:
        angles = read_reference(path)
        if not np.array_equal(angles, [float(r["two_theta_deg"]) for r in records]) or angles[0] <= 0 or angles[-1] >= 180:
            raise ValueError(f"Invalid reference angles in {path}")
        if not all(re.fullmatch("[1-9][0-9]{2}", r["hkl"]) for r in records): raise ValueError(f"Invalid hkl in {path}")
    return records
def scans(src):
    path = OUT / src["local_name"]
    if path.exists(): data = path.read_bytes()
    else:
        print("Downloading", path.name, flush=True)
        with urllib.request.urlopen(src["url"], timeout=90) as response: data = response.read()
    if hashlib.sha256(data).hexdigest() != src["sha256"]: raise ValueError(f"SHA-256 mismatch: {path}")
    if not path.exists(): path.write_bytes(data)
    if path.suffix == ".zip":
        with zipfile.ZipFile(path) as z:
            for n in sorted(v for v in z.namelist() if v.endswith(".cif") and "/" not in v):
                text = z.read(n).decode("latin1")
                parts = re.split(r"(?m)^data_pd_proc_.*_(meas|calc)\s*$", text)
                if parts[1::2] != ["meas", "calc"]: raise ValueError(n)
                meas, calc = [np.loadtxt(io.StringIO(p.split("_pd_proc_ls_weight")[1]), usecols=(0, 1)).T for p in parts[2::2]]
                tag = n.split("_")[-1][:-4] if src["scan"] == "N660" else n[8:23]
                yield src["scan"] + "-" + tag, *meas, calc, text.split("_pd_spec_vertical_displacement_mm")[1].split()[0]
        return
    if path.suffix == ".gsas":
        _, bank, *body = path.read_text("ascii").splitlines()
        y = np.array([int(t[j + 2:j + 8]) for t in body for j in range(0, 80, 8) if t[j:j + 8].strip()])
        x = (float(bank.split()[5]) + np.arange(len(y)) * float(bank.split()[6])) / 100
    else:
        x, y = np.loadtxt(path, usecols=(0, 1)).T if path.suffix == ".bz2" else read_scan(path)
    yield src["scan"], x, y, None, None
def maxima(x, y, t):
    mask = abs(x - t) <= .6
    return float(x[mask][np.argmax(y[mask])])
def measure(stage, src, name, x, y, calc, disp, references, summary, peaks):
    refs = [r for r in references[src["reference"]] if x[0] <= float(r["two_theta_deg"]) <= x[-1]]
    angles = np.array([float(r["two_theta_deg"]) for r in refs])
    np.savetxt(path := stage / f"{name}.xy", np.c_[x, y], fmt="%.17g")
    if not np.array_equal(scan := read_scan(path), (x, y)): raise ValueError(f"Round-trip mismatch in {path}")
    result, *others = [analyze(*scan, wavelength=CU_KA1_ANGSTROM, snip=k) for k in (40, 0, 20, 80)]
    check = compare_reference([p["two_theta_deg"] for p in result.peaks], angles)
    def strongest(run, t): return max((p for p in run.peaks if abs(p["two_theta_deg"] - t) <= .6), key=lambda p: p["intensity"])
    selected = [strongest(result, t) for t in angles]
    observed, raw = np.array([p["two_theta_deg"] for p in selected]), [maxima(x, y, t) for t in angles]
    for t, ref, row, peak, obs, top in zip(angles, refs, check["rows"], selected, observed, raw, strict=True):
        sensitivity = max(abs(strongest(r, t)["two_theta_deg"] - obs) for r in others)
        peaks.append([name, src["lab"], src["sample"], ref["hkl"], t, top, obs, obs - t, peak["fwhm_deg"], peak["status"],
                      int(strict_match(obs - t)), row["status"], sensitivity, maxima(*calc, t) if calc is not None else None])
    d, theta = observed - angles, np.radians(angles / 2)
    same, near = check["offset_warning"], check["near_miss"]
    one, c = np.ones_like(d), np.cos(theta)
    def loo(*columns):
        a = np.column_stack(columns)
        h = a @ np.linalg.pinv(a)
        return np.sqrt(np.mean(((d - h @ d) / (1 - h.diagonal()))**2))
    summary.append([name, *(src[k] for k in ("lab", "instrument", "sample", "mount", "optics")), len(x), np.median(np.diff(x)),
                result.effective["distance"], len(result.peaks), len(d), sum(abs(observed - raw) < 1e-10), sum(map(strict_match, d)),
                check["paired"], check["matched"], *(sum(r["status"] == s for r in check["rows"]) for s in ("ambiguous", "missing")),
                near, int(same), int(same or near > 0), d.mean(), d.min(), d.max(), *np.polynomial.polynomial.polyfit(c, d, 1),
                loo(one), loo(c), loo(one, c), loo(one, np.tan(theta)), float(disp) if disp else None])
def rebuild(stage, sources, references, expected):
    summary, peaks = [], []
    for src in sources:
        for scan in scans(src): measure(stage, src, *scan, references, summary, peaks)
    for filename, records, count in [("summary.csv", summary, 47), ("peaks.csv", peaks, 827)]:
        with (stage / filename).open("w", encoding="utf8", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(FIELDS[filename])
            for record in records:
                if len(record) != len(FIELDS[filename]): raise ValueError(f"Wrong field count in {filename}")
                writer.writerow(f"{v:.6f}" if isinstance(v, float) else v for v in record)
        actual = (stage / filename).read_text("utf8").splitlines()
        if len(records) != count or expected[filename] != actual:
            print(*islice(difflib.unified_diff(expected[filename], actual, lineterm=""), 100), sep="\n")
            raise ValueError(f"Mismatch in {filename}")
    publish(stage, OUT)
def publish(stage: Path, out: Path) -> None:
    """Replace one file at a time, restoring previous files on exceptions."""
    with ExitStack() as rollback:
        for file in sorted(stage.iterdir()):
            target = out / file.name
            if target.is_dir(): raise IsADirectoryError(target)
            if target.exists():
                backup = target.replace(file.with_name(file.name + ".bak"))
                rollback.callback(backup.replace, target)
            file.replace(target)
            rollback.callback(target.unlink)
        rollback.pop_all()
def main():
    expected = {name: baseline(DATA / name) for name in ("summary.csv", "peaks.csv")}
    references = {name: rows(DATA / name) for name in FIELDS if name.endswith("-ref.csv")}
    OUT.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=OUT) as tmp: rebuild(Path(tmp), rows(DATA / "sources.csv"), references, expected)
    print("summary.csv 47 OK\npeaks.csv 827 OK")
if __name__ == "__main__": main()
