"""Rebuild and verify the 47-scan, 827-peak Cu Ka benchmark from public sources.

Run from the repository root:
    python reproduce.py
"""

import csv
import difflib
import hashlib
import io
import json
import re
import tempfile
import urllib.request
import zipfile
from contextlib import ExitStack
from itertools import islice
from pathlib import Path

import numpy as np

from xrd_core.io import read_reference, read_scan
from xrd_core.processing import analyze, compare_reference, strict_match

DATA = Path("validation/copper")
OUT = Path("out/cross")
FIELDS = json.loads((Path(__file__).parent / DATA / "fields.json").read_text("utf-8"))
CU_KA1_ANGSTROM = 1.5405929


def baseline(path: Path) -> list[str]:
    """Validate that a benchmark CSV begins with its exact ordered schema header."""
    lines = path.read_text("utf-8").splitlines()
    header = ",".join(FIELDS[path.name])
    if lines[:1] != [header]:
        raise ValueError(f"Invalid header in {path.name}. Expected {header}")
    return lines


def rows(path: Path) -> list[dict[str, str]]:
    """Load and validate sources.csv or one of the fixed reference peak tables."""
    records = list(csv.DictReader(baseline(path), strict=True))
    if not records or any(
        None in record or not all(val and val.strip() for val in record.values())
        for record in records
    ):
        raise ValueError(f"Invalid fields in {path}")

    if path.name == "sources.csv":
        unique_keys = ("scan", "local_name", "sha256")
        if len(records) != 9 or any(len({r[k] for r in records}) != 9 for k in unique_keys):
            raise ValueError(f"Expected 9 distinct sources in {path}")
        for record in records:
            valid = (
                re.fullmatch(r"[\w-]+", record["scan"])
                and re.fullmatch(r"[\w.-]+\.(gsas|zip|txt|bz2)", record["local_name"])
                and re.fullmatch(r"[a-f0-9]{64}", record["sha256"])
                and record["url"].startswith("https://")
                and record["url"].split("/")[-1] == record["file"]
                and record["reference"] in FIELDS
                and record["reference"].endswith("-ref.csv")
            )
            if not valid:
                raise ValueError(f"Invalid source {record['scan']}")
    else:
        angles = read_reference(path)
        expected_angles = [float(record["two_theta_deg"]) for record in records]
        if not np.array_equal(angles, expected_angles) or angles[0] <= 0.0 or angles[-1] >= 180.0:
            raise ValueError(f"Invalid reference angles in {path}")
        if not all(re.fullmatch(r"[1-9][0-9]{2}", record["hkl"]) for record in records):
            raise ValueError(f"Invalid hkl in {path}")

    return records


def scans(src: dict[str, str]):
    """Yield (scan_name, x, y, calc_xy, vertical_displacement_mm) from a verified source."""
    path = OUT / src["local_name"]
    if path.exists():
        data = path.read_bytes()
    else:
        print("Downloading", path.name, flush=True)
        with urllib.request.urlopen(src["url"], timeout=90) as response:
            data = response.read()

    if hashlib.sha256(data).hexdigest() != src["sha256"]:
        raise ValueError(f"SHA-256 mismatch: {path}")
    if not path.exists():
        path.write_bytes(data)

    if path.suffix == ".zip":
        with zipfile.ZipFile(path) as archive:
            members = sorted(
                name for name in archive.namelist() if name.endswith(".cif") and "/" not in name
            )
            for member in members:
                text = archive.read(member).decode("latin1")
                parts = re.split(r"(?m)^data_pd_proc_.*_(meas|calc)\s*$", text)
                if parts[1::2] != ["meas", "calc"]:
                    raise ValueError(member)
                meas, calc = [
                    np.loadtxt(io.StringIO(part.split("_pd_proc_ls_weight")[1]), usecols=(0, 1)).T
                    for part in parts[2::2]
                ]
                tag = member.split("_")[-1][:-4] if src["scan"] == "N660" else member[8:23]
                disp = text.split("_pd_spec_vertical_displacement_mm")[1].split()[0]
                yield f"{src['scan']}-{tag}", meas[0], meas[1], calc, disp
        return

    if path.suffix == ".gsas":
        _, bank, *body = path.read_text("ascii").splitlines()
        y = np.array(
            [
                int(line[pos + 2 : pos + 8])
                for line in body
                for pos in range(0, 80, 8)
                if line[pos : pos + 8].strip()
            ]
        )
        bank_tokens = bank.split()
        x = (float(bank_tokens[5]) + np.arange(len(y)) * float(bank_tokens[6])) / 100.0
    elif path.suffix == ".bz2":
        x, y = np.loadtxt(path, usecols=(0, 1)).T
    else:
        x, y = read_scan(path)

    yield src["scan"], x, y, None, None


def maxima(x: np.ndarray, y: np.ndarray, target: float) -> float:
    """Return the first raw-intensity maximum within +-0.6 deg of target."""
    mask = np.abs(x - target) <= 0.6
    return float(x[mask][np.argmax(y[mask])])


def measure(
    stage: Path,
    src: dict[str, str],
    name: str,
    x: np.ndarray,
    y: np.ndarray,
    calc,
    disp: str | None,
    references: dict[str, list[dict[str, str]]],
    summary: list[list],
    peaks: list[list],
) -> None:
    """Export a scan to .xy, verify CLI round-trip readback, analyze, and append rows."""
    refs = [r for r in references[src["reference"]] if x[0] <= float(r["two_theta_deg"]) <= x[-1]]
    angles = np.array([float(r["two_theta_deg"]) for r in refs])

    xy_path = stage / f"{name}.xy"
    np.savetxt(xy_path, np.c_[x, y], fmt="%.17g")
    scan = read_scan(xy_path)
    if not np.array_equal(scan, (x, y)):
        raise ValueError(f"Round-trip mismatch in {xy_path}")

    result, *snip_variants = [
        analyze(*scan, wavelength=CU_KA1_ANGSTROM, snip=half_window)
        for half_window in (40, 0, 20, 80)
    ]
    check = compare_reference([p["two_theta_deg"] for p in result.peaks], angles)

    def main_peak(run_result, target: float) -> dict:
        return max(
            (p for p in run_result.peaks if abs(p["two_theta_deg"] - target) <= 0.6),
            key=lambda p: p["intensity"],
        )

    selected = [main_peak(result, float(target)) for target in angles]
    obs_angles = np.array([p["two_theta_deg"] for p in selected])
    raw_tops = [maxima(x, y, float(target)) for target in angles]

    for target, ref, row, peak, obs, top in zip(
        angles, refs, check["rows"], selected, obs_angles, raw_tops, strict=True
    ):
        sensitivity = max(
            abs(main_peak(variant, float(target))["two_theta_deg"] - float(obs))
            for variant in snip_variants
        )
        peaks.append(
            [
                name,
                src["lab"],
                src["sample"],
                ref["hkl"],
                float(target),
                top,
                float(obs),
                float(obs - target),
                peak["fwhm_deg"],
                peak["status"],
                int(strict_match(obs - target)),
                row["status"],
                sensitivity,
                maxima(*calc, float(target)) if calc is not None else None,
            ]
        )

    delta = obs_angles - angles
    theta = np.radians(angles / 2.0)
    same_warn = check["offset_warning"]
    near_miss = check["near_miss"]
    ones = np.ones_like(delta)
    cos_theta = np.cos(theta)

    def loocv_rmse(*columns: np.ndarray) -> float:
        design = np.column_stack(columns)
        hat = design @ np.linalg.pinv(design)
        return float(np.sqrt(np.mean(((delta - hat @ delta) / (1.0 - hat.diagonal())) ** 2)))

    fit_c, fit_b = np.polynomial.polynomial.polyfit(cos_theta, delta, 1)
    summary.append(
        [
            name,
            src["lab"],
            src["instrument"],
            src["sample"],
            src["mount"],
            src["optics"],
            len(x),
            float(np.median(np.diff(x))),
            result.effective["distance"],
            len(result.peaks),
            len(delta),
            int(np.sum(np.abs(obs_angles - raw_tops) < 1e-10)),
            sum(map(strict_match, delta)),
            check["paired"],
            check["matched"],
            sum(r["status"] == "ambiguous" for r in check["rows"]),
            sum(r["status"] == "missing" for r in check["rows"]),
            near_miss,
            int(same_warn),
            int(same_warn or near_miss > 0),
            float(delta.mean()),
            float(delta.min()),
            float(delta.max()),
            float(fit_c),
            float(fit_b),
            loocv_rmse(ones),
            loocv_rmse(cos_theta),
            loocv_rmse(ones, cos_theta),
            loocv_rmse(ones, np.tan(theta)),
            float(disp) if disp else None,
        ]
    )


def rebuild(
    stage: Path,
    sources: list[dict[str, str]],
    references: dict[str, list[dict[str, str]]],
    expected: dict[str, list[str]],
) -> None:
    """Recompute all 47 scans in a staging directory and atomically publish on exact match."""
    summary: list[list] = []
    peaks: list[list] = []

    for src in sources:
        for scan_tuple in scans(src):
            measure(stage, src, *scan_tuple, references, summary, peaks)

    for filename, records, count in [("summary.csv", summary, 47), ("peaks.csv", peaks, 827)]:
        with (stage / filename).open("w", encoding="utf-8", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(FIELDS[filename])
            for record in records:
                if len(record) != len(FIELDS[filename]):
                    raise ValueError(f"Wrong field count in {filename}")
                writer.writerow(f"{val:.6f}" if isinstance(val, float) else val for val in record)

        actual = (stage / filename).read_text("utf-8").splitlines()
        if len(records) != count or expected[filename] != actual:
            diff = difflib.unified_diff(expected[filename], actual, lineterm="")
            print(*islice(diff, 100), sep="\n")
            raise ValueError(f"Mismatch in {filename}")

    with ExitStack() as rollback:
        for staged_file in sorted(stage.iterdir()):
            target = OUT / staged_file.name
            if target.is_dir():
                raise IsADirectoryError(target)
            if target.exists():
                backup = target.replace(staged_file.with_name(f"{staged_file.name}.bak"))
                rollback.callback(backup.replace, target)
            staged_file.replace(target)
            rollback.callback(target.unlink)
        rollback.pop_all()


def main() -> None:
    """Validate schemas, rebuild benchmark outputs, and verify exact reproducibility."""
    expected = {name: baseline(DATA / name) for name in ("summary.csv", "peaks.csv")}
    sources = rows(DATA / "sources.csv")
    references = {name: rows(DATA / name) for name in FIELDS if name.endswith("-ref.csv")}
    OUT.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=OUT) as tmp:
        rebuild(Path(tmp), sources, references, expected)
    print("summary.csv 47 OK\npeaks.csv 827 OK")


if __name__ == "__main__":
    main()
