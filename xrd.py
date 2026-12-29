"""CLI for local powder XRD background subtraction, peak finding, FWHM, and Scherrer estimates."""

import argparse
import csv
import hashlib
import json
import platform
import sys
from pathlib import Path

import matplotlib
import numpy as np
import scipy

from xrd_core.io import read_reference, read_scan
from xrd_core.plotting import plot
from xrd_core.processing import analyze, compare_reference


def arguments(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("input", type=Path, help="Two-column .xy / .txt / .csv scan file")
    parser.add_argument("--out", type=Path, default=Path("out"), help="Output directory")
    parser.add_argument(
        "--reference",
        type=Path,
        help="Optional CSV reference peak table (column 1 = 2theta in degrees)",
    )
    parser.add_argument(
        "--export-profile",
        action="store_true",
        help="Also export point-by-point profile.csv",
    )
    parser.add_argument(
        "--range",
        dest="limits",
        type=float,
        nargs=2,
        metavar=("LOW", "HIGH"),
        help="Analysis 2theta window in degrees (applied after smoothing and SNIP)",
    )
    parser.add_argument(
        "--smooth",
        type=int,
        nargs="?",
        const=9,
        default=0,
        help="Savitzky-Golay odd window length (0 disables; bare --smooth uses 9)",
    )
    parser.add_argument(
        "--snip",
        type=int,
        default=40,
        help="Maximum SNIP half-window in points (0 disables baseline subtraction)",
    )
    parser.add_argument("--height", type=float, help="Minimum net peak height (auto if omitted)")
    parser.add_argument(
        "--prominence",
        type=float,
        help="Minimum peak prominence (auto if omitted)",
    )
    parser.add_argument(
        "--distance",
        type=float,
        help="Minimum peak spacing in degrees (auto from strong-peak widths, capped at 0.3)",
    )
    parser.add_argument(
        "--wavelength",
        type=float,
        default=1.5406,
        help="X-ray wavelength in angstroms (default Cu Ka1)",
    )
    parser.add_argument("--k", type=float, default=0.9, help="Scherrer shape factor K")
    return parser.parse_args(argv)


def source(path: Path) -> dict[str, str]:
    """Record normalized path and SHA-256 checksum for an input file."""
    return dict(file=path.as_posix(), sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def run(args: argparse.Namespace) -> None:
    """Execute XRD analysis, write outputs, and print diagnostics."""
    params = {
        key: val
        for key, val in vars(args).items()
        if key not in ("input", "out", "reference", "export_profile")
    }
    result = analyze(*read_scan(args.input), **params)
    refs = read_reference(args.reference) if args.reference else np.array([])
    refs = refs[(refs >= result.x[0]) & (refs <= result.x[-1])]

    warnings = [
        f"Peak {p['peak_id']}: status={p['status']}; FWHM and D_nm omitted"
        for p in result.peaks
        if p["status"] != "ok"
    ]
    if result.effective["snip"] != args.snip:
        warnings.append("Short scan: SNIP half-window was reduced to fit available points")
    if result.effective["scan_points"] < 15:
        warnings.append(
            "Scan has fewer than 15 points; automatic threshold skipped MAD noise estimation"
        )
    dx = np.diff(result.x)
    if not np.allclose(dx, np.median(dx), rtol=0.01):
        warnings.append(
            "Non-uniform angular step; SNIP and smoothing operate in sample points, verify widths"
        )

    metadata = dict(
        input=source(args.input),
        reference=source(args.reference) if args.reference else None,
        parameters=dict(params, export_profile=args.export_profile),
        effective=result.effective,
        reference_count=len(refs),
        warnings=warnings,
        method=dict(
            background="linear SNIP, decreasing window" if args.snip else "off",
            sg_order=2 if args.smooth else None,
            position="sample maximum",
            bragg_order=1,
            beta="FWHM(2theta) in radians",
            instrumental_correction=False,
            dpi=300,
        ),
        versions=dict(
            python=platform.python_version(),
            numpy=np.__version__,
            scipy=scipy.__version__,
            matplotlib=matplotlib.__version__,
        ),
    )

    if args.reference:
        check = metadata["reference_check"] = compare_reference(
            [p["two_theta_deg"] for p in result.peaks],
            refs,
        )
        if not len(refs):
            warnings.append("All reference peaks lie outside the analyzed 2theta range")
        if check["offset_warning"]:
            warnings.append(
                "All uniquely paired peaks shift in the same direction "
                f"(mean delta {check['mean_delta_deg']:+.5f} deg); "
                "verify wavelength, specimen height, and zero offset"
            )
        if near := check["near_miss"]:
            warnings.append(
                f"{near} reference line(s) had no match within +-0.1 deg but had a detected peak "
                "within +-0.3 deg; possible large angular offset"
            )

    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    targets = ["peaks.csv", "annotated.png", "params.json"]
    if args.export_profile:
        targets.append("profile.csv")

    for target in map(out.joinpath, targets):
        if target.exists() and any(p and target.samefile(p) for p in (args.input, args.reference)):
            raise ValueError(f"Output {target.name} would overwrite an input file; change --out")
        if target.is_dir():
            raise ValueError(f"Output filename conflicts with existing directory: {target}")

    plot(result, refs, params, out / "annotated.png")
    with (out / "peaks.csv").open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(result.peaks[0].keys()), lineterminator="\n")
        writer.writeheader()
        writer.writerows(result.peaks)

    if args.export_profile:
        profile = np.c_[result.x, result.raw, result.background, result.corrected]
        np.savetxt(
            out / "profile.csv",
            profile,
            delimiter=",",
            fmt="%.15g",
            comments="",
            header="two_theta_deg,raw_intensity,background,corrected_intensity",
        )

    (out / "params.json").write_text(
        json.dumps(metadata, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )

    for warning in warnings:
        print("Warning:", warning, file=sys.stderr)
    if len(refs):
        print(
            f"Reference lines: {len(refs)}, unique pairs: {check['paired']}, "
            f"matched (<0.05 deg): {check['matched']} (no angle correction applied)."
        )
    print(f"Detected {len(result.peaks)} peak(s); results saved to {out.resolve()}")
    print("Scherrer D_nm is in nm (beta in radians, no instrumental broadening correction).")


def main(argv: list[str] | None = None) -> None:
    """CLI entry point."""
    try:
        run(arguments(argv))
    except (OSError, ValueError, csv.Error) as exc:
        sys.exit(f"Error: {exc}")


if __name__ == "__main__":
    main()
