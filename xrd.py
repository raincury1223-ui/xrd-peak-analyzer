"""CLI for local powder XRD background subtraction, peak finding, FWHM, and Scherrer estimates."""
import argparse, csv, hashlib, json, platform, sys, matplotlib, scipy
from pathlib import Path
import numpy as np
from xrd_core.io import read_reference, read_scan
from xrd_core.plotting import plot
from xrd_core.processing import analyze, compare_reference
def arguments(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    add = parser.add_argument
    add("input", type=Path, help="Two-column .xy, .txt or .csv scan")
    add("--out", type=Path, default=Path("out"), help="Output directory")
    add("--reference", type=Path, help="Reference CSV with 2theta (degrees) in column 1")
    add("--export-profile", action="store_true", help="Also write profile.csv")
    add("--range", dest="limits", type=float, nargs=2, metavar=("LOW", "HIGH"), help="Crop after SNIP (degrees)")
    add("--smooth", type=int, nargs="?", const=9, default=0, help="Odd SG window (0 disables, flag alone uses 9)")
    add("--snip", type=int, default=40, help="Maximum SNIP half-window in points (0 disables)")
    add("--height", type=float, help="Minimum net peak height (auto if omitted)")
    add("--prominence", type=float, help="Minimum prominence (auto if omitted)")
    add("--distance", type=float, help="Minimum spacing in degrees (auto from peak widths, capped at 0.3)")
    add("--wavelength", type=float, default=1.5406, help="Wavelength in angstroms (default Cu Ka1)")
    add("--k", type=float, default=0.9, help="Scherrer shape factor K")
    return parser.parse_args(argv)
def source(path: Path) -> dict[str, str]:
    return dict(file=path.as_posix(), sha256=hashlib.sha256(path.read_bytes()).hexdigest())
def run(args: argparse.Namespace) -> None:
    params = {k: v for k, v in vars(args).items() if k not in ("input", "out", "reference", "export_profile")}
    result, out = analyze(*read_scan(args.input), **params), args.out
    refs = read_reference(args.reference) if args.reference else np.array([])
    refs = refs[(refs >= result.x[0]) & (refs <= result.x[-1])]
    warnings = [f"Peak {p['peak_id']} ({p['status']}), FWHM and D_nm omitted" for p in result.peaks if p["status"] != "ok"]
    if result.effective["snip"] != args.snip: warnings.append("Short scan, reduced SNIP half-window")
    if result.effective["scan_points"] < 15: warnings.append("Under 15 points, MAD noise estimation skipped")
    if not np.allclose(dx := np.diff(result.x), np.median(dx), rtol=0.01): warnings.append("Uneven steps, check SNIP and widths")
    metadata = dict(input=source(args.input), reference=source(args.reference) if args.reference else None,
            parameters=dict(params, export_profile=args.export_profile), effective=result.effective,
            reference_count=len(refs), warnings=warnings, method=dict(
            background="linear SNIP, decreasing window" if args.snip else "off", sg_order=2 if args.smooth else None,
            position="sample maximum", bragg_order=1, beta="FWHM(2theta) in radians", instrumental_correction=False,
            dpi=300), versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
            matplotlib=matplotlib.__version__))
    if args.reference:
        check = metadata["reference_check"] = compare_reference([p["two_theta_deg"] for p in result.peaks], refs)
        if not len(refs): warnings.append("All reference peaks lie outside the analyzed 2theta range")
        if check["offset_warning"]:
            warnings.append(f"Same-side offsets (mean {check['mean_delta_deg']:+.5f} deg), check wavelength, height and zero")
        if near := check["near_miss"]:
            warnings.append(f"{near} reference line(s) have a peak within 0.3 deg but none within 0.1 deg. Check offsets.")
    out.mkdir(parents=True, exist_ok=True)
    targets = ["peaks.csv", "annotated.png", "params.json"] + (["profile.csv"] if args.export_profile else [])
    for target in map(out.joinpath, targets):
        if target.exists() and any(p and target.samefile(p) for p in (args.input, args.reference)):
            raise ValueError(f"Output {target.name} would overwrite an input file; change --out")
        if target.is_dir(): raise ValueError(f"Output filename conflicts with existing directory: {target}")
    plot(result, refs, params, out / "annotated.png")
    with (out / "peaks.csv").open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(result.peaks[0].keys()), lineterminator="\n")
        writer.writeheader()
        writer.writerows(result.peaks)
    if args.export_profile:
        profile = np.c_[result.x, result.raw, result.background, result.corrected]
        np.savetxt(out / "profile.csv", profile, delimiter=",", fmt="%.15g", comments="",
                header="two_theta_deg,raw_intensity,background,corrected_intensity")
    (out / "params.json").write_text(json.dumps(metadata, indent=2, ensure_ascii=False, allow_nan=False) + "\n", "utf8")
    for warning in warnings: print("Warning:", warning, file=sys.stderr)
    if len(refs): print(f"{len(refs)} lines, {check['paired']} unique pairs, {check['matched']} matches. No angle correction.")
    print(f"Detected {len(result.peaks)} peak(s); results saved to {out.resolve()}")
    print("Scherrer D_nm is in nm (beta in radians, no instrumental broadening correction).")
def main(argv: list[str] | None = None) -> None:
    try: run(arguments(argv))
    except (OSError, ValueError, csv.Error) as exc: sys.exit(f"Error: {exc}")
if __name__ == "__main__": main()
