"""从两列 2θ–强度文本读取 XRD 峰位、FWHM、晶面间距和 Scherrer 尺寸。"""
import argparse, csv, hashlib, json
from pathlib import Path
import platform, sys

import matplotlib
import numpy as np
import scipy
from xrd_core.io import read_reference, read_scan
from xrd_core.plotting import plot
from xrd_core.processing import analyze, compare_reference

def arguments():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("input", type=Path, help="两列 .xy / .txt / .csv")
    p.add_argument("--out", type=Path, default=Path("out"), help="结果目录")
    p.add_argument("--reference", type=Path, help="第一列为 2θ 的参考峰表")
    p.add_argument("--export-profile", action="store_true", help="另外导出逐点谱线 profile.csv")
    p.add_argument("--range", dest="limits", type=float, nargs=2, metavar=("LOW", "HIGH"),
                   help="2θ 裁剪范围，度")
    p.add_argument("--smooth", type=int, nargs="?", const=9, default=0, help="SG 奇数窗，0 关闭")
    p.add_argument("--snip", type=int, default=40, help="SNIP 最大半窗点数，0 关闭")
    p.add_argument("--height", type=float, help="最小净峰高，默认自动估计")
    p.add_argument("--prominence", type=float, help="最小突出度，默认自动估计")
    p.add_argument("--distance", type=float, help="最小峰间距（度），默认按强峰宽度自动估计，最大 0.3°")
    p.add_argument("--wavelength", type=float, default=1.5406, help="波长，Å")
    p.add_argument("--k", type=float, default=.9, help="Scherrer 形状因子")
    return p.parse_args()

def source(path):
    return dict(file=path.as_posix(), sha256=hashlib.sha256(path.read_bytes()).hexdigest())

def run(args):
    params = {key: val for key, val in vars(args).items()
              if key not in ("input", "out", "reference", "export_profile")}
    result = analyze(*read_scan(args.input), **params)
    refs = read_reference(args.reference) if args.reference else np.array([])
    refs = refs[(refs >= result.x[0]) & (refs <= result.x[-1])]
    warnings = [f"峰 {p['peak_id']}: {p['status']}，不报告 FWHM 和 D"
                for p in result.peaks if p["status"] != "ok"]
    if result.effective["snip"] != args.snip:
        warnings.append("数据点数较少，已缩小 SNIP 半窗")
    if result.effective["scan_points"] < 15:
        warnings.append("扫描点不足 15 个，自动阈值未使用差分噪声估计，请复核峰形")
    dx = np.diff(result.x)
    if not np.allclose(dx, np.median(dx), rtol=0.01):
        warnings.append("步长不均匀，SNIP 和平滑按点数处理，建议复核背景和峰宽")
    metadata = dict(input=source(args.input), reference=source(args.reference) if args.reference else None,
                    parameters=dict(params, export_profile=args.export_profile),
                    effective=result.effective, reference_count=len(refs),
                    method=dict(background="linear SNIP, decreasing window" if args.snip else "off",
                                sg_order=2 if args.smooth else None, position="sample maximum",
                                bragg_order=1, beta="FWHM(2theta) in radians",
                                instrumental_correction=False, dpi=300),
                    versions=dict(python=platform.python_version(), numpy=np.__version__,
                                  scipy=scipy.__version__, matplotlib=matplotlib.__version__),
                    warnings=warnings)
    if args.reference:
        check = metadata["reference_check"] = compare_reference([p["two_theta_deg"] for p in result.peaks], refs)
        if not len(refs):
            warnings.append("参考峰均在扫描范围以外")
        else:
            if check["paired"] >= 5 and check["same_side"] and abs(check["mean_delta_deg"]) >= check["tolerance_deg"]:
                warnings.append(f"唯一配对的峰均向同一侧偏移，平均偏差 {check['mean_delta_deg']:+.5f}°，请核对波长、样品和仪器")
            angles = np.array([p["two_theta_deg"] for p in result.peaks])
            near_miss = sum(row["status"] == "missing" and float(np.min(np.abs(angles - row["reference_deg"]))) <= 0.3
                            for row in check["rows"])
            if near_miss:
                warnings.append(f"{near_miss} 条参考线在 ±{check['radius_deg']:g}° 内未配对，但 ±0.3° 内存在检出峰，可能存在较大角度偏移")
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    targets = ["peaks.csv", "annotated.png", "params.json"] + (["profile.csv"] if args.export_profile else [])
    for name in targets:
        target = out / name
        if target.exists() and any(p and target.samefile(p) for p in (args.input, args.reference)):
            raise ValueError(f"输出 {name} 会覆盖输入，请更改 --out")
        if target.is_dir():
            raise ValueError(f"输出文件名与目录冲突：{target}")
    plot(result, refs, params, out / "annotated.png")
    with (out / "peaks.csv").open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=result.peaks[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(result.peaks)
    if args.export_profile:
        profile = np.c_[result.x, result.raw, result.background, result.corrected]
        np.savetxt(out / "profile.csv", profile, delimiter=",", fmt="%.15g", comments="",
                   header="two_theta_deg,raw_intensity,background,corrected_intensity")
    (out / "params.json").write_text(json.dumps(metadata, indent=2, ensure_ascii=False,
                                                allow_nan=False) + "\n", encoding="utf-8")
    for warning in warnings:
        print("警告：", warning, file=sys.stderr)
    if len(refs):
        print(f"参考线 {len(refs)} 条，唯一配对 {check['paired']} 条，"
              f"其中 {check['matched']} 条绝对偏差小于 {check['tolerance_deg']}°，未校正角度。")
    print(f"检出 {len(result.peaks)} 个峰，结果已保存至 {out.resolve()}")
    print("Scherrer 尺寸单位 nm，β 已转弧度，未做仪器展宽校正。")

if __name__ == "__main__":
    try:
        run(arguments())
    except (OSError, ValueError, csv.Error) as exc:
        sys.exit(f"错误：{exc}")
