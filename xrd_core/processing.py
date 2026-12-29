from collections import namedtuple
import numpy as np
from scipy.signal import find_peaks, savgol_filter
from .physics import spacing, scherrer
TOLERANCE = .05
def strict_match(delta): return abs(round(float(delta), 12)) < TOLERANCE
def compare_reference(angles, refs):
    """只比较双向唯一的邻峰，保留未匹配和可能混入伴峰的参考线。"""
    angles, refs = np.sort(angles), np.unique(refs)
    def nearby(values, center, radius=.1):
        lo, hi = values.searchsorted([center-radius-1e-12, center+radius+1e-12])
        return values[lo:hi]
    rows, errors = [], []
    for ref in refs:
        candidates = nearby(angles, ref)
        delta, status = None, "ambiguous" if len(candidates) else "missing"
        if len(candidates) == 1 and len(nearby(refs, candidates[0])) == 1:
            delta = round(float(candidates[0] - ref), 12)
            errors.append(delta)
            status = "match" if strict_match(delta) else "outside"
        rows.append(dict(reference_deg=float(ref), candidates_deg=candidates.tolist(), delta_deg=delta, status=status))
    same = len(errors) >= 2 and (max(errors)<0 or min(errors)>0)
    mean = float(np.mean(errors)) if errors else None
    near = sum(r["status"]=="missing" and bool(len(nearby(angles,r["reference_deg"],.3))) for r in rows)
    return dict(radius_deg=.1, tolerance_deg=TOLERANCE, correction_applied=False, paired=len(errors),
                matched=sum(strict_match(d) for d in errors), mean_delta_deg=mean,
                same_side=same, rows=rows, near_miss=near, offset_warning=len(errors)>=5 and same and abs(mean)>=TOLERANCE)
def baseline(y, window):
    """线性强度域 SNIP，按递减半窗迭代削峰。"""
    b = np.array(y, dtype=float)
    for k in range(window, 0, -1): b[k:-k] = np.minimum(b[k:-k], (b[:-2*k] + b[2*k:]) / 2)
    return b
def crossings(x, y, i, section):
    """仅在峰顶所在的连续采样段内插值求半高交点。"""
    half = y[i] / 2
    def side(step):
        j = i
        while 0 <= j < len(x) and section[j] == section[i] and y[j] > half: j += step
        if not 0 <= j < len(x) or section[j] != section[i]: return np.nan
        return x[j] + (half - y[j]) * (x[j-step] - x[j]) / (y[j-step] - y[j])
    return side(-1), side(1)
Result = namedtuple("Result", "x raw background corrected peaks effective")
def analyze(x, y, *, limits=None, smooth=0, snip=40, height=None, prominence=None,
            distance=None, wavelength=1.5406, k=0.9):
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if x.ndim != 1 or x.shape != y.shape or x.size < 3: raise ValueError("需要至少 3 对一维角度和强度数据")
    if not np.isfinite(x).all() or not np.isfinite(y).all(): raise ValueError("角度与强度须为有限数")
    start, end, dx = x[0], x[-1], np.diff(x)
    if start < 0 or end > 180 or np.any(dx <= 0): raise ValueError("2θ 应在 0° 至 180° 内严格递增")
    if any(v < 0 or not np.isfinite(v) for v in (height, prominence, distance, wavelength, k) if v is not None):
        raise ValueError("各参数必须是非负有限数")
    if wavelength == 0 or k == 0 or snip < 0: raise ValueError("波长和 K 必须为正，SNIP 半窗须非负")
    if smooth and (smooth < 5 or smooth % 2 == 0 or smooth > len(x)): raise ValueError("平滑窗口须为 0 或不超过数据长度且至少为 5 的奇数")
    if limits and (not np.isfinite(limits).all() or limits[0] >= limits[1]): raise ValueError("裁剪范围应为两个递增的有限角度")
    # 先在原谱处理，防止裁剪端点被 SNIP 当作背景锚点。
    signal = savgol_filter(y, smooth, 2) if smooth else y
    window = min(snip, (len(x) - 1) // 2)
    bg = baseline(signal, window) if window else np.zeros_like(signal)
    lo, hi = limits or (start,end)
    keep = (x >= lo) & (x <= hi)
    gaps = dx > 5 * np.maximum(np.r_[0,dx[:-1]], np.r_[dx[1:],0]) + 1e-12
    section = np.r_[0,gaps.cumsum()][keep]
    x, raw, bg, z = x[keep], y[keep], bg[keep], (signal - bg)[keep]
    if len(x) < 3: raise ValueError("裁剪范围内不足 3 个数据点")
    # 用整条扫描的一阶差分 MAD 估计噪声，避免窄裁剪内的峰侧斜率主导阈值。
    diff = np.diff(y)
    noise = np.median(np.abs(diff - np.median(diff))) / (0.67449 * np.sqrt(2))
    floor = np.max(np.abs(raw)) * 1e-12
    # SNIP 削低噪声谷底，会放大净峰高。极短扫描的差分常被峰本身主导。
    auto = max(8 * noise if len(y) >= 15 else 0, 0.01 * z.max(), floor)
    h, p = (auto if v is None else v for v in (height, prominence))
    candidates, props = find_peaks(z, height=h, prominence=p, width=(None, None))
    if distance is None:
        # 仅用强峰的半突出度宽度估计分辨尺度。报告的 FWHM 仍由净峰高确定。
        strong = props["prominences"] >= .1 * z.max()
        a, b = props["left_ips"], props["right_ips"]
        strong &= section[a.astype(int)] == section[np.ceil(b).astype(int)]
        left, right = (np.interp(v[strong], np.arange(len(x)), x) for v in (a,b))
        width = np.median(right - left) if len(left) else .075
        distance = float(min(.3, max(5 * np.median(np.diff(x)), 4 * width)))
    candidates = candidates[z[candidates] > floor]
    positions = x[candidates]
    chosen, blocked = [], np.zeros(len(x), dtype=bool)
    for i in candidates[np.argsort(-z[candidates], kind="stable")]:
        if blocked[i]: continue
        chosen.append(i)
        a = x.searchsorted(x[i] - distance + 1e-12, "right")
        blocked[a:x.searchsorted(x[i] + distance - 1e-12)] = True
    if not chosen: raise ValueError("未检出峰，请检查裁剪范围、SNIP 窗口或降低高度和 prominence 阈值")
    peaks = []
    for number, i in enumerate(sorted(chosen), 1):
        left, right = crossings(x, z, i, section)
        width = beta = size = None
        if not np.isfinite(left + right): status = "incomplete"
        elif positions.searchsorted(right) - positions.searchsorted(left, "right") > 1: status = "overlap"
        elif window and min(x[i] - start, end - x[i]) < right - left:
            # SNIP 强制原谱两端的净强度为零，截断峰可能出现假交点。
            status = "edge"
        else:
            status, width = "ok", right - left
            beta, size = scherrer(x[i], width, wavelength, k)
        peaks.append(dict(peak_id=number, two_theta_deg=x[i], d_A=spacing(x[i], wavelength),
                          intensity=z[i], relative_pct=100 * z[i] / z[chosen[0]],
                          fwhm_deg=width, beta_rad=beta, D_nm=size, status=status))
    effective = dict(snip=window, height=float(h), prominence=float(p), distance=distance,
                     points=len(x), scan_points=len(y), range_deg=[x[0], x[-1]], noise_sigma=float(noise), auto_threshold=float(auto))
    return Result(x, raw, bg, z, peaks, effective)
