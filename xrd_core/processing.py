"""Core XRD signal processing: SNIP baseline, peak finding, FWHM, and reference checks."""

from dataclasses import dataclass

import numpy as np
from scipy.signal import find_peaks, savgol_filter

from .physics import scherrer, spacing

TOLERANCE = 0.05


def strict_match(delta: float) -> bool:
    """Return True when |delta| rounded to 12 decimals is strictly below 0.05 deg."""
    return abs(round(float(delta), 12)) < TOLERANCE


def compare_reference(angles, refs) -> dict:
    """Compare detected peaks to reference angles using mutual-unique +-0.10 deg pairing.

    Does not shift or calibrate peak positions. Ambiguous windows (multiple peaks
    or shared peaks) and missing lines are preserved explicitly.
    """
    angles = np.sort(np.asarray(angles, dtype=float))
    refs = np.unique(np.asarray(refs, dtype=float))

    def nearby(values: np.ndarray, center: float, radius: float = 0.1) -> np.ndarray:
        lo, hi = values.searchsorted([center - radius - 1e-12, center + radius + 1e-12])
        return values[lo:hi]

    rows = []
    errors: list[float] = []
    for ref in refs:
        candidates = nearby(angles, float(ref))
        delta = None
        status = "ambiguous" if len(candidates) else "missing"
        if len(candidates) == 1 and len(nearby(refs, float(candidates[0]))) == 1:
            delta = round(float(candidates[0] - ref), 12)
            errors.append(delta)
            status = "match" if strict_match(delta) else "outside"
        rows.append(
            dict(
                reference_deg=float(ref),
                candidates_deg=candidates.tolist(),
                delta_deg=delta,
                status=status,
            )
        )

    same_side = len(errors) >= 2 and (max(errors) < 0 or min(errors) > 0)
    mean_delta = float(np.mean(errors)) if errors else None
    near_miss = sum(
        row["status"] == "missing" and bool(len(nearby(angles, row["reference_deg"], 0.3)))
        for row in rows
    )
    offset_warning = len(errors) >= 5 and same_side and abs(mean_delta) >= TOLERANCE
    return dict(
        radius_deg=0.1,
        tolerance_deg=TOLERANCE,
        correction_applied=False,
        paired=len(errors),
        matched=sum(strict_match(d) for d in errors),
        mean_delta_deg=mean_delta,
        same_side=same_side,
        rows=rows,
        near_miss=near_miss,
        offset_warning=offset_warning,
    )


def baseline(y: np.ndarray, window: int) -> np.ndarray:
    """Linear-intensity SNIP background estimation with decreasing half-window."""
    b = np.array(y, dtype=float)
    for k in range(window, 0, -1):
        b[k:-k] = np.minimum(b[k:-k], (b[:-2 * k] + b[2 * k:]) / 2.0)
    return b


def crossings(x: np.ndarray, y: np.ndarray, i: int, section: np.ndarray) -> tuple[float, float]:
    """Interpolate left and right half-maximum crossings within the peak's sampled segment."""
    half = y[i] / 2.0

    def side(step: int) -> float:
        j = i
        while 0 <= j < len(x) and section[j] == section[i] and y[j] > half:
            j += step
        if not 0 <= j < len(x) or section[j] != section[i]:
            return np.nan
        return float(x[j] + (half - y[j]) * (x[j - step] - x[j]) / (y[j - step] - y[j]))

    return side(-1), side(1)


@dataclass
class Result:
    """Container for processed XRD profile, detected peaks, and effective parameters."""

    x: np.ndarray
    raw: np.ndarray
    background: np.ndarray
    corrected: np.ndarray
    peaks: list[dict]
    effective: dict


def analyze(
    x,
    y,
    *,
    limits=None,
    smooth: int = 0,
    snip: int = 40,
    height: float | None = None,
    prominence: float | None = None,
    distance: float | None = None,
    wavelength: float = 1.5406,
    k: float = 0.9,
) -> Result:
    """Subtract background, detect peaks, and compute FWHM, d-spacing, and Scherrer size."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.ndim != 1 or x.shape != y.shape or x.size < 3:
        raise ValueError("At least 3 one-dimensional (2theta, intensity) pairs are required")
    if not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("Angles and intensities must be finite numbers")

    start, end = float(x[0]), float(x[-1])
    dx = np.diff(x)
    if start < 0.0 or end > 180.0 or np.any(dx <= 0.0):
        raise ValueError("2theta must be strictly increasing within [0, 180] degrees")

    if any(
        val < 0.0 or not np.isfinite(val)
        for val in (height, prominence, distance, wavelength, k)
        if val is not None
    ):
        raise ValueError("Numeric parameters must be non-negative finite numbers")
    if wavelength == 0.0 or k == 0.0 or snip < 0:
        raise ValueError("Wavelength and K must be positive; SNIP half-window must be non-negative")
    if smooth and (smooth < 5 or smooth % 2 == 0 or smooth > len(x)):
        raise ValueError(
            "Smoothing window must be 0 or an odd integer between 5 and the scan length"
        )
    if limits and (not np.isfinite(limits).all() or limits[0] >= limits[1]):
        raise ValueError("Range limits must be two strictly increasing finite angles")

    # Smooth and estimate SNIP baseline on the full scan before cropping so crop edges
    # are not pinned as artificial baseline anchors.
    signal = savgol_filter(y, smooth, 2) if smooth else y
    window = min(snip, (len(x) - 1) // 2)
    bg = baseline(signal, window) if window else np.zeros_like(signal)

    lo, hi = limits or (start, end)
    keep = (x >= lo) & (x <= hi)
    gaps = dx > 5.0 * np.maximum(np.r_[0.0, dx[:-1]], np.r_[dx[1:], 0.0]) + 1e-12
    section = np.r_[0, gaps.cumsum()][keep]
    x, raw, bg, z = x[keep], y[keep], bg[keep], (signal - bg)[keep]
    if len(x) < 3:
        raise ValueError("Fewer than 3 data points remain inside the requested --range")

    # Estimate noise via first-difference MAD on the full raw scan so narrow crops
    # containing strong peak slopes do not inflate the threshold.
    diff = np.diff(y)
    noise = float(np.median(np.abs(diff - np.median(diff))) / (0.67449 * np.sqrt(2.0)))
    floor = float(np.max(np.abs(raw)) * 1e-12)
    auto = float(max(8.0 * noise if len(y) >= 15 else 0.0, 0.01 * z.max(), floor))
    h = auto if height is None else float(height)
    p = auto if prominence is None else float(prominence)

    candidates, props = find_peaks(z, height=h, prominence=p, width=(None, None))
    if distance is None:
        # Estimate angular resolution scale from strong peaks within continuous segments.
        strong = props["prominences"] >= 0.1 * z.max()
        left_idx, right_idx = props["left_ips"], props["right_ips"]
        strong &= section[left_idx.astype(int)] == section[np.ceil(right_idx).astype(int)]
        grid = np.arange(len(x))
        left_deg = np.interp(left_idx[strong], grid, x)
        right_deg = np.interp(right_idx[strong], grid, x)
        median_width = float(np.median(right_deg - left_deg)) if len(left_deg) else 0.075
        distance = float(min(0.3, max(5.0 * float(np.median(np.diff(x))), 4.0 * median_width)))

    candidates = candidates[z[candidates] > floor]
    positions = x[candidates]
    chosen: list[int] = []
    blocked = np.zeros(len(x), dtype=bool)
    for idx in candidates[np.argsort(-z[candidates], kind="stable")]:
        if blocked[idx]:
            continue
        chosen.append(int(idx))
        left_bound = x.searchsorted(x[idx] - distance + 1e-12, "right")
        right_bound = x.searchsorted(x[idx] + distance - 1e-12)
        blocked[left_bound:right_bound] = True

    if not chosen:
        raise ValueError(
            "No peaks detected; check --range, --snip, or lower --height / --prominence"
        )

    peaks = []
    max_intensity = float(z[chosen[0]])
    for number, idx in enumerate(sorted(chosen), 1):
        left, right = crossings(x, z, idx, section)
        width = beta = size = None
        if not np.isfinite(left + right):
            status = "incomplete"
        elif positions.searchsorted(right) - positions.searchsorted(left, "right") > 1:
            status = "overlap"
        elif window and min(x[idx] - start, end - x[idx]) < right - left:
            # SNIP pins raw scan endpoints to zero net intensity; near-edge peaks may be truncated.
            status = "edge"
        else:
            status = "ok"
            width = float(right - left)
            beta, size = scherrer(float(x[idx]), width, wavelength, k)

        peaks.append(
            dict(
                peak_id=number,
                two_theta_deg=float(x[idx]),
                d_A=spacing(float(x[idx]), wavelength),
                intensity=float(z[idx]),
                relative_pct=100.0 * float(z[idx]) / max_intensity,
                fwhm_deg=width,
                beta_rad=beta,
                D_nm=size,
                status=status,
            )
        )

    effective = dict(
        snip=window,
        height=h,
        prominence=p,
        distance=distance,
        points=len(x),
        scan_points=len(y),
        range_deg=[float(x[0]), float(x[-1])],
        noise_sigma=noise,
        auto_threshold=auto,
    )
    return Result(x, raw, bg, z, peaks, effective)
