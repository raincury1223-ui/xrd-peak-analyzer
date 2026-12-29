"""Headless 300-dpi plotting for processed and raw XRD scans."""

from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator


def plot(result, refs: np.ndarray, meta: dict, path: str | Path) -> None:
    """Export a dual-panel 300-dpi figure with shared 2theta axis."""
    x, z = result.x, result.corrected
    ink, teal, orange, gray = "#142F45", "#007F80", "#C65120", "#537086"

    fig = Figure(figsize=(10, 6.5), dpi=300, facecolor="white")
    upper, lower = fig.subplots(2, 1, sharex=True, height_ratios=[2.1, 1])
    fig.subplots_adjust(left=0.105, right=0.96, top=0.825, bottom=0.12, hspace=0.29)

    fig.text(0.104, 0.924, "X-ray diffraction", fontsize=19, color=ink, weight="bold")
    info = (
        rf"$\lambda$ = {meta['wavelength']:g} Å     /     "
        f"SNIP {result.effective['snip']} pts     /     "
        f"SG {meta['smooth'] or 'off'}     /     "
        f"{len(result.peaks)} peaks"
    )
    fig.text(0.105, 0.88, info, fontsize=10, color=gray)

    for ax in (upper, lower):
        ax.spines[:].set_visible(False)
        ax.tick_params(colors=gray, labelsize=9, length=0, pad=6)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4 if ax is upper else 3))
        ax.grid(axis="y", color="#E0E7EB", linewidth=0.6)
        ax.set_ylabel("Intensity", color=ink, labelpad=10)
        ax.set(axisbelow=True, xlim=(x[0], x[-1]))

    lower.plot(x, result.raw, color=gray, lw=0.8, label="Raw scan")
    if result.effective["snip"]:
        lower.plot(x, result.background, color=orange, lw=1.25, label="SNIP baseline")
    lower.set_xlabel(r"$2\theta$ (degrees)", labelpad=8, color=ink)

    upper.axhline(0, color=gray, lw=0.6)
    upper.plot(x, z, color=teal, lw=0.95, label="Processed scan")

    scale = float(z.max())
    bottom = min(0.0, float(z.min()))
    if len(refs):
        upper.vlines(
            refs,
            bottom - 0.12 * scale,
            bottom - 0.04 * scale,
            color="#7258A8",
            lw=1.4,
            label="Reference positions",
        )
        bottom -= 0.13 * scale
    upper.set_ylim(bottom - 0.03 * scale, 1.22 * scale)

    for ax in (upper, lower):
        ax.legend(
            loc="lower right",
            bbox_to_anchor=(1, 1),
            ncol=2,
            frameon=False,
            fontsize=9,
            labelcolor=ink,
            borderaxespad=0,
        )

    placed: list[tuple[float, float]] = []
    span = float(np.ptp(x))
    digits = int(np.clip(np.ceil(-np.log10(np.median(np.diff(x))) - 0.0001), 2, 5))
    gap = 0.085 + (digits - 2) * 0.012

    # Annotate strongest peaks first to avoid overlapping labels on dense scans;
    # all peaks still receive markers and CSV entries.
    for row in sorted(result.peaks, key=lambda r: -r["intensity"]):
        angle, height = row["two_theta_deg"], row["intensity"]
        upper.plot(angle, height, "o", ms=4, color=orange, mec="white", mew=0.6)
        pos = float(np.clip(angle, x[0] + gap * span / 2.0, x[-1] - gap * span / 2.0))
        for dy in (0.072, 0.16, 0.25, 0.34):
            y_text = height + dy * scale
            if y_text < 1.18 * scale and all(
                abs(pos - u) > gap * span or abs(y_text - v) > 0.08 * scale for u, v in placed
            ):
                upper.annotate(
                    f"{angle:.{digits}f}°",
                    (angle, height),
                    (pos, y_text),
                    ha="center",
                    va="center",
                    color=ink,
                    fontsize=9,
                    weight="bold",
                    arrowprops=dict(arrowstyle="-", color=orange, lw=0.65, shrinkB=3),
                )
                placed.append((pos, y_text))
                break

    fig.savefig(path, dpi=300)
