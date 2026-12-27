"""无界面导出 300 dpi 图，原始谱与处理谱共用横轴。"""
import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator


def plot(result, refs, meta, path):
    x, z = result.x, result.corrected
    ink, teal, orange, gray = "#142F45", "#007F80", "#C65120", "#537086"
    fig = Figure(figsize=(10, 6.5), dpi=300, facecolor="white")
    upper, lower = fig.subplots(2, 1, sharex=True, height_ratios=[2.1, 1])
    fig.subplots_adjust(left=.105, right=.96, top=.825, bottom=.12, hspace=.29)
    fig.text(.104, .924, "X-ray diffraction", fontsize=19, color=ink, weight="bold")
    info = (fr"$\lambda$ = {meta['wavelength']:g} Å     /     SNIP {result.effective['snip']} pts"
            f"     /     SG {meta['smooth'] or 'off'}     /     {len(result.peaks)} peaks")
    fig.text(.105, .88, info, fontsize=10, color=gray)
    for ax in (upper, lower):
        ax.spines[:].set_visible(False)
        ax.tick_params(colors=gray, labelsize=9, length=0, pad=6)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4 if ax is upper else 3))
        ax.grid(axis="y", color="#E0E7EB", linewidth=.6)
        ax.set_axisbelow(True)
        ax.set_ylabel("Intensity", color=ink, labelpad=10)
        ax.set_xlim(x[0], x[-1])
    lower.plot(x, result.raw, color=gray, lw=.8, label="Raw scan")
    if result.effective["snip"]:
        lower.plot(x, result.background, color=orange, lw=1.25, label="SNIP baseline")
    lower.set_xlabel(r"$2\theta$ (degrees)", labelpad=8, color=ink)
    upper.axhline(0, color=gray, lw=.6)
    upper.plot(x, z, color=teal, lw=.95, label="Processed scan")
    scale = z.max()
    bottom = min(0, z.min())
    if len(refs):
        upper.vlines(refs, bottom-.12*scale, bottom-.04*scale, color="#7258A8",
                     lw=1.4, label="Reference positions")
        bottom -= .13 * scale
    upper.set_ylim(bottom - .03*scale, 1.22*scale)
    for ax in (upper, lower):
        ax.legend(loc="lower right", bbox_to_anchor=(1, 1), ncol=2, frameon=False,
                  fontsize=9, labelcolor=ink, borderaxespad=0)
    placed = []
    span = np.ptp(x)
    digits = int(np.clip(np.ceil(-np.log10(np.median(np.diff(x))) - .0001), 2, 5))
    gap = .085 + (digits - 2) * .012
    for row in sorted(result.peaks, key=lambda r: -r["intensity"]):
        a, h = row["two_theta_deg"], row["intensity"]
        upper.plot(a, h, "o", ms=4, color=orange, mec="white", mew=.6)
        # 密集谱优先标注高峰，避免数字反复叠印；所有峰均保留圆点与 CSV 记录。
        pos = np.clip(a, x[0]+gap*span/2, x[-1]-gap*span/2)
        for dy in (.072, .16, .25, .34):
            y = h + dy * scale
            if y < 1.18*scale and all(abs(pos-u) > gap*span or abs(y-v) > .08*scale
                                      for u, v in placed):
                upper.annotate(f"{a:.{digits}f}°", (a, h), (pos, y), ha="center", va="center",
                               color=ink, fontsize=9, weight="bold",
                               arrowprops=dict(arrowstyle="-", color=orange, lw=.65, shrinkB=3))
                placed.append((pos, y))
                break
    fig.savefig(path, dpi=300)
