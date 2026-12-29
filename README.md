# XRD Peak Analyzer

[![Tests](https://github.com/raincury1223-ui/xrd-peak-analyzer/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/raincury1223-ui/xrd-peak-analyzer/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.11+](https://img.shields.io/badge/Python-3.11%2B-3776AB.svg)](pyproject.toml)

**English** · [简体中文](README_zh.md)

A deterministic, fully offline Python CLI for powder X-ray diffraction (XRD) analysis: reads two-column $2\theta$–intensity text scans, estimates baselines with decreasing-window SNIP, detects diffraction peaks with adaptive spacing, checks peak-width quality (`ok` / `overlap` / `incomplete` / `edge`), and computes Bragg $d$-spacings and apparent Scherrer coherent domain sizes. No AI models, external databases, or hidden angle calibration are used.

### Highlights

- **Peak widths and quality flags.** In the Jadarite scan, adaptive spacing retained both observed peaks at 7.446° and 7.514°. Their 0.068° separation is specific to that example. Half-height crossings stay within a continuous scan segment. The CLI omits FWHM and apparent domain size for peaks flagged `overlap`, `incomplete` or `edge`.
- **Zero hidden angle shifting**: optional `--reference` diagnostics use mutual-unique $\pm 0.10^\circ$ pairing and emit warnings for same-side systematic offsets or large near-missing shifts without altering reported peak positions.
- **51 distinct public scans.** Four [synchrotron scans](validation/README.md) complement [47 scans evaluated against Cu Kα₁ reference positions](validation/copper/README.md). The 47 include the [APS laboratory case study](validation/Cu-LaB6.md) as `APS-La`. The D500 comparison assumes Cu radiation because the source file does not confirm the anode.
- **Reproducible checks.** Windows and Ubuntu run the Python 3.11 test suite. Ubuntu also recomputes 47 scan summaries and 827 target-reflection records from nine SHA-256-verified sources on each push and pull request.

![Three Gaussian peaks in the synthetic benchmark scan. Top: net intensity and reference lines. Bottom: raw signal and SNIP baseline.](examples/annotated.png)

Orange markers denote retained peaks; purple ticks denote external reference positions. The lower panel lets users verify that the SNIP baseline does not cut into broad peaks. Both vertical axes keep the input intensity units and scale independently.

---

## Experimental Validation

### 1. Five-Scan APS Benchmark (Adaptive Spacing)

Five public experimental scans from the Advanced Photon Source (APS) GSAS-II tutorials were each analyzed at their documented wavelength with both spacing settings. A fixed 0.3° minimum spacing suppressed narrow adjacent peaks (e.g., Jadarite lines separated by 0.068°). Switching to adaptive spacing estimated from strong-peak widths increased reference-line hits ($|\Delta 2\theta| < 0.05^\circ$) from **52/79 to 64/79**. These data informed the spacing rule. The counts measure coverage of selected reference lines and do not estimate precision across all detected peaks.

![Jadarite close-peak recovery and peak-position residuals across five APS experimental scans](validation/comparison.png)

**Laboratory Cu Kα LaB₆ investigation (`5/20` within 0.05°).** All 20 primary peaks were detected and matched raw intensity maxima 1-to-1, with every line shifted toward lower angle (mean −0.05784°). Independent Cu Kα₁/Kα₂ doublet fitting still yielded 5/20. See [validation/Cu-LaB6.md](validation/Cu-LaB6.md) and [validation/README.md](validation/README.md).

### 2. Multi-Source Cu Kα LaB₆ & Si Cross-Validation

To check whether systematic angular offsets occur across laboratory diffractometers, we evaluated **45 primary scans** from Oxford IMC (Bruker D8, Panalytical X'Pert Alpha1, Panalytical Empyrean Alpha 1) and NIST MML MMSD (20 mounts each of SRM 660c LaB₆ and SRM 640f Si), together with **2 supplementary comparisons** (GSAS-II tutorial Cu LaB₆ and the `xrayutilities` D500 LaB₆ scan under an assumed Cu wavelength). Across all **47 scans and 827 target reflections**, **803** paired uniquely within $\pm 0.10^\circ$ and **739** fell strictly within $0.05^\circ$. Offsets of either sign are visible in the published profiles. Because 40 of 47 scans come from two NIST batches, this collection cannot estimate population incidence rates or isolate a single physical root cause.

Run `python reproduce.py` from the repository root to [reproduce all 47 scans and verify all 827 peak rows](validation/copper/README.md). Network access is only needed on the first run to download the 9 SHA-256-verified public source files; subsequent runs work fully offline from cache.

![Per-scan mean offsets across 47 scans compared with Cu Kα₁ references and per-reflection offsets within Oxford IMC](validation/copper/overview.png)

---

## Quick Start

Requires Python 3.11+ with NumPy, SciPy, and Matplotlib.

### Option A: Run directly from a clone

```bash
git clone https://github.com/raincury1223-ui/xrd-peak-analyzer.git
cd xrd-peak-analyzer
python -m venv .venv
# Windows PowerShell: .\.venv\Scripts\Activate.ps1
# macOS / Linux:      source .venv/bin/activate
python -m pip install -r requirements.txt
python xrd.py examples/synthetic.xy --out out/
```

### Option B: Install the `xrd-analyzer` CLI entry point

```bash
python -m pip install -e .
xrd-analyzer examples/synthetic.xy --reference examples/reference.csv --export-profile --out out/with-ref/
```

### Common Usage Examples

```bash
python xrd.py input.xy --out out/
python xrd.py input.xy --range 15 75 --smooth 9 --snip 40 --height 20 --prominence 15 --distance 0.3 --wavelength 1.5406 --k 0.9 --out out/trial/
python xrd.py --help
```

---

## Input Formats

- Accepts `.xy`, `.txt`, and `.csv` two-column text files (`2theta`, `intensity`) delimited by whitespace, tabs, commas, or semicolons. Decimal points (`.`) are recommended; decimal commas are supported with semicolons, tabs, or whitespace pairs. Decodes UTF-8 (with or without BOM), UTF-16 (with BOM), GB18030, and CP1252.
- Leading text headers, blank lines and comments starting with `#`, `!`, `%` or `//` are skipped. A leading `;` followed by a numeric intensity in a semicolon-delimited scan can indicate a missing angle and is rejected. Malformed rows inside the data section raise an error with the 1-based line number. Scans require at least 3 strictly monotonic points within $[0^\circ, 180^\circ]$; descending scans are automatically reversed.
- Once a semicolon-delimited header or data row is seen, a subsequent row with a missing angle and numeric intensity (e.g., `;500`) is rejected with its line number rather than silently ignored as a comment. Text comments starting with `;` remain valid; use `#` for numeric comments.
- Binary `.raw` files must be exported to two-column text in instrument software first.
- `--reference` reads $2\theta$ values from **column 1** of a CSV file (extra columns are ignored as notes). Reference lines must match the scan wavelength; they never alter peak detection or constitute phase identification ([example format](examples/reference.csv)).

---

## CLI Options & Processing Pipeline

| Option | Default | Description |
|---|---|---|
| `--out` | `out` | Output directory (overwrites same-named outputs from previous runs) |
| `--reference FILE` | None | Overlay reference $2\theta$ lines (col 1, degrees) and report diagnostics without calibrating |
| `--export-profile` | Off | Export point-by-point `profile.csv` for external plotting in Excel or Origin |
| `--range LOW HIGH` | Full scan | Closed analysis window in degrees, applied **after** full-scan smoothing and SNIP |
| `--smooth N` | `0` | 2nd-order Savitzky–Golay filter (`0` disables; bare `--smooth` uses `9`; odd integer $\ge 5$) |
| `--snip N` | `40` | Maximum SNIP half-window in points (`0` disables; auto-clamped on short scans) |
| `--height H` | Auto | Minimum net peak height in input intensity units |
| `--prominence P` | Auto | Minimum peak prominence in input intensity units |
| `--distance D` | Auto | Minimum angular spacing in degrees (keeps taller peak on conflict; `--distance 0.3` restores fixed spacing) |
| `--wavelength L` | `1.5406` | X-ray wavelength in Å (default Cu Kα₁) |
| `--k K` | `0.9` | Scherrer shape factor $K$ |

1. **Baseline (`--snip`)**: decreasing-window linear SNIP from maximum half-window down to 1. If the baseline cuts into broad peaks, increase `--snip`; for pre-subtracted data, pass `--snip 0`.
2. **Thresholding (`--height`, `--prominence`)**: when omitted, set to $\max(8\hat{\sigma},\, 0.01\max(z),\, 10^{-12}\max(|y|))$, where $\hat{\sigma} = \mathrm{MAD}(\Delta y)/(0.67449\sqrt{2})$ is estimated over the full raw scan (skipped when fewer than 15 points).
3. **Adaptive spacing (`--distance`)**: strong peaks (prominence $\ge 10\%$ of max net intensity, contained within a single continuous scan segment) yield median half-prominence width $w_{\mathrm{med}}$; spacing is $\min(0.3^\circ,\, \max(5\,\Delta 2\theta_{\mathrm{med}},\, 4\,w_{\mathrm{med}}))$, defaulting to $0.3^\circ$ if no strong peak qualifies.
4. **Width verification**: reported FWHM uses half of net peak height with linear interpolation on the actual $2\theta$ axis. Keep smoothing off when comparing peak widths.

---

## Outputs & Diagnostics

- [peaks.csv](examples/peaks.csv): UTF-8-BOM CSV sorted by increasing $2\theta$. `intensity` is processed peak height; `relative_pct` scales the tallest retained peak to 100% (not integrated area).
- [annotated.png](examples/annotated.png): 300 dpi ($3000 \times 1950$ px) dual-panel figure; tallest peaks are labeled first to prevent text collisions while all peaks keep markers and CSV rows.
- [params.json](examples/params.json): input/reference paths and SHA-256 digests, requested and effective parameters, library versions, method conventions, warnings, and optional `reference_check`.
- Optional `profile.csv`: ascending $2\theta$, raw intensity, SNIP background, and net intensity.

### Reference Diagnostics (`--reference`)

When `--reference` is passed, `params.json["reference_check"]` evaluates deduplicated in-range reference angles against detected peaks within a $\pm 0.10^\circ$ search radius while requiring **strict $|\Delta 2\theta| < 0.05^\circ$** for a match:

| Status | Interpretation |
|---|---|
| `match` / `outside` | Mutual-unique pairing inside $\pm 0.10^\circ$, respectively inside or outside the strict $0.05^\circ$ cutoff (`delta_deg` = observed − reference) |
| `ambiguous` | Multiple candidate peaks in one reference window, or one peak shared by multiple reference windows (`delta_deg` omitted) |
| `missing` | No retained peak inside $\pm 0.10^\circ$ |

Warnings fire when (a) $\ge 5$ uniquely paired lines all shift to the same side with $|\overline{\Delta 2\theta}| \ge 0.05^\circ$, or (b) one or more `missing` reference lines have a detected peak within $\pm 0.30^\circ$ (flagging large offsets without widening the pairing window into Cu Kα₂ doublets).

### FWHM, Scan Gaps, and Scherrer Formula

Half-maximum crossings are interpolated strictly inside the peak's continuous sampling segment (a gap is detected when a step exceeds $5\times$ the larger of its immediate neighboring steps). Peaks missing a crossing (`incomplete`), sharing their half-maximum interval with another candidate peak (`overlap`), or lying within one initial FWHM of a SNIP-pinned raw scan endpoint (`edge`) retain `two_theta_deg` and `d_A` while leaving `fwhm_deg`, `beta_rad`, and `D_nm` blank.

With $\theta = 2\theta / 2$:

$$
d = \frac{\lambda}{2\sin\theta}, \qquad
\beta = \mathrm{FWHM}_{2\theta}\frac{\pi}{180}, \qquad
D_{\mathrm{nm}} = \frac{K\lambda_{\mathrm{\mathring A}}}{10\,\beta\cos\theta}.
$$

**`D_nm` is an apparent coherent diffraction domain size without instrumental broadening correction or microstrain separation**; it should not be equated directly to metallographic grain size. This tool does not perform profile fitting or Rietveld refinement.

---

## Synthetic Benchmark & Testing

[examples/synthetic.xy](examples/synthetic.xy) (step $0.02^\circ$) contains three Gaussian peaks on a curved background with seeded Gaussian noise (`seed=42`). Default CLI output:

| True $2\theta$ | Detected $2\theta$ | Position Error | True FWHM | Measured FWHM | Width Rel. Error |
|---:|---:|---:|---:|---:|---:|
| 24.37° | 24.36° | 0.01° | 0.320° | 0.32233° | 0.73% |
| 43.18° | 43.20° | 0.02° | 0.500° | 0.50106° | 0.21% |
| 65.23° | 65.26° | 0.03° | 0.700° | 0.70327° | 0.47% |

Formula check at $2\theta = 60^\circ$, $\mathrm{FWHM} = 0.2^\circ$, $\lambda = 1.5406$ Å, $K = 0.9$: $d = 1.5406$ Å, $\beta = \pi/900$ rad, $D \approx 45.866374$ nm.

```bash
python examples/generate.py
python xrd.py examples/synthetic.xy --reference examples/reference.csv --out examples/
python -m unittest discover -s tests -v
python -m pip install ruff
python -m ruff check .
```

[GitHub Actions](.github/workflows/tests.yml) runs all 31 tests and the example CLI on both Windows and Ubuntu with Python 3.11. The suite covers six-field `Result` unpacking and rollback after a partial file replacement. Ubuntu additionally runs Ruff, enforces the 600-line limit across all tracked Python files (including tests and reproduction), checks the editable package entry point and runs `python reproduce.py`. A separate Ubuntu check mutates the last benchmark row and verifies that validation fails before existing results are replaced.

The 600-line budget counts physical lines in all tracked `.py` files. [Ruff settings](pyproject.toml) permit compact guards and grouped imports and set a 136-character line limit.

The [five-scan analysis and auxiliary fits](validation/README.md#local-reproduction) are separate research checks. The 47-scan workflow does not refit pseudo-Voigt profiles.

## License

Released under the [MIT License](LICENSE). Copyright (c) 2026 raincury1223-ui.
