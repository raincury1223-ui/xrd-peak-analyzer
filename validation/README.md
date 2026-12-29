# Validation on Five Experimental Powder XRD Scans

Follow-up checks in [Cu-LaB6.md](Cu-LaB6.md) confirmed byte-for-byte identical `peaks.csv` across all five scans. This page preserves the historical nearest-peak metrics; the newer `--reference` diagnostic additionally enforces mutual-unique pairing to flag overlapping windows for manual review.

Using a fixed 0.3° minimum spacing across all scans suppressed resolved narrow reflections—for example, two Jadarite reflections separated by only 0.068° (7.446° and 7.514°, direct FWHM 0.00826° and 0.00801°). Adaptive spacing derived from strong-peak widths recovers both peaks without changing thresholding rules.

![Left: zoomed net Jadarite profile showing close-peak recovery. Right: signed peak-position residuals across all five scans.](comparison.png)

[Raw sources & SHA-256](sources.csv) · [5-scan summary](summary.csv) · [79-line per-peak table](matches.csv) · [24-peak FWHM comparison](widths.csv)

## Fixed vs. Adaptive Spacing Results

Both versions were run on full scans with smoothing off, SNIP half-window 40 points, automatic height/prominence, and each scan's documented wavelength (no angle calibration). A reference line is counted as matched when its nearest detected peak satisfies $|2\theta_{\mathrm{obs}} - 2\theta_{\mathrm{ref}}| < 0.05^\circ$ (verified to reuse no peak twice within any scan).

| Scan | Points | Wavelength (Å) | Auto Distance (°) | Detected Peaks (Old → New) | Reference Hits (Old → New) | Mean Abs. Error (°) |
|---|---:|---:|---:|---:|---:|---:|
| 3844 · LaB₆ SRM 660a | 132,992 | 0.413128 | 0.02346 | 39 → 39 | 24/24 → 24/24 | 0.00034 |
| 6231 · Jadarite | 49,497 | 0.413529 | 0.03421 | 43 → 130 | 5/7 → 7/7 | 0.00925 |
| 8714 · Sucrose powder | 49,493 | 0.413259 | 0.02059 | 41 → 130 | 9/14 → 14/14 | 0.03212 |
| 8716 · Ground sucrose | 49,494 | 0.413259 | 0.02225 | 39 → 113 | 9/14 → 14/14 | 0.03227 |
| Cu · Lab LaB₆ | 8,378 | 1.5405929 | 0.30000 | 26 → 26 | 5/20 → 5/20 | 0.05784 |

**Interpreting `52/79 → 64/79`.** This measures coverage of designated reference reflections, not full-pattern precision (additional peaks are unlabeled). Because adaptive spacing was designed after inspecting these scans, this table is a development validation rather than a blind holdout. Under a tighter 0.02° cutoff, 32/79 fall inside the window.

## Data Provenance & Reference Lines

Raw scans come from the Advanced Photon Source [GSAS-II tutorials repository at commit `a921820`](https://github.com/AdvancedPhotonSource/GSAS-II-tutorials/tree/a9218206342c50ea89ae6442d4edc5760cad08b4): the first four from the [11-BM Fit Peaks tutorial](https://advancedphotonsource.github.io/GSAS-II-tutorials/FitPeaks/Fit%20Peaks.htm) and the fifth from the [CW Instrument Parameters tutorial](https://advancedphotonsource.github.io/GSAS-II-tutorials/CWInstDemo/FindProfParamCW.html). Only derived tables, URLs, and SHA-256 digests are stored in this repository.

- **3844 (LaB₆ SRM 660a)**: 24 reflections from [NIST SRM 660a](https://tsapps.nist.gov/srmext/certificates/archives/660a.pdf) ($a = 4.1569162$ Å) converted to the header wavelength (0.413128 Å); max absolute deviation 0.00108°.
- **6231 (Jadarite, 295 K)**: all 7 powder $d$-spacings from [Handbook of Mineralogy](https://www.handbookofmineralogy.org/pdfs/jadarite.pdf). The candidate near 10.580° is flagged `overlap` (width and $D$ omitted).
- **8714 & 8716 (Sucrose, 100 K)**: 14 lines with relative intensity $\ge 20$ from [NBS Monograph 25, Sec. 11, pp. 66–67](https://www.govinfo.gov/content/pkg/GOVPUB-C13-77345a4ae8aaffbb4f8366c763a5de89/pdf/GOVPUB-C13-77345a4ae8aaffbb4f8366c763a5de89.pdf#page=72) (measured at 25 °C; thermal contraction shifts the 100 K scans toward higher angle). Across both scans, mutual-nearest peaks within 0.003° rose from 33 to 110.
- **Cu (`NIST660CBI.gsas`)**: compared against [NIST SRM 660c](https://tsapps.nist.gov/srmext/certificates/660c.pdf) ($a = 4.156826$ Å, $\lambda = 1.5405929$ Å); detailed in [Cu-LaB6.md](Cu-LaB6.md).

## FWHM Cross-Check Against Pseudo-Voigt Fitting

For all 24 peaks of `3844`, raw-intensity windows ($\pm 0.06^\circ$) were independently fit with SciPy `curve_fit` using linear background plus a pseudo-Voigt profile:

$$
I(x) = b + m(x-c) + H\left[(1-\eta)e^{-4\ln(2)u} + \frac{\eta}{1+4u}\right], \quad u = \left(\frac{x-c}{w}\right)^2.
$$

Direct interpolated FWHM values from `xrd_core` agreed with fitted $w$ to a median absolute relative difference of **0.34%** (max **1.37%**; see [widths.csv](widths.csv)). This validates width-measurement consistency; without instrumental broadening correction, it does not validate absolute Scherrer crystallite sizes.

## Local Reproduction

Download the five files in [sources.csv](sources.csv) into `out/real/` as raw bytes (preserving line endings so SHA-256 digests match) and run from the repository root:

```python
import csv
import hashlib
from pathlib import Path
import numpy as np
from xrd_core.processing import analyze

root = Path("out/real")
refs = list(csv.DictReader(open("validation/matches.csv", encoding="utf-8")))
scans = list(csv.DictReader(open("validation/sources.csv", encoding="utf-8")))
for s in scans:
    name = s["scan"]
    raw = (root / s["url"].split("/")[-1]).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == s["sha256"]
    lines = raw.decode("latin1").splitlines()
    i = next(i for i, line in enumerate(lines) if line.startswith("BANK"))
    bank, body = lines[i].split(), lines[i + 1:]
    if name == "Cu":
        y = np.array([int(t[j + 2:j + 8]) for t in body for j in range(0, 80, 8) if t[j:j + 8].strip()])
        x = (float(bank[5]) + np.arange(len(y)) * float(bank[6])) / 100
    else:
        angle, y = np.loadtxt(body, usecols=(0, 1)).T
        x = angle / 100
    assert len(x) == int(s["points"]) == int(bank[2])
    np.savetxt(root / f"{name}.xy", np.c_[x, y], fmt="%.12g")
    reference = np.array([float(t["ref_2theta_deg"]) for t in refs if t["scan"] == name])
    for gap in (0.3, None):
        r = analyze(x, y, wavelength=float(s["wavelength_A"]), distance=gap)
        peaks = np.array([p["two_theta_deg"] for p in r.peaks])
        idx = abs(peaks[:, None] - reference).argmin(axis=0)
        ok = abs(peaks[idx] - reference) < 0.05
        assert len(set(idx[ok])) == ok.sum()
        print(name, r.effective["distance"], len(peaks), ok.sum(), "/", len(reference))
```

```bash
python xrd.py out/real/6231.xy --wavelength 0.413529 --distance 0.3 --out out/fixed
python xrd.py out/real/6231.xy --wavelength 0.413529 --out out/adaptive
```
