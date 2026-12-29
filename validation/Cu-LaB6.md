# Why Laboratory Cu Kα LaB₆ Matched Only 5/20 Within 0.05°

**All 20 primary peaks were detected.** Measured as $2\theta_{\mathrm{obs}} - 2\theta_{\mathrm{ref}}$, every reflection shifts to lower angle, spanning −0.07539° to −0.03351° with a mean of −0.05784°. Under the strict $|\Delta| < 0.05^\circ$ cutoff, 5 pass and 15 exceed the threshold. The five lowest-angle lines average −0.07110°, while the five highest-angle lines average −0.04387°. The raw intensity profile already exhibits this exact trend; neither SNIP background subtraction nor default peak picking introduced the offset.

![Left: signed offsets of raw maxima and independent Cu Kα₁ doublet fits. Right: a weak probable Kα₂ satellite near 37.44° lies closer to the reference line than the primary peak.](cu_offsets.png)

[20-row per-peak diagnostics](cu_diagnostics.csv) · [Raw sources & SHA-256](sources.csv) · [5-scan APS validation](README.md) · [47-scan multi-source Cu cross-validation](copper/README.md)

## Checking Input Reconstruction & Reference Scale

The [GSAS-II wide-angle tutorial](https://advancedphotonsource.github.io/GSAS-II-tutorials/CWInstDemo/FindProfParamCW.html) specifies [NIST660CBI.gsas](https://github.com/AdvancedPhotonSource/GSAS-II-tutorials/blob/a9218206342c50ea89ae6442d4edc5760cad08b4/MDtutorials/CWInstDemo/data/NIST660CBI.gsas), laboratory Cu Kα radiation, and 20 reflections (calibration constants from earlier sections of that tutorial belong to a different scan and cannot be transferred).

- Following [GSAS-II's STD reader](https://github.com/AdvancedPhotonSource/GSAS-II/blob/dba7ffb13acc41c1d2d8d054c3c0351710fb7b93/GSASII/imports/G2pwd_fxye.py#L157-L209), angles reconstruct as $2\theta_j = 15.0066 + 0.0131303j$ degrees with intensities from the last six digits of each 8-character field. All 8,378 intensities match the converted two-column file identically (angle difference $< 10^{-10}$ deg).
- External reference angles use [NIST SRM 660c Table 1](https://tsapps.nist.gov/srmext/certificates/660c.pdf#page=4) ($a = 4.156826$ Å at 22.5 °C, Cu Kα₁ $\lambda_1 = 1.5405929$ Å), matching tabulated three-decimal angles within 0.0005° and yielding 5/20 under either table.
- Switching $\lambda$ to the CLI default 1.5406 Å changes reference angles by at most 0.00093°; switching to [SRM 660a](https://tsapps.nist.gov/srmext/certificates/archives/660a.pdf) ($4.1569162$ Å) changes them by at most 0.00438°—both far smaller than the observed −0.058° shift.

## Separating Peak Finding, Cu Kα Doublets, and Measurement Offsets

Direct raw-intensity maxima in disjoint $\pm 0.6^\circ$ windows match the default CLI peak positions 20/20 identically. Varying individual processing steps confirms algorithmic stability:

| Processing check | Difference from raw maxima | Strict matches against the reference (<0.05°) |
|---|---|---:|
| Default spacing 0.30°, SNIP 40 pts | Identical on all 20 lines | 5/20 |
| SNIP off, 20 pts, or 80 pts | Identical on all 20 lines | 5/20 each |
| Spacing 0.65° | Identical on all 20 lines | 5/20 |
| Savitzky–Golay 5 pts or 9 pts | At most 1 sampling step | 5/20, 4/20 |

The two comparisons below use different baselines. Each entry is the arithmetic mean over 20 lines, with the indicated baseline subtracted from the reported position. The strict count uses the absolute offset from the reference for each line.

| Reported position | Mean difference from raw maximum (°) | Mean offset from reference (°) | Strict matches |
|---|---:|---:|---:|
| Raw maximum or default CLI | 0.00000 | −0.05784 | 5/20 |
| Fitted Kα₁ center, free height ratio | −0.00374 | −0.06158 | 5/20 |
| Fitted Kα₁ center, height ratio fixed at 0.5 | −0.00477 | −0.06261 | 5/20 |

**Why does `--distance 0` appear to improve matching to 7/20?** Retained peaks jump from 26 to 36. Naive nearest-peak matching picks secondary peaks to the right of 37.4425°, 43.5074°, and 48.9584°, pulling two of them inside 0.05°. Predicted [Cu Kα₂ positions ($\lambda_2 = 1.54443$ Å)](https://ywcmatsci.yale.edu/sites/default/files/files/s10832-021-00263-6.pdf#page=4) from the measured primary peaks lie within 0.00462°, 0.00866°, and 0.01162° (<1 step) of those three secondary peaks. As shown in Panel B, the primary peak at 37.3675° is flanked by a probable Kα₂ satellite at 37.4594° that happens to sit closer to the Kα₁ reference line (37.4425°). Rather than inflating matches with satellites, `compare_reference` flags multi-candidate windows as `ambiguous` (with `--distance 0`, 4 windows become ambiguous and the remaining 16 unique pairs still yield 5/16).

### Independent Doublet-Fit Check

For validation only, unweighted SciPy `curve_fit` modeled each $\pm 0.8^\circ$ raw-intensity window with linear background plus shared-width/shared-mixing pseudo-Voigt Kα₁/Kα₂ components:

$$
I(x) = b + m(x-c) + H\bigl[V(x; c, w, \eta) + r\,V(x; c_2, w, \eta)\bigr], \quad
c_2 = 2\arcsin\!\left(\frac{\lambda_2}{\lambda_1}\sin\frac{c}{2}\right).
$$

Here $V$ is the [unit-height pseudo-Voigt profile](README.md#fwhm-cross-check-against-pseudo-voigt-fitting). With angles in degrees, use $\lambda_1=1.5405929$ Å and $\lambda_2=1.54443$ Å and convert angles for the trigonometric functions. For each raw maximum $p$, center the window on $p$ and initialize $c=p$ with bounds $p\pm0.10^\circ$. Start $w$ at 0.09° with bounds [0.02°, 0.25°], $\eta$ at 0.5 with bounds [0, 1], and the height ratio $r$ at 0.5 with bounds [0.2, 0.8]. Initialize $H$ at the intensity range and $b$ at the window minimum, both constrained to be nonnegative. Start the unconstrained slope $m$ at zero. The first fitted ratio reached the lower bound of 0.2, so that estimate is constraint-limited. The fixed-ratio sensitivity check removes $r$ from the free parameters. [Reproduce the fits](README.md#auxiliary-fit-checks) separately from the 47-scan benchmark.

Widening windows to $\pm 1.0^\circ$ shifts Kα₁ centers by at most 0.000154°; fixing $r = 0.5$ shifts them by at most 0.00910°. All 20 lines remain negatively shifted with 5/20 inside 0.05°. The CLI never rewrites peak positions or Scherrer sizes from this diagnostic fit.

## Leave-One-Out Trend Comparison

Leave-one-out cross-validation RMSE across the 20 signed offsets ($\theta = 2\theta_{\mathrm{ref}}/2$, trend comparison only, with no calibration applied):

| Offset Model | Raw Maxima LOO-RMSE (°) | Doublet-Fit Kα₁ LOO-RMSE (°) |
|---|---:|---:|
| Constant (zero error only) | 0.01176 | 0.01502 |
| $A\tan\theta$ (first-order wavelength/lattice scale error) | 0.03751 | 0.04241 |
| $B\cos\theta$ (flat-plate specimen displacement) | 0.00430 | 0.00263 |
| Constant + $B\cos\theta$ | 0.00447 | 0.00157 |
| Constant + $A\tan\theta$ | 0.00429 | 0.00172 |

In flat-plate Bragg–Brentano geometry, specimen displacement produces $\Delta(2\theta) \simeq -2(s/R)\cos\theta$, where the shift is in radians, $s$ is the signed sample displacement along the surface normal and $R$ is the diffractometer radius in the same length units. The sign convention here gives a negative shift for positive $s$. This model is consistent with the decrease in offset magnitude. Because zero error, specimen displacement, and lattice/wavelength terms correlate strongly ([IUCr refinement guidelines](https://journals.iucr.org/j/issues/1999/01/00/gl0561/index.html)), a single scan confirms a systematic shift without uniquely separating individual mechanical parameters.

## Reproduction Commands

Generate `out/real/Cu.xy` via [validation/README.md](README.md#local-reproduction) and run:

```bash
python xrd.py out/real/Cu.xy --wavelength 1.5405929 --reference validation/cu_diagnostics.csv --out out/cu
python xrd.py out/real/Cu.xy --wavelength 1.5405929 --reference validation/cu_diagnostics.csv --distance 0 --out out/cu-all
python -m unittest discover -s tests -v
```

| Dataset | Nearest Peak <0.05° | Unique Pairs | Unique & <0.05° | Ambiguous |
|---|---:|---:|---:|---:|
| 3844 | 24/24 | 24 | 24 | 0 |
| 6231 | 7/7 | 3 | 3 | 4 |
| 8714 | 14/14 | 7 | 7 | 7 |
| 8716 | 14/14 | 7 | 7 | 7 |
| Cu (default) | 5/20 | 20 | 5 | 0 |
| Cu (`--distance 0`) | 7/20 | 16 | 5 | 4 |
