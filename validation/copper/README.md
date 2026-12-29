# Multi-Source Cu Kα LaB₆ & Si Cross-Validation

**In multiple published Cu Kα standard scans, systematic angular offsets are already present in the published intensity profiles and occur in both positive and negative directions.** In five of the 47 scans, the absolute value of the mean signed offset across all target reflections was at least 0.05° (`abs(mean_delta_deg)` in [summary.csv](summary.csv)). The D500 comparison assumes a Cu anode. Because 40 of the 47 scans come from two NIST certification batches (20 mounts each), the fraction 5/47 cannot be generalized as a laboratory-wide incidence rate. All analyses preserve the publisher's angle scale with no shifting, resampling, or calibration against reference lines.

![Per-scan mean offsets across 47 scans compared with Cu Kα₁ references and per-reflection offsets on Oxford IMC monochromatic diffractometers](overview.png)

[9 source files & SHA-256](sources.csv) · [Per-scan summary (47 rows)](summary.csv) · [Per-reflection table (827 rows)](peaks.csv) · [Original single-scan Cu investigation](../Cu-LaB6.md)

## Schema & Field Validation

[fields.json](fields.json) defines the exact ordered columns for the two benchmark tables (`summary.csv`, `peaks.csv`), the source manifest (`sources.csv`), and the three fixed reference tables (`La-ref.csv`, `La-660b-ref.csv`, `Si-ref.csv`). Before downloading or processing any scan, [reproduce.py](../../reproduce.py) checks all six CSV headers for exact column names, unit suffixes, order, and count; empty files, missing columns, duplicates, extras, or renamed headers abort immediately.

`sources.csv` must contain 9 distinct scan identifiers, cache filenames, and SHA-256 digests with HTTPS URLs matching the listed filenames and reference tables. Each fixed reference table stores strictly increasing finite `two_theta_deg,hkl` rows within $(0^\circ, 180^\circ)$, verified via the CLI's own reference parser.

## Reproducing From a Clean Clone

Every push and pull request runs `python reproduce.py` in the [Ubuntu GitHub Actions job](../../.github/workflows/tests.yml). The cache key hashes `sources.csv` and caches only the 9 raw source files—never derived `.xy` scans or result CSVs. Even on a cache hit, all 9 SHA-256 digests are re-verified and all 47 scans and 827 peak rows are recomputed and compared line-by-line against the committed benchmark tables.

```bash
git clone https://github.com/raincury1223-ui/xrd-peak-analyzer.git
cd xrd-peak-analyzer
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python reproduce.py
```

On the first run, [reproduce.py](../../reproduce.py) downloads the 9 raw source files, verifies every SHA-256 checksum before saving to `out/cross/`, writes all 47 two-column `.xy` scans into a staging directory at 17 significant digits, verifies exact round-trip readback through `xrd_core.io.read_scan`, and validates both output tables against `validation/copper/summary.csv` and `validation/copper/peaks.csv`. After both tables match completely, the script replaces output files in `out/cross/` one at a time. If a replacement raises an exception, the script attempts to restore previous files and remove newly installed ones. Concurrent readers can observe intermediate states. Recovery after process termination or a power failure is outside this guarantee. A successful run prints `summary.csv 47 OK` and `peaks.csv 827 OK`.

After running `reproduce.py`, individual scans can be inspected directly with the CLI:

```bash
python xrd.py out/cross/XP-La.xy --wavelength 1.5405929 --reference validation/copper/La-ref.csv --out out/xp-la
python xrd.py out/cross/EMP-Si.xy --wavelength 1.5405929 --reference validation/copper/Si-ref.csv --out out/emp-si
python xrd.py out/cross/CU-D500-La.xy --wavelength 1.5405929 --reference validation/copper/La-660b-ref.csv --out out/d500
```

## Sources & Scope of Evidence

| Source | Scans | Optics & Mounting Information |
|---|---:|---|
| [Oxford IMC](https://imc.site.ox.ac.uk/x-ray/learning-centre) | 5 | [Bruker D8](https://imc.site.ox.ac.uk/x-ray/instruments/bruker-d8-advance-eco) on glass-slide LaB₆; [X'Pert](https://imc.site.ox.ac.uk/x-ray/instruments/malvern-panalytical-xpert) and [Empyrean](https://imc.site.ox.ac.uk/x-ray/instruments/malvern-panalytical-empyrean-alpha-1) each measuring LaB₆ on a Si wafer spinner and Si on a glass-slide flat bracket |
| [NIST SRM 660c](https://data.nist.gov/od/id/mds2-2315) | 20 | Cu, post-specimen graphite analyzer, segmented scans (inter-segment gaps preserved without interpolation) |
| [NIST SRM 640f](https://data.nist.gov/od/id/mds2-2251) | 20 | Cu, pre-specimen Ge(111) monochromator, continuous scans |
| [GSAS-II wide-angle tutorial](https://advancedphotonsource.github.io/GSAS-II-tutorials/CWInstDemo/FindProfParamCW.html) | 1 | Historical ID `APS-La`; tutorial specifies Cu radiation, while originating lab and SRM lot are unverified (compared against 660c) |
| [xrayutilities example](https://github.com/dkriegner/xrayutilities/blob/deff08fbe98d5995513757b7a6d57cffe21b9a3f/examples/simpack_powdermodel.py) | 1 | Historical ID `CU-D500-La` (`D500` from filename); exact lab, anode, lot, and link to [related paper](https://journals.iucr.org/j/issues/2015/02/00/po5035/index.html) are unconfirmed in the file itself (compared under Cu + 660b assumptions) |

The primary analysis covers the **45 scans** from Oxford IMC and NIST with explicit institutional and SRM documentation. The remaining 2 scans retain continuity with prior benchmarks without inflating the count of independent laboratories. Excluded candidates: a Bruker UXD file whose header explicitly states `_ANODE = Co` (`meixide/xRay_spectra`), and a `oneXRD` test `.xrdml` lacking verifiable laboratory/instrument provenance.

GSAS STD angles are reconstructed from the `BANK` start and step with intensities taken from the last six characters of each 8-character field. NIST CIF files are analyzed strictly from the `*_meas` block (`_pd_proc_2theta_corrected` and `_pd_proc_intensity_total`), noting that `_pd_proc_2theta_corrected` is a publisher-processed coordinate rather than an unprocessed raw goniometer readout. The `*_calc` block is used only as a same-source reference in `nist_calc_max_deg`.

## Reference Angles & Summary Counts

Cubic reference positions are computed as $2\arcsin(\lambda\sqrt{h^2+k^2+l^2}/(2a))$ with Cu Kα₁ $\lambda = 1.5405929$ Å, without temperature or displacement adjustments:

| Reference Table | Lattice Parameter $a$ (Å) | Authority |
|---|---:|---|
| [La-ref.csv](La-ref.csv) | 4.156826 | [NIST SRM 660c Table 1](https://tsapps.nist.gov/srmext/certificates/660c.pdf#page=4) |
| [Si-ref.csv](Si-ref.csv) | 5.431144 | [NIST SRM 640f Table 1](https://tsapps.nist.gov/srmext/certificates/archives/640f.pdf#page=3) |
| [La-660b-ref.csv](La-660b-ref.csv) | 4.15689 | [SRM 660b comparison value](https://www.nist.gov/system/files/documents/mml/1-0_RVonDreele_APD_IV.pdf#page=2) (used for D500 example only) |

Peaks are detected independently using default parameters. For auditing, the tallest net peak within $\pm 0.6^\circ$ of each reference line is compared against the first raw-intensity maximum in that window. CLI diagnostics retain the mutual-unique $\pm 0.10^\circ$ pairing rule, rounding $\Delta 2\theta$ to 12 decimal places before checking $|\Delta 2\theta| < 0.05^\circ$ (exact $0.05^\circ$ is excluded). Per-scan means in `summary.csv` cover all target reflections, whereas `params.json` reports the mean over uniquely paired lines only.

| Scan / Batch | Target Lines | Unique Pairs | Strict Matches (<0.05°) | Mean Offset (°) |
|---|---:|---:|---:|---:|
| Oxford D8-La | 13 | 13 | 0 | +0.06991 |
| Oxford XP-La | 24 | 15 | 7 | −0.07785 |
| Oxford EMP-La | 24 | 9 | 2 | −0.11687 |
| Oxford XP-Si | 11 | 11 | 10 | +0.03096 |
| Oxford EMP-Si | 11 | 11 | 11 | −0.00452 |
| NIST 660c (20 scans) | 480 | 480 | 460 | +0.00856 to +0.05273 |
| NIST 640f (20 scans) | 220 | 220 | 220 | −0.02160 to −0.00742 |
| **Primary subtotal (45)** | **783** | **759** | **710** | |
| GSAS-II tutorial (`APS-La`) | 20 | 20 | 5 | −0.05784 |
| D500 example (`CU-D500-La`) | 24 | 24 | 24 | +0.00514 |
| **All scans (47)** | **827** | **803** | **739** | |

### Interpreting the Offsets & Algorithm Boundaries

- **Oxford IMC setup contrast**: On both monochromatic instruments (X'Pert Alpha1 and Empyrean Alpha 1), the two LaB₆ scans share a very similar $\cos\theta$ slope ($B \approx -0.218^\circ$), which shifts sharply when switching to the Si scans on the glass-slide flat bracket ($B \approx -0.071^\circ$). Because both the material and sample holder changed together, specimen-height effects cannot be isolated strictly from these files alone. `summary.csv` records empirical $c + B\cos\theta$ fits and leave-one-out RMSE across four models (`const`, `cos`, `const+cos`, `const+tan`) for trend comparison only—never for calibration.
- **NIST repeatability**: Per-scan mean offsets correlate strongly with the CIF-refined `_pd_spec_vertical_displacement_mm` ($r = -0.9986$ for 660c; $r = -0.9153$ for 640f). Because those displacements come from same-pattern refinements rather than independent mechanical metrology, they are consistent with [specimen-displacement and zero-offset models](https://journals.iucr.org/j/issues/1999/01/00/gl0561/index.html) without uniquely isolating a single cause. All 220 NIST 640f reflections fall within $0.05^\circ$, with `N640-20181018_115623` averaging −0.02160°.
- **Peak-finding fidelity & width guards**: All 827 target windows contain a detected peak, and **825/827** match the first raw-intensity maximum exactly. The only two 0.01° differences (`N660-500b` and `N660-700a` first peak) occur at exact two-point flat-top ties broken by the slightly sloped SNIP baseline. Varying SNIP half-window across `0, 20, 40, 80` shifts only 5 of 827 lines (max 0.015°). Thirteen NIST 660c `(110)` reflections had multiple candidate maxima inside the half-height interval. The observed separations (0.06° to 0.08°) are consistent with the expected Cu Kα doublet spacing of about 0.078° at this angle, using the [wavelengths in the doublet check](../Cu-LaB6.md#independent-doublet-fit-check). The `overlap` flag suppresses FWHM and $D_{\mathrm{nm}}$ but cannot identify the components.
- **Documented boundaries**: `XP-La` and `EMP-La` have 9 and 15 reflections shifted beyond the $\pm 0.10^\circ$ pairing radius while still having detected peaks inside $\pm 0.30^\circ$, triggering the large-offset warning. `CU-D500-La` yields 25 extra low-angle peaks below 18° in a high-variance background tail; passing `--range 18 150` removes them while leaving all 24 LaB₆ peaks unchanged.
