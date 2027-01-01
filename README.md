# Traced sheets and marks, carried from old scans to the rebuilt ones

*Part of my **Vesuvius Challenge** open-source portfolio: [vesuvius-worklog](https://github.com/mh0pe/vesuvius-worklog) · [fast-ink-maps](https://github.com/mh0pe/fast-ink-maps) · [vesuvius-accelerators](https://github.com/mh0pe/vesuvius-accelerators) · [vesuvius-hunt-skill](https://github.com/mh0pe/vesuvius-hunt-skill) · [**marks-between-scans**](https://github.com/mh0pe/marks-between-scans) · [cut-and-rejoin](https://github.com/mh0pe/cut-and-rejoin) · [faster-herculex](https://github.com/mh0pe/faster-herculex) · [awesome-project-vesuvius](https://github.com/mh0pe/awesome-project-vesuvius) · [Research Preprints](https://github.com/mh0pe/vesuvius-worklog/tree/main/papers)*

[![CI](https://github.com/mh0pe/marks-between-scans/actions/workflows/ci.yml/badge.svg)](https://github.com/mh0pe/marks-between-scans/actions/workflows/ci.yml)
[![Coverage](assets/coverage.svg)](https://github.com/mh0pe/marks-between-scans/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.12+](https://img.shields.io/badge/Python-3.12%2B-3776AB.svg)](https://www.python.org/)

> **Companion research preprints:**
> - **21** — [Local sub-voxel surface transfer across rebuilt CT volumes](https://github.com/mh0pe/vesuvius-worklog/blob/main/papers/21-local-sheet-registration-across-rebuilt-ct-scans.md) ([PDF](https://github.com/mh0pe/vesuvius-worklog/blob/main/papers/pdf/21-local-sheet-registration-across-rebuilt-ct-scans.pdf) · [TeX](https://github.com/mh0pe/vesuvius-worklog/blob/main/papers/latex/21-local-sheet-registration-across-rebuilt-ct-scans.tex))
> - **02** — [Negative controls for cross-resolution confirmation](https://github.com/mh0pe/vesuvius-worklog/blob/main/papers/02-negative-controls-cross-resolution-ink.md) ([PDF](https://github.com/mh0pe/vesuvius-worklog/blob/main/papers/pdf/02-negative-controls-cross-resolution-ink.pdf) · [TeX](https://github.com/mh0pe/vesuvius-worklog/blob/main/papers/latex/02-negative-controls-cross-resolution-ink.tex))
> - **08** — [Repeatability of letter identifications after retracing](https://github.com/mh0pe/vesuvius-worklog/blob/main/papers/08-repeatability-of-letter-identifications-after-retracing.md) ([PDF](https://github.com/mh0pe/vesuvius-worklog/blob/main/papers/pdf/08-repeatability-of-letter-identifications-after-retracing.pdf) · [TeX](https://github.com/mh0pe/vesuvius-worklog/blob/main/papers/latex/08-repeatability-of-letter-identifications-after-retracing.tex))
> - **00** — [Reassessment of 1,109 methods set aside](https://github.com/mh0pe/vesuvius-worklog/blob/main/papers/00-reassessment-of-methods-set-aside.md) ([PDF](https://github.com/mh0pe/vesuvius-worklog/blob/main/papers/pdf/00-reassessment-of-methods-set-aside.pdf) · [TeX](https://github.com/mh0pe/vesuvius-worklog/blob/main/papers/latex/00-reassessment-of-methods-set-aside.tex))

On 23 December 2026 the Vesuvius Challenge published rebuilt X-ray micro-CT (computed tomography) reconstructions (`vctomo-pag1000`), made again from the same raw X-ray projections as its earlier scans. They show carbonized papyrus fibers more clearly, but their voxel coordinates shifted: **a sheet traced on an old scan lies 9 to 42 voxels away from its papyrus on the rebuilt one** (median displacement across each of nine published sheets). Copying old coordinates straight over often lands on another papyrus layer.

This toolkit transfers traced 3D surface coordinate meshes (`tifxyz` folders containing `x.tif`, `y.tif`, `z.tif`, `meta.json`, and optional `mask.png`) to the rebuilt scans, reading directly from local OME-Zarr folders or `vc-delta3d`-compressed 3D CT volumes (`.vcd3d.zarr`) in the public store. [`move_sheet.py`](move_sheet.py) estimates local 3D shifts in small `72³`-voxel cubes along the sheet and records leave-one-out (`LOO`) validation error—holding out one in five measured sites and predicting each shift solely from neighboring cubes—in `report.json`. [`check_scrolls.py`](check_scrolls.py) is the 18-scroll validation suite behind it: across 1,047 sites on 18 scrolls, nine places in ten are found again within **0.09 to 0.34 voxel**, or within **0.12 to 0.54 voxel** when an independent `scikit-image` phase-correlation method measures where each place lies.

![A published sheet of PHerc. 814](pictures/PHerc0814-20260226113324.jpg)

*Left: a published sheet of PHerc. 814 on the scan it was traced on. Middle: the same numbers on the rebuilt scan. Right: moved with this program. Each picture is 200 voxels wide.*

```mermaid
flowchart TB
    subgraph S1["1. Measure Local 3D Shifts"]
        direction LR
        A["Old + Rebuilt Scan + tifxyz"] --> B["Coarse Match (160-vox, 8 heights)"]
        B --> C["Local 3D Fit (72-vox, r at least 0.85)"]
    end
    subgraph S2["2. Filter, Transfer, and Validate"]
        direction LR
        D["Outlier Filter + Weighted Shift"] --> E["Moved tifxyz + mask.png (200-vox cap)"]
        E --> F["report.json (1-in-5 LOO) + show_sheet.py Slice"]
    end
    S1 --> S2
```

## Table of Contents

- [Visual Slice Comparisons](#visual-slice-comparisons)
- [What was found](#what-was-found)
  - [18 scrolls, 60 places each (pooled n = 1,047 sites)](#18-scrolls-60-places-each-pooled-n--1047-sites)
  - [Pooled summary across all 1,047 sites (`results/places.csv`)](#pooled-summary-across-all-1047-sites-resultsplacescsv)
  - [Nine published sheets, moved (total 2,197 s = 36.6 min on 8 processors)](#nine-published-sheets-moved-total-2197-s--366-min-on-8-processors)
  - [Additional carried sheets, sharpness, and downstream ink test (`results/downstream_and_sharpness.csv`)](#additional-carried-sheets-sharpness-and-downstream-ink-test-resultsdownstream_and_sharpnesscsv)
- [Prerequisites](#prerequisites)
- [Installation & Quick Start](#installation--quick-start)
  - [Example `moved/report.json` output schema](#example-movedreportjson-output-schema)
  - [CLI tools and reference files](#cli-tools-and-reference-files)
- [Multi-resolution landmark and 3D field registration](#multi-resolution-landmark-and-3d-field-registration)
- [Docker](#docker)
- [How it works](#how-it-works)
- [Scope, Limits & Comparable Methods](#scope-limits--comparable-methods)
  - [When not to use this](#when-not-to-use-this)
- [Contributing & Support](#contributing--support)
- [Credit, Data & License](#credit-data--license)
- [How it was made](#how-it-was-made)

## Visual Slice Comparisons

Side-by-side CT slice comparisons included under `pictures/` (all derived from Vesuvius Challenge open data under `CC BY-NC 4.0`; see [`DATA.md`](DATA.md)). Two panel layouts are used: **3-panel strips** (`1800×596`, `200` vox per tile) generated by [`show_sheet.py`](show_sheet.py) and **2×2 grids** (`1219×1252`) comparing local shift against a single scroll-wide fit.

| Scroll & Sheet | Layout | Credit / Origin | Displacement & Error | Slice |
|---|---|---|---|---|
| **PHerc. 814** (`20260226113324`) | 3-panel strip | Published sheet (maker unnamed in `metadata.json`) | Moved `42.1` vox median (`39.2 to 44.6`); LOO `0.05 / 0.09` vox (mid / p90) | [Full JPG](pictures/PHerc0814-20260226113324.jpg) |
| **PHerc. 211** (`20261028201525`) | 3-panel strip | **Priyank Aranke** (First Letters Prize, PHerc. 211) | Moved `22.0` vox median (`19.5 to 24.2`); LOO `0.04 / 0.06` vox (mid / p90) | [Full JPG](pictures/PHerc0211-20261028201525.jpg) |
| **PHerc. 343** (`20261007213123`) | 3-panel strip | **Erwin Nieuwlaar** (First Letters Prize, PHerc. 343) | Moved `22.0` vox median (`19.2 to 25.1`); LOO `0.15 / 0.33` vox (mid / p90) | [Full JPG](pictures/PHerc0343-20261007213123.jpg) |
| **PHerc. 1203** (`j161`) | 2×2 grid | Traced sheet on old & rebuilt open-data scans | Median error `11.7` vox copied vs `0.22` vox global fit vs local shift | [Full JPG](pictures/PHerc1203_j161.jpg) |
| **PHerc. 1218** (`j46`) | 2×2 grid | Traced sheet on old & rebuilt open-data scans | Median error `31.4` vox copied vs `0.58` vox global fit vs local shift | [Full JPG](pictures/PHerc1218_j46.jpg) |

*Neither named maker (Priyank Aranke, Erwin Nieuwlaar) has reviewed or endorsed this work.*

**Published sheets — 3-panel strips** (*left: `old scan, as traced` in green · middle: `rebuilt scan, same numbers` in red · right: `rebuilt scan, moved` in green; each panel `200` voxels wide*):

[![PHerc. 814 sheet comparison](pictures/PHerc0814-20260226113324.jpg)](pictures/PHerc0814-20260226113324.jpg)

*PHerc. 814 (`20260226113324`, unnamed maker) — moved `42.1` vox median (`39.2 to 44.6`); LOO `0.05 / 0.09` vox (mid / p90).*

[![PHerc. 211 sheet comparison](pictures/PHerc0211-20261028201525.jpg)](pictures/PHerc0211-20261028201525.jpg)

*PHerc. 211 (`20261028201525`, by **Priyank Aranke**) — moved `22.0` vox median (`19.5 to 24.2`); LOO `0.04 / 0.06` vox (mid / p90).*

[![PHerc. 343 sheet comparison](pictures/PHerc0343-20261007213123.jpg)](pictures/PHerc0343-20261007213123.jpg)

*PHerc. 343 (`20261007213123`, by **Erwin Nieuwlaar**) — moved `22.0` vox median (`19.2 to 25.1`); LOO `0.15 / 0.33` vox (mid / p90).*

**Traced sheets — 2×2 grids** (*top-left: `our scan` in green · top-right: `rebuilt, same numbers` in red · bottom-left: `rebuilt, one fit for the scroll` in amber · bottom-right: `rebuilt, measured on the spot` in green*):

| PHerc. 1203 (`j161`) | PHerc. 1218 (`j46`) |
|---|---|
| [![PHerc. 1203 j161 slice comparison](pictures/PHerc1203_j161.jpg)](pictures/PHerc1203_j161.jpg) | [![PHerc. 1218 j46 slice comparison](pictures/PHerc1218_j46.jpg)](pictures/PHerc1218_j46.jpg) |
| Median error `11.7` vox copied vs `0.22` vox global fit vs local shift | Median error `31.4` vox copied vs `0.58` vox global fit vs local shift |

## What was found

**1. One transform for a whole scroll lands on the right sheet, but about a voxel off.** The rebuilt scans are stretched in height, by 2.6 to 2.9 voxels in 1,000 where a voxel is 9.4 microns and by 3.2 to 3.4 where it is 8.6. One transform takes that out. What is left changes from place to place, on most scrolls mostly in height. Nine places in ten are within 0.41 to 1.42 voxels with a straight-line transform, and within 0.36 to 1.46 with a smooth warp through all other places.

**2. Estimating the shift locally reduced the residual displacement.** With the shift measured in cubes around a place, never in the place itself, nine places in ten are within 0.09 to 0.34 voxel, 2.5 to 8.5 times closer than the better of the two transforms. Measured by a second method and another program (scikit-image), they stay within half a voxel on 17 of 18 scrolls. PHerc. 175B just misses, at 0.54.

**3. Some papyrus is missing on the rebuilt scans, mainly on PHerc. 343P.** Of 60 places drawn on each scroll, 12 on PHerc. 343P and one on PHerc. 1203 are empty there. Another 14, on nine scrolls, were left out because less than 90 in 100 of the cube is filled. Between 10 and 90 in 100 still is, and five of the 14 are cut on the old scan too.

**Correction, 1 January 2027.** No measured place on the two whole sheets of PHerc. 9B lost its papyrus. This page used to say that one in seven did. At those 811 of 5,811 places it is the old scan that is masked (at 748 only the old one, at 63 both), so there was nothing to compare. [`move_sheet.py`](move_sheet.py) now counts the two scans apart. It leaves a cell empty if nothing within 200 voxels of it could be measured, and zeroes lost cells in a companion `mask.png` when present.

![90th-percentile displacement error across 18 scrolls](results/scroll-errors.png)

*90th-percentile displacement error (voxels, lower is better) across 18 scrolls (`n = 1,047` sites). Vertical line marks `0.50` voxel; copied coordinates (`11.3–62.3` vox p90) are omitted from the horizontal scale.*

### 18 scrolls, 60 places each (pooled n = 1,047 sites)

| Scroll | Places | Copied | One affine transform | One smooth warp | **On the spot** | Second method |
|---|---:|---:|---:|---:|---:|---:|
| PHerc. 9B | 59 | 20.4 | 0.79 | 0.81 | **0.19** | 0.41 |
| PHerc. 125 | 60 | 43.5 | 0.86 | 0.66 | **0.12** | 0.19 |
| PHerc. 139 | 59 | 41.6 | 0.97 | 0.70 | **0.25** | 0.42 |
| PHerc. 175B | 59 | 42.0 | 1.15 | 1.17 | **0.34** | 0.54 |
| PHerc. 191 | 57 | 42.8 | 0.80 | 0.94 | **0.09** | 0.22 |
| PHerc. 211 | 59 | 45.2 | 0.72 | 0.54 | **0.13** | 0.17 |
| PHerc. 257 | 59 | 40.6 | 0.57 | 0.39 | **0.09** | 0.12 |
| PHerc. 268 | 58 | 31.2 | 1.13 | 1.46 | **0.22** | 0.41 |
| PHerc. 343 | 59 | 47.3 | 1.01 | 1.36 | **0.24** | 0.47 |
| PHerc. 343P | 47 | 11.3 | 0.57 | 0.38 | **0.15** | 0.40 |
| PHerc. 358 | 56 | 31.2 | 1.42 | 1.03 | **0.24** | 0.41 |
| PHerc. 483A | 59 | 43.1 | 1.01 | 1.33 | **0.17** | 0.45 |
| PHerc. 490A | 60 | 25.2 | 1.06 | 1.23 | **0.21** | 0.40 |
| PHerc. 490B | 60 | 23.4 | 0.92 | 1.22 | **0.19** | 0.39 |
| PHerc. 813 | 58 | 38.2 | 0.41 | 0.36 | **0.10** | 0.17 |
| PHerc. 814 | 60 | 42.9 | 0.50 | 0.39 | **0.11** | 0.16 |
| PHerc. 1203 | 58 | 40.6 | 0.51 | 0.44 | **0.13** | 0.20 |
| PHerc. 1218 | 60 | 62.3 | 1.08 | 1.14 | **0.18** | 0.47 |

How far off nine places in ten are at most, in voxels of 8.6 to 9.4 microns. "Copied": the same numbers on the new scan. "Affine" and "warp": one transform for the scroll, made from all its other places, straight or smoothly bent (thin-plate spline). "On the spot": from up to six cubes that share no voxel with the place. "Second method": the same, with the true place measured by scikit-image. [`results/places.csv`](results/places.csv) has every place (note: `(z, y, x)` is the **lower corner** of each `96³` block, so the block center is `(z+48, y+48, x+48)`), and [`results/scrolls.csv`](results/scrolls.csv) has this table with the lost places (27 less than 90 in 100 filled on the new scan, 6 matched too weakly).

### Pooled summary across all 1,047 sites (`results/places.csv`)

![Axial stretch and local vs global residuals](results/height-residuals.png)

*Left: axial shift `shift_z` vs lower-corner `z` across 18 scrolls showing the height stretch. Right: cumulative error share across all `1,047` sites (`spot` `99.9% ≤ 0.50` vox, `spot2` `95.5%`, `formula` `45.6%`).*

| Estimator | Median (vox) | 90th pct (vox) | Max (vox) | Sites `≤ 0.50` vox |
|---|---:|---:|---:|---:|
| Copied coordinates | 20.440 | 42.596 | 69.008 | 1 / 1,047 (0.1%) |
| `formula` (affine from other 2/3 height) | 0.532 | 1.131 | 3.693 | 477 / 1,047 (45.6%) |
| **On the spot (`spot`)** | **0.065** | **0.192** | **0.615** | **1,046 / 1,047 (99.9%)** |
| Second method (`spot2`, scikit-image) | 0.115 | 0.375 | 1.998 | 1,000 / 1,047 (95.5%) |

Direct Ref-1 vs Ref-2 floor: median `0.09` vox, 90th percentile `0.32` vox.

### Nine published sheets, moved (total 2,197 s = 36.6 min on 8 processors)

| Scroll | Published sheet | Moved by, vox (middle) | Least to most | LOO error: mid / p90 | Places used | Cells left empty | Time (8 proc) |
|---|---|---:|---:|---:|---:|---:|---:|
| PHerc. 9B | 20250511200236 | 8.8 | 2.2 to 15.6 | 0.13 / 0.29 | 2,124 | 1,563 | 334 s |
| PHerc. 9B | 20250919124917 | 13.0 | 2.2 to 25.4 | 0.12 / 0.24 | 2,868 | 2,114 | 437 s |
| PHerc. 139 | 20260302000001 | 12.9 | 5.8 to 19.3 | 0.10 / 0.29 | 2,877 | 0 | 408 s |
| PHerc. 139 | 20260422000000 | 23.8 | 21.6 to 26.1 | 0.03 / 0.06 | 1,391 | 0 | 206 s |
| PHerc. 211 | 20261028201525, by Priyank Aranke | 22.0 | 19.5 to 24.2 | 0.04 / 0.06 | 1,482 | 0 | 196 s |
| PHerc. 343 | 20261007213123, by Erwin Nieuwlaar | 22.0 | 19.2 to 25.1 | 0.15 / 0.33 | 1,774 | 0 | 251 s |
| PHerc. 814 | 20260225160055 | 37.8 | 35.1 to 40.3 | 0.05 / 0.12 | 578 | 0 | 103 s |
| PHerc. 814 | 20260226113324 | 42.1 | 39.2 to 44.6 | 0.05 / 0.09 | 883 | 0 | 127 s |
| PHerc. 814 | 20260226121302 | 42.1 | 39.1 to 44.6 | 0.05 / 0.10 | 870 | 0 | 135 s |

Places that are empty on either scan or disagree with their neighbors are dropped first. Of the rest, one in five is left out and found again from the others. That is the error in the table. [`results/sheets.csv`](results/sheets.csv) has full rows.

### Additional carried sheets, sharpness, and downstream ink test (`results/downstream_and_sharpness.csv`)

Full summary metrics are recorded in [`results/downstream_and_sharpness.csv`](results/downstream_and_sharpness.csv):

| Evaluation | Scope | Key Result | Caveat / Context |
|---|---|---|---|
| **Eight additional carried sheets** | `12.0 cm²` across `PHerc. 1218` (`j46, j28, j125, j33, j222`), `PHerc. 1203` (`j268, j161`), `PHerc. 343P` (`face1`) | LOO median `0.045–0.137` vox, p90 `0.093–0.357` vox, CT corr `0.939–0.986`, `50–118 s` | VC3D round-trip on `PHerc. 343P face1`: `56,381/56,381` points at `0.00` vox across `17/17` depths (`-8..+8`) |
| **Three early-December rebuilds** | `PHerc. 172`, `PHerc. 306B`, `PHerc. 125` (`vctomo-pag1000`) | Crop `Q017` CT corr `0.102 → 0.949`; tracer `Dice@2 = 0.8675` | — |
| **FSC mid-band sharpness** | `0.10–0.50` cyc/vox vs 2.2–2.4 µm reference | `PHerc. 1203` `0.720 → 0.800` (`+0.086`, `40/40` blocks); `PHerc. 343P` `0.760 → 0.830` (`+0.076`, `36/36` blocks) | Measures CT sharpness, not readable ink |
| **8-sheet V3+V5 rebuilt-scan ink test** | `36 cm²`, `480` maps, depth 0 `@0.50` | Written `43,911 → 60,406` (`+37.6%`), back `8,327 → 9,549` (`+14.7%`), front/back ratio `5.27 → 6.33` (`1.1996×`, 95% CI `0.60–1.58`; grey-matched `1.199×`) | V5 `1.25× [1.08, 1.45]`, V3 `1.10× [0.53, 1.54]` — **inconclusive** against `1.20×` target; `PHerc. 172` (10 windows) `Δ = -0.0004`; `PHerc. 343P` linear AUC `Δ = -0.0034` |
| **Label-shift cost** | `1,385` fields | `0.22 mm` (~25 vox) label shift erases `69–77%` of measured gain | `100%` erased at `0.43 mm` |

## Prerequisites

- **Python 3.12 or newer.**
- **Python packages** listed in [`requirements.txt`](requirements.txt): `numpy`, `scipy`, `tifffile`, `scikit-image`, `Pillow`, `numcodecs`, and [`vc-delta3d`](https://pypi.org/project/vc-delta3d/) (or set `VC_DELTA3D_LIB` to a shared library path), plus `pytest` for offline unit tests.
- **Optional accelerator:** [`vesuvius_core`](https://github.com/mh0pe/vesuvius-accelerators). [`scans.py`](scans.py) and [`move_sheet.py`](move_sheet.py) delegate to `vesuvius_core` automatically when installed and fall back to standalone code otherwise.
- **System fonts (chart rebuilds only):** `DejaVuSans` (`fonts-dejavu-core` on Debian/Ubuntu) when regenerating PNG figures with [`results/charts.py`](results/charts.py).
- **Local paths or public-store access:** Offline unit tests, [`compare_warp.py`](compare_warp.py), and [`results/charts.py`](results/charts.py) require no network access or CT downloads. [`move_sheet.py`](move_sheet.py), [`show_sheet.py`](show_sheet.py), and [`check_scrolls.py`](check_scrolls.py) accept local directories (including bare relative paths such as `moved/` or `scan.zarr`) or relative keys streamed via HTTPS byte-range requests from the public Vesuvius Challenge store (`https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/`). Both scans in a pair must share the same voxel size; scale any sheet traced at another resolution to the `--old` scan first.

## Installation & Quick Start

Clone the repository, install dependencies, and run the instant offline verification suite:

```bash
git clone https://github.com/mh0pe/marks-between-scans.git && cd marks-between-scans
pip install -r requirements.txt
pip install pytest
python3 -m pytest -q
```

Expected offline test output:

```text
............                                                             [100%]
12 passed in 4.2s
```

*(In a standalone clone without a sibling `cut-and-rejoin` checkout, the cross-repository `scans.py` hash check skips cleanly and pytest prints `11 passed, 1 skipped`.)*

Transfer a published `PHerc. 814` `tifxyz` sheet to the rebuilt `vctomo-pag1000` volume and render a side-by-side slice check:

```bash
SHEET=PHerc0814/segments/20260226113324-auto_grown_20260226113324624_abf/mesh/20260226113324-on-20250804134230-9.362um.tifxyz
OLD=PHerc0814/volumes/20250804134230-9.362um-1.2m-113keV-masked-fast-q1-c64-v0.3.2.vcd3d.zarr
NEW=PHerc0814/volumes/20261223201937-9.362um-1.2m-113keV-vctomo-pag1000-masked-fast-q1-c64-v0.3.2.vcd3d.zarr

python3 move_sheet.py $SHEET --old $OLD --new $NEW --out ./moved
python3 show_sheet.py $SHEET ./moved --old $OLD --new $NEW --out moved.png
```

### Example `moved/report.json` output schema

`./moved` receives the shifted `tifxyz` (`x.tif`, `y.tif`, `z.tif`, updated `meta.json`), a masked `mask.png` if present in the source (with lost cells zeroed), and `report.json`. Below is the exact `moved/report.json` schema written by [`move_sheet.py`](move_sheet.py), populated with the measured values from the `PHerc. 814` (`20260226113324`) run in [`results/sheets.csv`](results/sheets.csv) and [`pairs.json`](pairs.json):

```json
{
 "sheet": "PHerc0814/segments/20260226113324-auto_grown_20260226113324624_abf/mesh/20260226113324-on-20250804134230-9.362um.tifxyz",
 "old": "PHerc0814/volumes/20250804134230-9.362um-1.2m-113keV-masked-fast-q1-c64-v0.3.2.vcd3d.zarr",
 "new": "PHerc0814/volumes/20261223201937-9.362um-1.2m-113keV-vctomo-pag1000-masked-fast-q1-c64-v0.3.2.vcd3d.zarr",
 "seconds": 127,
 "cells": 883,
 "voxels_between_cells": 77.9,
 "cells_left_empty": 0,
 "places_measured": 883,
 "places_empty_on_the_old_scan": 0,
 "places_empty_only_on_the_new_scan": 0,
 "places_used": 883,
 "places_left_out_for_the_check": 177,
 "left_out_error_voxels": {
  "middle": 0.049,
  "ninety_in_100": 0.088
 },
 "moved_by_voxels": {
  "middle": 42.12,
  "least": 39.16,
  "most": 44.56
 }
}
```

**Look at `left_out_error_voxels` before you use the moved sheet.** Passing `--apart 160` measures fewer cubes along the sheet—quicker on large sheets, and a little less exact.

### CLI tools and reference files

| File | Usage | Purpose |
|---|---|---|
| [`move_sheet.py`](move_sheet.py) | `python3 move_sheet.py SHEET --old OLD --new NEW --out FOLDER [--processes 8] [--apart 80]` | Measures local 3D shifts along a `tifxyz` mesh and writes the transferred `tifxyz`, masked `mask.png` (if present), and `report.json`. |
| [`show_sheet.py`](show_sheet.py) | `python3 show_sheet.py SHEET MOVED --old OLD --new NEW --out PICTURE.png` | Renders a 3-panel `200`-voxel-wide slice comparison (old scan as traced, rebuilt scan with copied numbers, rebuilt scan moved). |
| [`check_scrolls.py`](check_scrolls.py) | `python3 check_scrolls.py OUT.csv [SCROLL ...]` | Runs the 60-site-per-scroll evaluation across all 18 scrolls in [`pairs.json`](pairs.json) (~30 min on 8 processors) or selected scrolls. |
| [`compare_warp.py`](compare_warp.py) | `python3 compare_warp.py results/places.csv` | Offline leave-one-out comparison of whole-scroll affine and thin-plate-spline (`RBFInterpolator`) warps against local `spot` shifts (needs no CT scan). |
| [`pairs.json`](pairs.json) | JSON manifest | Maps 18 scroll IDs (`PHerc0009B`–`PHerc1218`) to their paired pre-rebuild (`old`) and 23 Dec 2026 `vctomo-pag1000` (`new`) volume paths. |

Additional reproduction commands:

```bash
# Re-run the 18-scroll test on specific scrolls (or omit names to run all 18)
python3 check_scrolls.py places.csv PHerc0814 PHerc1203

# Compare global affine and thin-plate-spline warps offline against results/places.csv
python3 compare_warp.py results/places.csv

# Regenerate results/scroll-errors.png and results/height-residuals.png from CSVs
python3 results/charts.py
```

## Multi-resolution landmark and 3D field registration

Alongside sheet-coordinate transfer between paired same-session reconstructions, [`registration/`](registration/README.md) provides a standalone pure-`numpy`/`scipy` package for 3D volumetric field registration, Fourier Ring / Shell Correlation (`FRC`), and independent cross-resolution landmark auditing:

| Module | Purpose |
|---|---|
| [`registration/field_registration.py`](registration/field_registration.py) | Coarse-to-fine 3D translation pyramid (`pyramid_register`) with `±2`-voxel local Chebyshev NCC search and sub-voxel DFT refinement, plus polar-domain axial rotation + 3D translation (`register_rotation_translation`) for re-mounted scan pairs. |
| [`registration/frc.py`](registration/frc.py) | 3D Fourier Ring / Shell Correlation (`frc_curve`, `FRCResult`, `hann_window`, `shell_index`) with `1/7`-crossing resolution measurement, single-volume decimation splits (`alternating_split`, `checkerboard_split`), and sub-voxel FFT phase correlation (`phase_correlation_shift`, `apply_shift`). |
| [`registration/landmarks.py`](registration/landmarks.py) | Cross-scale native/binned coordinate transforms (`to_binned`, `to_native`), axis-aligned stroke-termination detectors (`ends`, `choose`, `end_of`, `binned_profile`), and IRLS circular support-tube inner-edge fitting (`inner_edge`). |
| [`registration/tubes.py`](registration/tubes.py) | Paired native-slab and binned-volume support-tube offset and scale measurements (`row`, `measure_slabs`, `python3 -m registration.tubes`). |
| [`registration/judge.py`](registration/judge.py) | Two-stage cluster-bootstrapped landmark residual audit and synthetic shift-sensitivity controls (`judge`, `interval`, `shifted`, `noticed`, `python3 -m registration.judge`). |

Quick Python usage and offline coverage check ([`tests/test_registration.py`](tests/test_registration.py)):

```python
import numpy as np
from registration import apply_shift, frc_curve, pyramid_register

ref = np.random.default_rng(0).normal(size=(32, 32, 32))
mov = apply_shift(ref, -np.array([3.25, -2.5, 1.75]))
reg = pyramid_register(ref, mov, levels=2, upsample=20)
frc = frc_curve(ref, apply_shift(mov, reg["shift"]), voxel_size_um=8.0)
print(np.round(reg["shift"], 2), frc.crossing_shell)
```

```bash
python3 -m pytest --cov=registration --cov-fail-under=95 tests/test_registration.py
```

## Docker

Build and run the self-contained offline test suite inside Docker ([`Dockerfile`](Dockerfile), based on `python:3.12-slim` with `fonts-dejavu-core`):

```bash
docker build -t marks-between-scans:ci .
docker run --rm marks-between-scans:ci
```

Run the `>= 95%` coverage gate or invoke [`move_sheet.py`](move_sheet.py) inside the container against bind-mounted data:

```bash
docker run --rm marks-between-scans:ci pytest --cov=. --cov-config=.coveragerc --cov-fail-under=95
docker run --rm -v "$PWD":/work marks-between-scans:ci python3 move_sheet.py --help
```

## How it works

1. At eight places from top to bottom of the sheet, a box of 160 voxels is compared by cross-correlation. That gives the shift in whole voxels as a line in height, a first guess.
2. Every 80 voxels along the sheet, a cube of 72 voxels is compared by least squares, starting from the guess. A cube counts if the two versions match at .85 or better.
3. Places that disagree with their neighbors are dropped. Every cell of the sheet moves by the shift around it, near places counting most.
4. Cells more than 200 voxels from any measured place are left empty (and zeroed in `mask.png` when preserved).

## Scope, Limits & Comparable Methods

- **Two versions of one measurement.** Old and new are made from the same X-ray data. Scans from two different sessions, where the scroll was moved or bent, weren't tested.
- **A few tenths of a voxel are close to what can be measured at all.** The last two columns of the first table differ by 0.03 to 0.29 voxel, only because the true place was measured in another way.
- **What the last voxel is worth isn't shown.** One transform already lands on the right sheet. Whether an ink map needs the rest wasn't tested.
- **More ink remains inconclusive.** Rebuilt scans show higher FSC mid-band sharpness; the 8-sheet V3+V5 front/back ratio (`1.1996×`, 95% CI `0.60–1.58`) is inconclusive relative to the `1.20×` target.
- **Places with little papyrus** aren't measured, and thin or torn edges may lose cells.
- **No person has checked places by eye.** Programs did all the comparing. PHerc. 1447 was left out.
- **Comparable registration methods.** [HARMOS](https://github.com/AndreasHad04/vctomo-align) uses the Challenge's [volume registration](https://github.com/ScrollPrize/villa/tree/main/foundation/volume-registration) to transfer surfaces, labels and points to rebuilt scans of 19 scrolls. Its [24 December documentation](https://github.com/AndreasHad04/vctomo-align/blob/827c8a830d047b2be1c8779611831982a4079f80/README.md) gives 90th-percentile errors of 0.38–0.97 voxel by scroll. Its [31 December v2 documentation](https://github.com/AndreasHad04/vctomo-align/blob/9be08f2b65eaac444d3ac27dd0e75a0e90952437/README.md) models 5 missing slices, 1,050-slice helical view-phase tables, and a 3D residual grid, reporting 0.09–0.66 per-scroll p90 / 0.38 pooled over 3,606 correlation-matched points in `<1–2 s` offline. We have not compared the two implementations at the same sites. Other public tools for the same transfer problem include `scroll-relink`, `scan-bridge`, and `carryover`.

### When not to use this

- **Scans from separate physical mounting sessions** where the scroll moved, rotated, settled, or bent non-locally between acquisitions—[`move_sheet.py`](move_sheet.py) assumes two reconstructions of the *same* X-ray projection dataset.
- **Cross-resolution scan pairs not yet rescaled to matching voxel pitch**—`--old` and `--new` must share identical voxel dimensions, so any `tifxyz` traced on a coarser or finer scan must be rescaled to `--old` first.
- **Sub-2-second offline parametric whole-volume transfers** (transferring bulk point clouds, labels, or many surfaces without streaming CT chunks along each sheet), where pre-fitted transforms in [HARMOS v2 (`vctomo-align`)](https://github.com/AndreasHad04/vctomo-align) fit better.

## Contributing & Support

See [`CONTRIBUTING.md`](CONTRIBUTING.md) for local test setup, the `>= 95%` coverage gate, Docker verification, and documentation checks. Bug reports, questions, and pull requests are welcome on the [GitHub issue tracker](https://github.com/mh0pe/marks-between-scans/issues). Please run `python3 -m pytest -q` locally before opening a pull request.

- **Synthetic fixtures only:** Keep tests offline and self-contained using small synthetic arrays and temporary Zarr/`tifxyz` folders (see [`tests/`](tests/)).
- **Data hygiene:** Never include unpublished papyrus readings, coordinates or data from restricted or sealed scrolls (such as `PHerc. 1447`), credentials, or raw `CC BY-NC 4.0` CT scan images in issues, fixtures, or pull requests.

## Credit, Data & License

- **Prior work (`HARMOS`):** Andreas Hadjinicolaou published HARMOS (`vctomo-align`, MIT) for this transfer task before this package. We cite it as prior work. Its transforms were not used to produce our results.
- **Code license:** MIT ([`LICENSE`](LICENSE)). The packed scans are read with [vc-delta3d](https://pypi.org/project/vc-delta3d/) (MIT).
- **Named sheet makers:** Two of the nine published sheets have a maker named in `metadata.json`: **Priyank Aranke** made the one of PHerc. 211 and **Erwin Nieuwlaar** the one of PHerc. 343, each for a First Letters Prize entry. They haven't reviewed this.
- **Open data (`CC BY-NC 4.0`):** The scans, sheets, and pictures made from them are the Vesuvius Challenge's open data under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/); see [`DATA.md`](DATA.md).
  - Source: Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge - CT Scans of Herculaneum Papyri*. Vesuvius Challenge. https://scrollprize.org/data
  - **EduceLab-Scrolls:** Stephen Parsons, C. Seth Parker, Christy Chapman, Mami Hayashida, and W. Brent Seales. 2023. *EduceLab-Scrolls: Verifiable Recovery of Text from Herculaneum Papyri Using X-ray CT.* `arXiv:2304.02084`. https://arxiv.org/abs/2304.02084

## How it was made

AI agents wrote the code and ran the tests under my direction. No outside expert has checked it.
