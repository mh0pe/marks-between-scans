# Traced sheets and marks, carried from old scans to the rebuilt ones

*Part of my [Vesuvius Challenge work log](https://github.com/mh0pe/vesuvius-worklog).*

On 23 December 2026 the Vesuvius Challenge published rebuilt versions of its scans, made again from the same X-ray measurements (`vctomo-pag1000`). They show papyrus more clearly, but their coordinates are slightly different: **a sheet that was traced on the old scan lies 9 to 42 voxels away from its papyrus on the new one** (nine published sheets, middle of each). Copying the numbers over often puts it on another layer.

`move_sheet.py` moves a traced sheet (tifxyz) to the rebuilt scan. It measures the shift in small cubes all along the sheet. `check_scrolls.py` is the test behind it: on 18 scrolls, nine places in ten are found again within 0.09 to 0.34 voxel, or within 0.12 to 0.54 voxel when another method says where the place really is.

![A published sheet of PHerc. 814](pictures/PHerc0814-20260226113324.jpg)

*Left: a published sheet of PHerc. 814 on the scan it was traced on. Middle: the same numbers on the rebuilt scan. Right: moved with this program. Each picture is 200 voxels wide. `pictures/` has the same for a sheet of PHerc. 211 by Priyank Aranke and a sheet of PHerc. 343 by Erwin Nieuwlaar.*

## What was found

**1. One transform for a whole scroll lands on the right sheet, but about a voxel off.** The rebuilt scans are stretched in height, by 2.6 to 2.9 voxels in 1,000 where a voxel is 9.4 microns and by 3.2 to 3.4 where it is 8.6. One transform takes that out. What is left changes from place to place, on most scrolls mostly in height. Nine places in ten are within 0.41 to 1.42 voxels with a straight-line transform, and within 0.36 to 1.46 with a smooth warp through all other places.

**2. Estimating the shift locally reduced the residual displacement.** With the shift measured in cubes around a place, never in the place itself, nine places in ten are within 0.09 to 0.34 voxel, 2.5 to 8.5 times closer than the better of the two transforms. Measured by a second method and another program (scikit-image), they stay within half a voxel on 17 of 18 scrolls. PHerc. 175B just misses, at 0.54.

**3. Some papyrus is missing on the rebuilt scans.** Of 60 places drawn on each scroll, 12 on PHerc. 343P and 4 on PHerc. 358 are empty there, and 11 on the other sixteen together. Along the two whole sheets of PHerc. 9B it is one measured place in seven. `move_sheet.py` leaves a cell empty if nothing within 200 voxels of it could be measured, and zeroes lost cells in a companion `mask.png` when present.

![90th-percentile displacement error across 18 scrolls](results/scroll-errors.png)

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

How far off nine places in ten are at most, in voxels of 8.6 to 9.4 microns. "Copied": the same numbers on the new scan. "Affine" and "warp": one transform for the scroll, made from all its other places, straight or smoothly bent (thin-plate spline). "On the spot": from up to six cubes that share no voxel with the place. "Second method": the same, with the true place measured by scikit-image. `results/places.csv` has every place (note: `(z, y, x)` is the **lower corner** of each `96³` block, so the block center is `(z+48, y+48, x+48)`), and `results/scrolls.csv` has this table with the lost places (27 empty on the new scan, 6 matched too weakly).

### Pooled summary across all 1,047 sites (`results/places.csv`)

![Axial stretch and local vs global residuals](results/height-residuals.png)

| Estimator | Median (vox) | 90th pct (vox) | Max (vox) | Sites `≤ 0.50` vox |
|---|---:|---:|---:|---:|
| Copied coordinates | 20.440 | 42.596 | 69.008 | 1 / 1,047 (0.1%) |
| `formula` (affine from other 2/3 height) | 0.532 | 1.131 | 3.693 | 477 / 1,047 (45.6%) |
| **On the spot (`spot`)** | **0.065** | **0.192** | **0.615** | **1,046 / 1,047 (99.9%)** |
| Second method (`spot2`, scikit-image) | 0.115 | 0.375 | 1.998 | 1,000 / 1,047 (95.5%) |

Direct Ref-1 vs Ref-2 floor: median `0.09` vox, 90th percentile `0.32` vox.

### Nine published sheets, moved (total 2,197 s = 36.6 min on 8 processors)

| Scroll | Published sheet | Moved by, vox (middle) | Least to most | LOO error: mid / p90 | Places used | Masked cells | Time (8 proc) |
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

Places that are empty or disagree with their neighbors are dropped first. Of the rest, one in five is left out and found again from the others. That is the error in the table. `results/sheets.csv` has full rows.

### Additional carried sheets, sharpness, and downstream ink test (`results/downstream_and_sharpness.csv`)

- **Eight additional carried sheets (`12.0 cm²`)** across `PHerc. 1218` (`j46, j28, j125, j33, j222`), `PHerc. 1203` (`j268, j161`), and `PHerc. 343P` (`face1`): LOO median `0.045–0.137` vox, p90 `0.093–0.357` vox, CT correlation `0.939–0.986`, runtime `50–118 s`. VC3D round-trip on `PHerc. 343P face1`: `56,381/56,381` points at `0.00` vox across `17/17` depths (`-8..+8`).
- **Three early-December `vctomo-pag1000` rebuilds** (`PHerc. 172`, `PHerc. 306B`, `PHerc. 125`): on crop `Q017`, CT correlation improved `0.102 → 0.949` with tracer `Dice@2 = 0.8675`.
- **FSC mid-band sharpness (`0.10–0.50` cyc/vox vs 2.2–2.4 µm reference):** `PHerc. 1203` `0.720 → 0.800` (`+0.086`, `40/40` blocks); `PHerc. 343P` `0.760 → 0.830` (`+0.076`, `36/36` blocks).
- **8-sheet V3+V5 rebuilt-scan ink test (`36 cm²`, `480` maps, depth 0 `@0.50`):** written `43,911 → 60,406` (`+37.6%`), back `8,327 → 9,549` (`+14.7%`), front/back ratio `5.27 → 6.33` (`1.1996×`, 95% CI `0.60–1.58`; grey-matched `1.199×`; V5 `1.25× [1.08, 1.45]`, V3 `1.10× [0.53, 1.54]` — **inconclusive** against the `1.20×` target). On `PHerc. 172` (10 windows) `Δ = -0.0004`; on `PHerc. 343P` linear AUC `Δ = -0.0034`.
- **Label-shift cost:** a `0.22 mm` (~25 vox) label shift erases `69–77%` of measured gain across 1,385 fields (`100%` at `0.43 mm`).

## Use it

```
pip install -r requirements.txt
SHEET=PHerc0814/segments/20260226113324-auto_grown_20260226113324624_abf/mesh/20260226113324-on-20250804134230-9.362um.tifxyz
OLD=PHerc0814/volumes/20250804134230-9.362um-1.2m-113keV-masked-fast-q1-c64-v0.3.2.vcd3d.zarr
NEW=PHerc0814/volumes/20261223201937-9.362um-1.2m-113keV-vctomo-pag1000-masked-fast-q1-c64-v0.3.2.vcd3d.zarr
python3 move_sheet.py $SHEET --old $OLD --new $NEW --out ./moved
python3 show_sheet.py $SHEET ./moved --old $OLD --new $NEW --out moved.png
python3 results/charts.py
```

Python 3.12 or newer. The sheet and the scans can be local folders (including bare relative paths such as `moved/` or `scan.zarr`) or paths in the public store. `pairs.json` lists old and new for 18 scrolls. `scans.py` and `move_sheet.py` optionally delegate to [`vesuvius_core`](https://github.com/mh0pe/vesuvius-accelerators) when installed, with standalone fallbacks. `moved/` gets the tifxyz (plus a masked `mask.png` if present in the source), and `report.json` with the error at the places left out. **Look at that error before you use the sheet.** `--apart 160` measures fewer places: quicker on large sheets, and a little less exact.

A sheet traced on a scan of another resolution has to be scaled to the old scan of the pair first, because the two versions compared must have the same voxel size.

Repeat the test: `python3 check_scrolls.py places.csv` (about half an hour on eight processors, all 18), or `python3 check_scrolls.py places.csv PHerc0814 PHerc1203` for some. Run local unit tests with `python3 -m pytest -q`.

## How it works

1. At eight places from top to bottom of the sheet, a box of 160 voxels is compared by cross-correlation. That gives the shift in whole voxels as a line in height, a first guess.
2. Every 80 voxels along the sheet, a cube of 72 voxels is compared by least squares, starting from the guess. A cube counts if the two versions match at .85 or better.
3. Places that disagree with their neighbors are dropped. Every cell of the sheet moves by the shift around it, near places counting most.
4. Cells more than 200 voxels from any measured place are left empty (and zeroed in `mask.png` when preserved).

## Limits

- **Two versions of one measurement.** Old and new are made from the same X-ray data. Scans from two different sessions, where the scroll was moved or bent, weren't tested.
- **A few tenths of a voxel are close to what can be measured at all.** The last two columns of the first table differ by 0.03 to 0.29 voxel, only because the true place was measured in another way.
- **What the last voxel is worth isn't shown.** One transform already lands on the right sheet. Whether an ink map needs the rest wasn't tested.
- **More ink remains inconclusive.** Rebuilt scans show higher FSC mid-band sharpness; the 8-sheet V3+V5 front/back ratio (`1.1996×`, 95% CI `0.60–1.58`) is inconclusive relative to the `1.20×` target.
- **Places with little papyrus** aren't measured, and thin or torn edges may lose cells.
- **No person has checked places by eye.** Programs did all the comparing. PHerc. 1447 was left out.
- **Comparable registration methods.** [HARMOS](https://github.com/AndreasHad04/vctomo-align) uses the Challenge’s [volume registration](https://github.com/ScrollPrize/villa/tree/main/foundation/volume-registration) to transfer surfaces, labels and points to rebuilt scans of 19 scrolls. Its [24 December documentation](https://github.com/AndreasHad04/vctomo-align/blob/827c8a830d047b2be1c8779611831982a4079f80/README.md) gives 90th-percentile errors of 0.38–0.97 voxel by scroll. Its [31 December v2 documentation](https://github.com/AndreasHad04/vctomo-align/blob/9be08f2b65eaac444d3ac27dd0e75a0e90952437/README.md) models 5 missing slices, 1,050-slice helical view-phase tables, and a 3D residual grid, reporting 0.09–0.66 per-scroll p90 / 0.38 pooled over 3,606 correlation-matched points in `<1–2 s` offline. We have not compared the two implementations at the same sites. Other public tools for the same transfer problem include `scroll-relink`, `scan-bridge`, and `carryover`.

## Credit and license

Andreas Hadjinicolaou published HARMOS (vctomo-align, MIT) for this transfer task before this package. We cite it as prior work. Its transforms were not used to produce our results.

The code is under the MIT license (`LICENSE`). The scans, sheets and pictures made from them are the Vesuvius Challenge's open data under CC BY-NC 4.0, see `DATA.md`. Two of the nine sheets have a maker named there: **Priyank Aranke** made the one of PHerc. 211 and **Erwin Nieuwlaar** the one of PHerc. 343, each for a First Letters Prize entry. They haven't reviewed this. The packed scans are read with [vc-delta3d](https://pypi.org/project/vc-delta3d/) (MIT).

## How it was made

AI agents wrote the code and ran the tests under my direction. No outside expert has checked it.
