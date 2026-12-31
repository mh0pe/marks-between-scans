# Traced sheets and marks, carried from old scans to the rebuilt ones

On 23 December 2026 the Vesuvius Challenge published rebuilt versions of its scans, made again from the same X-ray measurements (`vctomo-pag1000`). They show papyrus more clearly, but their coordinates are slightly different: **a sheet that was traced on the old scan lies 9 to 42 voxels away from its papyrus on the new one** (nine published sheets, middle of each). Copying the numbers over often puts it on another layer.

`move_sheet.py` moves a traced sheet (tifxyz) to the rebuilt scan. It measures the shift in small cubes all along the sheet. `check_scrolls.py` is the test behind it: on 18 scrolls, nine places in ten are found again within a third of a voxel, or within .12 to .54 voxel when another method says where the place really is.

![A published sheet of PHerc. 814](pictures/PHerc0814-20260226113324.jpg)

*Left: a published sheet of PHerc. 814 on the scan it was traced on. Middle: the same numbers on the rebuilt scan. Right: moved with this program. Each picture is 200 voxels wide. `pictures/` has the same for a sheet of PHerc. 211 by Priyank Aranke and a sheet of PHerc. 343 by Erwin Nieuwlaar.*

## What was found

**1. One transform for a whole scroll lands on the right sheet, but about a voxel off.** The rebuilt scans are stretched in height, by 2.6 to 2.9 voxels in 1,000 where a voxel is 9.4 microns and by 3.2 to 3.4 where it is 8.6. One transform takes that out. What is left changes from place to place, on most scrolls mostly in height. Nine places in ten are within .41 to 1.42 voxels with a straight-line transform, and within .36 to 1.46 with a smooth warp through all other places.

**2. Estimating the shift locally reduced the residual displacement.** With the shift measured in cubes around a place, never in the place itself, nine places in ten are within .09 to .34 voxel, 2.5 to 8.5 times closer than the better of the two transforms. Measured by a second method and another program (scikit-image), they stay within half a voxel on 17 of 18 scrolls. PHerc. 175B just misses, at .54.

**3. Some papyrus is missing on the rebuilt scans.** Of 60 places drawn on each scroll, 12 on PHerc. 343P and 4 on PHerc. 358 are empty there, and 11 on the other sixteen together. Along the two whole sheets of PHerc. 9B it is one measured place in seven. `move_sheet.py` leaves a cell empty if nothing within 200 voxels of it could be measured. Nearer to a gap, a cell still gets a place, worked out from its neighbors.

### 18 scrolls, 60 places each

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

How far off nine places in ten are at most, in voxels of 8.6 to 9.4 microns. "Copied": the same numbers on the new scan. "Affine" and "warp": one transform for the scroll, made from all its other places, straight or smoothly bent (thin-plate spline). "On the spot": from up to six cubes that share no voxel with the place. "Second method": the same, with the true place measured by scikit-image. `results/places.csv` has every place, `results/scrolls.csv` this table with the places that were lost: 27 are empty on the new scan, and at 6 the two versions matched too weakly. Places are drawn only where papyrus is dense. `compare_warp.py` makes the two transform columns. The column `formula` in `places.csv`, which the test also prints, is a harder case of the first one: the transform comes from the other two thirds of the scroll's height only.

### Nine published sheets, moved

| Scroll | Published sheet | Moved by, voxels (middle place) | Least to most | Error at places left out, voxels: middle | 90 in 100 within | Places used |
|---|---|---:|---:|---:|---:|---:|
| PHerc. 9B | 20250511200236 | 8.8 | 2.2 to 15.6 | 0.13 | 0.29 | 2,124 |
| PHerc. 9B | 20250919124917 | 13.0 | 2.2 to 25.4 | 0.12 | 0.24 | 2,868 |
| PHerc. 139 | 20260302000001 | 12.9 | 5.8 to 19.3 | 0.10 | 0.29 | 2,877 |
| PHerc. 139 | 20260422000000 | 23.8 | 21.6 to 26.1 | 0.03 | 0.06 | 1,391 |
| PHerc. 211 | 20261028201525, by Priyank Aranke | 22.0 | 19.5 to 24.2 | 0.04 | 0.06 | 1,482 |
| PHerc. 343 | 20261007213123, by Erwin Nieuwlaar | 22.0 | 19.2 to 25.1 | 0.15 | 0.33 | 1,774 |
| PHerc. 814 | 20260225160055 | 37.8 | 35.1 to 40.3 | 0.05 | 0.12 | 578 |
| PHerc. 814 | 20260226113324 | 42.1 | 39.2 to 44.6 | 0.05 | 0.09 | 883 |
| PHerc. 814 | 20260226121302 | 42.1 | 39.1 to 44.6 | 0.05 | 0.10 | 870 |

Places that are empty or disagree with their neighbors are dropped first. Of the rest, one in five is left out and found again from the others. That is the error in the table. `results/sheets.csv` has more on each sheet. The makers of two sheets are named because the public store names them. For the other seven it names nobody.

## Use it

```
pip install -r requirements.txt
SHEET=PHerc0814/segments/20260226113324-auto_grown_20260226113324624_abf/mesh/20260226113324-on-20250804134230-9.362um.tifxyz
OLD=PHerc0814/volumes/20250804134230-9.362um-1.2m-113keV-masked-fast-q1-c64-v0.3.2.vcd3d.zarr
NEW=PHerc0814/volumes/20261223201937-9.362um-1.2m-113keV-vctomo-pag1000-masked-fast-q1-c64-v0.3.2.vcd3d.zarr
python3 move_sheet.py $SHEET --old $OLD --new $NEW --out ./moved
python3 show_sheet.py $SHEET ./moved --old $OLD --new $NEW --out moved.png
```

Python 3.12 or newer. This example takes about two minutes on eight processors and reads only the blocks along the sheet. The sheet and the scans can be local folders or paths in the public store. `pairs.json` lists old and new for 18 scrolls. `moved/` gets the tifxyz and `report.json` with the error at the places left out. **Look at that error before you use the sheet.** `--apart 160` measures fewer places: quicker on large sheets, and a little less exact.

A sheet traced on a scan of another resolution has to be scaled to the old scan of the pair first, because the two versions compared must have the same voxel size.

Repeat the test: `python3 check_scrolls.py places.csv` (about half an hour on eight processors, all 18), or `python3 check_scrolls.py places.csv PHerc0814 PHerc1203` for some.

## How it works

1. At eight places from top to bottom of the sheet, a box of 160 voxels is compared by cross-correlation. That gives the shift in whole voxels as a line in height, a first guess.
2. Every 80 voxels along the sheet, a cube of 72 voxels is compared by least squares, starting from the guess. A cube counts if the two versions match at .85 or better.
3. Places that disagree with their neighbors are dropped. Every cell of the sheet moves by the shift around it, near places counting most.
4. Cells more than 200 voxels from any measured place are left empty.

## Limits

- **Two versions of one measurement.** Old and new are made from the same X-ray data. Scans from two different sessions, where the scroll was moved or bent, weren't tested.
- **A few tenths of a voxel are close to what can be measured at all.** The last two columns of the first table differ by .03 to .29 voxel, only because the true place was measured in another way.
- **What the last voxel is worth isn't shown.** One transform already lands on the right sheet. Whether an ink map needs the rest wasn't tested.
- **More ink isn't shown.** Papyrus is clearer on the rebuilt scans. Whether ink readers find more there is open.
- **Places with little papyrus** aren't measured, and thin or torn edges may lose cells.
- **No person has checked places by eye.** Programs did all the comparing. PHerc. 1447 was left out.
- **Comparable registration methods.** [HARMOS](https://github.com/AndreasHad04/vctomo-align) uses the Challenge’s [volume registration](https://github.com/ScrollPrize/villa/tree/main/foundation/volume-registration) to transfer surfaces, labels and points to rebuilt scans of 19 scrolls. The [24 December documentation](https://github.com/AndreasHad04/vctomo-align/blob/827c8a830d047b2be1c8779611831982a4079f80/README.md) gives 90th-percentile errors of 0.38–0.97 voxel by scroll. The [31 December documentation](https://github.com/AndreasHad04/vctomo-align/blob/9be08f2b65eaac444d3ac27dd0e75a0e90952437/README.md) reports a pooled 90th percentile of 0.38 voxel over 3,606 correlation-matched points. We have not compared the two implementations at the same sites. The warp in our table uses 46–59 points. Our comparison measures the gain from estimating a local shift along each sheet relative to our whole-scroll transforms.

## Credit and license

Andreas Hadjinicolaou published HARMOS (vctomo-align, MIT) for this transfer task before this package. We cite it as prior work. Its transforms were not used to produce our results.

The code is under the MIT license (`LICENSE`). The scans, sheets and pictures made from them are the Vesuvius Challenge's open data under CC BY-NC 4.0, see `DATA.md`. Two of the nine sheets have a maker named there: **Priyank Aranke** made the one of PHerc. 211 and **Erwin Nieuwlaar** the one of PHerc. 343, each for a First Letters Prize entry. They haven't reviewed this. The packed scans are read with [vc-delta3d](https://pypi.org/project/vc-delta3d/) (MIT).

## How it was made

AI agents wrote the code and ran the tests under my direction. No outside expert has checked it.
