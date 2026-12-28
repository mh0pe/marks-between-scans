# Data in this folder

The code is under the MIT license (`LICENSE`). These files are not code. They are made from the Vesuvius Challenge's open data and keep its license, [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/):

| Files | Made from |
| --- | --- |
| `pictures/*.jpg` | One slice each of the old and the rebuilt scan, with a published sheet drawn on it |
| `results/*.csv` | Positions in the public scans and the shift measured there |

The changes made: cut to the parts shown, brightness stretched, lines drawn on top.

## Sheets with a named maker

The store's list (`metadata.json`, read on 28 December 2026) names a maker for two of the nine sheets, both under CC BY-NC 4.0:

| Sheet | Maker | Used in | What was changed |
| --- | --- | --- | --- |
| PHerc. 211, `20261028201525-crop1711-lines123-v9` | **Priyank Aranke** (First Letters Prize, PHerc. 211) | `pictures/PHerc0211-20261028201525.jpg`, one row of `results/sheets.csv` | One slice of its line drawn on the scans, as it is and moved by this program; the shift measured along it |
| PHerc. 343, `20261007213123-concat_w047-w048_R5B2_z9500-11000` | **Erwin Nieuwlaar** (First Letters Prize, PHerc. 343) | `pictures/PHerc0343-20261007213123.jpg`, one row of `results/sheets.csv` | The same |

For the other seven sheets (PHerc. 9B, 139 and 814) the list names nobody. Neither maker has reviewed or endorsed this work.

Source: Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge - CT Scans of Herculaneum Papyri*. Vesuvius Challenge. https://scrollprize.org/data

The scans are listed in `pairs.json`, the published sheets in `results/sheets.csv`. The programs read them from the public store and ship none of them.
