#!/usr/bin/env python3
"""Move a traced sheet (tifxyz) from one version of a scan to a rebuilt version.

  python3 move_sheet.py SHEET --old OLD.zarr --new NEW.zarr --out FOLDER

SHEET is a tifxyz folder, on disk or in the public store. The shift between the versions is
measured in small cubes along the sheet, and each cell of the sheet moves by the shift around it.
FOLDER gets the moved tifxyz and report.json, which says how well places left out were found again.
"""
import argparse
import io
import json
import os
import time
from multiprocessing import Pool

import numpy as np
import tifffile
from scipy.spatial import cKDTree

import shift
from scans import Scan, read

CUBE = 72        # voxels, the cube in which a shift is measured
MATCH = .85      # least correlation of the two cubes for a shift to count
APART = 80       # voxels between measured places along the sheet


def load(folder):
    """Positions as rows x columns x (z, y, x), NaN where there is no sheet, and the meta file."""
    try:
        from vesuvius_core.surfaces import load_tifxyz
        try:
            return load_tifxyz(folder)
        except FileNotFoundError:
            raise SystemExit(f"no tifxyz found at {os.path.abspath(folder).rstrip('/') if os.path.isdir(folder) else folder.rstrip('/')}")
    except ImportError:
        pass
    # A relative output such as "moved" is local, even without an explicit "./".
    if os.path.isdir(folder):
        folder = os.path.abspath(folder)
    folder = folder.rstrip("/")
    get = lambda n: read(f"{folder}/{n}")
    meta = get("meta.json")
    if meta is None:
        raise SystemExit(f"no tifxyz found at {folder}")
    p = np.stack([tifffile.imread(io.BytesIO(get(f"{a}.tif"))).astype("f8") for a in "zyx"], -1)
    p[~(p > 0).all(-1)] = np.nan
    return p, json.loads(meta)


def save(folder, p, meta, source_folder=None):
    try:
        from vesuvius_core.surfaces import save_tifxyz
        save_tifxyz(folder, p, meta, source_folder=source_folder)
        return
    except ImportError:
        pass
    os.makedirs(folder, exist_ok=True)
    ok = np.isfinite(p[..., 0])
    for i, a in enumerate("zyx"):
        tifffile.imwrite(f"{folder}/{a}.tif", np.where(ok, p[..., i], -1).astype("f4"))
    meta = dict(meta, bbox=[p[ok].min(0)[::-1].tolist(), p[ok].max(0)[::-1].tolist()])
    with open(f"{folder}/meta.json", "w") as f:
        json.dump(meta, f, indent=1)
    if source_folder:
        src = os.path.abspath(source_folder) if os.path.isdir(source_folder) else source_folder.rstrip("/")
        mask_bytes = read(f"{src}/mask.png")
        if mask_bytes is not None:
            from PIL import Image
            im = Image.open(io.BytesIO(mask_bytes))
            if (im.height, im.width) == p.shape[:2]:
                arr = np.array(im)
                arr[~ok] = 0
                Image.fromarray(arr).save(f"{folder}/mask.png")


def _open(old, new):
    global OLD, NEW
    OLD, NEW = Scan(old), Scan(new)


def _look(p):
    """Whole-voxel shift in a large box around one place."""
    o = np.round(p).astype(int) - 80
    s, peak = shift.coarse(OLD.box(o, 160), NEW.box(o, 160))
    OLD.forget(), NEW.forget()
    return (*s, peak)


def _measure(job):
    """Shifts in a group of neighboring cubes, starting from the first guess.
    The last number of a row is the match, 0 where only the new scan has no papyrus, or NaN where
    the old scan has none."""
    out = []
    for p, s0 in zip(*job):
        o = np.round(p).astype(int) - CUBE // 2
        a, b = OLD.box(o, CUBE), NEW.box(o + s0, CUBE)
        if (a > 0).mean() < .9:
            out.append((*s0, np.nan))
            continue
        if (b > 1).mean() < .9:
            out.append((*s0, 0.))
            continue
        s, match = shift.fine(a, b)
        out.append((*(s + s0), match))
    OLD.forget(), NEW.forget()
    return out


def first_guess(places, looks):
    """Shift as a line in height from the large boxes; a constant if the sheet is low."""
    good = looks[:, 3] > 60
    if good.sum() < 2:
        raise SystemExit("the two versions don't match along this sheet: are they the same scan?")
    z, s = places[good, 0], looks[good, :3]
    if good.sum() < 3 or np.ptp(z) < 1500:
        m = np.median(s, 0)
        return lambda p: np.round(np.tile(m, (len(p), 1))).astype(int)
    fit = np.array([np.polyfit(z, s[:, i], 1) for i in range(3)])
    return lambda p: np.round(fit[:, 0] * p[:, :1] + fit[:, 1]).astype(int)


def spacing(p):
    """Voxels between neighboring cells, from the positions: a sheet that was moved to another
    resolution keeps the scale of the first one in its meta file."""
    return float(np.nanmedian([np.nanmedian(np.linalg.norm(np.diff(p, axis=i), axis=-1))
                               for i in (0, 1)]))


def move(p, old, new, processes=8, apart=APART):
    cell = spacing(p)
    apart = max(apart, cell)
    width = max(130., .8 * apart)
    ok = np.isfinite(p[..., 0])
    y, x = np.where(ok)
    n = max(1, round(apart / cell))
    _, i = np.unique((y // n) * 10 ** 6 + x // n, return_index=True)
    i = i[np.lexsort((x[i] // n, y[i] // n, x[i] // (6 * n), y[i] // (6 * n)))]    # by neighborhood
    places = p[y[i], x[i]]
    group = (y[i] // (6 * n)) * 10 ** 6 + x[i] // (6 * n)
    cuts = np.flatnonzero(np.diff(group)) + 1
    order = np.argsort(places[:, 0])
    far = places[order[np.linspace(0, len(order) - 1, min(8, len(order))).astype(int)]]
    with Pool(processes, _open, (old, new)) as pool:
        guess = first_guess(far, np.array(pool.map(_look, far, 1)))
        jobs = zip(np.split(places, cuts), np.split(guess(places), cuts))
        s = np.array([r for g in pool.map(_measure, list(jobs), 1) for r in g])
    good = s[:, 3] > MATCH
    P, S = places[good], s[good, :3]
    if len(P) < 10:
        raise SystemExit(f"only {len(P)} of {len(places)} places match: too few to move the sheet")
    for _ in range(2):       # drop places that disagree with their neighbors
        e = np.linalg.norm(shift.field(P, S, P, .7 * width) - S, axis=1)
        keep = e < max(.6, 3 * np.median(e))
        P, S = P[keep], S[keep]
    test = np.arange(len(P)) % 5 == 0
    e = np.linalg.norm(shift.field(P[~test], S[~test], P[test], width) - S[test], axis=1)
    q = np.full_like(p, np.nan)
    q[ok] = p[ok] + shift.field(P, S, p[ok], width)
    lost = np.zeros(ok.shape, bool)      # no measured place nearby: nothing to go by
    lost[ok] = cKDTree(P).query(p[ok])[0] > 2.5 * apart
    q[lost] = np.nan
    copied = np.linalg.norm((q - p)[ok & ~lost], axis=1)
    return q, dict(
        cells=int(ok.sum()), voxels_between_cells=round(cell, 1), cells_left_empty=int(lost.sum()),
        places_measured=len(places), places_empty_on_the_old_scan=int(np.isnan(s[:, 3]).sum()),
        places_empty_only_on_the_new_scan=int((s[:, 3] == 0).sum()),
        places_used=len(P), places_left_out_for_the_check=int(test.sum()),
        left_out_error_voxels=dict(middle=round(float(np.median(e)), 3),
                                   ninety_in_100=round(float(np.percentile(e, 90)), 3)),
        moved_by_voxels=dict(middle=round(float(np.median(copied)), 2),
                             least=round(float(copied.min()), 2), most=round(float(copied.max()), 2)))


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    a.add_argument("sheet")
    a.add_argument("--old", required=True, help="the scan the sheet was traced on")
    a.add_argument("--new", required=True, help="the rebuilt version of the same scan")
    a.add_argument("--out", required=True)
    a.add_argument("--processes", type=int, default=8)
    a.add_argument("--apart", type=int, default=APART, help="voxels between measured places")
    a = a.parse_args()
    t = time.time()
    sheet, meta = load(a.sheet)
    moved, report = move(sheet, a.old, a.new, a.processes, a.apart)
    save(a.out, moved, dict(meta, moved_from=a.old, moved_to=a.new), source_folder=a.sheet)
    report = dict(sheet=a.sheet, old=a.old, new=a.new, seconds=round(time.time() - t), **report)
    with open(f"{a.out}/report.json", "w") as f:
        json.dump(report, f, indent=1)
    print(json.dumps(report, indent=1))
