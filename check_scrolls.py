#!/usr/bin/env python3
"""The test behind the results: how well are places found again on the rebuilt scan?

  python3 check_scrolls.py OUT.csv [SCROLL ...]        # all 18 of pairs.json, or some of them

60 places of papyrus a scroll. The scroll is split by height into three parts, and the places of
each part are judged with what the other two parts show. Four ways to carry a place over:
  copied     the same numbers on the new scan
  formula    one straight-line formula for the scroll, fitted on the other two parts
  spot       the shift measured in up to six cubes around the place, which share no voxel with it
  spot2      the same, but the true place is measured by another method (scikit-image)
"""
import csv
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

import shift
from scans import Scan, _pool

HERE = os.path.dirname(os.path.abspath(__file__))
SIZE, CUBE, MATCH = 96, 72, .85
AROUND = [tuple(s * 100 if i == j else 0 for j in range(3)) for i in range(3) for s in (-1, 1)]


def choose(scan, n=60):
    """Places full of papyrus, drawn by lot between 3 and 97 in 100 of the height."""
    rng, sh, out, tried = np.random.default_rng(1203), scan.shape, [], 0

    def full(o):
        a = scan.chunk(tuple((q + SIZE // 2) // scan.c for q in o))
        return a is not None and (a > 0).mean() > .97 and a.std() > 18
    while len(out) < n and tried < 4000:
        k = [(int(rng.uniform(.03 * sh[0], .97 * sh[0])), int(rng.uniform(.05, .95) * sh[1]),
              int(rng.uniform(.05, .95) * sh[2])) for _ in range(48)]
        tried += 48
        out += [o for o, good in zip(k, _pool().map(full, k)) if good]
    return out[:n]


def true_places(old, new):
    """Rows of z, y, x, shift z, y, x, match for each place. Match 0: less than 90 in 100 of the cube
    filled on the new scan."""
    P = choose(old)
    order = np.argsort([p[0] for p in P])
    looks = []
    for i in order[np.linspace(0, len(P) - 1, 8).astype(int)]:
        s, peak = shift.coarse(old.box(P[i], 160), new.box(P[i], 160))
        looks.append((P[i][0], *s, peak))
    looks = np.array(looks, float)
    looks = looks[looks[:, 4] > 60]
    fit = np.array([np.polyfit(looks[:, 0], looks[:, 1 + i], 1) for i in range(3)])
    rows = []
    for p in np.array(P):
        s = np.round(fit[:, 0] * p[0] + fit[:, 1])
        a, b = old.box(p, SIZE), new.box(p + s, SIZE)
        if (b > 1).mean() < .9:
            rows.append((*p, 0, 0, 0, 0))
            continue
        s = s + shift.coarse(a, b)[0]
        d, match = shift.fine(a, new.box(p + s, SIZE))
        rows.append((*p, *(s + d), match))
    return np.array(rows)


def test(job):
    name, pair = job
    old, new = Scan(pair["old"]), Scan(pair["new"])
    rows = true_places(old, new)
    old.forget(), new.forget()
    empty = int((rows[:, 6] == 0).sum())
    R = rows[rows[:, 6] >= MATCH]
    R = R[np.argsort(R[:, 0])]
    out = []
    for part in np.array_split(np.arange(len(R)), 3):
        rest = np.delete(R, part, 0)
        formula = shift.line(rest[:, :3], rest[:, 3:6])
        for r in R[part]:
            true, S = r[3:6], []
            for d in AROUND:
                c = (r[:3] + SIZE // 2 + d).astype(int)
                s0 = np.round(formula(c - SIZE // 2)[0]).astype(int)
                a, b = old.box(c - CUBE // 2, CUBE), new.box(c - CUBE // 2 + s0, CUBE)
                if (a > 0).mean() < .9 or (b > 1).mean() < .9:
                    continue
                s, match = shift.fine(a, b)
                if match > MATCH:
                    S.append(s + s0)
            off = lambda s, t: round(float(np.linalg.norm(s - t)), 3)
            row = [name, *r[:3].astype(int), *true.round(3), off(0, true),
                   off(formula(r[:3])[0], true)]
            if len(S) >= 3:
                spot = np.mean(S, 0)
                c, s0 = r[:3].astype(int) + 16, np.round(spot).astype(int)
                true2 = s0 + shift.second(old.box(c, 64), new.box(c + s0, 64))
                row += [off(spot, true), off(spot, true2)]
            else:
                row += ["", ""]
            out.append(row)
            old.forget(), new.forget()
    return name, empty, out


if __name__ == "__main__":
    with open(f"{HERE}/pairs.json") as f:
        pairs = json.load(f)
    names = sys.argv[2:] or list(pairs)
    t = time.time()
    with open(sys.argv[1], "w", newline="") as f, Pool(min(8, len(names))) as pool:
        w = csv.writer(f)
        w.writerow("scroll z y x shift_z shift_y shift_x copied formula spot spot2".split())
        for name, empty, rows in pool.imap_unordered(test, [(n, pairs[n]) for n in names]):
            w.writerows(rows)
            f.flush()
            e = lambda i: np.array([r[i] for r in rows if r[i] != ""], float)
            p = {k: round(float(np.percentile(e(i), 90)), 2)
                 for i, k in ((7, "copied"), (8, "formula"), (9, "spot"), (10, "spot2"))}
            print(f"{time.time() - t:5.0f} s  {name}: {len(rows)} places, {empty} less than 90 in "
                  f"100 filled on the new scan, 90 in 100 within {p} voxels", flush=True)
