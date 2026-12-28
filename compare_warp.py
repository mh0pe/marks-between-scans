#!/usr/bin/env python3
"""How far would one smooth transform for the whole scroll get? Reads the places of check_scrolls.py, needs no scan.

  python3 compare_warp.py results/places.csv

Every place is left out in turn and predicted from all the others of its scroll, in two ways:
  affine     one straight-line transform (12 numbers)
  warp       a thin-plate spline through the other places, the kind of model that the
             Challenge's own volume registration fits between scans of different resolution
Printed: how far off nine places in ten are at most, in voxels.
"""
import csv
import sys

import numpy as np
from scipy.interpolate import RBFInterpolator


def predict(X, S):
    """Each row's shift, from all other rows: affine and warp."""
    out = []
    for i in range(len(X)):
        m = np.arange(len(X)) != i
        Q = np.c_[np.ones(len(X)), X]
        line = Q[i] @ np.linalg.lstsq(Q[m], S[m], rcond=None)[0]
        warp = RBFInterpolator(X[m], S[m], kernel="thin_plate_spline", degree=1)(X[i:i + 1])[0]
        out.append([np.linalg.norm(line - S[i]), np.linalg.norm(warp - S[i])])
    return np.percentile(out, 90, axis=0)


if __name__ == "__main__":
    scrolls = {}
    with open(sys.argv[1]) as f:
        for r in csv.DictReader(f):
            row = [float(r[k]) for k in ("z", "y", "x", "shift_z", "shift_y", "shift_x")]
            scrolls.setdefault(r["scroll"], []).append(row + [float(r["spot"] or "nan")])
    print("scroll,places,affine,warp,on_the_spot")
    for name, rows in sorted(scrolls.items()):
        A = np.array(rows)
        affine, warp = predict(A[:, :3] / 1000, A[:, 3:6])
        print(f"{name},{len(A)},{affine:.2f},{warp:.2f},{np.nanpercentile(A[:, 6], 90):.2f}")
