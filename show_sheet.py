#!/usr/bin/env python3
"""Look at a moved sheet: one slice of the old scan and one of the new scan, with the sheet drawn on them.

  python3 show_sheet.py SHEET MOVED --old OLD.zarr --new NEW.zarr --out PICTURE.png

Left: the sheet on the scan it was traced on. Middle: the same numbers on the new scan (red).
Right: the sheet as move_sheet.py moved it (green). SHEET and MOVED are tifxyz folders.
"""
import argparse

import numpy as np
from PIL import Image, ImageDraw

from move_sheet import load
from scans import Scan

HALF, ZOOM, GREEN, RED = 100, 5, (90, 220, 90), (255, 80, 80)


def panel(scan, row, center, color, name):
    z, y, x = (int(round(v)) for v in center)
    a = scan.box((z, y - HALF, x - HALF), (1, 2 * HALF, 2 * HALF))[0].astype("f4")
    lo, hi = np.percentile(a[a > 0], (1, 99.5)) if (a > 0).any() else (0, 1)
    im = Image.fromarray((np.clip((a - lo) / (hi - lo), 0, 1) * 255).astype("u1"))
    im = im.resize((2 * HALF * ZOOM,) * 2, Image.BICUBIC).convert("RGB")
    draw = ImageDraw.Draw(im)
    q = [((p[2] - x + HALF + .5) * ZOOM, (p[1] - y + HALF + .5) * ZOOM) if np.isfinite(p[0]) else None for p in row]
    for a, b in zip(q[:-1], q[1:]):
        if a and b:
            draw.line([a, b], fill=color, width=2)
    draw.rectangle([0, 0, im.width, 34], fill=(255, 255, 255))
    draw.text((8, 6), name, fill=(0, 0, 0), font_size=20)
    return im


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    a.add_argument("sheet")
    a.add_argument("moved")
    a.add_argument("--old", required=True)
    a.add_argument("--new", required=True)
    a.add_argument("--out", required=True)
    a = a.parse_args()
    p, q = load(a.sheet)[0], load(a.moved)[0]
    # the slice shown is the one in the middle of the sheet; a row of the grid lies nearly in one slice
    if np.nanmedian(abs(np.diff(p[..., 0], axis=0))) < np.nanmedian(abs(np.diff(p[..., 0], axis=1))):
        p, q = p.swapaxes(0, 1), q.swapaxes(0, 1)
    ok = np.isfinite(p[..., 0]) & np.isfinite(q[..., 0])
    full = np.flatnonzero(ok.sum(1) >= .8 * ok.sum(1).max())
    r = full[len(full) // 2]
    c = np.flatnonzero(ok[r])
    c = c[len(c) // 2]
    old, new = Scan(a.old), Scan(a.new)
    T = [panel(old, p[r], p[r, c], GREEN, "old scan, as traced"),
         panel(new, p[r], p[r, c], RED, "rebuilt scan, same numbers"),
         panel(new, q[r], q[r, c], GREEN, "rebuilt scan, moved")]
    im = Image.new("RGB", (sum(t.width for t in T) + 8 * (len(T) - 1), T[0].height), (255, 255, 255))
    for i, t in enumerate(T):
        im.paste(t, (i * (t.width + 8), 0))
    im.save(a.out)
