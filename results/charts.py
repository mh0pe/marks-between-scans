"""Rebuild marks-between-scans README figures from CSVs using Python and Pillow."""
import csv
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent
NAVY, MUTED, BLUE, TEAL, SLATE, AMBER, RED, GRID = (
    "#142e45",
    "#40596d",
    "#49789f",
    "#00766c",
    "#5d6f7e",
    "#a66322",
    "#a63a3a",
    "#ced9e1",
)
S = 3
W = 940


def rows(name):
    with (ROOT / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


class Chart:
    def __init__(self, height, title, details):
        self.im = Image.new("RGB", (W * S, height * S), "#f6f8fa")
        self.draw = ImageDraw.Draw(self.im)
        self.text(25, 39, title, 24, bold=True)
        self.text(25, 70, details, 15, MUTED)

    def text(self, x, y, value, size=14, color=NAVY, bold=False, right=False):
        face = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
        self.draw.text(
            (S * x, S * y),
            value,
            fill=color,
            font=ImageFont.truetype(face, size * S),
            anchor="rs" if right else "ls",
        )

    def bar(self, x, y, length, color, h=14):
        if length <= 0:
            return
        xx, yy = S * x, S * y
        width, height = max(1, round(S * length)), S * h
        self.draw.rectangle((xx, yy, xx + width - 1, yy + height - 1), fill=color)

    def line(self, x0, y0, x1, y1, color, width=1.5):
        self.draw.line((S * x0, S * y0, S * x1, S * y1), fill=color, width=max(1, round(S * width)))

    def dot(self, x, y, r, color):
        self.draw.ellipse((S * (x - r), S * (y - r), S * (x + r), S * (y + r)), fill=color)

    def save(self, name):
        self.im.save(ROOT / name, optimize=True)


def scroll_errors():
    data = rows("scrolls.csv")
    fig = Chart(
        640,
        "90th-percentile displacement error across 18 scrolls",
        "Voxels of 8.6-9.4 um    /    Lower is better    /    Pooled n = 1,047 sites",
    )
    # Legend
    lx = 25
    for label, col in [("Affine (scroll)", SLATE), ("Warp (TPS)", BLUE), ("Second method (skimage)", AMBER), ("On the spot", TEAL)]:
        fig.bar(lx, 96, 16, col, h=10)
        fig.text(lx + 22, 105, label, 12, MUTED)
        lx += 165 if label != "Second method (skimage)" else 205

    x0, scale = 155, 420.0  # 1.60 vox -> 672 px
    max_v = 1.60
    # Grid lines
    for tick in (0.0, 0.25, 0.50, 0.75, 1.00, 1.25, 1.50):
        tx = x0 + tick / max_v * 640
        fig.line(tx, 122, tx, 560, RED if tick == 0.50 else GRID, 2 if tick == 0.50 else 1)
        fig.text(tx, 578, f"{tick:.2f}", 11, RED if tick == 0.50 else MUTED, bold=(tick == 0.50), right=False)

    for i, r in enumerate(data):
        y = 128 + i * 24
        fig.text(25, y + 12, r["scroll"], 12, bold=True)
        aff = float(r["affine"])
        wrp = float(r["warp"])
        sp2 = float(r["second_method"])
        spt = float(r["on_the_spot"])
        # Horizontal range connectors
        fig.bar(x0, y + 2, min(aff, max_v) / max_v * 640, SLATE, h=4)
        fig.bar(x0, y + 7, min(wrp, max_v) / max_v * 640, BLUE, h=4)
        fig.bar(x0, y + 12, min(sp2, max_v) / max_v * 640, AMBER, h=4)
        fig.bar(x0, y + 17, min(spt, max_v) / max_v * 640, TEAL, h=4)
        fig.text(915, y + 12, f"{spt:.2f} / {sp2:.2f} vox", 11, bold=True, right=True)

    fig.line(25, 592, 915, 592, GRID, 1)
    fig.text(25, 613, "Pooled 1,047 sites: spot 1,046/1,047 (99.9%) <= 0.50 vox (p90 0.192); skimage 1,000/1,047 (95.5%, p90 0.375); formula 477/1,047 (p90 1.131).", 11.5, MUTED)
    fig.text(25, 631, "Copied coordinates (not plotted) span 11.3-62.3 vox p90 (pooled med 20.440, max 69.008). Right column: on the spot / second method.", 11.5, MUTED)
    fig.save("scroll-errors.png")


def height_residuals():
    data = rows("places.csv")
    z = np.array([float(r["z"]) for r in data])
    sz = np.array([float(r["shift_z"]) for r in data])
    formula = np.array([float(r["formula"]) for r in data])
    spot = np.array([float(r["spot"]) for r in data])
    spot2 = np.array([float(r["spot2"]) for r in data])

    fig = Chart(
        470,
        "Axial stretch and local vs global residuals (1,047 sites)",
        "Left: shift_z vs lower-corner z across 18 scrolls    /    Right: error distribution (CDF)",
    )
    # Left panel: shift_z vs z
    lx0, ly0, lw, lh = 68, 122, 390, 270
    fig.draw.rectangle((S * lx0, S * ly0, S * (lx0 + lw), S * (ly0 + lh)), outline=GRID, fill="#ffffff", width=S)
    z_min, z_max = 0.0, float(np.ceil(z.max() / 2000) * 2000)
    sz_min, sz_max = float(np.floor(sz.min() / 10) * 10), float(np.ceil(sz.max() / 10) * 10)
    for frac in (0.25, 0.5, 0.75):
        fig.line(lx0, ly0 + lh * frac, lx0 + lw, ly0 + lh * frac, GRID, 1)
        fig.line(lx0 + lw * frac, ly0, lx0 + lw * frac, ly0 + lh, GRID, 1)
    fig.text(lx0 - 8, ly0 + 10, f"{sz_max:.0f}", 11, MUTED, right=True)
    fig.text(lx0 - 8, ly0 + lh, f"{sz_min:.0f}", 11, MUTED, right=True)
    fig.text(lx0, ly0 + lh + 18, f"{z_min:.0f}", 11, MUTED)
    fig.text(lx0 + lw, ly0 + lh + 18, f"z = {z_max:.0f}", 11, MUTED, right=True)
    fig.text(lx0 + lw / 2 - 42, ly0 - 10, "shift_z (vx) vs z", 12, bold=True)
    for zi, szi in zip(z, sz):
        px = lx0 + (zi - z_min) / (z_max - z_min) * lw
        py = ly0 + lh - (szi - sz_min) / (sz_max - sz_min) * lh
        fig.dot(px, py, 1.8, BLUE)

    # Right panel: empirical CDF of error (0 to 1.5 vox)
    rx0, ry0, rw, rh = 525, 122, 390, 270
    fig.draw.rectangle((S * rx0, S * ry0, S * (rx0 + rw), S * (ry0 + rh)), outline=GRID, fill="#ffffff", width=S)
    xmax = 1.5
    for frac in (0.25, 0.5, 0.75, 0.90):
        gy = ry0 + rh * (1.0 - frac)
        fig.line(rx0, gy, rx0 + rw, gy, GRID, 1)
        fig.text(rx0 - 8, gy + 4, f"{int(frac*100)}%", 11, MUTED, right=True)
    x05 = rx0 + 0.5 / xmax * rw
    fig.line(x05, ry0, x05, ry0 + rh, RED, 1.5)
    fig.text(x05 + 4, ry0 + rh - 6, "0.50 vox", 11, RED, bold=True)
    fig.text(rx0, ry0 + rh + 18, "0.0", 11, MUTED)
    fig.text(rx0 + rw, ry0 + rh + 18, "1.5 vox", 11, MUTED, right=True)
    fig.text(rx0 + 95, ry0 - 10, "Cumulative share of 1,047 sites", 12, bold=True)

    xs = np.linspace(0, xmax, 151)
    for arr, col, label, ly in [
        (spot, TEAL, "spot (99.9% <= 0.5)", ry0 + 195),
        (spot2, AMBER, "spot2 skimage (95.5%)", ry0 + 215),
        (formula, SLATE, "formula (45.6%)", ry0 + 235),
    ]:
        ys = np.array([(arr <= t).mean() for t in xs])
        for i in range(len(xs) - 1):
            fig.line(
                rx0 + xs[i] / xmax * rw,
                ry0 + rh * (1.0 - ys[i]),
                rx0 + xs[i + 1] / xmax * rw,
                ry0 + rh * (1.0 - ys[i + 1]),
                col,
                2.2,
            )
        fig.bar(rx0 + rw - 190, ly - 6, 14, col, h=6)
        fig.text(rx0 + rw - 170, ly, label, 11, NAVY, bold=True)

    fig.line(25, 422, 915, 422, GRID, 1)
    fig.text(25, 443, "Coordinates (z, y, x) in places.csv mark the lower corner of each 96^3 block; block center is (z+48, y+48, x+48).", 12, MUTED)
    fig.text(25, 462, "Direct Ref-1 vs Ref-2 floor: median 0.09 vox, 90th percentile 0.32 vox.", 12, MUTED)
    fig.save("height-residuals.png")


if __name__ == "__main__":
    scroll_errors()
    height_residuals()
    print("Generated scroll-errors.png and height-residuals.png")
