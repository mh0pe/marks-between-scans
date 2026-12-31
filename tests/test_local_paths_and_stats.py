"""Tests for local relative Zarr paths, mask.png preservation, and pooled places.csv counts."""
import csv
import json
import os
from pathlib import Path

import numpy as np
from PIL import Image
import tifffile

import move_sheet
from scans import Scan


def test_bare_relative_zarr_v2_local_path(tmp_path, monkeypatch):
    """A bare relative directory name (no ./ prefix) must resolve locally, not against S3."""
    scan_dir = tmp_path / "rel_scan.zarr"
    lvl = scan_dir / "0"
    lvl.mkdir(parents=True)
    meta = {
        "zarr_format": 2,
        "shape": [4, 4, 4],
        "chunks": [4, 4, 4],
        "dtype": "|u1",
        "compressor": None,
        "dimension_separator": ".",
    }
    (lvl / ".zarray").write_text(json.dumps(meta))
    arr = np.arange(64, dtype=np.uint8).reshape(4, 4, 4)
    (lvl / "0.0.0").write_bytes(arr.tobytes())

    monkeypatch.chdir(tmp_path)
    scan = Scan("rel_scan.zarr", level=0)
    got = scan.box((0, 0, 0), 4)
    np.testing.assert_array_equal(got, arr)


def test_save_preserves_mask_and_zeroes_lost_cells(tmp_path):
    src = tmp_path / "src_sheet"
    out = tmp_path / "moved_sheet"
    src.mkdir()
    mask = np.full((3, 4), 255, dtype=np.uint8)
    mask[0, 0] = 0
    Image.fromarray(mask).save(src / "mask.png")

    pts = np.ones((3, 4, 3), dtype=np.float64) * 10.0
    pts[2, 3, :] = np.nan
    move_sheet.save(str(out), pts, {"format": "tifxyz"}, source_folder=str(src))

    saved_mask = np.array(Image.open(out / "mask.png"))
    assert saved_mask.shape == (3, 4)
    assert saved_mask[0, 0] == 0
    assert saved_mask[2, 3] == 0
    assert saved_mask[1, 1] == 255
    assert tifffile.imread(out / "z.tif")[2, 3] == -1.0


def test_pooled_places_csv_counts():
    places = Path(__file__).resolve().parent.parent / "results" / "places.csv"
    with places.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 1047
    spot = np.array([float(r["spot"]) for r in rows])
    spot2 = np.array([float(r["spot2"]) for r in rows])
    formula = np.array([float(r["formula"]) for r in rows])
    copied = np.array([float(r["copied"]) for r in rows])
    assert int((spot <= 0.5).sum()) == 1046
    assert int((spot2 <= 0.5).sum()) == 1000
    assert int((formula <= 0.5).sum()) == 477
    assert int((copied <= 0.5).sum()) == 1
