"""Equivalence tests for marks-between-scans with and without vesuvius_core."""
import hashlib
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import move_sheet
import scans


def test_scans_py_matches_cut_and_rejoin():
    peer = ROOT.parent / "cut-and-rejoin" / "scans.py"
    if not peer.exists():
        pytest.skip("cut-and-rejoin sibling fork not present")
    assert hashlib.sha256((ROOT / "scans.py").read_bytes()).digest() == hashlib.sha256(peer.read_bytes()).digest()


def test_move_sheet_load_save_roundtrip(tmp_path):
    pytest.importorskip("tifffile")
    p = np.array([[[10.0, 20.0, 30.0], [10.0, 28.0, 30.0]], [[18.0, 20.0, 30.0], [np.nan, np.nan, np.nan]]], dtype=np.float64)
    out = tmp_path / "sheet"
    move_sheet.save(str(out), p, {"uuid": "s1"})
    loaded, meta = move_sheet.load(str(out))
    np.testing.assert_allclose(loaded, p, equal_nan=True)
    assert meta["uuid"] == "s1"
    assert hasattr(scans, "Scan")
