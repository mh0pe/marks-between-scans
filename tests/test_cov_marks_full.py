"""Comprehensive offline synthetic unit tests covering all 7 modules in marks-between-scans."""
from __future__ import annotations

import ctypes
import csv
import importlib
import io
import json
import os
from pathlib import Path
import runpy
import struct
import sys
import types
import urllib.error

import numcodecs
import numpy as np
from PIL import Image
import pytest
from scipy.ndimage import gaussian_filter, shift as nd_shift

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import check_scrolls
import compare_warp
import move_sheet
from results import charts as results_charts
import scans
import shift
import show_sheet


class InProcessPool:
    """Deterministic in-process drop-in replacement for multiprocessing.Pool."""

    def __init__(self, processes=None, initializer=None, initargs=()):
        self.processes = processes
        self._initializer = initializer
        self._initargs = initargs

    def __enter__(self):
        if self._initializer is not None:
            self._initializer(*self._initargs)
        return self

    def __exit__(self, exc_type, exc, tb):
        return False

    def map(self, func, iterable, chunksize=1):
        return [func(item) for item in iterable]

    def imap_unordered(self, func, iterable, chunksize=1):
        for item in iterable:
            yield func(item)


def _make_textured_volume(shape=(96, 96, 96), seed=42) -> np.ndarray:
    """Create a smooth, high-contrast 8-bit 3D texture suitable for correlation and least squares."""
    rng = np.random.default_rng(seed)
    base = gaussian_filter(rng.normal(0.0, 1.0, size=shape), sigma=2.2)
    lo, hi = float(base.min()), float(base.max())
    scaled = 35.0 + 200.0 * (base - lo) / (hi - lo + 1e-9)
    return np.clip(np.round(scaled), 10, 250).astype(np.uint8)


def _write_zarr_v2(scan_dir: Path, vol: np.ndarray, chunk_size: int = 32, compressor: dict | None = None) -> Path:
    """Write a local Zarr v2 level-0 volume directory from a 3D uint8 array."""
    lvl = scan_dir / "0"
    lvl.mkdir(parents=True, exist_ok=True)
    codec = numcodecs.get_codec(compressor) if compressor else None
    meta = {
        "zarr_format": 2,
        "shape": list(vol.shape),
        "chunks": [chunk_size, chunk_size, chunk_size],
        "dtype": "|u1",
        "compressor": compressor,
        "dimension_separator": ".",
    }
    (lvl / ".zarray").write_text(json.dumps(meta), encoding="utf-8")
    nz, ny, nx = [int(np.ceil(s / chunk_size)) for s in vol.shape]
    for kz in range(nz):
        for ky in range(ny):
            for kx in range(nx):
                block = np.zeros((chunk_size, chunk_size, chunk_size), dtype=np.uint8)
                sub = vol[
                    kz * chunk_size : (kz + 1) * chunk_size,
                    ky * chunk_size : (ky + 1) * chunk_size,
                    kx * chunk_size : (kx + 1) * chunk_size,
                ]
                block[: sub.shape[0], : sub.shape[1], : sub.shape[2]] = sub
                if (block == 0).all():
                    continue
                raw = block.tobytes()
                payload = bytes(codec.encode(raw)) if codec is not None else raw
                (lvl / f"{kz}.{ky}.{kx}").write_bytes(payload)
    return scan_dir


def test_shift_estimators_and_fields():
    flat = np.ones((24, 24, 24), dtype=np.uint8) * 50
    s_c0, p_c0 = shift.coarse(flat, flat)
    assert np.array_equal(s_c0, np.zeros(3, dtype=int)) and p_c0 == 0.0
    s_f0, m_f0 = shift.fine(flat, flat)
    assert np.array_equal(s_f0, np.zeros(3)) and m_f0 == 0.0

    # Recall shift convention: new(x + s) == old(x), i.e., new = nd_shift(old, +s)
    vol = _make_textured_volume((48, 48, 48), seed=7)
    int_shift = np.array([3, -2, 4], dtype=int)
    moved_int = np.clip(np.round(nd_shift(vol.astype(np.float32), int_shift, order=1, mode="nearest")), 0, 255).astype(
        np.uint8
    )
    got_coarse, peak = shift.coarse(vol, moved_int)
    np.testing.assert_array_equal(got_coarse, int_shift)
    assert peak > 5.0

    sub_shift = np.array([0.45, -0.35, 0.25])
    moved_sub = np.clip(nd_shift(vol.astype(np.float32), sub_shift, order=3, mode="nearest"), 0, 255).astype(np.uint8)
    got_fine, match = shift.fine(vol, moved_sub)
    assert match > 0.95
    assert np.linalg.norm(got_fine - sub_shift) < 0.12

    # Exercise non-early-exit loop completion when rounds=1
    got_one, match_one = shift.fine(vol, moved_sub, rounds=1)
    assert match_one > 0.9

    got_second = shift.second(vol, moved_sub)
    assert np.linalg.norm(got_second - sub_shift) < 0.15

    rng = np.random.default_rng(11)
    places = rng.uniform(0.0, 2000.0, size=(25, 3))
    true_shifts = np.c_[0.003 * places[:, 0] + 5.0, -0.001 * places[:, 1] + 2.0, np.full(len(places), -1.5)]
    fn_line = shift.line(places, true_shifts)
    np.testing.assert_allclose(fn_line(places[0]), true_shifts[0:1], atol=1e-6)
    np.testing.assert_allclose(fn_line(places[:4]), true_shifts[:4], atol=1e-6)

    # Exercise multi-batch (>512) evaluation in shift.field (ridge penalty 0.5 regularizes slopes, 1e-9 on intercept)
    places_dense = rng.uniform(0.0, 200.0, size=(60, 3))
    shifts_dense = np.c_[0.003 * places_dense[:, 0] + 5.0, -0.001 * places_dense[:, 1] + 2.0, np.full(len(places_dense), -1.5)]
    queries = rng.uniform(20.0, 180.0, size=(600, 3))
    expected_q = np.c_[0.003 * queries[:, 0] + 5.0, -0.001 * queries[:, 1] + 2.0, np.full(len(queries), -1.5)]
    pred_field = shift.field(places_dense, shifts_dense, queries, width=150.0)
    assert pred_field.shape == (600, 3)
    np.testing.assert_allclose(pred_field, expected_q, atol=0.05)


def test_scans_read_local_remote_and_retries(tmp_path, monkeypatch):
    missing = tmp_path / "does_not_exist.bin"
    assert scans.read(str(missing)) is None

    sample = tmp_path / "sample.bin"
    sample.write_bytes(b"0123456789abcdef")
    assert scans.read(str(sample)) == b"0123456789abcdef"
    assert scans.read(str(sample), span=(2, 5)) == b"2345"
    assert scans.read(str(sample), span=(-4, 0)) == b"cdef"

    seen_headers = []

    class FakeResp:
        def __init__(self, data: bytes):
            self._data = data

        def read(self):
            return self._data

    def fake_urlopen(req, timeout=20):
        seen_headers.append((req.full_url, dict(req.headers)))
        if "notfound" in req.full_url:
            raise urllib.error.HTTPError(req.full_url, 404, "Not Found", hdrs=None, fp=None)
        if "flaky" in req.full_url and len(seen_headers) == 1:
            raise RuntimeError("transient network hiccup")
        if "always500" in req.full_url:
            raise urllib.error.HTTPError(req.full_url, 500, "Server Error", hdrs=None, fp=None)
        return FakeResp(b"payload")

    monkeypatch.setattr(scans.urllib.request, "urlopen", fake_urlopen)
    monkeypatch.setattr(scans.time, "sleep", lambda _: None)

    assert scans.read("flaky/key.bin", span=(0, 6), tries=2) == b"payload"
    assert seen_headers[0][0].startswith(scans.STORE)
    assert seen_headers[0][1].get("Range") == "bytes=0-6"

    assert scans.read("https://example.test/tail.bin", span=(-16, 0), tries=1) == b"payload"
    assert seen_headers[-1][1].get("Range") == "bytes=-16"

    assert scans.read("notfound/key.bin", tries=2) is None

    with pytest.raises(IOError, match="could not read"):
        scans.read("always500/key.bin", tries=2)


def test_scans_unpacker_compressed_zarr2_and_packed_vcd3d(tmp_path, monkeypatch):
    # 1. _unpacker via fake vc_delta3d Python module
    fake_vc = types.ModuleType("vc_delta3d")

    class FakeDelta3D:
        def decode(self, raw: bytes) -> bytes:
            return raw[::-1]

    fake_vc.Delta3D = FakeDelta3D
    monkeypatch.delenv("VC_DELTA3D_LIB", raising=False)
    monkeypatch.setitem(sys.modules, "vc_delta3d", fake_vc)
    unpack_py = scans._unpacker()
    chunk = np.arange(8, dtype=np.uint8).reshape(2, 2, 2)
    np.testing.assert_array_equal(unpack_py(chunk.tobytes()[::-1], 2), chunk)

    # 2. _unpacker via VC_DELTA3D_LIB ctypes branch (success and failure)
    monkeypatch.setenv("VC_DELTA3D_LIB", "/fake/libvc_delta3d.so")
    state = {"ret": 1}

    class FakeCDLL:
        def __init__(self, path):
            self.path = path

            def vc_decompress(src_ptr, src_len, dst_ptr, dst_len):
                if state["ret"] == 1:
                    ctypes.memmove(dst_ptr, src_ptr, dst_len)
                return state["ret"]

            self.vc_decompress = vc_decompress

    monkeypatch.setattr(ctypes, "CDLL", FakeCDLL)
    unpack_c = scans._unpacker()
    np.testing.assert_array_equal(unpack_c(chunk.tobytes(), 2), chunk)
    state["ret"] = 0
    with pytest.raises(ValueError, match="could not unpack"):
        unpack_c(chunk.tobytes(), 2)
    monkeypatch.delenv("VC_DELTA3D_LIB", raising=False)

    # 3. Missing scan metadata raises FileNotFoundError
    with pytest.raises(FileNotFoundError):
        scans.Scan(str(tmp_path / "missing_scan.zarr"))

    # 4. Zarr v2 with zlib compression, missing chunks, cache hit, and forget()
    vol = np.zeros((8, 8, 8), dtype=np.uint8)
    vol[:4, :4, :4] = np.arange(1, 65, dtype=np.uint8).reshape(4, 4, 4)
    z2_dir = _write_zarr_v2(tmp_path / "comp.zarr", vol, chunk_size=4, compressor={"id": "zlib", "level": 1})
    s2 = scans.Scan(str(z2_dir))
    got = s2.box((0, 0, 0), 8)
    np.testing.assert_array_equal(got, vol)
    # Second call hits in-memory chunk cache; out-of-bounds returns zeros
    np.testing.assert_array_equal(s2.box((-2, 0, 0), (4, 4, 4))[2:], vol[:2, :4, :4])
    s2.forget()
    assert s2.cache == {}

    # 5. Zarr v3 packed (.vcd3d.zarr) with shard footer index
    v3_dir = tmp_path / "packed.vcd3d.zarr"
    lvl = v3_dir / "0"
    shard_dir = lvl / "c" / "0" / "0"
    shard_dir.mkdir(parents=True)
    zarr_json = {
        "shape": [8, 8, 8],
        "chunk_grid": {"configuration": {"chunk_shape": [8, 8, 8]}},
        "codecs": [{"configuration": {"chunk_shape": [4, 4, 4]}}],
    }
    (lvl / "zarr.json").write_text(json.dumps(zarr_json), encoding="utf-8")
    # Build shard 0/0/0 with chunk (0,0,0) populated and the other 7 chunks marked empty (2**64 - 1)
    c000_raw = vol[:4, :4, :4].tobytes()[::-1]  # reversed to match FakeDelta3D
    empty_sentinel = 2**64 - 1
    entries = [(0, len(c000_raw))] + [(empty_sentinel, 0)] * 7
    index_bytes = b"".join(struct.pack("<QQ", st, sz) for st, sz in entries) + b"CRC!"
    (shard_dir / "0").write_bytes(c000_raw + index_bytes)

    s3 = scans.Scan(str(v3_dir))
    np.testing.assert_array_equal(s3.box((0, 0, 0), 8), vol)
    # Reading a missing shard (0/0/1 if shape allowed, or direct _shard((9,0,0))) returns None cleanly
    assert s3._shard((9, 0, 0)) is None


def test_vesuvius_core_delegation_paths(tmp_path, monkeypatch):
    fake_core = types.ModuleType("vesuvius_core")
    fake_core_scans = types.ModuleType("vesuvius_core.scans")
    fake_core_surfaces = types.ModuleType("vesuvius_core.surfaces")

    for attr in ("STORE", "Scan", "_pool", "_pools", "_unpacker", "read"):
        setattr(fake_core_scans, attr, getattr(scans, attr))

    saved_calls = []

    def fake_load_tifxyz(folder):
        if "missing" in str(folder):
            raise FileNotFoundError(folder)
        return np.ones((2, 2, 3)), {"uuid": "delegated"}

    def fake_save_tifxyz(folder, p, meta, source_folder=None):
        saved_calls.append((folder, p.shape, meta, source_folder))

    fake_core_surfaces.load_tifxyz = fake_load_tifxyz
    fake_core_surfaces.save_tifxyz = fake_save_tifxyz

    try:
        with monkeypatch.context() as mp:
            mp.setitem(sys.modules, "vesuvius_core", fake_core)
            mp.setitem(sys.modules, "vesuvius_core.scans", fake_core_scans)
            mp.setitem(sys.modules, "vesuvius_core.surfaces", fake_core_surfaces)

            importlib.reload(scans)
            assert scans._USING_VESUVIUS_CORE is True

            p, meta = move_sheet.load("some_sheet")
            assert meta["uuid"] == "delegated" and p.shape == (2, 2, 3)

            missing_dir = tmp_path / "missing_dir"
            missing_dir.mkdir()
            with pytest.raises(SystemExit, match="no tifxyz found"):
                move_sheet.load(str(missing_dir))

            move_sheet.save(str(tmp_path / "out"), p, meta, source_folder="src")
            assert len(saved_calls) == 1
    finally:
        importlib.reload(scans)
        assert scans._USING_VESUVIUS_CORE is False


def test_move_sheet_first_guess_pipeline_and_cli(tmp_path, monkeypatch):
    # Missing local folder without vesuvius_core
    with pytest.raises(SystemExit, match="no tifxyz found"):
        move_sheet.load(str(tmp_path / "absent_tifxyz"))

    # first_guess error, constant-shift branch (low z span), and linear-polyfit branch (large z span)
    places3 = np.array([[100.0, 50.0, 50.0], [900.0, 50.0, 50.0], [2200.0, 50.0, 50.0]])
    with pytest.raises(SystemExit, match="don't match along this sheet"):
        move_sheet.first_guess(places3, np.array([[0, 0, 0, 10.0], [0, 0, 0, 70.0], [0, 0, 0, 5.0]]))

    const_fn = move_sheet.first_guess(
        places3[:2],
        np.array([[4.0, -2.0, 1.0, 80.0], [6.0, -2.0, 1.0, 90.0]]),
    )
    np.testing.assert_array_equal(const_fn(places3[:2]), np.array([[5, -2, 1], [5, -2, 1]]))

    lin_fn = move_sheet.first_guess(
        places3,
        np.array([[2.0, 1.0, -1.0, 85.0], [4.0, 1.0, -1.0, 85.0], [8.0, 1.0, -1.0, 85.0]]),
    )
    assert lin_fn(places3).shape == (3, 3)

    # Build synthetic old/new Zarr volumes with a known uniform shift + an empty corner to exercise
    # empty-cube rejection, lost-cell masking, and full move_sheet CLI execution.
    old_vol = _make_textured_volume((168, 200, 200), seed=99)
    applied_shift = np.array([3.25, -1.5, 2.2])
    new_vol = np.clip(nd_shift(old_vol.astype(np.float32), applied_shift, order=3, mode="nearest"), 0, 255).astype(
        np.uint8
    )
    # No papyrus on the new scan at high y, none on the old one at high x
    new_vol[:, 150:, :90] = 0
    old_vol[:, :90, 150:] = 0

    old_dir = _write_zarr_v2(tmp_path / "old.zarr", old_vol, chunk_size=64)
    new_dir = _write_zarr_v2(tmp_path / "new.zarr", new_vol, chunk_size=64)

    # Create a 5x5 grid with 12-voxel spacing (plus three cells more than 2.5*apart away)
    yy, xx = np.meshgrid(np.linspace(56.0, 104.0, 5), np.linspace(56.0, 104.0, 5), indexing="ij")
    zz = np.full_like(yy, 84.0)
    grid = np.stack([zz, yy, xx], axis=-1)
    # Expand by one extra row: empty on the new scan only, on the old scan only, and outside both scans
    extra = np.full((1, 5, 3), np.nan)
    extra[0, 0] = [84.0, 160.0, 56.0]
    extra[0, 2] = [84.0, 56.0, 160.0]
    extra[0, 4] = [84.0, 182.0, 182.0]
    sheet_pts = np.concatenate([grid, extra], axis=0)

    sheet_dir = tmp_path / "sheet.tifxyz"
    move_sheet.save(str(sheet_dir), sheet_pts, {"uuid": "synth-sheet"})
    mask_img = np.where(np.isfinite(sheet_pts[..., 0]), 255, 0).astype(np.uint8)
    Image.fromarray(mask_img).save(sheet_dir / "mask.png")

    monkeypatch.setattr(move_sheet, "Pool", InProcessPool)

    # First check too-few-matches failure when new scan is completely empty
    empty_dir = _write_zarr_v2(tmp_path / "empty.zarr", np.zeros((168, 200, 200), dtype=np.uint8), chunk_size=64)
    with pytest.raises(SystemExit, match="don't match|too few to move"):
        move_sheet.move(grid[:2, :2], str(old_dir), str(empty_dir), processes=1, apart=12)

    # Also test `len(P) < 10` specifically when coarse guess succeeds on 2 points but only <10 fine cubes match
    small_grid = grid[:2, :3]  # 6 cells < 10
    with pytest.raises(SystemExit, match="too few to move the sheet"):
        move_sheet.move(small_grid, str(old_dir), str(new_dir), processes=1, apart=10)

    # Now run move_sheet.py as __main__ via runpy (with multiprocessing.Pool patched globally)
    import multiprocessing

    monkeypatch.setattr(multiprocessing, "Pool", InProcessPool)
    out_dir = tmp_path / "moved_out"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "move_sheet.py",
            str(sheet_dir),
            "--old",
            str(old_dir),
            "--new",
            str(new_dir),
            "--out",
            str(out_dir),
            "--processes",
            "1",
            "--apart",
            "12",
        ],
    )
    runpy.run_path(str(ROOT / "move_sheet.py"), run_name="__main__")

    report = json.loads((out_dir / "report.json").read_text(encoding="utf-8"))
    assert report["cells"] == 28
    assert report["places_empty_on_the_old_scan"] == 2
    assert report["places_empty_only_on_the_new_scan"] == 1
    assert report["cells_left_empty"] == 3
    assert report["left_out_error_voxels"]["middle"] < 0.25
    assert abs(report["moved_by_voxels"]["middle"] - float(np.linalg.norm(applied_shift))) < 0.25

    # Run show_sheet.py as __main__ on both orientations (triggering swapaxes and non-swapaxes) and all-zero panel
    zero_scan = scans.Scan(str(empty_dir))
    blank_panel = show_sheet.panel(zero_scan, sheet_pts[0], [84.0, 80.0, 80.0], show_sheet.GREEN, "empty")
    assert blank_panel.size == (1000, 1000)

    pic_path = tmp_path / "preview.png"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "show_sheet.py",
            str(sheet_dir),
            str(out_dir),
            "--old",
            str(old_dir),
            "--new",
            str(new_dir),
            "--out",
            str(pic_path),
        ],
    )
    runpy.run_path(str(ROOT / "show_sheet.py"), run_name="__main__")
    assert pic_path.exists()
    with Image.open(pic_path) as im:
        assert im.size == (3016, 1000)

    # Second orientation where z varies along axis 1 (columns) more than axis 0 (rows) so swapaxes executes
    tilted = grid.copy()
    for c_idx in range(tilted.shape[1]):
        tilted[:, c_idx, 0] += c_idx * 5.0
    tilted_src = tmp_path / "tilted_src.tifxyz"
    tilted_mov = tmp_path / "tilted_mov.tifxyz"
    move_sheet.save(str(tilted_src), tilted, {"uuid": "t1"})
    move_sheet.save(str(tilted_mov), tilted + applied_shift, {"uuid": "t2"})
    pic2_path = tmp_path / "preview2.png"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "show_sheet.py",
            str(tilted_src),
            str(tilted_mov),
            "--old",
            str(old_dir),
            "--new",
            str(new_dir),
            "--out",
            str(pic2_path),
        ],
    )
    runpy.run_path(str(ROOT / "show_sheet.py"), run_name="__main__")
    assert pic2_path.exists()


def test_compare_warp_and_charts_offline(tmp_path, monkeypatch, capsys):
    # 1. compare_warp.py CLI & predict()
    rng = np.random.default_rng(123)
    csv_path = tmp_path / "places_synth.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["scroll", "z", "y", "x", "shift_z", "shift_y", "shift_x", "copied", "formula", "spot", "spot2"])
        for idx in range(8):
            z, y, x = rng.uniform(100, 3000, size=3)
            sz, sy, sx = 0.002 * z + 4.0, -1.0, 2.0
            spot_val = "" if idx == 0 else "0.08"
            w.writerow(["PHercSynth", f"{z:.1f}", f"{y:.1f}", f"{x:.1f}", f"{sz:.3f}", f"{sy:.3f}", f"{sx:.3f}", "10.0", "0.2", spot_val, "0.12"])

    monkeypatch.setattr(sys, "argv", ["compare_warp.py", str(csv_path)])
    runpy.run_path(str(ROOT / "compare_warp.py"), run_name="__main__")
    out_text = capsys.readouterr().out
    assert "scroll,places,affine,warp,on_the_spot" in out_text
    assert "PHercSynth,8," in out_text

    # 2. results/charts.py rendering redirected into tmp_path so tracked results/*.png are never modified
    real_save = Image.Image.save
    saved_files = []

    def redirect_save(self, fp, format=None, **params):
        p = Path(fp)
        target = tmp_path / p.name if p.parent.resolve() == (ROOT / "results").resolve() else p
        saved_files.append(target)
        return real_save(self, target, format=format, **params)

    monkeypatch.setattr(Image.Image, "save", redirect_save)
    # Exercise zero-length bar early return
    c = results_charts.Chart(120, "Title", "Details")
    c.bar(10, 10, 0, "#000000")

    runpy.run_path(str(ROOT / "results" / "charts.py"), run_name="__main__")
    names = {p.name for p in saved_files}
    assert {"scroll-errors.png", "height-residuals.png"}.issubset(names)
    for name in ("scroll-errors.png", "height-residuals.png"):
        assert (tmp_path / name).stat().st_size > 10_000


def _wave_volume(shape, shift_zyx=(0.0, 0.0, 0.0)) -> np.ndarray:
    """Fast non-periodic multi-scale 3D textured volume with std > 40 and exact sub-voxel shift."""
    sz, sy, sx = shift_zyx
    z = (np.arange(shape[0], dtype=np.float32) - sz)[:, None, None]
    y = (np.arange(shape[1], dtype=np.float32) - sy)[None, :, None]
    x = (np.arange(shape[2], dtype=np.float32) - sx)[None, None, :]
    field = (
        128.0
        + 32.0 * np.sin(z / 3.7 + 0.4 * np.cos(y / 11.3))
        + 30.0 * np.cos(y / 3.3 + 0.4 * np.sin(x / 10.7))
        + 30.0 * np.sin(x / 3.5 + 0.4 * np.cos(z / 12.1))
        + 26.0 * np.sin(z / 19.0) * np.cos(y / 23.0)
        + 24.0 * np.cos(x / 29.0 + z / 31.0)
        + 20.0 * np.cos((z + y - x) / 6.1)
    )
    return np.clip(np.round(field), 10, 250).astype(np.uint8)


def test_check_scrolls_choose_true_places_and_cli(tmp_path, monkeypatch):
    # 1. Exercise choose() quickly on a small 128^3 high-contrast scan (std > 18, nonzero > 0.97)
    choose_dir = _write_zarr_v2(tmp_path / "choose.zarr", _wave_volume((128, 128, 128)), chunk_size=64)
    chosen = check_scrolls.choose(scans.Scan(str(choose_dir)), n=4)
    assert len(chosen) == 4

    # 2. Compact (260, 304, 304) analytical wave pair with exact sub-voxel shift and one empty corner on new_vol
    applied = (2.4, -1.2, 1.6)
    old_vol = _wave_volume((260, 304, 304), (0.0, 0.0, 0.0))
    new_vol = _wave_volume((260, 304, 304), applied)
    new_vol[:96, :96, :96] = 0

    old_dir = _write_zarr_v2(tmp_path / "cs_old.zarr", old_vol, chunk_size=64)
    new_dir = _write_zarr_v2(tmp_path / "cs_new.zarr", new_vol, chunk_size=64)

    # Deterministic 8 places:
    # - (8, 8, 8) lies inside new_vol[:96, :96, :96] == 0 -> empty == 1
    # - (98, 12, 12) has valid 96^3 block, but -y/-x/+z/-z AROUND (+/-100) cubes fall outside or in empty corner -> <3 neighbors ("", "")
    # - 6 interior places around z=92..102, y=108..116, x=108..116 have >=5 valid AROUND cubes -> spot & spot2 computed!
    fixed_places = [
        (8, 8, 8),
        (98, 12, 12),
        (92, 108, 108),
        (94, 112, 108),
        (96, 108, 112),
        (98, 114, 114),
        (100, 110, 114),
        (102, 114, 110),
    ]

    class FastCheckPool(InProcessPool):
        def imap_unordered(self, func, iterable, chunksize=1):
            if hasattr(func, "__globals__") and "choose" in func.__globals__:
                func.__globals__["choose"] = lambda scan, n=60: fixed_places
            for item in iterable:
                yield func(item)

    import multiprocessing

    monkeypatch.setattr(multiprocessing, "Pool", FastCheckPool)

    real_json_load = json.load

    def fake_json_load(fp, *args, **kwargs):
        data = real_json_load(fp, *args, **kwargs)
        if isinstance(data, dict) and "PHerc0814" in data:
            return {"PHerc0814": {"old": str(old_dir), "new": str(new_dir)}}
        return data

    monkeypatch.setattr(json, "load", fake_json_load)
    out_csv = tmp_path / "check_out.csv"
    monkeypatch.setattr(sys, "argv", ["check_scrolls.py", str(out_csv), "PHerc0814"])
    runpy.run_path(str(ROOT / "check_scrolls.py"), run_name="__main__")

    with out_csv.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 7  # 8 places minus 1 empty on new scan
    blank_spot = [r for r in rows if r["spot"] == ""]
    filled_spot = [r for r in rows if r["spot"] != ""]
    assert len(blank_spot) >= 1
    assert len(filled_spot) >= 5
    assert all(float(r["spot"]) < 0.25 for r in filled_spot)
    assert all(float(r["spot2"]) < 0.35 for r in filled_spot)
