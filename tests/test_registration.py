"""Synthetic offline unit tests for multi-resolution landmark and 3D field registration."""

from __future__ import annotations

import csv
from pathlib import Path
import runpy
import sys

import numpy as np
import pytest
from scipy.ndimage import gaussian_filter, rotate

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import registration
from registration import (
    FRC_THRESHOLD,
    FRCResult,
    alternating_split,
    apply_shift,
    binned_profile,
    checkerboard_split,
    choose,
    end_of,
    ends,
    field_registration,
    frc,
    frc_curve,
    hann_window,
    inner_edge,
    interval,
    judge,
    judge_residuals,
    landmarks,
    measure_slabs,
    middle,
    noticed,
    phase_correlation_shift,
    pyramid_register,
    read,
    register_rotation_translation,
    shell_index,
    shifted,
    to_binned,
    to_native,
    tube_row,
    tubes,
)


def _make_smooth_3d(shape: tuple[int, int, int] = (32, 32, 32), seed: int = 11) -> np.ndarray:
    """Create a smooth band-limited 3D synthetic volume with zero-periodic artefacts suppressed."""
    rng = np.random.default_rng(seed)
    vol = gaussian_filter(rng.normal(0.0, 1.0, size=shape), sigma=1.8, mode="wrap")
    return vol.astype(np.float64)


def _make_tube_image(
    shape: tuple[int, int],
    centre_rc: tuple[float, float],
    radius: float,
    ramp_halfwidth: float = 1.5,
) -> np.ndarray:
    """Synthesize a 2D cross-section with a dark circular bore and bright surrounding wall."""
    yy, xx = np.indices(shape, dtype=np.float64)
    rr = np.hypot(yy - centre_rc[0], xx - centre_rc[1])
    return np.clip((rr - (radius - ramp_halfwidth)) / (2.0 * ramp_halfwidth), 0.0, 1.0)


def test_package_exports():
    for symbol in registration.__all__:
        assert hasattr(registration, symbol)


def test_coordinate_maps_roundtrip():
    single = np.array([2500.0, 1550.0, 1600.0])
    binned = to_binned(single)
    assert binned.shape == (3,)
    recovered = to_native(binned)
    np.testing.assert_allclose(recovered, single, atol=1e-6)

    batch = np.array(
        [
            [1800.0, 900.0, 1100.0],
            [2600.0, 1560.0, 1614.0],
            [3400.0, 2100.0, 1950.0],
        ]
    )
    np.testing.assert_allclose(to_native(to_binned(batch)), batch, atol=1e-6)


def test_stroke_ends_and_choose_selection():
    vol = np.zeros((32, 32, 32), dtype=np.float64)
    # Stroke along axis 0 terminating toward +z at slice 15 and toward -z at slice 8
    vol[8:16, 14, 14] = 0.12
    # Nearby weaker stroke along axis 0 (should be filtered out by apart=6.0 in choose)
    vol[8:16, 16, 16] = 0.06
    # Contaminated gap stroke along axis 0 (gap contains bright outlier > low * hi -> skipped)
    vol[8:16, 22, 22] = 0.10
    vol[18, 22, 22] = 0.08

    # Stroke along axis 1
    vol[16, 9:18, 20] = 0.15
    # Stroke along axis 2
    vol[18, 20, 10:19] = 0.14

    found_z = ends(vol, axis=0, limits=(5, 25), far=1.0, centre=(0.0, 0.0), border=4)
    assert len(found_z) >= 4
    sides_z = {row[4] for row in found_z}
    assert sides_z == {-1, 1}
    assert all((row[2], row[3]) != (22, 22) or row[4] == -1 for row in found_z)

    chosen_z = choose(found_z, most=2, apart=6.0)
    assert len(chosen_z) == 2
    assert chosen_z[0][5] >= chosen_z[1][5]
    dist = np.linalg.norm(np.array(chosen_z[0][1:4]) - np.array(chosen_z[1][1:4]))
    assert dist >= 6.0

    found_y = ends(vol, axis=1, limits=(10, 22), far=1.0, centre=(0.0, 0.0), border=4)
    found_x = ends(vol, axis=2, limits=(10, 22), far=1.0, centre=(0.0, 0.0), border=4)
    assert len(found_y) >= 2
    assert len(found_x) >= 2


def test_end_of_all_outcomes_and_binned_profile():
    n_len = 2 * landmarks.WIDE + 1  # 145
    xs = np.arange(n_len, dtype=np.float64) - landmarks.WIDE

    # 1. Valid step edge toward +1 and -1
    true_offset = 4.25
    prof_pos = 1.0 / (1.0 + np.exp((xs - true_offset) / 0.8))
    est_pos, reason_pos = end_of(prof_pos, side=1)
    assert reason_pos == ""
    assert est_pos is not None and abs(est_pos - true_offset) < 0.25

    prof_neg = prof_pos[::-1]
    est_neg, reason_neg = end_of(prof_neg, side=-1)
    assert reason_neg == ""
    assert est_neg is not None and abs(est_neg + true_offset) < 0.25

    # 2. 'no end': flat zero profile
    est, reason = end_of(np.zeros(n_len), side=1)
    assert est is None and reason == "no end"

    # 3. 'two ends': two bright strokes separated by a dark gap produce two local step maxima > 12 px apart
    two_steps = np.zeros(n_len, dtype=np.float64)
    two_steps[: landmarks.WIDE - 18] = 1.0
    two_steps[landmarks.WIDE - 2 : landmarks.WIDE + 18] = 1.0
    est, reason = end_of(two_steps, side=1)
    assert est is None and reason == "two ends"

    # 4. 'no clear end': downstream baseline remains > 0.6 * upstream plateau
    unclear = np.where(xs <= 0.0, 1.0, 0.75)
    est, reason = end_of(unclear, side=1)
    assert est is None and reason == "no clear end"

    # 5. 'no crossing': step occurs far left (index 30), outside [idx-10, idx+10) around s[0]=45
    no_cross = np.zeros(n_len, dtype=np.float64)
    no_cross[:30] = 1.0
    est, reason = end_of(no_cross, side=1)
    assert est is None and reason == "no crossing"

    # 6. 'at the limit': step at index 36 falls inside [35, 55) around s[0]=45 with |edge|=36.5 > 27
    at_limit = np.zeros(n_len, dtype=np.float64)
    at_limit[:36] = 1.0
    est, reason = end_of(at_limit, side=1)
    assert est is None and reason == "at the limit"

    # 7. binned_profile sampling along all 3 axes
    vol = np.zeros((30, 30, 30), dtype=np.float64)
    vol[:16, 15, 15] = 1.0
    sampled = binned_profile(vol, (15.5, 15.0, 15.0), axis=0)
    assert sampled.shape == (n_len,)
    bp_offset, bp_reason = end_of(sampled, side=1)
    assert bp_reason == "" and bp_offset is not None and abs(bp_offset) < 2.0


def test_inner_edge_and_tubes_pipeline(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    # Direct inner_edge check at native scale=1.0
    native_true = (350.0, 355.0, 72.0)
    slab = _make_tube_image((520, 520), (native_true[0], native_true[1]), native_true[2], ramp_halfwidth=2.0)
    r_est, c_est, rad_est, spread, n_pts = inner_edge(slab, 348.0, 357.0, 70.5, scale=1.0, n=360)
    assert abs(r_est - native_true[0]) < 0.15
    assert abs(c_est - native_true[1]) < 0.15
    assert abs(rad_est - native_true[2]) < 0.15
    assert spread < 0.2
    assert n_pts > 300

    # Paired binned volume at z = -200
    plane_z = -200
    b_centre = to_binned([plane_z, native_true[0], native_true[1]])
    b_slice_2d = _make_tube_image(
        (64, 64),
        (float(b_centre[1]), float(b_centre[2])),
        native_true[2] / 9.0,
        ramp_halfwidth=0.35,
    )
    binned_vol = np.repeat(b_slice_2d[None, :, :], 8, axis=0)

    info = tube_row(
        plane_z,
        slab,
        binned_vol,
        native_init=(348.5, 356.5, 71.0),
    )
    assert abs(float(info["row_um"])) < 6.0
    assert abs(float(info["col_um"])) < 6.0
    assert abs(float(info["scale"]) - 1.0) < 0.02

    # Save slab NPZ and binned NPY for measure_slabs + CLI __main__ tests
    slabs_dir = tmp_path / "slabs"
    slabs_dir.mkdir()
    np.savez(slabs_dir / f"{plane_z}.npz", m=slab)
    binned_npy = tmp_path / "binned.npy"
    np.save(binned_npy, binned_vol)
    out_csv = tmp_path / "tube.csv"

    rows = measure_slabs(
        slabs_dir,
        out_csv,
        [plane_z],
        binned_path=binned_npy,
        native_init=(348.5, 356.5, 71.0),
    )
    assert len(rows) == 1 and out_csv.is_file()

    cli_csv = tmp_path / "tube_cli.csv"
    cli_rows = tubes.main(
        [
            "--binned",
            str(binned_npy),
            "--native-init",
            "348.5",
            "356.5",
            "71.0",
            str(slabs_dir),
            str(cli_csv),
            str(plane_z),
        ]
    )
    assert len(cli_rows) == 1 and cli_csv.is_file()

    # Cover `if __name__ == "__main__":` via runpy
    main_csv = tmp_path / "tube_main.csv"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "registration.tubes",
            "--binned",
            str(binned_npy),
            "--native-init",
            "348.5",
            "356.5",
            "71.0",
            str(slabs_dir),
            str(main_csv),
            str(plane_z),
        ],
    )
    monkeypatch.delitem(sys.modules, "registration.tubes", raising=False)
    runpy.run_module("registration.tubes", run_name="__main__")
    assert main_csv.is_file()


def test_judge_audit_and_shift_controls(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    assert middle([-12.0, 4.0, 9.0]) == 9.0
    ci = interval([[2.0, 4.0, 6.0], [3.0, 5.0, 7.0], [1.0, 5.0, 8.0]], middle, n=80, seed=3)
    assert len(ci) == 2 and ci[0] <= ci[1]

    ends_rows = []
    rng = np.random.default_rng(5)
    for axis in range(3):
        for r_idx in range(3):
            for k in range(4):
                res = float(rng.uniform(-14.0, 14.0))
                ends_rows.append(
                    {
                        "axis": str(axis),
                        "range": f"band_{r_idx}",
                        "binned_reason": "",
                        "residual_um": f"{res:.3f}",
                        "turned_um": f"{185.0 + res:.3f}",
                    }
                )
        # Also include a rejected binned row so filter logic is exercised
        ends_rows.append(
            {
                "axis": str(axis),
                "range": "band_0",
                "binned_reason": "no end",
                "residual_um": "",
                "turned_um": "",
            }
        )

    tube_rows = [
        {"row_um": "4.5", "col_um": "-6.0", "scale": "1.0008"},
        {"row_um": "-3.2", "col_um": "5.1", "scale": "0.9993"},
        {"row_um": "2.0", "col_um": "-1.5", "scale": "1.0002"},
    ]

    verdict = judge_residuals(ends_rows, tube_rows, boot=80)
    assert verdict["passes"] is True
    for name in ("depth", "row", "column"):
        assert verdict["directions"][name]["passes"] is True

    # Sparse range case: >= 8 measurements across 3 ranges, each with < 4 points (worst = NaN),
    # plus an under-powered axis (< 8 measurements -> passes = False)
    sparse_ends = []
    for r_idx, count in enumerate((3, 3, 2)):
        for _ in range(count):
            sparse_ends.append(
                {
                    "axis": "0",
                    "range": f"s_{r_idx}",
                    "binned_reason": "",
                    "residual_um": "8.0",
                }
            )
    sparse_ends.append({"axis": "1", "range": "s_0", "binned_reason": "", "residual_um": "5.0"})
    sparse_verdict = judge_residuals(sparse_ends, tube_rows, boot=40)
    assert np.isnan(sparse_verdict["directions"]["depth"]["largest_range_median"])
    assert sparse_verdict["directions"]["depth"]["passes"] is True
    assert sparse_verdict["directions"]["row"]["passes"] is False
    assert sparse_verdict["passes"] is False

    ctrl = shifted(ends_rows, tube_rows, sizes=(130.0, 260.0), boot=30)
    for label, per_dir in ctrl.items():
        assert per_dir == {"depth": False, "row": False, "column": False}, f"Unexpected pass at {label}"

    min_shift = noticed(ends_rows, tube_rows, step=25, boot=25)
    assert all(0 < min_shift[name] <= 100 for name in ("depth", "row", "column"))

    # Write CSVs and run CLI + __main__
    ends_csv = tmp_path / "ends.csv"
    with ends_csv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(ends_rows[0]))
        writer.writeheader()
        writer.writerows(ends_rows)

    tube_csv = tmp_path / "tube.csv"
    with tube_csv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(tube_rows[0]))
        writer.writeheader()
        writer.writerows(tube_rows)

    assert len(read(ends_csv)) == len(ends_rows)
    summary = judge.main([str(tmp_path), "--boot", "40", "--control-boot", "20"])
    assert summary["result"]["passes"] is True
    assert all(not summary["turned_by_90_degrees"][d]["passes"] for d in ("depth", "row", "column"))

    monkeypatch.setattr(
        sys,
        "argv",
        ["registration.judge", str(tmp_path), "--boot", "30", "--control-boot", "15"],
    )
    monkeypatch.delitem(sys.modules, "registration.judge", raising=False)
    runpy.run_module("registration.judge", run_name="__main__")


def test_frc_and_phase_correlation():
    # hann_window including degenerate axis n < 2
    w_deg = hann_window((1, 8, 8))
    assert w_deg.shape == (1, 8, 8)
    assert np.allclose(w_deg[0, 0, :], 0.0)

    idx_iso, l_iso = shell_index((16, 16, 16))
    assert idx_iso.shape == (16, 16, 16) and l_iso == 16.0
    idx_dec, l_dec = shell_index((8, 8, 8), spacing=(2.0, 2.0, 2.0))
    assert idx_dec.shape == (8, 8, 8) and l_dec == 16.0

    with pytest.raises(ValueError, match="identical shapes"):
        frc_curve(np.zeros((8, 8, 8)), np.zeros((8, 8, 10)))

    # Identical volumes stay correlated across all shells -> crossing_shell is None
    sig = _make_smooth_3d((24, 24, 24), seed=19)
    same_res = frc_curve(sig, sig, apodise=False)
    assert same_res.crossing_shell is None
    assert same_res.resolution_voxels is None
    assert same_res.as_dict()["crossing_shell"] is None

    # Signal + independent high-frequency noise crosses 1/7 threshold cleanly
    rng = np.random.default_rng(23)
    low_freq = gaussian_filter(rng.normal(size=(32, 32, 32)), sigma=3.2, mode="wrap")
    v1 = low_freq + 0.45 * rng.normal(size=(32, 32, 32))
    v2 = low_freq + 0.45 * rng.normal(size=(32, 32, 32))
    noisy_res = frc_curve(v1, v2, apodise=True, voxel_size_um=8.0)
    assert isinstance(noisy_res, FRCResult)
    assert noisy_res.crossing_shell is not None and noisy_res.crossing_shell > 1.0
    assert noisy_res.resolution_voxels is not None and noisy_res.resolution_voxels > 2.0
    assert noisy_res.resolution_um is not None
    as_d = noisy_res.as_dict()
    assert as_d["threshold"] == pytest.approx(FRC_THRESHOLD)
    assert as_d["resolution_um"] == pytest.approx(8.0 * as_d["resolution_voxels"])

    # Direct _first_crossing edge cases: NaN shell and immediate shell-1 drop
    shells = np.arange(5)
    assert frc._first_crossing(shells, np.array([1.0, np.nan, 0.5, 0.05, 0.0]), FRC_THRESHOLD) is not None
    assert frc._first_crossing(shells, np.array([1.0, 0.05, 0.02, 0.01, 0.0]), FRC_THRESHOLD) == 1.0

    # Alternating and checkerboard half-set splits (odd dimensions verify trimming)
    odd_vol = rng.normal(size=(17, 19, 21))
    a_alt, b_alt = alternating_split(odd_vol, axis=1)
    assert a_alt.shape == (17, 9, 21) and b_alt.shape == (17, 9, 21)
    a_chk, b_chk = checkerboard_split(odd_vol)
    assert a_chk.shape == (8, 9, 10) and b_chk.shape == (8, 9, 10)

    # Phase correlation & Fourier shift
    with pytest.raises(ValueError, match="identical shapes"):
        phase_correlation_shift(np.zeros((8, 8, 8)), np.zeros((8, 10, 8)))

    # Constant volume safe division check
    zero_shift, zero_peak = phase_correlation_shift(np.ones((8, 8, 8)), np.ones((8, 8, 8)), upsample=1)
    np.testing.assert_array_equal(zero_shift, np.zeros(3))
    assert zero_peak == 0.0

    int_true = np.array([3.0, -4.0, 2.0])
    mov_int = apply_shift(sig, -int_true)
    est_int, pk_int = phase_correlation_shift(sig, mov_int, upsample=1)
    np.testing.assert_array_equal(est_int, int_true)
    assert pk_int > 0.5

    sub_true = np.array([2.35, -1.65, 0.80])
    mov_sub = apply_shift(sig, -sub_true)
    est_sub, _ = phase_correlation_shift(sig, mov_sub, upsample=20)
    np.testing.assert_allclose(est_sub, sub_true, atol=0.06)


def test_field_registration_pyramid_and_rotation():
    # Helper & error-branch checks
    odd = np.ones((9, 11, 13), dtype=np.float64)
    assert field_registration._box_downsample(odd, 1) is odd
    assert field_registration._box_downsample(odd, 2).shape == (4, 5, 6)
    assert field_registration._ncc(odd, odd) == 0.0

    with pytest.raises(ValueError, match="3-D only"):
        pyramid_register(np.zeros((16, 16)), np.zeros((16, 16)))
    with pytest.raises(ValueError, match="share shape"):
        pyramid_register(np.zeros((8, 8, 8)), np.zeros((8, 8, 10)))
    with pytest.raises(ValueError, match="levels must be >= 1"):
        pyramid_register(np.zeros((8, 8, 8)), np.zeros((8, 8, 8)), levels=0)

    # Single-level pyramid (levels=1)
    ref = _make_smooth_3d((32, 32, 32), seed=31)
    s1_true = np.array([1.25, -0.75, 2.10])
    res_l1 = pyramid_register(ref, apply_shift(ref, -s1_true), levels=1, upsample=20)
    np.testing.assert_allclose(res_l1["shift"], s1_true, atol=0.06)
    assert len(res_l1["per_level"]) == 1

    # 3-level coarse-to-fine pyramid (exercises coarsest, intermediate level=1, and finest level=0)
    s3_true = np.array([5.30, -4.20, 3.60])
    res_l3 = pyramid_register(ref, apply_shift(ref, -s3_true), levels=3, upsample=20)
    np.testing.assert_allclose(res_l3["shift"], s3_true, atol=0.10)
    assert [entry["level"] for entry in res_l3["per_level"]] == [2, 1, 0]
    assert res_l3["near_ambiguity_boundary"] == (False, False, False)

    # Ambiguity boundary detection near N / 2 = 16.0
    s_edge = np.array([15.4, 0.0, 0.0])
    res_edge = pyramid_register(ref, apply_shift(ref, -s_edge), levels=1, upsample=10)
    assert res_edge["near_ambiguity_boundary"][0] is True

    # Angular peak refinement edge cases: flat curve and negative wrapped angle (p_frac > n_t / 2)
    p_flat, v_flat = field_registration._refine_angular_peak(np.ones(36))
    assert p_flat == 0.0 and v_flat == 1.0
    neg_curve = np.cos(np.linspace(0.0, 2.0 * np.pi, 360, endpoint=False) - np.deg2rad(335.0))
    p_neg, _ = field_registration._refine_angular_peak(neg_curve)
    assert p_neg == pytest.approx(-25.0, abs=0.2)

    # Joint rotation + translation error branches & recovery
    with pytest.raises(ValueError, match="3-D only"):
        register_rotation_translation(np.zeros((16, 16)), np.zeros((16, 16)))
    with pytest.raises(ValueError, match="share shape"):
        register_rotation_translation(np.zeros((8, 8, 8)), np.zeros((8, 10, 8)))

    # Build an asymmetric cylindrical 3D phantom confined well inside the inscribed circle
    zz, yy, xx = np.indices((16, 64, 64), dtype=np.float64)
    cy, cx = 31.5, 31.5
    rr = np.hypot(yy - cy, xx - cx)
    ang = np.arctan2(yy - cy, xx - cx)
    radial_env = np.exp(-((rr - 18.0) ** 2) / (2.0 * 4.0 ** 2))
    axial_mod = 1.0 + 0.40 * np.sin(2.0 * np.pi * zz / 16.0) + 0.25 * np.cos(4.0 * np.pi * zz / 16.0)
    angular_pattern = np.cos(ang - 0.4) + 0.7 * np.sin(2.0 * ang + 0.9) + 0.5 * np.cos(3.0 * ang - 1.1)
    phantom_ref = radial_env * axial_mod * angular_pattern

    true_angle_deg = 24.0
    true_shift = np.array([2.30, -0.50, 0.40])
    shifted_ref = apply_shift(phantom_ref, -true_shift)
    moving = rotate(shifted_ref, angle=true_angle_deg, axes=(1, 2), reshape=False, order=3, mode="nearest")

    rt = register_rotation_translation(
        phantom_ref,
        moving,
        rotation_axis=0,
        n_r=48,
        n_t=360,
        levels=2,
        upsample=10,
    )
    assert abs(rt["rotation_deg"] - true_angle_deg) < 1.5
    assert rt["correlation_after"] > rt["correlation_before"] + 0.2
    np.testing.assert_allclose(rt["shift"], true_shift, atol=0.35)
