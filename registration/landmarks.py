"""Independent multi-resolution landmark measurements between native and binned CT scans.

Verifies a cross-resolution coordinate map using two classes of geometric landmarks
that are distinct from image patches used to fit the map:

- ``end``: Where a high-contrast stroke terminates along one axis. Candidate ends
  are detected in the binned volume alone; a 1-D native-resolution profile is then
  sampled around the predicted native position and measured by the same step-edge
  locator (``end_of``). Ends along axis 0 probe axial depth; ends along axes 1 and 2
  probe the two in-plane directions.
- ``tube``: The circular inner edge of a cylindrical support tube (``inner_edge``),
  constraining the two in-plane coordinates and isotropic scale across depth slabs.

Default physical scale for the 9x binned model-scroll calibration:
1 binned voxel = 9 native pixels = 129.6 micrometres.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as nd

UM = 129.6

C = np.array(
    [
        [-1.8802651586739665, -0.16869263076942526, 0.056288451050005406],
        [0.10891992178627352, -0.0036793653795210383, 1.4968050141514513],
        [-0.008565473150422262, 0.029708331932601438, 1.7757695386422245e-05],
        [-1.075524122210802, 0.01535848453398191, 0.036830225503645675],
    ],
    dtype=np.float64,
)

INK = 0.02
REACH = 27
WIDE = 72


def to_binned(p: np.ndarray | list[float], C: np.ndarray = C) -> np.ndarray:
    """Map ``... x 3`` native ``(plane, row, column)`` to binned ``(slice, row, column)``.

    Note that the binned in-plane grid is transposed relative to the native plane.
    """
    pts = np.asarray(p, dtype=np.float64)
    z = pts[..., 0]
    y = (pts[..., 2] - 6.0) / 9.0
    x = (pts[..., 1] - 103.0) / 9.0
    basis = np.stack(
        [
            np.ones_like(z),
            (z - 2600.0) / 1000.0,
            (y - 178.0) / 100.0,
            (x - 178.0) / 100.0,
        ],
        axis=-1,
    )
    return np.stack([z / 9.0 + 27.0, y - 12.0, x - 9.0], axis=-1) + basis @ C


def to_native(b: np.ndarray | list[float], C: np.ndarray = C, rounds: int = 12) -> np.ndarray:
    """Invert ``to_binned`` via fixed-point iteration from binned to native coordinates."""
    binned = np.asarray(b, dtype=np.float64)
    pts = np.stack(
        [
            (binned[..., 0] - 27.0) * 9.0,
            (binned[..., 2] + 9.0) * 9.0 + 103.0,
            (binned[..., 1] + 12.0) * 9.0 + 6.0,
        ],
        axis=-1,
    )
    for _ in range(rounds):
        err = binned - to_binned(pts, C)
        pts = pts + np.stack([err[..., 0], err[..., 2], err[..., 1]], axis=-1) * 9.0
    return pts


def ends(
    V: np.ndarray,
    axis: int,
    limits: tuple[float, float],
    far: float = 76.0,
    centre: tuple[float, float] = (168.0, 162.0),
    run: int = 6,
    gap: int = 5,
    low: float = 0.4,
    *,
    ink: float = INK,
    border: int = 10,
) -> list[tuple[int, int, int, int, int, float]]:
    """Detect stroke terminations along ``axis`` of the binned volume ``V``.

    Requires at least ``run`` consecutive voxels at or above ``ink`` along ``axis``,
    immediately followed by at least ``gap`` voxels whose maximum intensity does not
    exceed ``low`` times the stroke's median plateau height.

    Returns tuples ``(edge, slice, row, column, side, height)``, where ``edge`` is the
    local coordinate of the last bright voxel along ``axis`` and ``side`` is ``+1`` when
    the stroke terminates toward increasing coordinates (``-1`` otherwise).
    """
    vol_arr = np.asarray(V)
    pad = 12 if axis == 0 else 0
    a0 = max(0, int(np.floor(limits[0])) - pad)
    a1 = min(len(vol_arr), int(np.ceil(limits[1])) + 1 + pad)
    v = np.moveaxis(np.asarray(vol_arr[a0:a1]), axis, 0)
    n_axis = len(v)
    mask = v >= ink
    csum = np.concatenate(
        [np.zeros((1,) + mask.shape[1:], dtype=np.int32), np.cumsum(mask, axis=0, dtype=np.int32)],
        axis=0,
    )
    max_row = vol_arr.shape[1] - border
    max_col = vol_arr.shape[2] - border
    out: list[tuple[int, int, int, int, int, float]] = []

    for side in (1, -1):
        for i in range(run + 1, n_axis - run - 1):
            j = i + side
            full = (csum[i + 1] - csum[i + 1 - run] == run) if side > 0 else (csum[i + run] - csum[i] == run)
            for q in np.argwhere(full & ~mask[j]):
                prof = v[(slice(None),) + tuple(q)]
                hi = np.median(prof[i - 4 : i]) if side > 0 else np.median(prof[i + 1 : i + 5])
                outside = prof[j + 1 : j + 1 + gap] if side > 0 else prof[max(0, j - gap) : j]
                if len(outside) < gap or outside.max() > low * hi:
                    continue
                x = np.insert(np.asarray(q), axis, i)
                x[0] += a0
                in_plane_ok = (
                    x[1] >= border
                    and x[2] >= border
                    and x[1] < max_row
                    and x[2] < max_col
                )
                if (
                    limits[0] <= x[0] <= limits[1]
                    and np.hypot(x[1] - centre[0], x[2] - centre[1]) > far
                    and in_plane_ok
                ):
                    out.append((int(i), int(x[0]), int(x[1]), int(x[2]), side, float(hi)))
    return out


def choose(
    rows: list[tuple[int, int, int, int, int, float]],
    most: int = 15,
    apart: float = 8.0,
) -> list[tuple[int, int, int, int, int, float]]:
    """Select up to ``most`` highest-contrast ends separated by at least ``apart`` voxels."""
    keep: list[tuple[int, int, int, int, int, float]] = []
    for cand in sorted(rows, key=lambda item: -item[5]):
        if len(keep) < most and all(
            np.linalg.norm(np.array(cand[1:4], dtype=np.float64) - np.array(prev[1:4], dtype=np.float64)) >= apart
            for prev in keep
        ):
            keep.append(cand)
    return keep


def end_of(p: np.ndarray | list[float], side: int) -> tuple[float | None, str]:
    """Locate a stroke end in a 1-D profile of ``2 * WIDE + 1`` native pixels.

    The profile has step 1 native pixel with its centre at the predicted landmark
    location. Returns ``(offset_native_px, "")`` on success or ``(None, reason)``
    when no clean single step crossing exists within ``+-REACH`` native pixels.
    """
    q = np.asarray(p, dtype=np.float64)[::side]
    mid = len(q) // 2
    csum = np.concatenate([[0.0], np.cumsum(q)])
    s = np.arange(-REACH, REACH + 1) + mid
    w = 36
    step = (csum[s] - csum[s - w] - (csum[s + w] - csum[s])) / w
    k = int(step.argmax())
    peak = (
        (step[1:-1] >= step[:-2])
        & (step[1:-1] >= step[2:])
        & (np.abs(np.arange(1, len(s) - 1) - k) > 12)
    )
    second = float(step[1:-1][peak].max()) if peak.any() else -np.inf
    if step[k] <= 0:
        return None, "no end"
    if second > 0.6 * step[k]:
        return None, "two ends"

    idx = int(s[k])
    hi = float(np.median(q[idx - w : idx - 6]))
    lo = float(np.median(q[idx + 6 : idx + w]))
    lev = 0.5 * (hi + lo)
    if lo > 0.6 * hi:
        return None, "no clear end"

    window = np.arange(idx - 10, idx + 10)
    diff = q[window] - lev
    crossings = np.nonzero((diff[:-1] > 0) & (diff[1:] <= 0))[0]
    if not len(crossings):
        return None, "no crossing"

    best = int(crossings[np.abs(crossings - 9.5).argmin()])
    edge = float(window[best] + diff[best] / (diff[best] - diff[best + 1]) - mid)
    if abs(edge) > REACH:
        return None, "at the limit"
    return edge * side, ""


def binned_profile(
    V: np.ndarray,
    x: np.ndarray | list[float] | tuple[float, ...],
    axis: int,
    *,
    scale: float = 9.0,
    wide: int = WIDE,
) -> np.ndarray:
    """Sample ``V`` along ``axis`` around voxel ``x`` at ``1 / scale`` voxel steps."""
    offsets = np.arange(-wide, wide + 1, dtype=np.float64) / scale
    coords = [np.full(len(offsets), float(coord), dtype=np.float64) for coord in x]
    coords[axis] = coords[axis] + offsets
    return nd.map_coordinates(V, coords, order=1, mode="nearest")


def inner_edge(
    img: np.ndarray,
    row: float,
    col: float,
    r0: float,
    scale: float = 1.0,
    n: int = 720,
) -> tuple[float, float, float, float, int]:
    """Fit a circle to the inner edge of a cylindrical support tube via radial profiles.

    ``scale`` is the pixel size of ``img`` in native pixels (``1.0`` for native slabs,
    ``9.0`` for 9x binned slices). Returns ``(row, col, radius, spread, n_points)``
    where ``row``, ``col``, ``radius``, and ``spread`` are in pixels of ``img``.
    """
    theta = np.arange(n, dtype=np.float64) * (2.0 * np.pi / n)
    circle = np.array([row, col, r0], dtype=np.float64)
    res = np.zeros(0, dtype=np.float64)
    edge_r = np.zeros(0, dtype=np.float64)

    for _ in range(4):
        step = min(0.5, 0.05 * 9.0 / scale)
        radii = np.arange(circle[2] - 36.0 / scale, circle[2] + 30.0 / scale, step)
        samples = nd.map_coordinates(
            img,
            [
                circle[0] + radii[:, None] * np.sin(theta),
                circle[1] + radii[:, None] * np.cos(theta),
            ],
            order=1,
        )
        n_inner = max(3, int(12.0 / scale / (radii[1] - radii[0])))
        lo = np.median(samples[:n_inner])
        hi_mask = (radii > circle[2] + 12.0 / scale) & (radii < circle[2] + 27.0 / scale)
        hi = np.median(samples[hi_mask])
        mid_level = 0.5 * (lo + hi)

        above = samples > mid_level
        first = above.argmax(axis=0)
        valid = (first > 0) & above.any(axis=0)
        valid_idx = np.nonzero(valid)[0]

        a = samples[first[valid_idx] - 1, valid_idx]
        b = samples[first[valid_idx], valid_idx]
        dr = radii[1] - radii[0]
        edge_r = radii[first[valid_idx] - 1] + dr * (mid_level - a) / (b - a)
        angles = theta[valid_idx]

        sol = np.zeros(3, dtype=np.float64)
        for _ in range(3):
            design = np.c_[np.sin(angles), np.cos(angles), np.ones(len(angles))]
            sol = np.linalg.lstsq(design, edge_r, rcond=None)[0]
            res = edge_r - design @ sol
            mad_thresh = max(3.0 * 1.4826 * float(np.median(np.abs(res))), 1e-3)
            inliers = np.abs(res) <= mad_thresh
            edge_r = edge_r[inliers]
            angles = angles[inliers]

        circle = np.array([circle[0] + sol[0], circle[1] + sol[1], sol[2]], dtype=np.float64)

    return float(circle[0]), float(circle[1]), float(circle[2]), float(res.std()), int(len(edge_r))
