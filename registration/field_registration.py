"""Coarse-to-fine 3-D field translation and axial-rotation registration.

Provides two 3-D volumetric field alignment operators built on a shared
Fourier-shift sign convention (a returned ``shift`` is what ``moving`` must be
Fourier-shifted by via ``frc.apply_shift(moving, shift)`` to align with
``reference``):

1. ``pyramid_register``: Multi-scale 3-D translation pyramid.
   - **Coarsest level**: box-downsamples both volumes by ``2**(levels - 1)`` and
     runs an unrestricted integer FFT phase-correlation search.
   - **Intermediate levels**: doubles the previous level's estimate into the
     current level's voxel grid and runs a direct brute-force integer search
     over the ``5 x 5 x 5 = 125`` candidate offsets within ``+-2`` voxels
     scored by zero-mean normalised cross-correlation (preventing distant
     periodic-texture peaks from hijacking the estimate).
   - **Finest level**: performs the ``+-2``-voxel local integer search,
     pre-aligns ``moving`` via ``apply_shift``, and refines the sub-voxel
     residual to ``1 / upsample`` voxel via ``phase_correlation_shift``.
   - Reports per-level diagnostics plus periodic-correlation ambiguity limits
     ``shape[a] / 2`` and ``near_ambiguity_boundary`` flags within 1 voxel of
     ``+-N/2``.

2. ``register_rotation_translation``: Recovers an in-plane rigid rotation about
   a shared cylinder/scroll ``rotation_axis`` (such as re-mounting between two
   CT acquisitions) followed by a 3-D translation via ``pyramid_register``.
   Projects both volumes along ``rotation_axis``, resamples the 2-D projections
   into polar coordinates ``(r, theta)`` strictly inside the inscribed disk
   (``r_max = 0.45 * min(H, W)``), estimates the angular offset by per-ring
   mean-centred circular FFT cross-correlation with parabolic sub-bin peak
   refinement, de-rotates ``moving`` in 3-D, and hands the de-rotated pair to
   ``pyramid_register``.
"""

from __future__ import annotations

from itertools import product

import numpy as np
from scipy.ndimage import map_coordinates, rotate

from .frc import apply_shift, phase_correlation_shift

_LOCAL_SEARCH_RADIUS = 2


def _box_downsample(volume: np.ndarray, factor: int) -> np.ndarray:
    """Box-average ``volume`` by an integer ``factor`` along all 3 axes.

    Trims each axis from index 0 to the largest multiple of ``factor``
    (identically for ``reference`` and ``moving`` so no relative shift is
    introduced), then averages each ``factor``-sized block.
    """
    if factor == 1:
        return volume
    trimmed_shape = tuple((n // factor) * factor for n in volume.shape)
    sl = tuple(slice(0, n) for n in trimmed_shape)
    v = volume[sl]
    reshaped = v.reshape(
        trimmed_shape[0] // factor,
        factor,
        trimmed_shape[1] // factor,
        factor,
        trimmed_shape[2] // factor,
        factor,
    )
    return reshaped.mean(axis=(1, 3, 5))


def _ncc(a: np.ndarray, b: np.ndarray) -> float:
    """Zero-mean normalised cross-correlation in ``[-1, 1]``."""
    am = a - a.mean()
    bm = b - b.mean()
    denom = np.sqrt(np.sum(am * am) * np.sum(bm * bm))
    if denom <= 0:
        return 0.0
    return float(np.sum(am * bm) / denom)


def _restricted_integer_search(
    reference: np.ndarray,
    moving: np.ndarray,
    centre: np.ndarray,
    radius: int,
) -> tuple[np.ndarray, float]:
    """Best integer offset within Chebyshev ``radius`` of ``centre`` by NCC."""
    centre_int = np.round(np.asarray(centre, dtype=np.float64)).astype(np.int64)
    offsets = range(-radius, radius + 1)
    best_cand = centre_int.astype(np.float64)
    best_score = -np.inf
    for dz, dy, dx in product(offsets, offsets, offsets):
        cand = centre_int + np.array([dz, dy, dx], dtype=np.int64)
        shifted = apply_shift(moving, cand.astype(np.float64))
        score = _ncc(reference, shifted)
        if score > best_score:
            best_score = score
            best_cand = cand.astype(np.float64)
    return best_cand, best_score


def pyramid_register(
    reference: np.ndarray,
    moving: np.ndarray,
    *,
    levels: int = 3,
    upsample: int = 20,
) -> dict:
    """Coarse-to-fine 3-D translation alignment of two identically shaped volumes."""
    ref = np.asarray(reference, dtype=np.float64)
    mov = np.asarray(moving, dtype=np.float64)
    if ref.ndim != 3 or mov.ndim != 3:
        raise ValueError(
            "pyramid_register is 3-D only (frc's upsampled peak refinement assumes exactly 3 axes)"
        )
    if ref.shape != mov.shape:
        raise ValueError(
            f"reference and moving must share shape, got {ref.shape} and {mov.shape}"
        )
    if levels < 1:
        raise ValueError("levels must be >= 1")

    per_level: list[dict] = []
    shift_fine: np.ndarray = np.zeros(3, dtype=np.float64)
    peak = 0.0

    for level in range(levels - 1, -1, -1):
        factor = 2 ** level
        ref_ds = _box_downsample(ref, factor)
        mov_ds = _box_downsample(mov, factor)
        is_coarsest = level == levels - 1
        is_finest = level == 0

        if is_coarsest:
            starting_offset = None
            est, peak_here = phase_correlation_shift(
                ref_ds,
                mov_ds,
                upsample=upsample if is_finest else 1,
            )
        else:
            starting_offset = shift_fine / factor
            local_int, ncc_score = _restricted_integer_search(
                ref_ds,
                mov_ds,
                starting_offset,
                _LOCAL_SEARCH_RADIUS,
            )
            if is_finest:
                mov_pre = apply_shift(mov_ds, local_int)
                residual, peak_here = phase_correlation_shift(
                    ref_ds,
                    mov_pre,
                    upsample=upsample,
                )
                est = local_int + residual
            else:
                est = local_int
                peak_here = ncc_score

        shift_fine = est * factor
        peak = peak_here
        per_level.append(
            {
                "level": level,
                "factor": factor,
                "downsampled_shape": tuple(int(n) for n in ref_ds.shape),
                "starting_offset_level_units": (
                    None if starting_offset is None else [float(x) for x in starting_offset]
                ),
                "estimate_level_units": [float(x) for x in est],
                "estimate_fine_voxels": [float(x) for x in shift_fine],
                "peak": float(peak_here),
            }
        )

    ambiguity_limit = tuple(n / 2.0 for n in ref.shape)
    near_boundary = tuple(
        bool(abs(shift_fine[a]) > ambiguity_limit[a] - 1.0) for a in range(3)
    )

    return {
        "shift": shift_fine,
        "per_level": per_level,
        "peak": float(peak),
        "ambiguity_limit": ambiguity_limit,
        "near_ambiguity_boundary": near_boundary,
    }


def _in_plane_axes(ndim: int, rotation_axis: int) -> tuple[int, int]:
    """Return the two axes other than ``rotation_axis`` in ascending order."""
    return tuple(a for a in range(ndim) if a != rotation_axis)  # type: ignore[return-value]


def _polar_resample_2d(
    image: np.ndarray,
    centre: tuple[float, float],
    n_r: int,
    n_t: int,
    r_max: float,
) -> np.ndarray:
    """Resample a 2-D image into polar coordinates ``P[r, t]`` on ``[0, r_max] x [0, 2*pi)``."""
    r = np.linspace(0.0, r_max, n_r)
    theta = np.linspace(0.0, 2.0 * np.pi, n_t, endpoint=False)
    rr, tt = np.meshgrid(r, theta, indexing="ij")
    yy = centre[0] + rr * np.sin(tt)
    xx = centre[1] + rr * np.cos(tt)
    coords = np.stack([yy.ravel(), xx.ravel()])
    out = map_coordinates(image, coords, order=1, mode="nearest")
    return out.reshape(n_r, n_t)


def _angular_correlation_curve(polar_ref: np.ndarray, polar_mov: np.ndarray) -> np.ndarray:
    """Per-ring mean-centred normalised circular cross-correlation along the angle axis."""
    a = polar_ref - polar_ref.mean(axis=1, keepdims=True)
    b = polar_mov - polar_mov.mean(axis=1, keepdims=True)
    fa = np.fft.fft(a, axis=1)
    fb = np.fft.fft(b, axis=1)
    cross = fa * np.conj(fb)
    curve = np.real(np.fft.ifft(cross, axis=1)).sum(axis=0)
    denom = np.sqrt(np.sum(a * a) * np.sum(b * b)) + 1e-30
    return curve / denom


def _refine_angular_peak(curve: np.ndarray) -> tuple[float, float]:
    """Locate integer arg-max of ``curve`` with parabolic sub-bin refinement in ``(-n_t/2, n_t/2]``."""
    n_t = curve.shape[0]
    p = int(np.argmax(curve))
    left = curve[(p - 1) % n_t]
    centre = curve[p]
    right = curve[(p + 1) % n_t]
    denom = left - 2.0 * centre + right
    delta = 0.0 if abs(denom) < 1e-12 else 0.5 * (left - right) / denom
    delta = float(np.clip(delta, -0.5, 0.5))
    p_frac = p + delta
    if p_frac > n_t / 2.0:
        p_frac -= n_t
    value = centre - 0.25 * (left - right) * delta
    return p_frac, float(value)


def register_rotation_translation(
    reference: np.ndarray,
    moving: np.ndarray,
    *,
    rotation_axis: int = 0,
    n_r: int = 64,
    n_t: int = 360,
    levels: int = 3,
    upsample: int = 20,
) -> dict:
    """Recover an in-plane rotation about ``rotation_axis`` plus a 3-D translation."""
    ref = np.asarray(reference, dtype=np.float64)
    mov = np.asarray(moving, dtype=np.float64)
    if ref.ndim != 3 or mov.ndim != 3:
        raise ValueError("register_rotation_translation is 3-D only")
    if ref.shape != mov.shape:
        raise ValueError(
            f"reference and moving must share shape, got {ref.shape} and {mov.shape}"
        )

    plane_axes = _in_plane_axes(3, rotation_axis)
    ref_proj = ref.mean(axis=rotation_axis)
    mov_proj = mov.mean(axis=rotation_axis)

    centre = ((ref_proj.shape[0] - 1) / 2.0, (ref_proj.shape[1] - 1) / 2.0)
    r_max = 0.45 * min(ref_proj.shape)

    polar_ref = _polar_resample_2d(ref_proj, centre, n_r, n_t, r_max)
    polar_mov = _polar_resample_2d(mov_proj, centre, n_r, n_t, r_max)

    curve = _angular_correlation_curve(polar_ref, polar_mov)
    bin_offset, value_at_peak = _refine_angular_peak(curve)
    rotation_deg = 360.0 * bin_offset / n_t

    derotated = rotate(
        mov,
        angle=-rotation_deg,
        axes=plane_axes,
        reshape=False,
        order=1,
        mode="nearest",
    )

    translation = pyramid_register(ref, derotated, levels=levels, upsample=upsample)

    return {
        "rotation_deg": float(rotation_deg),
        "rotation_axis": rotation_axis,
        "correlation_before": float(curve[0]),
        "correlation_after": float(value_at_peak),
        "shift": translation["shift"],
        "translation": translation,
    }
