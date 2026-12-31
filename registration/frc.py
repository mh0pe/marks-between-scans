"""3-D Fourier Ring / Shell Correlation (FRC) and sub-voxel FFT phase correlation.

Computes per-shell complex cross-correlation of the 3-D Fourier transforms of two
independently acquired volumes (or decimated single-volume noise splits) and locates
the spatial frequency at which correlation crosses the ``1/7`` resolution criterion
(Zhou et al., PMC9581041)::

    FRC_xy(r_i) = sum_{r in r_i} F_x(r) F_y(r)*
                  / [ sqrt(sum |F_x|^2) sqrt(sum |F_y|^2) ]

Conventions:
- Separable Hann apodisation is applied by default to suppress box-edge high-frequency
  leakage.
- Shell index ``i = round(|k| * L_ref)`` spans shells ``1 .. Nyquist`` with DC
  (shell 0) excluded from threshold crossing gates.
- Downward threshold crossing is located by linear interpolation between bracketing
  shells; achieved resolution is ``L_ref / i_cross`` in base voxels and
  ``voxel_size_um * L_ref / i_cross`` in micrometres.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

FRC_THRESHOLD = 1.0 / 7.0


def hann_window(shape: tuple[int, ...]) -> np.ndarray:
    """Separable Hann apodisation window over ``shape``."""
    window = np.ones(shape, dtype=np.float64)
    for axis, n in enumerate(shape):
        if n < 2:
            continue
        w = np.hanning(n)
        window = window * w.reshape([-1 if a == axis else 1 for a in range(len(shape))])
    return window


def shell_index(
    shape: tuple[int, ...],
    spacing: tuple[float, ...] | None = None,
) -> tuple[np.ndarray, float]:
    """Integer Fourier shell index and reference extent, honouring axis ``spacing``.

    ``spacing[a]`` is the sample pitch along axis ``a`` in base voxels of the
    original grid (``1.0`` for a full-grid crop, ``2.0`` for an interleaved
    checkerboard half-set). Frequencies are measured in cycles per base voxel and
    binned by ``round(|k| * L_ref)`` where ``L_ref = max(n_a * spacing_a)``.
    """
    if spacing is None:
        spacing = tuple(1.0 for _ in shape)
    extents = [n * s for n, s in zip(shape, spacing)]
    l_ref = float(max(extents))
    grids = np.meshgrid(
        *[np.fft.fftfreq(n, d=s) for n, s in zip(shape, spacing)],
        indexing="ij",
    )
    k = np.sqrt(sum(g ** 2 for g in grids))
    return np.rint(k * l_ref).astype(np.int64), l_ref


@dataclass
class FRCResult:
    """Container for a 3-D Fourier Ring / Shell Correlation measurement."""

    shells: np.ndarray
    frc: np.ndarray
    counts: np.ndarray
    crossing_shell: float | None
    resolution_voxels: float | None
    resolution_um: float | None
    voxel_size_um: float | None
    n_ref: int
    threshold: float = FRC_THRESHOLD
    notes: dict = field(default_factory=dict)

    def as_dict(self) -> dict:
        """Serialize the FRC curve and resolution summary to plain Python types."""
        return {
            "shells": [int(s) for s in self.shells],
            "frc": [float(v) for v in self.frc],
            "counts": [int(c) for c in self.counts],
            "crossing_shell": None if self.crossing_shell is None else float(self.crossing_shell),
            "resolution_voxels": (
                None if self.resolution_voxels is None else float(self.resolution_voxels)
            ),
            "resolution_um": None if self.resolution_um is None else float(self.resolution_um),
            "voxel_size_um": self.voxel_size_um,
            "n_ref": int(self.n_ref),
            "threshold": float(self.threshold),
            "notes": self.notes,
        }


def frc_curve(
    v1: np.ndarray,
    v2: np.ndarray,
    *,
    apodise: bool = True,
    voxel_size_um: float | None = None,
    spacing: tuple[float, ...] | None = None,
) -> FRCResult:
    """Compute per-shell FRC of two identically shaped volumes and its ``1/7`` crossing.

    ``crossing_shell`` is ``None`` when correlation remains at or above ``FRC_THRESHOLD``
    across all measurable shells up to the coarsest-axis Nyquist limit.
    """
    a = np.asarray(v1, dtype=np.float64)
    b = np.asarray(v2, dtype=np.float64)
    if a.shape != b.shape:
        raise ValueError(f"FRC needs identical shapes, got {a.shape} and {b.shape}")

    a = a - a.mean()
    b = b - b.mean()
    if apodise:
        w = hann_window(a.shape)
        a = a * w
        b = b * w

    fa = np.fft.fftn(a)
    fb = np.fft.fftn(b)
    idx, l_ref = shell_index(a.shape, spacing)
    n_ref = int(round(l_ref))
    step = 1.0 if spacing is None else float(max(spacing))
    n_shells = int(n_ref // (2 * step))

    cross = np.real(fa * np.conj(fb))
    pa = np.abs(fa) ** 2
    pb = np.abs(fb) ** 2

    flat = idx.ravel()
    sum_cross = np.bincount(flat, weights=cross.ravel(), minlength=n_shells + 1)
    sum_a = np.bincount(flat, weights=pa.ravel(), minlength=n_shells + 1)
    sum_b = np.bincount(flat, weights=pb.ravel(), minlength=n_shells + 1)
    counts = np.bincount(flat, minlength=n_shells + 1)

    shells = np.arange(0, n_shells + 1)
    sum_cross = sum_cross[: n_shells + 1]
    sum_a = sum_a[: n_shells + 1]
    sum_b = sum_b[: n_shells + 1]
    counts = counts[: n_shells + 1]

    denom = np.sqrt(sum_a * sum_b)
    with np.errstate(divide="ignore", invalid="ignore"):
        frc = np.where(denom > 0, sum_cross / denom, np.nan)

    crossing = _first_crossing(shells, frc, FRC_THRESHOLD)
    if crossing is None:
        res_vox = None
        res_um = None
    else:
        res_vox = n_ref / crossing
        res_um = None if voxel_size_um is None else voxel_size_um * n_ref / crossing

    return FRCResult(
        shells=shells,
        frc=frc,
        counts=counts,
        crossing_shell=crossing,
        resolution_voxels=res_vox,
        resolution_um=res_um,
        voxel_size_um=voxel_size_um,
        n_ref=n_ref,
    )


def _first_crossing(shells: np.ndarray, frc: np.ndarray, threshold: float) -> float | None:
    """First downward crossing of ``threshold`` excluding DC (shell 0), linearly interpolated."""
    for i in range(1, len(shells)):
        if not np.isfinite(frc[i]):
            continue
        if frc[i] < threshold:
            prev = i - 1
            if prev < 1 or not np.isfinite(frc[prev]) or frc[prev] <= threshold:
                return float(shells[i])
            span = frc[prev] - frc[i]
            frac = (frc[prev] - threshold) / span
            return float(shells[prev] + frac * (shells[i] - shells[prev]))
    return None


def alternating_split(volume: np.ndarray, axis: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """Split one volume into two half-sets by alternating voxels along ``axis``.

    The two halves share underlying structure while sampling noise at interleaved
    positions along ``axis`` (grid spacing ``2`` along ``axis``).
    """
    slicer_even = [slice(None)] * volume.ndim
    slicer_odd = [slice(None)] * volume.ndim
    slicer_even[axis] = slice(0, None, 2)
    slicer_odd[axis] = slice(1, None, 2)
    a = volume[tuple(slicer_even)]
    b = volume[tuple(slicer_odd)]
    n = min(a.shape[axis], b.shape[axis])
    trim = [slice(None)] * volume.ndim
    trim[axis] = slice(0, n)
    return np.ascontiguousarray(a[tuple(trim)]), np.ascontiguousarray(b[tuple(trim)])


def checkerboard_split(volume: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Split a 3-D volume into two isotropic half-sets offset by ``(0, 0, 0)`` and ``(1, 1, 1)``."""
    a = volume[0::2, 0::2, 0::2]
    b = volume[1::2, 1::2, 1::2]
    shape = tuple(min(x, y) for x, y in zip(a.shape, b.shape))
    sl = tuple(slice(0, s) for s in shape)
    return np.ascontiguousarray(a[sl]), np.ascontiguousarray(b[sl])


def phase_correlation_shift(
    reference: np.ndarray,
    moving: np.ndarray,
    *,
    upsample: int = 20,
) -> tuple[np.ndarray, float]:
    """Estimate the 3-D translation that maps ``moving`` onto ``reference``.

    Finds the integer peak of the normalised phase-correlation surface, followed by
    matrix-multiply IDFT sub-voxel refinement over ``+-1`` voxel when ``upsample > 1``.
    Returns ``(shift, peak_value)`` where ``apply_shift(moving, shift)`` aligns
    ``moving`` with ``reference``.
    """
    a = np.asarray(reference, dtype=np.float64)
    b = np.asarray(moving, dtype=np.float64)
    if a.shape != b.shape:
        raise ValueError("registration needs identical shapes")
    fa = np.fft.fftn(a - a.mean())
    fb = np.fft.fftn(b - b.mean())
    cross = fa * np.conj(fb)
    mag = np.abs(cross)
    cross = np.divide(cross, mag, out=np.zeros_like(cross), where=mag > 0)
    corr = np.real(np.fft.ifftn(cross))
    peak = np.unravel_index(int(np.argmax(corr)), corr.shape)
    shift = np.array(
        [p - n if p > n // 2 else p for p, n in zip(peak, corr.shape)],
        dtype=np.float64,
    )
    if upsample <= 1:
        return shift, float(corr[peak])

    refined = _upsampled_peak(cross, shift, upsample)
    return refined, float(corr[peak])


def _upsampled_peak(
    cross_normalised: np.ndarray,
    coarse: np.ndarray,
    upsample: int,
) -> np.ndarray:
    """Refine ``coarse`` 3-D shift to ``1 / upsample`` voxel via local upsampled IDFT."""
    shape = cross_normalised.shape
    span = 1.0
    offsets = [
        np.linspace(c - span, c + span, int(2 * span * upsample) + 1)
        for c in coarse
    ]
    kernels = []
    for axis, n in enumerate(shape):
        freq = np.fft.fftfreq(n)
        kernels.append(np.exp(2j * np.pi * np.outer(offsets[axis], freq)))
    acc = cross_normalised
    acc = np.tensordot(kernels[0], acc, axes=([1], [0]))
    acc = np.tensordot(kernels[1], acc, axes=([1], [1])).transpose(1, 0, 2)
    acc = np.tensordot(kernels[2], acc, axes=([1], [2])).transpose(1, 2, 0)
    power = np.abs(np.real(acc))
    peak = np.unravel_index(int(np.argmax(power)), power.shape)
    return np.array([offsets[a][peak[a]] for a in range(3)], dtype=np.float64)


def apply_shift(volume: np.ndarray, shift: np.ndarray | list[float] | tuple[float, ...]) -> np.ndarray:
    """Fourier-shift ``volume`` by ``shift`` voxels (exact for periodic sub-voxel shifts)."""
    f = np.fft.fftn(np.asarray(volume, dtype=np.float64))
    grids = np.meshgrid(*[np.fft.fftfreq(n) for n in volume.shape], indexing="ij")
    phase = np.zeros(volume.shape, dtype=np.float64)
    for g, s in zip(grids, shift):
        phase = phase - 2.0 * np.pi * g * s
    return np.real(np.fft.ifftn(f * np.exp(1j * phase)))
