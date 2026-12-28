"""Measure how far the same papyrus lies apart in two versions of a scan.

A shift s means: new(x + s) shows what old(x) shows. Everything is z, y, x in voxels.
"""
import numpy as np
from scipy.ndimage import gaussian_filter, shift as move


def _norm(a):
    a = a - a.mean()
    return a / (a.std() + 1e-9)


def coarse(a, b):
    """Whole-voxel shift between two boxes and how far its peak stands out (cross-correlation)."""
    a, b = np.asarray(a, "f4"), np.asarray(b, "f4")
    if a.std() < 1 or b.std() < 1:
        return np.zeros(3, int), 0.
    w = np.ones(a.shape)
    for i, n in enumerate(a.shape):
        w = w * np.hanning(n + 2)[1:-1].reshape([-1 if j == i else 1 for j in range(3)])
    fa = np.fft.rfftn(_norm(a) * w)
    c = np.fft.rfftn(_norm(b) * w) * fa.conj()
    c /= abs(c) ** .7 + 1e-9
    c = np.fft.irfftn(c, a.shape)
    p = np.array(np.unravel_index(c.argmax(), c.shape))
    n = np.array(a.shape)
    return np.where(p > n // 2, p - n, p), c.max() / c.std()


def fine(a, b, rounds=6, margin=8):
    """Shift in parts of a voxel by least squares, for boxes that lie within a few voxels.

    Returns the shift and the match (correlation) of the two boxes once moved together.
    """
    if a.std() < 1 or b.std() < 1:
        return np.zeros(3), 0.
    s = np.zeros(3)
    a, b = gaussian_filter(a.astype("f4"), 1.), gaussian_filter(b.astype("f4"), 1.)
    inside = (slice(margin, -margin),) * 3
    for _ in range(rounds):
        q = move(b, -s, order=1, mode="nearest")
        A, Q = _norm(a[inside]), _norm(q[inside])
        g = [x[inside] / (q[inside].std() + 1e-9) for x in np.gradient(q)]
        M = np.array([[(x * y).sum() for y in g] for x in g])
        r = np.array([(x * (A - Q)).sum() for x in g])
        d = np.linalg.solve(M + np.eye(3) * (1e-9 + 1e-6 * np.trace(M)), r)
        s += np.clip(d, -1, 1)
        if abs(d).max() < 1e-3:
            break
    return s, float((A * Q).mean())


def second(a, b):
    """The same shift by another method and another program: the peak of scikit-image's
    cross-correlation, to a twentieth of a voxel."""
    from skimage.registration import phase_cross_correlation
    a, b = np.asarray(a, "f4"), np.asarray(b, "f4")
    h = np.hanning(a.shape[0])
    w = h[:, None, None] * h[None, :, None] * h[None, None, :]
    return -phase_cross_correlation((a - a.mean()) * w, (b - b.mean()) * w,
                                    upsample_factor=20, normalization=None)[0]


def line(places, shifts):
    """One straight-line formula for the shift: returns a function of the place."""
    X = np.c_[np.asarray(places, float) / 1000, np.ones(len(places))]
    F = np.linalg.lstsq(X, np.asarray(shifts, float), rcond=None)[0]
    return lambda p: np.c_[np.atleast_2d(p) / 1000, np.ones(len(np.atleast_2d(p)))] @ F


def field(places, shifts, at, width=130.):
    """The shift at other places: a straight line through the neighbors, near ones count more."""
    places, shifts, at = (np.asarray(v, float) for v in (places, shifts, at))
    out = np.empty((len(at), 3))
    keep = np.diag([.5, .5, .5, 1e-9])
    for i in range(0, len(at), 512):
        d = (places[None] - at[i:i + 512, None]) / width
        k = np.exp(-(d ** 2).sum(-1) / 2) + 1e-9
        X = np.concatenate([d, np.ones(d.shape[:2] + (1,))], -1)
        W = (X * k[..., None]).swapaxes(1, 2)
        out[i:i + 512] = np.linalg.solve(W @ X + keep, W @ shifts)[:, 3]
    return out
