"""From samples on a grid to clean surfaces: true distances, evened out, kept as a field."""
import ctypes as C
import numpy as np
from . import native as N
from .source import volume

N.L.fk_fair.restype = None


def fair(v, t, rounds=40):
    """Evens out ripples of a mesh a few edges long, without shrinking it (Taubin 1995)"""
    v, t = np.array(v, "f4"), np.ascontiguousarray(t, "u4"); N.L.fk_fair(N.ptr(v), C.c_uint64(len(v)), N.ptr(t), C.c_uint64(len(t)), rounds); return v


def fill(v, known):
    """Samples [z, y, x] where known is false get the value of their nearest known neighbours"""
    a = np.ascontiguousarray(v[..., None], "f4"); k = np.ascontiguousarray(known, "u1"); N.L.fk_fill(N.ptr(np.array(v.shape[::-1], "i4")), 1, N.ptr(a), N.ptr(k)); return a[..., 0]


def grid(lo, hi, step):
    """Sample positions [z, y, x, 3] in the middle of cells of about `step` that fill a box"""
    n = np.maximum(np.ceil((hi - lo) / step - 1e-6).astype(int), 2); ax = [lo[i] + (np.arange(n[i]) + .5) * (hi[i] - lo[i]) / n[i] for i in range(3)]; return np.stack(np.meshgrid(*ax, indexing="ij"), -1).transpose(2, 1, 0, 3).astype("f4")


def distances(v, lo, hi, cell, step, limit=None, rounds=40, bits=13, name="shape", near=None):
    """Field of true distances to the surface where samples v [z, y, x] change sign (negative: inside), and its samples. cell: triangle size, step: spacing of the samples that are kept. near: body outside which the distances do not matter."""
    from .body import Body
    from .shapes import box
    lo, hi = np.asarray(lo, float), np.asarray(hi, float); h = (hi - lo) / v.shape[::-1]; mid, size = (lo + hi) / 2, hi - lo; b = Body(volume(v[..., None], lo, hi, name)[0], lo, hi) & box(*(size - 1.2 * h).tolist()).move(*mid.tolist()); b = b if near is None else b & near; m = b.mesh(cell, sharp=False)
    P = grid(lo, hi, step); f = N.Source.mesh(fair(m.verts, m.tris, rounds), m.tris); q = P.reshape(-1, 3); known = None
    if near is None: D = f(q).reshape(P.shape[:3])
    else: k = near(q) < 2 * step; D = np.zeros(len(q), "f4"); D[k] = f(q[k]); known = k.reshape(P.shape[:3]); D = D.reshape(known.shape)   # 0 further out: never more than the true distance, and it takes no space in files
    if limit is not None: D = np.clip(D, -limit, limit); known = np.abs(D) < 4 * step if known is None else known   # further out a coarser number does, and makes the file much smaller
    return volume(D[..., None], lo, hi, name, bits=[bits], sure=known)[0], D
