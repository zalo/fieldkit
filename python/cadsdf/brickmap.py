"""Adaptive brickmap: build from an exact Brep, sample, and score against exact distances."""
import ctypes as C, time
import numpy as np
from .engine import L, ptr

L.bm_build.restype = C.c_void_p; L.bm_evals.restype = C.c_double


class BrickMap:
    """nodes: (n,6) int32 level,i,j,k,parent,octant (parents always precede children); val: (n,9,9,9) float32 [z,y,x]."""
    def __init__(s, org, h0, nb, L_, nodes, val, evals=0, secs=0):
        s.org, s.h0, s.nb, s.L, s.nodes, s.val, s.evals, s.secs = np.asarray(org, "f8"), float(h0), np.asarray(nb, "i4"), L_, nodes, val, evals, secs; s._idx = None

    @property
    def h(s): return s.h0 / 2 ** s.L
    def with_values(s, val): m = BrickMap(s.org, s.h0, s.nb, s.L, s.nodes, np.ascontiguousarray(val, "f4")); m._idx = s._idx; return m

    @property
    def idx(s):
        if s._idx is None:
            s._idx = np.empty(np.prod(s.nb.astype(np.int64)) << (3 * s.L), "i4"); L.bm_index(ptr(s.nb), s.L, len(s.nodes), ptr(s.nodes), ptr(s._idx))
        return s._idx

    def sample(s, P, grad=False):
        P = np.ascontiguousarray(P, "f8"); d = np.empty(len(P)); g = np.empty((len(P), 3)) if grad else None
        L.bm_sample(ptr(s.org), C.c_double(s.h0), ptr(s.nb), s.L, ptr(s.nodes), ptr(s.val), ptr(s.idx), C.c_int64(len(P)), ptr(P), ptr(d), ptr(g)); return (d, g) if grad else d


def domain(brep, N, margin=0.06, root=2):
    """Root grid: `root` bricks along the longest axis, others rounded up; returns org, h0, nb, levels for N cells on the longest axis."""
    lo, hi = brep.bbox[:3], brep.bbox[3:]; ext = hi - lo; m = margin * ext.max(); size = ext.max() + 2 * m; L_ = int(np.log2(N / (8 * root))); assert 8 * root << L_ == N
    bs = size / root; nb = np.maximum(1, np.ceil((ext + 2 * m) / bs - 1e-9)).astype("i4"); return (lo + hi) / 2 - nb * bs / 2, bs / 8, nb, L_


def build(brep, N=256, tol=2e-5, alpha=0.01, mode="adaptive", exact=True, margin=0.06, root=2):
    """tol is relative to the part diagonal; alpha relaxes it in proportion to |distance|."""
    org, h0, nb, L_ = domain(brep, N, margin, root); t = time.time()
    h = C.c_void_p(L.bm_build(brep.h, ptr(org), C.c_double(h0), ptr(nb), L_, C.c_double(tol * brep.diag), C.c_double(alpha), 1 if mode == "uniform" else 0, int(exact))); n = L.bm_count(h)
    nodes, val = np.empty((n, 6), "i4"), np.empty((n, 9, 9, 9), "f4"); L.bm_get(h, ptr(nodes), ptr(val)); ev = L.bm_evals(h); L.bm_free(h); return BrickMap(org, h0, nb, L_, nodes, val, ev, time.time() - t)


class Scorer:
    """Fixed exact reference samples per part, so every codec is scored on the same points."""
    def __init__(s, brep, n=200_000, seed=7):
        s.b = brep; D = brep.diag; r = np.random.default_rng(seed); s.P, s.N, s.F = brep.sample(n, seed)
        s.V = r.uniform(brep.bbox[:3] - .04 * D / 3 ** .5, brep.bbox[3:] + .04 * D / 3 ** .5, (n // 2, 3)); s.dV = brep.query(s.V)
        s.B = s.P[: n // 2] + s.N[: n // 2] * r.uniform(-.01, .01, (n // 2, 1)) * D; s.dB = brep.query(s.B)

    def __call__(s, f):
        """f(P, grad) -> d or (d, g). Errors in units of part diagonal; normals in degrees."""
        D = s.b.diag; d, g = f(s.P, True); e = np.abs(d) / D; g = g / np.maximum(np.linalg.norm(g, axis=1, keepdims=True), 1e-30); a = np.degrees(np.arccos(np.clip((g * s.N).sum(1), -1, 1)))
        dv, db = f(s.V, False), f(s.B, False); ev, eb = np.abs(dv - s.dV) / D, np.abs(db - s.dB) / D; q = lambda x, p: float(np.nanquantile(x, p))
        return dict(surf_rms=float(np.sqrt(np.nanmean(e * e))), surf_mean=float(np.nanmean(e)), surf_p99=q(e, .99), surf_max=float(np.nanmax(e)), nrm_med=q(a, .5), nrm_p95=q(a, .95), band_mean=float(np.nanmean(eb)), band_p99=q(eb, .99),
                    vol_mean=float(np.nanmean(ev)), vol_p99=q(ev, .99), sign_err=float(np.nanmean((dv < 0) != (s.dV < 0))), cover=float(np.isfinite(dv).mean()))


ND = np.dtype([("level", "i4"), ("ijk", "i4", 3), ("parent", "i4"), ("oct", "i4"), ("op", "i4"), ("ref", "i4", 3), ("c", "f4", 3), ("r", "f4")]); NOREF = -2 ** 31
L.fb_build.restype = C.c_void_p


class FeatureMap:
    """Octree of bricks with 1-3 channels each; ref >= 0 is a voxel channel (m,9,9,9), ref < 0 is ~index into prims (p,12): analytic faces first, then fitted planes."""
    def __init__(s, org, h0, nb, L_, nodes, vox, prims, evals=0, secs=0):
        s.org, s.h0, s.nb, s.L, s.nodes, s.vox, s.prims, s.evals, s.secs = np.asarray(org, "f8"), float(h0), np.asarray(nb, "i4"), L_, nodes, vox, prims, evals, secs; s._idx = None

    @property
    def h(s): return s.h0 / 2 ** s.L

    def with_data(s, vox=None, prims=None, nodes=None):
        m = FeatureMap(s.org, s.h0, s.nb, s.L, s.nodes if nodes is None else nodes, s.vox if vox is None else np.ascontiguousarray(vox, "f4"), s.prims if prims is None else np.ascontiguousarray(prims, "f4")); m._idx = s._idx; return m

    @property
    def idx(s):
        if s._idx is None: s._idx = np.empty(np.prod(s.nb.astype(np.int64)) << (3 * s.L), "i4"); L.fb_index(ptr(s.nb), s.L, len(s.nodes), ptr(s.nodes), ptr(s._idx))
        return s._idx

    def sample(s, P, grad=False):
        P = np.ascontiguousarray(P, "f8"); d = np.empty(len(P)); g = np.empty((len(P), 3)) if grad else None
        L.fb_sample(ptr(s.org), C.c_double(s.h0), ptr(s.nb), s.L, ptr(s.nodes), ptr(s.vox), ptr(s.prims), ptr(s.idx), C.c_int64(len(P)), ptr(P), ptr(d), ptr(g)); return (d, g) if grad else d


def build_features(brep, N=256, tol=5e-5, alpha=0.02, features=True, margin=0.06, root=2):
    org, h0, nb, L_ = domain(brep, N, margin, root); t = time.time()
    h = C.c_void_p(L.fb_build(brep.h, ptr(org), C.c_double(h0), ptr(nb), L_, C.c_double(tol * brep.diag), C.c_double(alpha), int(features))); z = np.zeros(4, "i8"); L.fb_size(h, ptr(z)); secs = time.time() - t
    n, v, p = np.empty(z[0], ND), np.empty((z[1], 9, 9, 9), "f4"), np.empty((z[2], 12), "f4"); L.fb_get(h, ptr(n), ptr(v), ptr(p)); L.fb_free(h); return FeatureMap(org, h0, nb, L_, n, v, p, int(z[3]), secs)
