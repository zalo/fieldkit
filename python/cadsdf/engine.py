"""ctypes binding to libbrepsdf.so, the engine for exact distances to CAD surfaces and for bricks. Optional: fieldkit loads it only for engine="exact" and "bricks"."""
import ctypes as C
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
_so = next((p for p in (Path(__file__).with_name("libbrepsdf.so"), ROOT / "native/libbrepsdf.so") if p.exists()), None)
if _so is None: raise ImportError('engine="exact" and engine="bricks" need libbrepsdf.so, which could not be built when fieldkit was installed. In a checkout run `python native/make.py`; engine="mesh" works without it')
L = C.CDLL(str(_so))
L.bs_create.restype = C.c_void_p; L.bs_delta.restype = L.bs_check.restype = C.c_double


def ptr(a): return None if a is None else a.ctypes.data_as(C.c_void_p)


class Brep:
    def __init__(self, flat):
        f = self.flat = flat; self.diag = float(f["diag"]); self.bbox = np.asarray(f["bbox"])
        c = lambda k, t: np.ascontiguousarray(f[k], dtype=t)
        a = dict(st=c("surf_type", "i4"), so=c("surf_off", "i8"), sd=c("surf_data", "f8"), so2=c("surf_orient", "i4"), uv=c("surf_uv", "f8"), sol=c("surf_solid", "i4"))
        b = dict(ct=c("curve_type", "i4"), co=c("curve_off", "i8"), cd=c("curve_data", "f8"), cr=c("curve_rng", "f8"))
        m = dict(TF=c("tri_face", "i4"), tuv=c("tri_uv", "f8"), TC=c("tri_curve", "i4"), tct=c("tri_curve_t", "f8"), vco=c("vert_curve_off", "i4"), vcc=c("vert_curve", "i4"), vct=c("vert_curve_t", "f8"))
        V, T = c("verts", "f8"), c("tris", "i4")
        self.h = C.c_void_p(L.bs_create(len(a["st"]), *map(ptr, a.values()), len(b["ct"]), *map(ptr, b.values()), len(V), ptr(V), len(T), ptr(T), *map(ptr, m.values()), C.c_double(self.diag)))

    def __del__(self):
        if getattr(self, "h", None): L.bs_free(self.h); self.h = None

    @property
    def delta(self): return L.bs_delta(self.h)

    def check(self): return L.bs_check(self.h)

    def query(self, P, exact=True, grad=False, face=False, closest=False, threads=0):
        P = np.ascontiguousarray(P, "f8"); n = len(P); d = np.empty(n)
        g = np.empty((n, 3)) if grad else None; f = np.empty(n, "i4") if face else None; q = np.empty((n, 3)) if closest else None
        L.bs_query(self.h, C.c_int64(n), ptr(P), ptr(d), ptr(g), ptr(f), ptr(q), int(exact), threads)
        r = [d] + [x for x in (g, f, q) if x is not None]
        return r[0] if len(r) == 1 else r

    def sample(self, n, seed=0):
        P, N, F = np.empty((n, 3)), np.empty((n, 3)), np.empty(n, "i4")
        L.bs_sample(self.h, C.c_int64(n), C.c_uint64(seed), ptr(P), ptr(N), ptr(F)); return P, N, F
