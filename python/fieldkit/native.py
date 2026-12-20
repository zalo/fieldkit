"""ctypes binding to the compiled core, libfieldkit.so (called so on every system)."""
import ctypes as C, json, os, warnings
from pathlib import Path
import numpy as np

from ._version import core as _core, version as _version

_repo = Path(__file__).resolve().parents[2] / "native"; _own = (_repo / "make.py").exists()
_so = os.environ.get("FIELDKIT_LIB") or next((p for p in (Path(__file__).with_name("libfieldkit.so"), _repo / "libfieldkit.so") if p.exists()), None)
_how = "Run `python native/make.py` in the checkout." if _own else "Install fieldkit again: pip install --force-reinstall --no-cache-dir git+https://github.com/zalo/fieldkit"
if _so is None: raise ImportError(f"the compiled core of fieldkit is missing. {_how}")
try: L = C.CDLL(str(_so))
except OSError as e: raise ImportError(f"the compiled core {_so} does not load on this system: {e}. {_how}") from e
_has = L.fk_core() if hasattr(L, "fk_core") else 0
if _has != _core: raise ImportError(f"the compiled core {_so} has interface {_has}, but the Python code of fieldkit {_version} needs {_core}: they come from different versions. {_how}")
if _own and Path(_so).parent == _repo and max(p.stat().st_mtime for p in (_repo / "fk").glob("*.*")) > Path(_so).stat().st_mtime + 2: warnings.warn(f"native/fk changed after {_so} was built. {_how}")
P, U64, I = C.c_void_p, C.c_uint64, C.c_int
L.fk_error.restype = C.c_char_p
for name in ("fk_simplify", "fk_read", "fk_write", "fk_blob", "fk_doc_json", "fk_doc_buffer"): getattr(L, name).restype = P
DTYPE = {ord("B"): np.uint8, ord("f"): np.float32, ord("I"): np.uint32}


class FieldkitError(ValueError): pass


def check(h):
    if not h: raise FieldkitError(L.fk_error().decode())
    return h


def ptr(a): return a.ctypes.data_as(P)


def take(blob):
    """bytes of a Blob handle, which is freed"""
    n = U64(); p = L.fk_blob(P(blob), C.byref(n)); b = C.string_at(p, n.value); L.fk_blob_free(P(blob)); return b


def read(data):
    """3MF bytes -> (document dict, list of flat numpy arrays)"""
    data = np.frombuffer(data, np.uint8); h = check(L.fk_read(ptr(data), U64(len(data))))
    try:
        n, t = U64(), I(); doc = json.loads(C.string_at(L.fk_doc_json(P(h), C.byref(n)), n.value)); bufs = []
        for i in range(L.fk_doc_buffers(P(h))):
            p = L.fk_doc_buffer(P(h), i, C.byref(n), C.byref(t)); d = DTYPE[t.value]
            bufs.append(np.frombuffer(C.string_at(p, n.value), d))
        return doc, bufs
    finally: L.fk_doc_free(P(h))


def _views(bufs):
    b = [np.frombuffer(x, np.uint8) if isinstance(x, (bytes, bytearray, memoryview)) else np.ascontiguousarray(x) for x in bufs]
    return b, (P * max(1, len(b)))(*[x.ctypes.data for x in b]), (U64 * max(1, len(b)))(*[x.nbytes for x in b])


def write(doc, bufs, level=6, path=None):
    """(document dict, buffers) -> 3MF bytes, or the number of bytes written to a file"""
    j = json.dumps(doc, separators=(",", ":")).encode(); b, ps, ls = _views(bufs)
    blob = check(L.fk_write(j, U64(len(j)), len(b), ps, ls, level))
    if path is None: return take(blob)
    try:   # straight from the core to the file, without a copy
        n = U64(); p = L.fk_blob(P(blob), C.byref(n))
        with open(path, "wb") as o: o.write(memoryview((C.c_ubyte * n.value).from_address(p)))
        return n.value
    finally: L.fk_blob_free(P(blob))


for name in ("fk_leaves_new", "fk_compile", "fk_tape_info", "fk_tape_wgsl", "fk_surface", "fk_surface_verts", "fk_surface_tris", "fk_leaf_mesh", "fk_leaf_query", "fk_leaf_boxed", "fk_leaf_beams"): getattr(L, name).restype = P
L.fk_surface_samples.restype = C.c_double
F, D = C.c_float, C.c_double


class Source:
    """A distance source that can serve several documents: a mesh or an outside function (the exact BRep engine, or bricks)."""
    def __init__(self, handle, keep=None): self.h, self.keep = P(handle), keep
    def __del__(self):
        if getattr(self, "h", None): L.fk_leaf_free(self.h); self.h = None
    @classmethod
    def mesh(cls, verts, tris, signed=True): v, t = np.ascontiguousarray(verts, "f4"), np.ascontiguousarray(tris, "u4"); return cls(L.fk_leaf_mesh(ptr(v), len(v), ptr(t), len(t), int(signed)))
    @classmethod
    def query(cls, function, handle, keep): return cls(L.fk_leaf_query(C.cast(function, P), handle), keep)
    @classmethod
    def beams(cls, nodes, beams, radii, caps=None): v, e, r = np.ascontiguousarray(nodes, "f4"), np.ascontiguousarray(beams, "u4"), np.ascontiguousarray(radii, "f4"); c = None if caps is None else np.ascontiguousarray(caps, "u1"); return cls(L.fk_leaf_beams(ptr(v), ptr(e), len(e), ptr(r), None if c is None else ptr(c)))
    @classmethod
    def boxed(cls, inside, outside, lo, hi): b = np.array([*lo, *hi], "f4"); return cls(L.fk_leaf_boxed(inside.h, outside.h, ptr(b)), (inside, outside))
    def __call__(self, points): p = np.ascontiguousarray(points, "f4").reshape(-1, 3); r = np.empty(len(p), "f4"); L.fk_leaf_eval(self.h, U64(len(p)), ptr(p), ptr(r)); return r


def _triangles(s):
    n = U64(); p = L.fk_surface_verts(s, C.byref(n)); v = np.frombuffer(C.string_at(p, 12 * n.value), "f4").reshape(-1, 3) if n.value else np.zeros((0, 3), "f4")
    p = L.fk_surface_tris(s, C.byref(n)); t = np.frombuffer(C.string_at(p, 12 * n.value), "u4").reshape(-1, 3) if n.value else np.zeros((0, 3), "u4"); L.fk_surface_free(s); return v, t
L.fk_shells.restype = U64
def pieces(verts, tris, least=0.): return counts(verts, tris, least)[0]
def counts(verts, tris, least=0.): """(separate solids of a closed mesh, crumbs smaller than `least`)"""; v, t, c = np.ascontiguousarray(verts, "f4"), np.ascontiguousarray(tris, "u4"), U64(); n = L.fk_shells(ptr(v), U64(len(v)), ptr(t), U64(len(t)), D(least), None, None, U64(0), C.byref(c)); return int(n), int(c.value)
def shells(verts, tris, least=0.):
    """Separate solids of a closed mesh, largest first: (n, 10) volume, centre, low and high corner; and the number of the solid of every vertex, -1 for hollows. Solids with less volume than `least` do not count"""
    v, t = np.ascontiguousarray(verts, "f4"), np.ascontiguousarray(tris, "u4"); n = pieces(v, t, least); r, k = np.empty((n, 10)), np.empty(len(v), "u4"); L.fk_shells(ptr(v), U64(len(v)), ptr(t), U64(len(t)), D(least), ptr(k), ptr(r), U64(n), None); return r, k.view("i4")
def spread(tris, label): t, k = np.ascontiguousarray(tris, "u4"), np.array(label, "i4"); L.fk_spread(U64(len(k)), ptr(t), U64(len(t)), ptr(k)); return k
def simplify(verts, tris, tolerance): v, t = np.ascontiguousarray(verts, "f4"), np.ascontiguousarray(tris, "u4"); return _triangles(P(L.fk_simplify(ptr(v), U64(len(v)), ptr(t), U64(len(t)), F(tolerance))))


class Leaves:
    """Distance sources (meshes, beams, images, exact BReps) a compiled graph refers to, by model part and resource id."""
    def __init__(self): self.h = P(L.fk_leaves_new()); self.keep = []
    def __del__(self):
        if getattr(self, "h", None): L.fk_leaves_free(self.h); self.h = None
    def put(self, part, id, kind, source): self.keep.append(source); L.fk_leaves_put(self.h, part.encode(), 4 * id + kind, source.h)
    def mesh(self, part, id, verts, tris, signed=True, unsigned=False):
        v, t = np.ascontiguousarray(verts, "f4").reshape(-1, 3), np.ascontiguousarray(tris, "u4").reshape(-1, 3); L.fk_leaves_mesh(self.h, part.encode(), id, ptr(v), len(v), ptr(t), len(t), int(signed) | 2 * int(unsigned))
    def beams(self, part, id, verts, beams, radii, caps=None):
        v, e, r = np.ascontiguousarray(verts, "f4").reshape(-1, 3), np.ascontiguousarray(beams, "u4").reshape(-1, 2), np.ascontiguousarray(radii, "f4").reshape(-1, 2); c = None if caps is None else np.ascontiguousarray(caps, "u1")
        L.fk_leaves_beams(self.h, part.encode(), id, ptr(v), len(v), ptr(e), len(e), ptr(r), None if c is None else ptr(c))
    def image(self, part, id, data, nearest=False, tile=(0, 0, 0), offset=0., scale=1.):
        a = np.ascontiguousarray(data, "f4"); d, h, w, ch = a.shape; L.fk_leaves_image(self.h, part.encode(), id, w, h, d, ch, ptr(a), int(nearest), *tile, D(offset), D(scale))


class Tape:
    """A compiled field. Calling it with an (n, inputs) array returns (n, outputs)."""
    def __init__(self, doc, what, leaves=None, bufs=()):
        j, w = json.dumps(doc, separators=(",", ":")).encode() if isinstance(doc, dict) else doc, json.dumps(what).encode(); self.leaves = leaves = leaves or Leaves(); self.h = None; b, ps, ls = _views(bufs)
        self.h = P(check(L.fk_compile(j, U64(len(j)), w, U64(len(w)), leaves.h, len(b), ps, ls))); self.info = json.loads(take(L.fk_tape_info(self.h)))
    def __del__(self):
        if getattr(self, "h", None): L.fk_tape_free(self.h); self.h = None
    def set(self, name, value):
        i = next((i for i, p in enumerate(self.info["params"]) if p["name"] == name), None)
        if i is None: raise KeyError(f"no parameter {name!r}; this field has {[p['name'] for p in self.info['params']]}")
        L.fk_tape_param(self.h, i, D(value)); self.info["params"][i]["value"] = float(value)
    def __call__(self, x):
        x = np.ascontiguousarray(x, "f4").reshape(-1, self.info["inputs"]); r = np.empty((len(x), self.info["outputs"]), "f4"); L.fk_tape_eval(self.h, U64(len(x)), ptr(x), ptr(r)); return r
    def bounds(self, lo, hi, tol=None, budget=20000):
        """Box around the solid part of the field within (lo, hi), or None when there is none. Never too small; may be slightly too large."""
        b = np.array([*lo, *hi], "f4"); return b.reshape(2, 3) if L.fk_tape_bounds(self.h, ptr(b), F(tol or float((b[3:] - b[:3]).max()) / 4096), budget) else None
    def wgsl(self, name="field"): return take(L.fk_tape_wgsl(self.h, name.encode())).decode()
    def surface(self, lo, hi, h, sharp=True):
        lo, hi = np.asarray(lo, "f4").copy(), np.asarray(hi, "f4").copy(); s = P(check(L.fk_surface(self.h, ptr(lo), ptr(hi), F(h), int(sharp)))); self.samples = L.fk_surface_samples(s); return _triangles(s)
    def render(self, verts, tris, view, center, half, w, h, feature):
        v, t = np.ascontiguousarray(verts, "f4"), np.ascontiguousarray(tris, "u4"); m, c = np.ascontiguousarray(view, "f4"), np.ascontiguousarray(center, "f4"); im, pos = np.empty((h, w, 4), "u1"), np.empty((h, w, 3), "f4")
        L.fk_render(self.h, ptr(v), ptr(t), U64(len(t)), ptr(m), ptr(c), F(half), w, h, F(feature), ptr(im), ptr(pos)); return im, pos


def mass(verts, tris):
    """(volume, area, centroid, inertia tensor about the centroid, box) of a closed mesh of density 1"""
    v, t = np.ascontiguousarray(verts, "f4"), np.ascontiguousarray(tris, "u4"); o = np.zeros(17); L.fk_mass(ptr(v), ptr(t), U64(len(t)), ptr(o)); i = np.diag(o[5:8]); i[0, 1] = i[1, 0] = o[8]; i[1, 2] = i[2, 1] = o[9]; i[0, 2] = i[2, 0] = o[10]
    return float(o[0]), float(o[1]), o[2:5], i, o[11:].reshape(2, 3)
