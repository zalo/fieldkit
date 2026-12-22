"""Geometry that comes from outside the graph: triangle meshes, STEP parts, beam lattices and images.

A STEP part keeps three forms. The mesh is what a 3MF stores and what every program can evaluate. The exact BRep and the bricks are
built from the STEP file when asked for, and cached on disk because they take seconds to make (see `cache_dir`)."""
import ctypes, hashlib, os, struct, tempfile, time, zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from . import native as N
from .graph import Node, Value, Function, R, S, V, pos, lift

VERSION = "1"


def cache_dir():
    """Where flattened STEP parts and bricks are kept: $FIELDKIT_CACHE or ~/.cache/fieldkit. Safe to delete."""
    d = Path(os.environ.get("FIELDKIT_CACHE") or Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache") / "fieldkit"); d.mkdir(parents=True, exist_ok=True); return d


def _gone(f):
    try: f.unlink(missing_ok=True)
    except OSError: pass   # Windows: open in another program


def cached(key, make, limit=4 << 30):
    """dict of arrays from the disk cache, made with make() the first time. The oldest entries go when the cache exceeds `limit` bytes."""
    f = cache_dir() / f"{key}-v{VERSION}.npz"
    if f.exists():
        try:
            with open(f, "rb") as o, np.load(o, allow_pickle=False) as z: r = {k: z[k] for k in z.files}   # opened here, so that it is closed again when it is damaged: Windows deletes no open file
            os.utime(f); return r
        except Exception: _gone(f)   # cut off or from another version
    r = make(); h, tmp = tempfile.mkstemp(dir=f.parent, suffix=".tmp"); os.close(h)
    try:
        with open(tmp, "wb") as o: np.savez(o, **r)
        os.replace(tmp, f)
    except OSError: _gone(Path(tmp)); return r   # disk full, or another program reads the entry right now: go on without the cache
    fs = [(q.stat(), q) for q in f.parent.glob("*.npz") if q.exists()]; fs.sort(key=lambda q: q[0].st_mtime); size = sum(q.st_size for q, _ in fs)
    while size > limit and len(fs) > 1: q, old = fs.pop(0); size -= q.st_size; _gone(old)
    return r


def resource(source): return Value(Node("constresourceid", (), {"value": source}, (("value", R),)), "value", R)


class Source:
    """A closed triangle mesh, optionally with the STEP file it was made from. `faces` lists (name, first triangle, end)."""
    kind = "mesh"
    def __init__(s, verts, tris, faces=(), step=None, tol=None, name="mesh", key=None):
        s.verts, s.tris = np.ascontiguousarray(verts, "f4").reshape(-1, 3), np.ascontiguousarray(tris, "u4").reshape(-1, 3); s.faces, s.step, s.tol, s.name, s.key = list(faces), step, tol, name, key; s._leaf, s._flat = {}, None
        if len(s.tris) == 0: raise ValueError("the mesh has no triangles")
    @property
    def box(s): used = s.verts[np.unique(s.tris)] if len(s.verts) < 1 << 16 else s.verts; return used.min(0).astype(float), used.max(0).astype(float)
    def sha(s): return hashlib.sha256(s.verts.tobytes() + s.tris.tobytes()).hexdigest()
    # --- the exact BRep and the bricks
    def _flatten(s):
        from cadsdf.flatten import flatten
        if s.step is None: raise ValueError(f"{s.name!r} has no STEP file, so only its mesh can be used")
        if s._flat is None:
            def make():
                with tempfile.NamedTemporaryFile(suffix=".step", delete_on_close=False) as f: f.write(s.step); f.close(); return flatten(f.name, **({"lin_rel": s.tol} if s.tol else {}))
            s._flat = cached(f"{s.key}-{s.tol or 0:g}-flat", make)
        return s._flat
    def brep(s):
        from cadsdf.engine import Brep
        if "brep" not in s._leaf: s._leaf["brep"] = Brep(s._flatten())
        return s._leaf["brep"]
    def bricks(s, cells=512):
        """Adaptive bricks with sharp edges, down to 1/`cells` of the longest side where the shape needs it. Up to a minute to build for gears and
        threads, milliseconds to load again. Error near the surface at 512: under 4e-4 of the size for most points of most parts, 1e-3 in the worst corners; 1024 is 4 times better and slower to build."""
        from cadsdf import brickmap as B
        k = ("bricks", cells)
        if k not in s._leaf:
            def make(): m = B.build_features(s.brep(), N=cells); return dict(org=m.org, h0=m.h0, nb=m.nb, L=m.L, nodes=m.nodes, vox=m.vox, prims=m.prims)
            d = cached(f"{s.key}-{s.tol or 0:g}-bricks{cells}", make); s._leaf[k] = B.FeatureMap(d["org"], float(d["h0"]), d["nb"], int(d["L"]), d["nodes"], d["vox"], d["prims"])
        return s._leaf[k]
    def leaf(s, kind="mesh", engine="mesh"):
        """The native distance source. engine: "mesh", "bricks" (fastest; about as accurate as the mesh at the surface, and within 2 % of the distance away from it) or "exact" (slowest)"""
        if kind == "unsignedmesh" or s.step is None or engine == "mesh": k = (kind, "mesh")
        else: k = (kind, engine)
        if k in s._leaf: return s._leaf[k]
        if k[1] == "mesh": r = N.Source.mesh(s.verts, s.tris, kind == "mesh")
        elif engine == "exact":
            from cadsdf.engine import L
            b = s.brep(); r = N.Source.query(L.bs_query, b.h, b)
        elif engine == "bricks":
            from cadsdf.engine import L
            m = s.bricks()
            class View(ctypes.Structure): _fields_ = [("org", ctypes.c_double * 3), ("h0", ctypes.c_double), ("nb", ctypes.c_int * 3), ("L", ctypes.c_int)] + [(k, ctypes.c_void_p) for k in ("N", "vox", "pl", "idx")]
            v = View((ctypes.c_double * 3)(*m.org), m.h0, (ctypes.c_int * 3)(*map(int, m.nb)), m.L, m.nodes.ctypes.data, m.vox.ctypes.data, m.prims.ctypes.data, m.idx.ctypes.data); hi = np.asarray(m.org) + np.asarray(m.nb) * m.h0 * 8; e = m.h * .5
            r = N.Source.boxed(N.Source.query(L.fb_query, ctypes.cast(ctypes.pointer(v), ctypes.c_void_p), (v, m)), s.leaf(), np.asarray(m.org) + e, hi - e)
        else: raise ValueError(f"engine has to be 'mesh', 'bricks' or 'exact', not {engine!r}")
        s._leaf[k] = r; return r
    def distance(s, points, kind="mesh"): return s.leaf(kind)(points)
    def field(s, at=pos): return Value(Node("mesh", (at, resource(s)), None, (("distance", S),), s.name), "distance", S)
    def part(s, faces):
        """The triangles of some faces as an open surface, for fields such as "distance to the mounting faces"."""
        k = ("part", tuple(faces))
        if k not in s._leaf: s._leaf[k] = Source(s.verts, np.concatenate([s.tris[s.faces[i][1]:s.faces[i][2]] for i in faces]), name=f"{s.name}_faces_" + "_".join(map(str, faces)))
        return s._leaf[k]
    def __repr__(s): return f"<{s.name}: {len(s.tris):,} triangles, {len(s.faces)} faces{', STEP' if s.step else ''}>"


class Beams:
    """A beam lattice: nodes, pairs of nodes, and a radius for every beam end."""
    kind = "beamlattice"
    def __init__(s, nodes, beams, radii, caps=None, name="beams"):
        s.nodes, s.beams = np.ascontiguousarray(nodes, "f4").reshape(-1, 3), np.ascontiguousarray(beams, "u4").reshape(-1, 2); r = np.asarray(radii, "f4"); s.radii = np.ascontiguousarray(np.full((len(s.beams), 2), r) if r.ndim == 0 else r[s.beams] if r.ndim == 1 and len(r) == len(s.nodes) else np.repeat(r[:, None], 2, 1) if r.ndim == 1 else r); s.caps, s.name, s._leaf = caps, name, None
        if len(s.beams) == 0: raise ValueError("a beam lattice needs at least one beam")
    @property
    def box(s): p, r = s.nodes[s.beams], s.radii[..., None]; return (p - r).min((0, 1)).astype(float), (p + r).max((0, 1)).astype(float)
    def leaf(s, kind=None, engine=None): 
        if s._leaf is None: s._leaf = N.Source.beams(s.nodes, s.beams, s.radii, s.caps)
        return s._leaf
    def distance(s, points, kind=None): return s.leaf()(points)
    def field(s, at=pos): return Value(Node("beamlattice", (at, resource(s)), None, (("distance", S),), s.name), "distance", S)
    def __repr__(s): return f"<{s.name}: {len(s.beams):,} beams>"


class Image(Function):
    """An image stack. Called like a function of pos in texture coordinates (0..1), with outputs color, red, green, blue, alpha."""
    def __init__(s, name, records, parts): 
        s.records, s.parts, s._tape = records, parts, None; super().__init__(name, [("pos", V, None)], {})
    def call(s, a, k, kind="functioncall", extra=(), attrs=None):
        if kind != "functioncall": return super().call(a, k, kind, extra, attrs)
        outs = [("color", V)] + [(c, S) for c in ("red", "green", "blue", "alpha")]; n = Node(kind, s.bind(a, k), {"fn": s}, outs); return {o: Value(n, o, t) for o, t in outs}
    def __call__(s, *a, **k): return s.call(a, k)
    def sample(s, p):
        """The outputs at an array of texture coordinates."""
        if s._tape is None: from .file import Builder; s._tape = Builder({}).tape({c: v for c, v in s(pos).items() if c != "color"})
        r = s._tape(np.asarray(p).reshape(-1, 3)).reshape(*np.shape(p)[:-1], 4).astype(float); return {"color": r[..., :3]} | {c: r[..., i] for i, c in enumerate(("red", "green", "blue", "alpha"))}


def _png(a):
    """16-bit PNG of an (h, w, 1, 3 or 4) array of uint16"""
    h, w, c = a.shape; b = np.frombuffer(a.astype(">u2").tobytes(), "u1").reshape(h, -1); f = np.empty((h, b.shape[1] + 1), "u1"); f[:, 0] = 1; k = 2 * c; f[:, 1:k + 1] = b[:, :k]; f[:, k + 1:] = b[:, k:] - b[:, :-k]   # every sample less its left neighbour
    part = lambda t, d: struct.pack(">I", len(d)) + t + d + struct.pack(">I", zlib.crc32(t + d)); return b"\x89PNG\r\n\x1a\n" + part(b"IHDR", struct.pack(">IIBBBBB", w, h, 16, {1: 0, 3: 2, 4: 6}[c], 0, 0, 0)) + part(b"IDAT", zlib.compress(f.tobytes(), 6)) + part(b"IEND", b"")


def _coarse(u, bits): q = 1 << 16 - bits; return (np.minimum((u.astype("u4") + q // 2) // q * q, 65535)).astype("u2")


def volume(data, lo, hi, name="volume", at=pos, bits=None, sure=None):
    """Graph values, one per channel, from an array of voxels [z, y, x, channel] that fill the box lo..hi. Linear in between, constant outside. Stored as 16-bit image stacks, with up to 4 channels each.
    To keep the file small, channels can be rounded to fewer bits, and voxels outside the mask `sure`, whose values do not matter much, are rounded to 8."""
    data = np.asarray(data, "f4"); lo, hi = np.asarray(lo, float), np.asarray(hi, float); d, h, w, n = data.shape; q = (at - lo.tolist()) / lift((hi - lo).tolist()); out = []
    if not np.isfinite(data).all(): raise ValueError("the samples of a field have to be finite numbers")
    a, b = data.min((0, 1, 2)).astype(float), data.max((0, 1, 2)).astype(float); span = b - a; live = [i for i in range(n) if span[i] > 1e-9 * max(abs(a[i]), abs(b[i]), 1e-30)]; got = {}
    for g in range(0, len(live), 4):
        c = live[g:g + 4]; u = np.zeros((d, h, w, {2: 3}.get(len(c), len(c))), "u2"); u[..., :len(c)] = np.clip((data[..., c] - a[c].astype("f4")) / span[c].astype("f4") * 65535 + .5, 0, 65535).astype("u2")
        for j, i in enumerate(c):
            if bits is not None and bits[i] < 16: u[..., j] = _coarse(u[..., j], bits[i])
        if sure is not None: u = np.where(sure[..., None], u, _coarse(u, 8))
        key = hashlib.sha256(u.tobytes()).hexdigest()[:12]; label = f"{name}_{g // 4 + 1}" if len(live) > 4 else name
        with ThreadPoolExecutor() as pool: sheets = list(pool.map(lambda k: _png(u[k, ::-1]), range(d)))   # the last row of a sheet is at v = 0
        path = [f"/3D/images/{key}/{k:03}.png" for k in range(d)]; stack = {"tag": "v:imagestack", "attrs": {"rowcount": str(h), "columncount": str(w), "sheetcount": str(d)}, "children": [{"tag": "v:imagesheet", "attrs": {"path": p}} for p in path]}
        im = Image(label, [{"id": 1, "kind": "xml", "tag": "v:image3d", "attrs": {"id": "1", "name": label}, "children": [stack]}, {"id": 2, "kind": "xml", "tag": "v:functionfromimage3d", "attrs": {"id": "2", "displayname": label, "image3did": "1", "valueoffset": "0", "valuescale": "1", "filter": "linear", "tilestyleu": "clamp", "tilestylev": "clamp", "tilestylew": "clamp"}}], dict(zip(path, sheets)))
        r = im(q); got |= {i: r[o] * float(span[i]) + float(a[i]) for i, o in zip(c, ("red", "green", "blue", "alpha"))}
    return [got.get(i, lift(float(a[i]))) for i in range(n)]


# --- making sources
def from_shape(shape, tol=None, step=None, name=None, key=None):
    """Source from a build123d object. tol: largest distance between mesh and surface, in model units; default 1/2000 of the size"""
    from cadsdf.flatten import flatten
    from build123d import export_step, Compound
    import io
    if step is None:
        if not hasattr(shape, "wrapped"): shape = Compound(children=list(shape)) if isinstance(shape, (list, tuple)) else shape
        with tempfile.TemporaryDirectory() as d: export_step(shape, d + "/a.step"); step = Path(d, "a.step").read_bytes()
        body = step.split(b"DATA;", 1)[-1]; key = hashlib.sha256(body).hexdigest()   # the header holds the time of writing
    rel = tol / shape.bounding_box().diagonal if tol and hasattr(shape, "bounding_box") else None; return _source(step, key, rel, name or getattr(shape, "label", "") or "part", lambda: flatten(shape, **({"lin_rel": rel} if rel else {})), tol)


def from_step(path, tol=None, name=None):
    """Source from a STEP file or its bytes. The second import of the same file comes from the cache."""
    from cadsdf.flatten import flatten
    data = path if isinstance(path, (bytes, bytearray)) else Path(path).read_bytes(); key = hashlib.sha256(data).hexdigest(); name = name or ("part" if isinstance(path, (bytes, bytearray)) else Path(path).stem)
    def run(rel):
        with tempfile.NamedTemporaryFile(suffix=".step", delete_on_close=False) as f: f.write(data); f.close(); return flatten(f.name, **({"lin_rel": rel} if rel else {}))
    rel = None
    if tol:
        d = cached(f"{key}-0-flat", lambda: run(None)); rel = tol / float(d["diag"])
    return _source(bytes(data), key, rel, name, lambda: run(rel), tol)


def _source(step, key, rel, name, make, tol):
    f = cached(f"{key}-{rel or 0:g}-flat", make); tf = np.asarray(f["tri_face"]); o = np.argsort(tf, kind="stable"); tf = tf[o]; ids, start = np.unique(tf, return_index=True); end = [*start[1:], len(tf)]
    s = Source(f["verts"], np.asarray(f["tris"])[o], [(f"face {i}", int(a), int(b)) for i, a, b in zip(ids, start, end)], step, rel, name, key); s._flat = f; return s


def read_obj(path):
    """Points and triangles of a Wavefront OBJ file; polygons are split into fans"""
    v, f = [], []
    for l in open(path, errors="replace"):
        if l.startswith("v "): v.append(l.split()[1:4])
        elif l.startswith("f "): q = [int(w.split("/", 1)[0]) for w in l.split()[1:]]; q = [i - 1 if i > 0 else len(v) + i for i in q]; f += [(q[0], q[k], q[k + 1]) for k in range(1, len(q) - 1)]
    return np.array(v, "f4").reshape(-1, 3), np.array(f, "u4").reshape(-1, 3)
def read_ply(path):
    """(points, triangles, columns of the points by name) of a PLY file, text or binary; triangles are empty for a cloud of points"""
    b = Path(path).read_bytes(); e = b.find(b"end_header"); e = b.find(b"\n", e) + 1
    if b[:3] != b"ply" or not e: raise ValueError(f"{path} is not a PLY file")
    T = dict(char="i1", int8="i1", uchar="u1", uint8="u1", short="i2", int16="i2", ushort="u2", uint16="u2", int="i4", int32="i4", uint="u4", uint32="u4", float="f4", float32="f4", double="f8", float64="f8"); parts = []; kind = "ascii"
    for l in b[:e].decode("latin1").splitlines():
        w = l.split()
        if w[:1] == ["format"]: kind = w[1]
        elif w[:1] == ["element"]: parts.append((w[1], int(w[2]), []))
        elif w[:1] == ["property"]: parts[-1][2].append((w[-1], w[2], w[3]) if w[1] == "list" else (w[-1], w[1]))
    d = b[e:]; o = 0; col, tris = {}, np.zeros((0, 3), "u4"); end = ">" if "big" in kind else "<"; words = d.split() if kind == "ascii" else None
    fan = lambda f: [(f[0], f[k], f[k + 1]) for k in range(1, len(f) - 1)]
    for name, n, props in parts:
        flat = all(len(p) == 2 for p in props)
        if flat and words is None: a = np.frombuffer(d, np.dtype([(p[0], end + T[p[1]]) for p in props]), n, o); o += a.nbytes; q = {p[0]: a[p[0]] for p in props}
        elif flat: a = np.array(words[o:o + n * len(props)], float).reshape(n, -1); o += n * len(props); q = {p[0]: a[:, i] for i, p in enumerate(props)}
        else:
            if words is None and n and len(props) == 1:   # usual case: all faces are triangles
                r = np.dtype([("n", end + T[props[0][1]]), ("v", end + T[props[0][2]], 3)]); a = np.frombuffer(d, r, n, o) if o + n * r.itemsize <= len(d) else None
                if a is not None and (a["n"] == 3).all(): o += a.nbytes; tris = a["v"].astype("u4") if name == "face" else tris; continue
            f = []
            for _ in range(n):
                for p in props:
                    if words is None: get = lambda t, m: np.frombuffer(d, end + T[t], m, o).tolist(); step = lambda t, m: m * np.dtype(T[t]).itemsize
                    else: get = lambda t, m: [float(x) for x in words[o:o + m]]; step = lambda t, m: m
                    if len(p) == 2: o += step(p[1], 1); continue
                    k = int(get(p[1], 1)[0]); o += step(p[1], 1); v = get(p[2], k); o += step(p[2], k)
                    if name == "face" and p[0] in ("vertex_indices", "vertex_index"): f += fan([int(x) for x in v])
            if name == "face": tris = np.array(f, "u4").reshape(-1, 3)
            continue
        if name == "vertex": col = q
    if not all(k in col for k in "xyz"): raise ValueError(f"{path} has no points with x, y and z")
    return np.stack([col[k] for k in "xyz"], 1).astype("f4"), tris, col
def read_mesh(path):
    """Points and triangles of an STL, OBJ or PLY file"""
    q = str(path).lower(); v, t = (read_obj if q.endswith(".obj") else (lambda p: read_ply(p)[:2]) if q.endswith(".ply") else read_stl)(path)
    if not len(t): raise ValueError(f"{path} has no triangles" + ("; fk.from_points makes a body from points" if len(v) else ""))
    return v, t
def read_stl(path):
    b = Path(path).read_bytes()
    if b[:5] == b"solid" and b"facet" in b[:1000]: v = np.array([l.split()[1:4] for l in b.decode("latin1").splitlines() if l.strip().startswith("vertex")], "f4")
    else: n = int.from_bytes(b[80:84], "little"); v = np.frombuffer(b, np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]), n, 84)["v"].reshape(-1, 3)
    u, i = np.unique(v, axis=0, return_inverse=True); return u, i.reshape(-1, 3)
