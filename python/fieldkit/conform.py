"""Cell maps: coordinates that count lattice cells along a CAD face, or from one face to another, so that a lattice follows the shape of a part.

    cells = fk.cells_on(face, cell=6, layers=2)            # face: a build123d face, or (part, number)
    core  = fk.gyroid(cells, 0.8)                          # walls
    rods  = fk.strut_lattice("bcc", cells, 0.5)            # struts between points on the true surface
    grown = fk.gyroid(cells, fk.ramp(cells.depth, 0, 6, 1.5, 0.5))

On planes, cylinders, cones, spheres and tori the coordinates are formulas. On other faces they are sampled once, to a chosen accuracy, and stored in the
3MF as an image stack. Walls and sizes stay adjustable in both cases."""
import copy, math, warnings
import numpy as np
from . import graph as G, native as N
from .graph import Value, lift, pos, sqrt, maximum, norm, vector, atan2, asin, clip, dot, sin, cos, S
from .body import Body, num
from .source import Source, volume

N.L.fk_conform.restype = N.U64
PI2 = 2 * math.pi


class CellMap:
    """uvw   position counted in cells, a vector field of pos
    size  local edge lengths of a cell: 1 / length of the gradient of u, v and w
    skew  cosines between those gradients (u v, u w, v w) where the cells are not rectangular, else None
    solid the space that the cells fill, as a body; lattices made with the map are clipped to it
    Made by cells_on and cells_between; a map of your own needs uvw and size."""
    def __init__(s, uvw, size, skew=None, solid=None, count=None, closed=(False, False, False), forward=None, error=0.): s.uvw, s.size, s.skew, s.solid, s.count, s.closed, s.forward, s.error, s.cut = vector(uvw), vector(size), skew, solid, count, closed, forward, error, True
    u, v, w = (property(lambda s, i=i: s.uvw[i]) for i in range(3))
    @property
    def depth(s): """Distance from the first face, in model units."""; return s.w * s.size.z
    def slope(s, g):
        """Length of the gradient in space of a function whose gradient per cell is g."""
        a = g / s.size; q = dot(a, a)
        if s.skew is not None:
            for c, i, j in zip(s.skew, (0, 0, 1), (1, 2, 2)):
                if not (isinstance(c, (int, float)) and c == 0): q = q + a[i] * a[j] * c * 2.
        return sqrt(maximum(q, 0.))
    def clip(s, b): return b if s.solid is None or not s.cut else (b & s.solid).named(b.name)
    def unclipped(s):
        """The same map for lattices that are not cut at the border of the cells. Quicker, when the lattice is intersected with a part anyway that lies within the cells:
        beyond them the coordinates mean nothing. For struts it keeps those along the border whole."""
        r = copy.copy(s); r.cut = False; return r
    def struts(s, unit, radius, curve=.1):
        """Beams along the edges `unit` (pairs of points of one cell, 0..1), tiled over the cells. Struts are split where the surface curves by more than `curve` radii."""
        if s.forward is None: raise ValueError("struts need a map made by cells_on or cells_between")
        from .cad import beams
        n = np.array(s.count); o = np.stack(np.meshgrid(*[np.arange(k) for k in n], indexing="ij"), -1).reshape(-1, 1, 1, 3); e = (np.asarray(unit, float)[None] + o).reshape(-1, 2, 3); e = e[((e > -1e-9) & (e < n + 1e-9) | s.closed).all((1, 2))]
        key = np.round(e * 720).astype(np.int64); wrap = np.where(s.closed, n * 720, 1 << 40); c = np.sort(np.ascontiguousarray(key % wrap).view([("", np.int64)] * 3).reshape(-1, 2), 1).view(np.int64).reshape(-1, 6); mid = (key.sum(1) % (2 * wrap)); e = e[np.unique(np.c_[c, mid % (2 * wrap)], axis=0, return_index=True)[1]]
        r0 = float(radius if num(radius) else radius.node.attrs["value"] if isinstance(radius, Value) and (radius.node.tag or "").startswith("param") else .1 * np.min(s.mean)); t = np.linspace(0, 1, 9); P = s.forward((e[:, :1] + (e[:, 1:] - e[:, :1]) * t[None, :, None]).reshape(-1, 3)).reshape(len(e), 9, 3); chord = P[:, :1] + (P[:, 8:] - P[:, :1]) * t[None, :, None]; sag = np.linalg.norm(P - chord, axis=2).max(1); length = np.linalg.norm(P[:, 8] - P[:, 0], axis=1)
        keep = length > 1e-9 * max(1., float(length.max())); keep &= s.solid(P[:, 4]) < length / 2 + r0 if s.solid is not None else True; e, sag = e[keep], sag[keep]; k = np.clip(np.ceil(np.sqrt(sag / (curve * r0))), 1, 32).astype(int); parts = []
        for m in np.unique(k): q = e[k == m]; f = np.arange(m + 1) / m; q = q[:, :1] + (q[:, 1:] - q[:, :1]) * f[None, :, None]; parts.append(np.stack([q[:, :-1], q[:, 1:]], 2).reshape(-1, 2, 3))
        e = np.concatenate(parts).reshape(-1, 3); u, i = np.unique(np.round(e * 1e6).astype(np.int64) % np.where(s.closed, n * 1000000, 1 << 50), axis=0, return_inverse=True); nodes = np.empty((len(u), 3)); nodes[i.reshape(-1)] = s.forward(e); pairs = np.unique(np.sort(i.reshape(-1, 2), 1), axis=0)
        if num(radius): return beams(nodes, pairs, radius, name="struts")
        thin = 1e-3 * r0; b = beams(nodes, pairs, thin, name="struts"); return Body(b.field + thin - radius, name="struts")
    def __repr__(s): return f"<CellMap {' x '.join(map(str, s.count)) if s.count else ''} cells{f', error {s.error:.2g}' if s.error else ''}>"


# --- faces
class _Face:
    """Points and outward normals of a CAD face for s, t in 0..1. Along s and t the cells keep an even length on average, whatever the parameters of the surface do."""
    def __init__(f, face, tol=None):
        from nanocct.BRepAdaptor import BRepAdaptor_Surface
        from nanocct.BRepTools import BRepTools
        from nanocct.TopAbs import TopAbs_Orientation
        from nanocct import gp
        f.face = face; f.occ = face.wrapped if hasattr(face, "wrapped") else face; f.a = a = BRepAdaptor_Surface(f.occ, True); f.sign = -1. if f.occ.Orientation() == TopAbs_Orientation.TopAbs_REVERSED else 1.; f.gp = gp
        f.lo, f.hi = (np.array(q, float) for q in (lambda r: ((r[0], r[2]), (r[1], r[3])))(BRepTools.UVBounds_s(f.occ))); f.kind = str(a.GetType()).rsplit("_", 1)[-1]; f.closed = [False, False]; f.map = [None, None]
        q = np.linspace(0, 1, 49); g = f.raw(*np.meshgrid(f.lo[0] + (f.hi[0] - f.lo[0]) * q, f.lo[1] + (f.hi[1] - f.lo[1]) * q)); f.length = [0, 0]
        from scipy.interpolate import PchipInterpolator
        for k in range(2):   # closed: both ends are the same curve, and not just a point
            e = [np.take(g[0], i, 1 - k) for i in (0, -1)]; whole = float(np.ptp(g[0].reshape(-1, 3), axis=0).max()); f.closed[k] = bool(np.abs(e[0] - e[1]).max() < 1e-5 * whole and np.ptp(e[0], axis=0).max() > 1e-3 * whole)
            v = np.linalg.norm(g[1 + k], axis=-1).mean(k and 1); L = np.concatenate([[0], np.cumsum((v[1:] + v[:-1]) / 2)]) / 48 * (f.hi[k] - f.lo[k]); f.length[k] = float(L[-1])
            if not L[-1] > 0: raise ValueError("this face has no width")
            if f.kind not in ANALYTIC and np.abs(L / L[-1] - q).max() > 1e-3: L = np.maximum.accumulate(L + 1e-9 * L[-1] * np.arange(49)); L /= L[-1]; f.map[k] = (PchipInterpolator(L, q), PchipInterpolator(q, L))
    def raw(f, u, v):
        """Point, derivatives and outward normal at surface parameters."""
        P, U, V = f.gp.gp_Pnt(), f.gp.gp_Vec(), f.gp.gp_Vec(); u, v = np.asarray(u, float), np.asarray(v, float); o = np.empty((u.size, 9)); D = f.a.D1
        for i, (x, y) in enumerate(zip(u.ravel().tolist(), v.ravel().tolist())): D(x, y, P, U, V); o[i] = P.X(), P.Y(), P.Z(), U.X(), U.Y(), U.Z(), V.X(), V.Y(), V.Z()
        n = np.cross(o[:, 3:6], o[:, 6:]) * f.sign; l = np.linalg.norm(n, axis=1); bad = l < 1e-9 * max(float(l.max()), 1e-30)
        if bad.any() and not bad.all():   # poles: the normal a little further inside
            m = (f.lo + f.hi) / 2; k = np.where(bad)[0]; n[k] = f.raw(u.ravel()[k] + (m[0] - u.ravel()[k]) * 1e-4, v.ravel()[k] + (m[1] - v.ravel()[k]) * 1e-4)[3].reshape(-1, 3); l[k] = np.linalg.norm(n[k], axis=1)
        n /= np.maximum(l, 1e-30)[:, None]; return tuple(q.reshape(*u.shape, 3) for q in (o[:, :3], o[:, 3:6], o[:, 6:], n))
    def param(f, k, x): x = np.mod(x, 1.) if f.closed[k] else np.asarray(x, float); return f.lo[k] + (f.hi[k] - f.lo[k]) * (f.map[k][0](x) if f.map[k] else x)
    def place(f, k, u): x = (u - f.lo[k]) / (f.hi[k] - f.lo[k]); return f.map[k][1](np.clip(x, 0, 1)) if f.map[k] else x
    def at(f, s, t):
        """Points and normals; beyond an open end the surface goes on straight."""
        s, t = np.broadcast_arrays(np.asarray(s, float), np.asarray(t, float)); q = [s if f.closed[0] else np.clip(s, 0, 1), t if f.closed[1] else np.clip(t, 0, 1)]; P, _, _, n = f.raw(f.param(0, q[0]), f.param(1, q[1]))
        for k, x in enumerate((s, t)):
            d = x - q[k]
            if np.any(d != 0):
                i = d != 0; h = 1e-3 * np.sign(d[i]); r = [q[0][i].copy(), q[1][i].copy()]; r[k] -= h; B = f.raw(f.param(0, r[0]), f.param(1, r[1]))[0]; P[i] += (P[i] - B) / h[:, None] * d[i][:, None]
        return P, n
    def triangles(f, tol):
        """Triangles of the trimmed face as surface parameters (n, 2) and indexes."""
        from nanocct.BRep import BRep_Tool
        from nanocct.BRepMesh import BRepMesh_IncrementalMesh
        from nanocct.TopLoc import TopLoc_Location
        BRepMesh_IncrementalMesh(f.occ, tol, False, .2, True); m = BRep_Tool.Triangulation_s(f.occ, TopLoc_Location())
        if m is None or not m.HasUVNodes(): raise ValueError("this face could not be meshed")
        return np.array([(m.UVNode(i + 1).X(), m.UVNode(i + 1).Y()) for i in range(m.NbNodes())]), np.array(m.InternalTriangles()).reshape(-1, 3) - 1


def _face(face, tol=None):
    """A build123d face, or (body, number) for a face of an imported part."""
    if isinstance(face, (tuple, list)) and len(face) == 2 and isinstance(face[0], Body):
        from .cad import sources
        b, i = face; q = sources(b); src = q[0] if q and getattr(q[0], "step", None) else None
        if src is None: raise ValueError("this body was not made from a STEP file or build123d object, so it has no CAD faces; pass a build123d face")
        if getattr(src, "_cad", None) is None:
            import tempfile
            from build123d import import_step
            with tempfile.NamedTemporaryFile(suffix=".step", delete_on_close=False) as o: o.write(src.step); o.close(); src._cad = [c for x in import_step(o.name).solids() for c in x.faces()]
        if not 0 <= i < len(src._cad): raise ValueError(f"{src.name} has faces 0 to {len(src._cad) - 1}")
        return _Face(src._cad[i], tol)
    if isinstance(face, _Face): return face
    if not hasattr(face, "wrapped"): raise TypeError("a face is a build123d face, or (body, number) for a face of an imported part")
    return _Face(face, tol)


def _several(face):
    """Separate faces out of a list or (part, [numbers]); None for a single one."""
    if isinstance(face, _Face) or hasattr(face, "wrapped") or not isinstance(face, (tuple, list)): return None
    if len(face) == 2 and isinstance(face[0], Body) and not isinstance(face[1], (Body, tuple)) and not hasattr(face[1], "wrapped"): return [(face[0], int(i)) for i in face[1]] if hasattr(face[1], "__iter__") else None
    if not len(face): raise ValueError("no faces given")
    return list(face)


ANALYTIC = {"Plane": "x y", "Cylinder": "a z", "Cone": "a s", "Sphere": "a b", "Torus": "a c"}


def _formula(f):
    """(s, t, height along the outward normal, local lengths of s and t) as graph values, for the simple surfaces."""
    A = {"Plane": lambda a: a.Plane(), "Cylinder": lambda a: a.Cylinder(), "Cone": lambda a: a.Cone(), "Sphere": lambda a: a.Sphere(), "Torus": lambda a: a.Torus()}[f.kind](f.a); P = A.Position(); v = lambda q: np.array([q.X(), q.Y(), q.Z()]); O, X, Y = v(P.Location()), v(P.XDirection()), v(P.YDirection()); Z = v(P.Direction()) if f.kind != "Plane" else np.cross(X, Y)
    span = f.hi - f.lo; mid = (f.hi + f.lo) / 2; tidy = lambda q: [0. if abs(c) < 1e-14 else float(c) for c in q]; along = lambda q, d: dot(q, lift(tidy(d))) - (float(O @ d) if abs(float(O @ d)) > 1e-12 else 0.)
    if f.kind == "Plane": n = f.raw(*mid)[3]; return (along(pos, X) - float(f.lo[0])) / float(span[0]), (along(pos, Y) - float(f.lo[1])) / float(span[1]), along(pos, n), float(span[0]), float(span[1])
    c, s = math.cos(mid[0]), math.sin(mid[0]); x, y, z = along(pos, c * X + s * Y), along(pos, c * Y - s * X), along(pos, Z); r = sqrt(maximum(x * x + y * y, 1e-12)); part = lambda angle, k: angle / float(span[k]) + .5; a = part(atan2(y, x), 0); turn = float(span[0])   # the jump of atan2 lies opposite to the middle of the face
    if f.kind == "Cylinder": R = A.Radius(); t, h, Lt = (z - float(f.lo[1])) / float(span[1]), r - R, float(span[1])
    elif f.kind == "Cone": R, w = A.RefRadius(), A.SemiAngle(); t = ((r - R) * math.sin(w) + z * math.cos(w) - float(f.lo[1])) / float(span[1]); h = (r - R) * math.cos(w) - z * math.sin(w); Lt = float(span[1])
    elif f.kind == "Sphere": R = A.Radius(); q = sqrt(maximum(r * r + z * z, 1e-12)); t, h, Lt = (atan2(z, r) - float(f.lo[1])) / float(span[1]), q - R, q * float(span[1])
    else:
        R, w = A.MajorRadius(), A.MinorRadius(); c, s = math.cos(mid[1]), math.sin(mid[1]); i, j = r - R, z; q = sqrt(maximum(i * i + j * j, 1e-12)); t = part(atan2(j * c - i * s, i * c + j * s), 1); h, Lt = q - w, q * float(span[1])
    p, _, _, n = f.raw(*mid); e = 1e-3 * max(1., R); g = Body(h)(np.stack([p + e * n, p - e * n])); return a, t, h if g[0] > g[1] else -h, r * turn, Lt


def _solid(uv, tri, bottom, top, name):
    """Closed mesh between two copies of a trimmed face."""
    from scipy.spatial import cKDTree
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    d = float(np.ptp(bottom, axis=0).max()); pr = cKDTree(np.c_[bottom, top]).query_pairs(1e-7 * d, output_type="ndarray"); k, lab = connected_components(coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(len(bottom),) * 2), directed=False); B, T = np.zeros((k, 3)), np.zeros((k, 3)); B[lab], T[lab] = bottom, top; t = lab[tri]; t = t[(t[:, 0] != t[:, 1]) & (t[:, 1] != t[:, 2]) & (t[:, 2] != t[:, 0])]
    e = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]); a = {(int(x), int(y)) for x, y in e}; rim = np.array([(x, y) for x, y in map(tuple, e.tolist()) if (y, x) not in a], int).reshape(-1, 2); f = np.concatenate([t[:, ::-1], t + k, np.c_[rim, rim[:, 1] + k], np.c_[rim[:, 0], rim[:, 1] + k, rim[:, 0] + k]]); V = np.concatenate([B, T]); g = V[f]
    if np.einsum("ij,ij->i", g[:, 0], np.cross(g[:, 1], g[:, 2])).sum() < 0: f = f[:, ::-1]
    m = Source(V, f, name=name); return Body(m.field(), *m.box, name=name)


def _numbers(cell, count, length, closed, what):
    """Cells along a direction: the count, or the length divided by the cell size, at least one."""
    if count is not None: 
        if int(count) != count or count < 1: raise ValueError(f"the number of cells along {what} has to be a whole number of at least 1")
        return int(count)
    return max(1, round(length / float(cell)))


def _three(v): return tuple(v) if isinstance(v, (tuple, list, np.ndarray)) else (v, v, v)


def cells_on(face, cell=10., layers=1, depth=None, side="in", count=None, tol=None, along=None):
    """Lattice cells that follow a CAD face, or several faces that touch: u and v run along the face, w away from it.

    face    a build123d face, or (part, number) for a face of a part made with fk.step or fk.cad. Several: a list of faces, or (part, [numbers]). Rows of cells
            then run on from face to face; straight borders and sharp edges lie between cells where the cell size allows it
    cell    size of a cell: a number or (u, v, w). A whole number of cells is fitted to the face, so the actual size differs a little
    layers  cells on top of each other;  depth: their total height (default: layers x cell)
    side    "in": into the material behind the face; "out": away from it
    count   (u, v) number of cells instead of a size
    tol     accuracy of sampled maps (freeform faces), in model units; default 1/100 of a cell
    along   direction in space for v, for several faces or a trimmed one; default: the direction that the faces share, like the axis of a tube"""
    several = _several(face)
    if several and len(several) == 1: face, several = several[0], None
    if several or along is not None:
        if count is not None: raise ValueError("count works for a single face without along; give the size of a cell instead")
        if side not in ("in", "out"): raise ValueError('side has to be "in" or "out"')
        if depth is not None and not depth > 0: raise ValueError("depth has to be positive")
        from .across import across
        return across([_face(q) for q in several or [face]], tuple(map(float, _three(cell))), _numbers(1, layers, 0, False, "w"), depth, side, along, tol)
    f = _face(face); cu, cv, cw = _three(cell); nu, nv = (_numbers(c, count[k] if count is not None else None, f.length[k], f.closed[k], "uv"[k]) for k, c in enumerate((cu, cv))); nw = _numbers(1, layers, 0, False, "w"); T = float(depth) if depth is not None else nw * float(cw)
    if side not in ("in", "out"): raise ValueError('side has to be "in" or "out"')
    if T <= 0: raise ValueError("depth has to be positive")
    sg = -1. if side == "in" else 1.; uv, tri = f.triangles(tol or .01 * min(f.length[0] / nu, f.length[1] / nv, T / nw)); P, _, _, n = f.raw(uv[:, 0], uv[:, 1]); solid = _solid(uv, tri, P, P + n * sg * T, "cells")
    def forward(q): p, m = f.at(q[:, 0] / nu, q[:, 1] / nv); return p + m * (sg * T / nw * q[:, 2:])
    g = np.linspace(0, 1, 33); s, t = np.meshgrid(g, g); p0, n0 = f.at(s, t); _folds(f, p0, n0 * sg * T); mean = (f.length[0] / nu, f.length[1] / nv, T / nw)
    if f.kind in ANALYTIC:
        a, b, h, Ls, Lt = _formula(f); m = CellMap(vector(a * nu, b * nv, h * (sg * nw / T)), vector(Ls * (1 / nu), Lt * (1 / nv), T / nw), None, solid, (nu, nv, nw), (*f.closed, False), forward)
    else: m = _sampled(lambda s, t: (lambda r: (r[0], r[1] * sg * T))(f.at(s, t)), f.closed, (nu, nv, nw), solid, forward, tol or .01 * min(mean), T)
    m.mean = mean; return m


def cells_between(first, second, cell=10., layers=None, count=None, tol=None):
    """Lattice cells that fill the space between two CAD faces: w runs from 0 on the first to `layers` on the second one. The second face is turned, flipped or shifted
    so that opposite points match best. Arguments as in cells_on; layers defaults to the mean distance divided by the cell size."""
    A, B = _face(first), _face(second); q = (np.arange(16) + .5) / 16; s, t = np.meshgrid(q, q); a = A.at(s, t)[0]; best = None
    for swap in (False, True):
        c = [B.closed[1], B.closed[0]] if swap else B.closed
        if list(c) != list(A.closed): continue
        for fs in (1, -1):
            for ft in (1, -1):
                for ds in (np.arange(32) / 32 if A.closed[0] else (0.,)):
                    for dt in (np.arange(32) / 32 if A.closed[1] else (0.,)):
                        x, y = (s if fs > 0 else 1 - s) + ds, (t if ft > 0 else 1 - t) + dt; k = float(((_grid(B, y, x) if swap else _grid(B, x, y)) - a).__pow__(2).sum()); best = min(best or (k + 1, None), (k, (swap, fs, ft, float(ds), float(dt))), key=lambda r: r[0])
    if best is None: raise ValueError("one face is closed (like a full cylinder) and the other one is not, so their cells cannot be matched")
    swap, fs, ft, ds, dt = best[1]
    def far(s, t): x, y = (s if fs > 0 else 1 - s) + ds, (t if ft > 0 else 1 - t) + dt; return B.at(y, x)[0] if swap else B.at(x, y)[0]
    gap = np.linalg.norm(far(s, t) - a, axis=-1); D = float(gap.mean()); cu, cv, cw = _three(cell); LB = B.length[::-1] if swap else B.length; L = [(A.length[k] + LB[k]) / 2 for k in range(2)]; nu, nv = (_numbers(c, count[k] if count is not None else None, L[k], A.closed[k], "uv"[k]) for k, c in enumerate((cu, cv))); nw = _numbers(cw, layers, D, False, "w"); mean = (L[0] / nu, L[1] / nv, D / nw); tol = tol or .01 * min(mean)
    uv, tri = A.triangles(tol); across = lambda q: far(A.place(0, q[:, 0]), A.place(1, q[:, 1]))
    for _ in range(6):   # the triangles of the first face can be too long for the second one: split them until both faces are met
        e, at = np.unique(np.sort(tri[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1), axis=0, return_inverse=True); half = (uv[e[:, 0]] + uv[e[:, 1]]) / 2; Q = across(uv)
        if len(tri) > 6e4 or np.linalg.norm(across(half) - (Q[e[:, 0]] + Q[e[:, 1]]) / 2, axis=1).max() < 2 * tol: break
        (a_, b_, c_), (u_, v_, w_) = tri.T, at.reshape(-1, 3).T + len(uv); uv = np.concatenate([uv, half]); tri = np.concatenate([np.stack(q, 1) for q in ((a_, u_, w_), (u_, b_, v_), (w_, v_, c_), (u_, v_, w_))])
    P = A.raw(uv[:, 0], uv[:, 1])[0]; solid = _solid(uv, tri, P, across(uv), "cells"); both = lambda s, t: (lambda p: (p, far(s, t) - p))(A.at(s, t)[0])
    def forward(q): p, d = both(q[:, 0] / nu, q[:, 1] / nv); return p + d * (q[:, 2:] / nw)
    m = _sampled(both, A.closed, (nu, nv, nw), solid, forward, tol, float(gap.max()), True); m.mean = mean; return m


def _grid(f, s, t):   # bilinear look-up in a small table, for trying many positions
    if not hasattr(f, "_tab"): g = (np.arange(64) + .5) / 64; f._tab = f.at(*np.meshgrid(g, g))[0]
    i, j = (np.floor(np.mod(q, 1.) * 64).astype(int) for q in (s, t)); return f._tab[j % 64, i % 64]


def _folds(f, P, D):
    """Cells turn inside out below the smallest radius of curvature."""
    d = lambda q: (np.roll(q, -1, 1) - np.roll(q, 1, 1))[1:-1, 1:-1], lambda q: (np.roll(q, -1, 0) - np.roll(q, 1, 0))[1:-1, 1:-1]; det = lambda w: np.einsum("...i,...i", np.cross(d[0](P + w * D), d[1](P + w * D)), D[1:-1, 1:-1]); a = det(0.); ok = np.abs(a) > 1e-6 * np.abs(a).max(); w = np.linspace(0, 1, 101)[1:]; bad = [k for k in w if (det(k)[ok] * np.sign(a[ok]) <= 0).any()]
    if bad: raise ValueError(f"cells {np.linalg.norm(D[0, 0]):.4g} deep do not fit: the face curves so tightly that they would overlap beyond a depth of about {np.linalg.norm(D[0, 0]) * bad[0]:.3g}. For a thin or pointed part, use cells_between with the faces on both sides")


def _sampled(surface, closed, count, solid, forward, tol, T, slanted=False):
    """Cell map of a surface given by a function of s and t in 0..1: points, and vectors to the last layer."""
    n = [96, 96]; pad = 0 if all(closed) else 12; ax = [np.arange(n[k]) / n[k] if closed[k] else (np.arange(n[k] + 2 * pad) - pad) / (n[k] - 1) for k in range(2)]; s, t = np.meshgrid(*ax); A, D = (np.ascontiguousarray(q) for q in surface(s, t)); org = [0. if closed[k] else -float(pad) for k in range(2)]; per = [float(n[k]) if closed[k] else float(n[k] - 1) for k in range(2)]
    q = np.random.default_rng(0).uniform(0, 1, (6000, 3)) * count; P = forward(q); inside = solid(P) < 0; q, P = (q[inside], P[inside]) if inside.sum() > 200 else (q, P); inner = np.array([-org[0], -org[0] + per[0], -org[1], -org[1] + per[1]])
    def table(b, dims, h):
        e = 2.5 * h / T; o = np.empty((*dims[::-1], 9), "f4"); known = np.empty(dims[::-1], "u1")
        N.L.fk_conform(len(ax[0]), len(ax[1]), int(closed[0]), int(closed[1]), N.ptr(A), N.ptr(D), N.ptr(b), N.ptr(dims.astype("i4")), C_(-e), C_(1 + e), N.ptr(inner), N.ptr(o), N.ptr(known)); o[known == 0] = 1
        return [(o[..., k] + (0 if closed[k] else org[k])) / per[k] for k in range(2)], o[..., 2], [o[..., 3 + k] * (1 / per[k] if k < 2 else 1) for k in range(3)], o[..., 6:], known
    return _fit(table, P, q / count, closed, count, solid, forward, tol, T, slanted)


def _fit(table, P, q, closed, count, solid, forward, tol, T, slanted, most=5e5, far=None):
    """Cell map from samples: table(box, dims, voxel) gives s and t (0..1), w (0..1), the lengths of their gradients, the cosines between those, and where they are known.
    The voxels are made smaller until the coordinates are right to within tol at the points P, whose coordinates are q."""
    from scipy.ndimage import map_coordinates, binary_dilation
    lo, hi = solid.lo, solid.hi; size = hi - lo; h = float(size.max()) / 28; err = None
    for step in range(5):
        h = max(h, float(np.prod(size + 4 * h) / most) ** (1 / 3)); dims = np.ceil(size / h).astype(int) + 4; mid = (lo + hi) / 2; b = np.array([mid - dims * h / 2, mid + dims * h / 2]); st, w, g, cosine, known = table(b, dims, h); ch = []
        for k in range(2): ch += [np.cos(PI2 * st[k]), np.sin(PI2 * st[k])] if closed[k] else [st[k]]
        big = 4 * float(size.max()); L = [np.minimum(1 / np.maximum(q, 1e-9), big) for q in g]; ch += [w, L[0], L[1], cosine[..., 0]] + ([L[2], cosine[..., 1], cosine[..., 2]] if slanted else []); V = np.stack(ch, -1).astype("f4"); V[known == 0] = 0; sure = binary_dilation(known > 0, iterations=1); V = np.ascontiguousarray(V); N.L.fk_fill(N.ptr(dims.astype("i4")), V.shape[3], N.ptr(V), N.ptr(known))
        # how far the coordinates are off at points where they are known
        x = ((P - b[0]) / h - .5).T[::-1]; g = [map_coordinates(V[..., c], x, order=1, mode="nearest") for c in range(V.shape[3])]; i = 0; off = []
        for k in range(2):
            if closed[k]: d = np.arctan2(g[i + 1], g[i]) / PI2 - q[:, k]; i += 2; d -= np.round(d)
            else: d = g[i] - q[:, k]; i += 1
            off.append(d)
        j = i + 1; off = np.sqrt((off[0] * g[j]) ** 2 + (off[1] * g[j + 1]) ** 2 + ((g[i] - q[:, 2]) * (g[j + 3] if slanted else T)) ** 2); err = float(np.quantile(off, .99))
        if err <= tol or np.prod(dims) > .8 * most: break
        h *= min(.8, max(.3, .9 * math.sqrt(tol / err)))
    if err > max(4 * tol, far or 0): warnings.warn(f"the cells follow the face only to within {err:.3g} (wanted {tol:.3g}); the face may be too intricate for one map", stacklevel=4)
    c = volume(V, b[0], b[1], "cell_map", bits=[16 if k < i + 1 else 11 for k in range(V.shape[3])], sure=sure); i = 0; uv = []; nu, nv, nw = count
    for k, m in enumerate((nu, nv)):
        if closed[k]: uv.append(atan2(c[i + 1], c[i]) * (m / PI2)); i += 2
        else: uv.append(c[i] * m); i += 1
    return CellMap(vector(*uv, c[i] * nw), vector(c[i + 1] / nu, c[i + 2] / nv, c[i + 4] / nw if slanted else lift(T / nw)), (c[i + 3], c[i + 5], c[i + 6]) if slanted else (c[i + 3], 0, 0), solid, count, (*closed, False), forward, err)


def C_(v): import ctypes; return ctypes.c_double(v)
