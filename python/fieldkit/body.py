"""Solids as fields: negative inside, positive outside. Every operation returns a new Body and only extends the graph; nothing is computed until
you evaluate, mesh, measure, preview or save. Any size, radius or thickness may be a number, a parameter or a whole field."""
import math, os, warnings
import numpy as np
from . import graph as G, native as N
from .graph import Value, Function, function, lift, const, op, pos, param, sqrt, maximum, minimum, norm, vector, where, atan2, sin, cos, clip, S, V, M
from .mesh import Mesh

INF = math.inf
LIMIT = 1e4   # unbounded bodies are searched for within +- this distance


def num(v): return isinstance(v, (int, float, np.number))
def _hint(v): return np.array([float(c) if num(c) else INF for c in v])


# --- blends, kept as named functions so that files stay readable
@function
def union_round(a, b, radius):
    """Union with a circular fillet of the given radius in the inside corner"""
    u, v = maximum(radius - a, 0), maximum(radius - b, 0); return maximum(radius, minimum(a, b)) - sqrt(u * u + v * v)
@function
def intersect_round(a, b, radius):
    """Intersection with the outside edge rounded to the given radius"""
    u, v = maximum(radius + a, 0), maximum(radius + b, 0); return minimum(-radius, maximum(a, b)) + sqrt(u * u + v * v)
@function
def union_chamfer(a, b, size): return minimum(minimum(a, b), (a + b - size) * math.sqrt(.5))
@function
def intersect_chamfer(a, b, size): return maximum(maximum(a, b), (a + b + size) * math.sqrt(.5))
@function
def union_smooth(a, b, width):
    """Soft union that adds material within `width` of the seam"""
    h = maximum(width - abs(a - b), 0) / width; return minimum(a, b) - h * h * width * .25
@function
def intersect_smooth(a, b, width): h = maximum(width - abs(a - b), 0) / width; return maximum(a, b) + h * h * width * .25


def _blend(kind, a, b, round, chamfer, smooth):
    r = [(n, v) for n, v in (("round", round), ("chamfer", chamfer), ("smooth", smooth)) if v is not None and not (num(v) and v == 0)]
    if len(r) > 1: raise ValueError("choose one of round, chamfer and smooth")
    if not r: return (minimum if kind == "union" else maximum)(a, b)
    return {"union_round": union_round, "union_chamfer": union_chamfer, "union_smooth": union_smooth, "intersect_round": intersect_round, "intersect_chamfer": intersect_chamfer, "intersect_smooth": intersect_smooth}[f"{kind}_{r[0][0]}"](a, b, lift(r[0][1]))


class Body:
    """A solid. `field` is its graph value; `lo` and `hi` a box known to contain it (infinite when unknown, which is fine)."""
    __array_ufunc__ = None
    def __init__(s, field, lo=None, hi=None, color=None, props=None, values=None, name=None):
        s.field = lift(field)
        if s.field.type != S: raise G.GraphError("the field of a body has to be a scalar")
        s.lo, s.hi = (np.full(3, -INF) if lo is None else np.asarray(lo, float)), (np.full(3, INF) if hi is None else np.asarray(hi, float)); s.color_, s.props, s.values, s.name = color, props or {}, values or {}, name; s._c = {}; s._apart = 1; s._cell = s._stored = None   # _cell: cells known to be fine enough; _stored: the mesh of the file, as long as nothing changes
    def _with(s, field=None, lo=None, hi=None, **k): b = Body(s.field if field is None else field, s.lo if lo is None else lo, s.hi if hi is None else hi, k.get("color", s.color_), k.get("props", s.props), k.get("values", s.values), k.get("name", s.name)); b._apart, b._cell = k.get("apart", s._apart), s._cell if field is None else None; return b
    def __repr__(s): return f"<Body {s.name or ''}{' ' + str(s.params) if s.params else ''}>".replace(" >", ">")
    def named(s, name): """Name of the object in the file."""; return s._with(name=name)

    # --- booleans
    def _join(s, o, field, lo, hi, first):
        o = body(o); c, n = s.color_, {k: v for k, v in (o.props | s.props).items()}
        if s.color_ is not None or o.color_ is not None: g = lift((.7, .75, .81)); c = s.color_ if first is None else first(s.field, o.field, g if s.color_ is None else s.color_, g if o.color_ is None else o.color_)
        for k in n:
            if first is not None and k in s.props and k in o.props: n[k] = first(s.field, o.field, s.props[k], o.props[k])
        return Body(field, lo, hi, c, n, o.values | s.values, s.name)
    def union(s, *others, round=None, chamfer=None, smooth=None):
        """s | b. round gives a true fillet of that radius along the seam, chamfer a bevel, smooth an organic blend."""
        for o in others: o = body(o); w, k = next(((v, k) for v, k in ((round, .293), (chamfer, .5), (smooth, .25)) if v is not None), (0, 0)); pad = w * k if num(w) else INF; s = s._join(o, _blend("union", s.field, o.field, round, chamfer, smooth), np.minimum(s.lo, o.lo) - pad, np.maximum(s.hi, o.hi) + pad, lambda a, b, x, y: where(a < b, x, y))
        return s
    def intersect(s, *others, round=None, chamfer=None, smooth=None):
        for o in others: o = body(o); s = s._join(o, _blend("intersect", s.field, o.field, round, chamfer, smooth), np.maximum(s.lo, o.lo), np.minimum(s.hi, o.hi), None)
        return s
    def subtract(s, *others, round=None, chamfer=None, smooth=None):
        for o in others: o = body(o); s = s._join(o, _blend("intersect", s.field, -o.field, round, chamfer, smooth), s.lo, s.hi, None)
        return s
    __or__, __add__, __and__, __sub__ = union, union, intersect, subtract
    def __ror__(s, o): return s if o is None or num(o) and o == 0 else body(o) | s
    __radd__ = __ror__   # sum([...]) works
    def __invert__(s): return s._with(-s.field, np.full(3, -INF), np.full(3, INF))
    def morph(s, other, t): """Blend from this body (t = 0) to another (t = 1); t may be a field."""; o = body(other); return s._join(o, G.mix(s.field, o.field, t), np.minimum(s.lo, o.lo), np.maximum(s.hi, o.hi), None)

    # --- offsets
    def offset(s, distance): """Grow (positive) or shrink by a distance, which may vary in space."""; d = distance if num(distance) else INF; return s._with(s.field - distance, s.lo - max(d, 0), s.hi + max(d, 0))
    def shell(s, thickness, side="in"):
        """Hollow wall of a thickness, which may vary in space, on the inside ("in"), outside ("out") or both ("center") of the surface."""
        d, t = s.field, thickness; g = 0 if side == "in" else (t / (2 if side == "center" else 1) if num(t) else INF)
        f = maximum(d, -d - t) if side == "in" else maximum(d - t, -d) if side == "out" else abs(d) - t * .5; return s._with(f, s.lo - g, s.hi + g)
    def normalized(s, step=1e-3):
        """Divide by the length of the gradient, so that values are distances near the surface again (after warps, twists or uneven scaling)."""
        g = norm(G.gradient(s.field, step)); return s._with(s.field / maximum(g, 1e-3))
    def redistance(s, h=None):
        """A copy whose field is the true distance to its surface, by meshing it now with cells of size h. Parameters are frozen."""
        m = s.mesh(h); from .source import Source
        r = Source(m.verts, m.tris, name=(s.name or "body") + "_mesh"); return s._with(r.field(), *r.box, values={})
    def round_edges(s, radius, h=None): """Round all outside edges to a radius: inset, true distance, offset. Meshes the body at size h."""; return s.offset(-radius).redistance(h).offset(radius)
    def fill_corners(s, radius, h=None): """Fill all inside corners with a radius. Meshes the body at size h."""; return s.offset(radius).redistance(h).offset(-radius)

    # --- placement and deformation
    def at(s, where_, lo=None, hi=None, scale=None):
        """The body read at another position: at(p - (5, 0, 0)) moves it by 5 in x. The general form of every transform below."""
        q = where_(pos) if callable(where_) and not isinstance(where_, Value) else vector(where_); f = lambda v: _call(v, q); r = f(s.field); return s._with(r if scale is None else r * scale, np.full(3, -INF) if lo is None else lo, np.full(3, INF) if hi is None else hi, color=None if s.color_ is None else f(s.color_), props={k: f(v) for k, v in s.props.items()})
    def move(s, x=0, y=0, z=0):
        """move(x, y, z) or move((x, y, z))"""
        t = (x, y, z) if num(x) or isinstance(x, Value) and x.type == S else tuple(lift(x)); t = [G._k(c) if isinstance(c, Value) and G._k(c) is not None else c for c in t]; h = _hint(t); return s.at(pos - vector(t if all(map(num, t)) else op("composevector", *t)), s.lo + np.where(np.isinf(h), -INF, h), s.hi + h)
    def rotate(s, angle, axis="z", about=(0, 0, 0)):
        """Turn by degrees around "x", "y", "z" or any direction, through the point `about`."""
        a = np.array({"x": (1, 0, 0), "y": (0, 1, 0), "z": (0, 0, 1)}.get(axis, axis) if isinstance(axis, str) else axis, float); a /= np.linalg.norm(a); c = np.asarray(about, float)
        if num(angle):
            t = math.radians(angle); K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]]); R = np.eye(3) + math.sin(t) * K + (1 - math.cos(t)) * K @ K; R = np.where(np.abs(R) < 1e-15, 0, R); T = np.eye(4); T[:3, :3] = R.T; T[:3, 3] = c - R.T @ c
            if np.isfinite(s.lo).all() and np.isfinite(s.hi).all(): m, e = (s.lo + s.hi) / 2, (s.hi - s.lo) / 2; m = R @ (m - c) + c; e = np.abs(R) @ e; lo, hi = m - e, m + e
            else: keep = np.abs(a) > .999999; lo, hi = np.where(keep, s.lo, -INF), np.where(keep, s.hi, INF)
            return s.at(op("matvecmultiplication", T.tolist(), pos), lo, hi)
        t = -angle * (math.pi / 180); k, p = lift(a.tolist()), pos - c.tolist(); ct = cos(t); q = p * ct + G.cross(k, p) * sin(t) + k * (G.dot(k, p) * (1 - ct)); return s.at(q + c.tolist())
    def scale(s, factor):
        """One factor, or (x, y, z). Uneven scaling leaves the field smaller than the distance; use .normalized() before an offset or shell."""
        if num(factor) or isinstance(factor, Value) and factor.type == S: h = float(factor) if num(factor) else INF; return s.at(pos / factor, s.lo * h if num(factor) else None, s.hi * h if num(factor) else None, factor)
        f = np.asarray(factor, float); return s.at(pos / lift(f.tolist()), s.lo * f, s.hi * f, float(f.min()))
    def mirror(s, axis="x", at=0., both=False):
        """Reflect in the plane axis = at; both=True keeps the original side and mirrors it onto the other."""
        i = "xyz".index(axis); p = list(pos); p[i] = at * 2 - p[i] if not both else abs(p[i] - at) + at; lo, hi = s.lo.copy(), s.hi.copy(); lo[i], hi[i] = 2 * at - s.hi[i], 2 * at - s.lo[i]
        if both: lo[i], hi[i] = 2 * at - s.hi[i], s.hi[i]
        return s.at(op("composevector", *p), lo, hi)
    def twist(s, degrees_per_unit):
        """Turn the cross-section around z as z grows."""
        t = pos.z * degrees_per_unit * (-math.pi / 180); c, n = cos(t), sin(t); r = np.hypot(*np.maximum(np.abs(s.lo), np.abs(s.hi))[:2]); return s.at(vector(pos.x * c - pos.y * n, pos.x * n + pos.y * c, pos.z), (-r, -r, s.lo[2]), (r, r, s.hi[2]))
    def bend(s, radius):
        """Bend a body lying along x upwards, around an axis parallel to y at height `radius`. Lengths at z = 0 are kept."""
        u = radius - pos.z; r = np.max(np.abs(radius - np.array([s.lo[2], s.hi[2]]))) if num(radius) else INF; return s.at(vector(atan2(pos.x, u) * radius, pos.y, radius - sqrt(pos.x * pos.x + u * u)), (-r, s.lo[1], (radius if num(radius) else 0) - r), (r, s.hi[1], (radius if num(radius) else 0) + r))
    def warp(s, displacement, reach=INF): """Shift every point of the surface by a vector field; reach is the longest shift, if known."""; return s.at(pos - vector(displacement), s.lo - reach, s.hi + reach)

    # --- flat profiles: a body that does not depend on z
    def extrude(s, height, center=True):
        """Give a flat profile a height along z."""
        z = pos.z if center else pos.z - lift(height) * .5; d, w = s.field, abs(z) - lift(height) * .5; u, v = maximum(d, 0), maximum(w, 0); h = height if num(height) else INF; return s._with(minimum(maximum(d, w), 0) + sqrt(u * u + v * v), [*s.lo[:2], -h / 2 if center else 0.], [*s.hi[:2], h / 2 if center else h])
    def revolve(s, offset=0.):
        """Turn a flat profile around the z axis: its x becomes the radius, its y the height."""
        r = max(abs(s.lo[0] + offset), abs(s.hi[0] + offset)) if num(offset) else INF; return s.at(vector(norm(pos[:2]) - offset, pos.z, 0), (-r, -r, s.lo[1]), (r, r, s.hi[1]))

    # --- patterns
    def pattern(s, count, step):
        """Copies along x, y, z: pattern((4, 3, 1), (20, 20, 0)), or pattern(5, (10, 0, 5)) along one direction. Large counts cost no more than small ones."""
        if num(count):
            st = np.asarray(step, float); st = np.array([st, 0, 0]) if st.ndim == 0 else st; lo, hi = np.minimum(s.lo, s.lo + st * (count - 1)), np.maximum(s.hi, s.hi + st * (count - 1)); L = float(np.linalg.norm(st)); u = G.dot(pos, lift((st / L ** 2).tolist())) - float(_mid(s) @ st) / L ** 2; k = clip(G.round_(u), 0, count - 1)
            if count <= 4: return Body.union(*[s.move(*(st * i)) for i in range(int(count))])
            o = clip(k + G.sign(u - k), 0, count - 1); v = lift(st.tolist()); return s.at(pos - v * k, lo, hi).union(s.at(pos - v * o, lo, hi))
        r = s
        for i, (n, d) in enumerate(zip(count, step)):
            if n > 1: r = r.pattern(int(n), np.eye(3)[i] * d)
        return r
    def polar(s, count, axis="z", angle=360.):
        """Copies around an axis through the origin; angle is the full turn they are spread over."""
        if count <= 4 or angle != 360: return Body.union(*[s.rotate(angle / count * i, axis) for i in range(int(count))])
        i = "xyz".index(axis); p = list(pos); a, b = p[(i + 1) % 3], p[(i + 2) % 3]; w = 2 * math.pi / count; m = _mid(s); m0 = math.atan2(m[(i + 2) % 3], m[(i + 1) % 3]); t = (atan2(b, a) - m0) / w; k = G.round_(t); r = []
        for q in (k, k + G.sign(t - k)):
            c, n = cos(q * w), sin(q * w); v = [None] * 3; v[i] = p[i]; v[(i + 1) % 3] = a * c + b * n; v[(i + 2) % 3] = b * c - a * n; e = np.hypot(*np.maximum(np.abs(s.lo), np.abs(s.hi))[[(i + 1) % 3, (i + 2) % 3]]); lo, hi = np.full(3, -e), np.full(3, e); lo[i], hi[i] = s.lo[i], s.hi[i]; r.append(s.at(op("composevector", *v), lo, hi))
        return r[0] | r[1]

    # --- properties stored with the part
    def color(s, rgb): """A colour (linear RGB, 0..1) or a vector field of them."""; return s._with(color=vector(rgb))
    def attribute(s, name, value): """Attach any scalar or vector field, such as stiffness or temperature, under a name."""; return s._with(props=s.props | {name: lift(value)})
    def bounded(s, lo, hi): """State a box that contains the body. Needed only when it cannot be found automatically."""; return s._with(lo=np.maximum(s.lo, lo), hi=np.minimum(s.hi, hi))

    # --- parameters
    @property
    def params(s): return {k: G.param_info(n) | ({"value": s.values[k]} if k in s.values else {}) for k, n in G.params(s._outs()).items()}
    def set(s, **values):
        """The same design with other parameter values: part.set(wall=1.2)"""
        bad = set(values) - set(s.params)
        if bad: raise KeyError(f"no parameter {sorted(bad)}; this body has {sorted(s.params)}")
        b = s._with(values=s.values | {k: float(v) for k, v in values.items()}, lo=np.full(3, -INF) if s.lo is not None and s.params else None, hi=np.full(3, INF) if s.params else None); b._c = {k: v for k, v in s._c.items() if k[0] == "tape"}; return b
    def _outs(s): return [s.field] + ([s.color_] if s.color_ is not None else []) + list(s.props.values())

    # --- evaluation
    def tape(s, engine=None, extra=()):
        """The compiled field (native.Tape); its outputs are the distance and, if set, the colour."""
        from .file import Builder
        k = ("tape", engine or ENGINE, tuple(id(e) for e in extra))
        if k not in s._c:
            outs = {"distance": s.field} | {f"extra{i}": e for i, e in enumerate(extra)}
            if not extra and s.color_ is not None: outs["color"] = s.color_
            s._c[k] = (Builder({}).tape(outs, engine or ENGINE), extra)
        t = s._c[k][0]
        for p in t.info["params"]:
            v = s.values.get(p["name"], p.setdefault("default", p["value"]))
            if v != p["value"]: t.set(p["name"], v)
        return t
    def __call__(s, points, engine=None):
        """Signed distances at an (n, 3) array of points."""
        p = np.asarray(points, float); return s.tape(engine)(p.reshape(-1, 3))[:, 0].reshape(p.shape[:-1])
    distance = __call__
    def normals(s, points, step=None, engine=None):
        """Unit gradients of the field at points."""
        p = np.asarray(points, float).reshape(-1, 3); h = step or max(1e-4, 1e-4 * float(np.ptp(p, axis=0).max() if len(p) > 1 else 1)); q = np.concatenate([p + e * h for e in np.eye(3)] + [p - e * h for e in np.eye(3)]); d = s.tape(engine)(q)[:, 0].reshape(2, 3, -1).astype(float); g = (d[0] - d[1]).T; return g / np.maximum(np.linalg.norm(g, axis=1, keepdims=True), 1e-30)
    def box(s, engine=None, tol=None):
        """A box around the body from interval arithmetic: never too small, usually a little too large. tol: how closely each side is searched."""
        k = ("box", engine or ENGINE)
        if k in s._c: return s._c[k]
        t = s.tape(engine); lo, hi = np.maximum(s.lo, -LIMIT), np.minimum(s.hi, LIMIT); b = np.array([lo, hi])
        if (b[0] >= b[1]).any(): raise ValueError("the body is empty")
        for _ in range(8):
            n = t.bounds(*b, tol and max(tol, float((b[1] - b[0]).max()) / 4096))
            if n is None: raise ValueError("the body is empty")
            n = n.astype(float); done = (n[1] - n[0]).max() > .5 * (b[1] - b[0]).max(); b = n
            if done: break
        if (b[0] <= -LIMIT * .999).any() or (b[1] >= LIMIT * .999).any(): raise ValueError("the body has no end that can be found; intersect it with another body, or give a box with .bounded(lo, hi)")
        if tol is None: s._c[k] = b
        return b
    def extent(s, engine=None):
        """The box of the actual surface, from a coarse mesh, padded by one of its cells."""
        k = ("extent", engine or ENGINE)
        if k not in s._c:
            b = s.box(engine) if s._stored is None else np.array([s._stored.verts.min(0) - s._stored.h, s._stored.verts.max(0) + s._stored.h], float)
            for _ in range(3 if s._stored is None else 0):
                h = float((b[1] - b[0]).max()) / 64; v, _t = s.tape(engine).surface(b[0], b[1], h, False)
                if not len(v): break
                n = np.array([np.maximum(v.min(0) - h, b[0]), np.minimum(v.max(0) + h, b[1])]); done = (n[1] - n[0]).max() > .6 * (b[1] - b[0]).max(); b = n
                if done: break
            s._c[k] = b
        return s._c[k]
    def mesh(s, h=None, sharp=True, engine=None):
        """Closed triangle mesh with cells of size h (default: 1/200 of the longest side). Edges and corners stay sharp."""
        h = float(h or (lambda e: (e[1] - e[0]).max())(s.extent(engine)) / 200); k = ("mesh", h, sharp, engine or ENGINE)
        if k not in s._c:
            s._c = {q: w for q, w in s._c.items() if q[0] != "mesh"}; b = s.box(engine, h); v, t = s.tape(engine).surface(b[0], b[1], h, sharp)   # the last mesh goes first, so that there is never more than one here
            if not len(t): raise ValueError(f"nothing was found with cells of {h:g}; the body is empty or thinner than that")
            s._c[k] = Mesh(v, t, h)
        return s._c[k]
    def fea_mesh(s, h=None, quadratic=False, **k):
        """Tetrahedra through the whole body for other finite element programs, with elements of size h in mm; write them with .save("part.inp"), .msh, .vol, .bdf or .vtu. See fieldkit.fea_mesh."""
        from .tets import fea_mesh; return fea_mesh(s, h, quadratic, **k)
    def _settled(s, h=None, engine=None, most=4e6, meant=None):
        """Mesh whose number of separate pieces no longer changes with smaller cells, that number, and whether this was reached. Starts with the cells that were fine enough when the file was written, if it says so."""
        from .file import _coarse
        from .native import FieldkitError
        meant = int(meant or s._apart); m = s.mesh(h or s._cell or _coarse(s, engine), engine=engine); n, c = m._state(); good = lambda: n == meant and c <= CRUMBS; settled = good()
        while not settled and 2 * len(m.tris) < most:
            try: f = s.mesh(.7 * m.h, engine=engine)
            except FieldkitError: break   # too large for this machine
            k, d = f._state()
            if abs(k - n) <= .02 * n and abs(d - c) <= .02 * c + CRUMBS and abs(f._volume() / m._volume() - 1) < .05: settled = True   # torn walls can have the same number of pieces by chance, but not the same volume
            else: m, n, c = f, k, d; settled = good()
        return m, n, settled
    def print_mesh(s, h=None, engine=None, most=4e6, pieces=None):
        """The mesh for slicers and other programs that need triangles. Where walls are too thin for cells of size h, a mesh falls apart: then smaller cells are used until the number of separate pieces stays the same, and triangles are merged where the surface is flat (within a tenth of a cell).
        A warning tells about loose pieces. pieces: how many there should be, see apart()."""
        m, _, settled = s._settled(h, engine, most, pieces); s._notice(m, settled, pieces)
        if len(m.tris) > 4e5 and not (h and m.h > .99 * h): s._c = {q: w for q, w in s._c.items() if q[0] != "mesh"}; m = m.simplify(m.h / 10)
        return m
    def _notice(s, m, settled=True, pieces=None, fixed=False):
        from .connect import notice
        meant = int(pieces or s._apart); n, crumbs = m._state(); crumbs = crumbs if crumbs > CRUMBS else 0
        if n == meant and settled and not crumbs: return
        warnings.warn(notice(m.shells()[0], m.h, settled, meant, s.name, fixed, crumbs), skip_file_prefixes=(os.path.dirname(__file__),))
    def _file_mesh(s, h=None, engine=None, pieces=None):
        if not h and s._stored is not None: s._notice(s._stored, True, pieces); return s._stored   # nothing has changed since the file was read
        if not h: return s.print_mesh(engine=engine, pieces=pieces)
        m = s.mesh(h, engine=engine); s._notice(m, True, pieces, fixed=True); return m
    def apart(s, pieces):
        """Announces that this body is meant to be so many separate pieces, for example several parts on one plate. Files keep the number. Saving warns when it is different."""
        if int(pieces) < 1: raise ValueError("a body has at least one piece")
        return s._with(apart=int(pieces))
    def connections(s, least=None, h=None, engine=None):
        """Does the body hang together? Print the result, or read .whole, .pieces, .parts, .necks and .thin (see fieldkit.connect.Connections).

        least   a width in mm, such as the thinnest wall that your printer makes: also finds what would come off without all thinner material, and where the necks are that hold it
        h       cell size to start with; smaller cells are used until the number of pieces stays the same"""
        from .connect import connections
        return connections(s, least, h, engine)
    def connected(s, h=None, engine=None, keep=None):
        """The largest piece alone, or the `keep` largest (default: as many as announced with apart()): drops pieces that touch it nowhere and would fall off, such as scraps where a lattice is cut. They are found with cells of size h, for the present values of parameters."""
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        from . import native as N
        from .samples import grid
        from .source import volume
        m = s.mesh(h, sharp=False, engine=engine); v, t = m.verts, m.tris.astype(np.int64); n, k = connected_components(coo_matrix((np.ones(2 * len(t), "i1"), (t[:, :2].T.ravel(), t[:, 1:].T.ravel())), (len(v), len(v))), directed=False); of = k[t[:, 0]]; f = v[t].astype(float); size = np.bincount(of, np.einsum("ij,ij->i", f[:, 0], np.cross(f[:, 1], f[:, 2])), n) / 6   # hollows have negative volumes and stay
        main = np.isin(np.arange(n), np.argsort(-size)[:keep or s._apart]); loose = (size > 0) & ~main & (np.bincount(of, minlength=n) > 0)
        if not loose.any(): return s if not keep or keep == s._apart else s.apart(keep)
        cut = loose[of]; p = v[np.unique(t[cut])]; pad = 3 * m.h; lo, hi = p.min(0) - pad, p.max(0) + pad; q = grid(lo, hi, max(m.h, float(np.prod(hi - lo) / 8e6) ** (1 / 3))); d = [N.Source.mesh(v, t[c])(q.reshape(-1, 3)).reshape(q.shape[:3]) for c in (cut, main[of])]
        x = np.clip((d[0] - d[1]) / 2, -4 * m.h, 4 * m.h); e = np.ones(x.shape, bool); e[1:-1, 1:-1, 1:-1] = False; x[e] = np.maximum(x[e], .5 * m.h); r = s - Body(volume(x[..., None], lo, hi, "loose", bits=[10])[0], lo, hi); r._apart = keep or s._apart; r.dropped = int(loose.sum()), float(size[loose].sum()); return r
    def measure(s, h=None, engine=None):
        """Volume, area, centroid, inertia and box, with an error estimate from a second mesh of twice the cell size. Without h, cells get smaller until the volume
        changes by less than 1 %, at most three times: thin walls get lost in coarse ones."""
        m = s.mesh(h, engine=engine); a = m.measure(); b = s._with(); b._c = {k: v for k, v in s._c.items() if k[0] in ("tape", "box")}
        try: c = b.mesh(2 * a["h"], engine=engine).measure()
        except ValueError: c = {"volume": INF, "area": INF}
        for _ in range(3):
            if h is not None or abs(a["volume"] - c["volume"]) <= .01 * abs(a["volume"]) or len(m.tris) > 5e6: break
            try: m = b.mesh(a["h"] / 2, engine=engine)
            except N.FieldkitError: break   # not enough memory for more; the error says how good this one is
            a, c = m.measure(), a
        a["error"] = {k: abs(a[k] - c[k]) for k in ("volume", "area")}; return a
    def _through(s, m, samples, engine=None):
        """Points of the surface near a mesh, and how thick the wall is behind them"""
        r = np.random.default_rng(0); f = m.verts[m.tris].astype(float); n = np.cross(f[:, 1] - f[:, 0], f[:, 2] - f[:, 0]); a = np.linalg.norm(n, axis=1); i = r.choice(len(a), samples, p=a / a.sum()); u = r.dirichlet((1, 1, 1), samples); p = (f[i] * u[..., None]).sum(1); d = -(n[i] / a[i][:, None]); T = s.tape(engine); at = lambda q: T(q)[:, 0].astype(float)
        for _ in range(6): p += d * np.clip(at(p), -.5 * m.h, .5 * m.h)[:, None]   # from the mesh onto the surface itself
        first = .01 * m.h; good = (np.abs(at(p)) < .2 * first) & (at(p + d * first) < 0)
        if not good.any(): raise ValueError("no wall was found with these cells; try a smaller h")
        p, d = p[good], d[good]; last = np.full(len(p), first); t = last.copy(); live = np.arange(len(p))
        for _ in range(4000):
            if not len(live): break
            v = at(p[live] + d[live] * t[live][:, None]); live, v = live[v <= 0], v[v <= 0]; last[live] = t[live]; t[live] += np.maximum(-v * .9, .02 * m.h)
        lo, hi = last.copy(), t.copy()
        for _ in range(20): c = (lo + hi) / 2; inside = at(p + d * c[:, None]) <= 0; lo, hi = np.where(inside, c, lo), np.where(inside, hi, c)
        q, e = p + d * hi[:, None], .05 * m.h; g = np.stack([at(q + e * a) - at(q - e * a) for a in np.eye(3)], 1); k = (g * d).sum(1) > .72 * np.linalg.norm(g, axis=1)   # next to a sharp edge the other face is close, but that is no wall
        if k.any(): p, hi = p[k], hi[k]
        return p, hi
    def thickness(s, samples=20000, h=None, engine=None):
        """Wall thickness through surface points, straight along the inward normal to a face within 45 degrees of parallel: smallest, 1 % and median values and where the smallest is. h: cell size of the mesh the points lie on (default: fine enough to show thin walls whole)"""
        p, hi = s._through(s._settled(h, engine, 3e6)[0], samples, engine)
        k = int(np.argmin(hi)); return {"min": float(hi[k]), "p1": float(np.quantile(hi, .01)), "median": float(np.median(hi)), "at": p[k].tolist()}
    def clearance(s, other, engine=None):
        """Smallest gap to another body; negative when they overlap."""
        o = body(other); return float(min(o(s.mesh(engine=engine).verts, engine).min(), s(o.mesh(engine=engine).verts, engine).min()))
    def preview(s, path=None, views=("iso", "front", "top", "right"), size=480, h=None, cut=None, field=None, range=None, engine=None):
        """PNG of one or more views. cut="x", ("y", 3.0) removes the half towards the viewer; field colours the surface by a value."""
        from .preview import sheet
        im = sheet(s, views, size, h, cut, field, range, engine)
        if path: im.save(path)
        return im
    def section(s, axis="z", at=None, size=640, path=None, engine=None):
        """Slice: {"area", "image"}. The image shows the solid in dark blue and distance as contour bands."""
        from .preview import section
        return section(s, axis, at, size, path, engine)
    def slices(s, layer=.05, h=None, tolerance=None, engine=None):
        """Contours of every layer for a machine (see fieldkit.slices): .save("part.cli"), .3mf, .svg or PNG masks. h: spacing of the samples that find the contours, at most half the thinnest wall
        (default: 1/500 of the longest side, but no more than 0.2 mm); tolerance: how far the thinned contours may be off (default: 0.005 mm, or h / 25 if that is more)."""
        from .slices import Slices
        e = s.extent(engine); h = float(h or min(.2, (e[1] - e[0]).max() / 500)); return Slices(s, layer, h, tolerance or max(.005, h / 25), engine)
    def wgsl(s, name="field"): """The field as a WGSL function for WebGPU."""; return s.tape().wgsl(name)
    def torch(s): """The field as a differentiable torch.nn.Module whose parameters are the parameters of the design."""; return G.to_torch(s)
    def python(s): """The graph as editable Python source."""; return G.to_python(Function(s.name or "part", [("pos", V, None)], {"result": s.field}))
    def save(s, path, **k):
        """Write .3mf (see fieldkit.save), .stl or .step (a solid with flat faces, for CAD programs). h: cell size of the mesh, by default small enough for the thinnest walls; simplify: tolerance in mm for fewer triangles (STEP: h/10 unless given); pieces: how many separate pieces the body is meant to have, otherwise a warning tells about loose ones"""
        from .file import save
        if str(path).lower().endswith((".step", ".stp")): m = s._file_mesh(k.get("h"), k.get("engine"), k.get("pieces")); return m.simplify(k.get("simplify") or m.h / 10).save(path, s.name or None)
        if str(path).lower().endswith(".stl"): m = s._file_mesh(k.get("h"), k.get("engine"), k.get("pieces")); return (m.simplify(k["simplify"]) if k.get("simplify") else m).save(path)
        return save(path, s, **k)


ENGINE = "mesh"
CRUMBS = 20   # so many specks smaller than a cell are no sign of torn walls
def set_engine(name):
    """Default for imported STEP parts: "mesh" (as stored in the file), "bricks" (fastest once cached) or "exact"."""
    global ENGINE; assert name in ("mesh", "bricks", "exact"); ENGINE = name


def _mid(s): m = (s.lo + s.hi) / 2; return np.where(np.isfinite(m), m, 0.)


def _call(v, q):
    """v at position q: small graphs are copied, larger ones become a function that is called."""
    if v.node.op == "input" or len(G.order([v])) <= 16: return G.at(v, q)
    if v.node.wrap is None: v.node.wrap = {}
    if v.out not in v.node.wrap: v.node.wrap[v.out] = Function(v.node.name or (v.node.attrs["fn"].name if "fn" in v.node.attrs else "body"), [("pos", V, None)], {"result": v})
    return v.node.wrap[v.out](q)


def body(v, lo=None, hi=None, name=None):
    """A Body from a graph value, a fieldkit function of pos, or a build123d object."""
    if isinstance(v, Body): return v
    if isinstance(v, Function): v = v(pos)
    if isinstance(v, Value): return Body(v, lo, hi, name=name)
    if callable(v) and not hasattr(v, "wrapped"): return Body(function(v)(pos), lo, hi, name=name or getattr(v, "__name__", None))
    from .cad import cad
    return cad(v)
