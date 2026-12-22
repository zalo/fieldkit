"""Lattices and fields that drive them. Cell size, thickness and radius may be numbers, parameters or fields.

Lattices fill all of space; intersect them with a body:   part = shell | (fk.gyroid(8, 0.8) & part)"""
import functools, math
from itertools import permutations
import numpy as np
from . import graph as G
from .graph import function, lift, op, pos, sqrt, maximum, minimum, norm, vector, where, clip, atan2, sin, cos, Vec3, Value, Function, const
from .body import Body, INF, num, body
from .conform import CellMap

PI2 = 2 * math.pi


# --- triply periodic minimal surfaces: value of the usual approximation for a position in radians
def _s2(p): return sin(p * 2), cos(p * 2)
def _gyroid(s, c, p): return s.x * c.y + s.y * c.z + s.z * c.x
def _schwarz(s, c, p): return c.x + c.y + c.z
def _diamond(s, c, p): return s.x * s.y * s.z + s.x * c.y * c.z + c.x * s.y * c.z + c.x * c.y * s.z
def _iwp(s, c, p): _, d = _s2(p); return (c.x * c.y + c.y * c.z + c.z * c.x) * 2 - (d.x + d.y + d.z)
def _neovius(s, c, p): return (c.x + c.y + c.z) * 3 + c.x * c.y * c.z * 4
def _frd(s, c, p): _, d = _s2(p); return c.x * c.y * c.z * 4 - (d.x * d.y + d.y * d.z + d.z * d.x)
def _lidinoid(s, c, p): t, d = _s2(p); return (t.x * c.y * s.z + t.y * c.z * s.x + t.z * c.x * s.y - d.x * d.y - d.y * d.z - d.z * d.x) * .5 + .15
def _split_p(s, c, p): t, d = _s2(p); return (t.x * s.z * c.y + t.y * s.x * c.z + t.z * s.y * c.x) * 1.1 - (d.x * d.y + d.y * d.z + d.z * d.x) * .2 - (d.x + d.y + d.z) * .4
TPMS = {"gyroid": _gyroid, "schwarz": _schwarz, "diamond": _diamond, "iwp": _iwp, "neovius": _neovius, "frd": _frd, "lidinoid": _lidinoid, "split_p": _split_p}
_FN = {}


# The distance to such a surface is close to atan(a x) / a cells, with x = value / (2 pi x length of the gradient): exact for a plain wave, and within 1 % (gyroid) to 6 % up to
# an eighth of a cell away. a, and the shortest gradient that is believed, were fitted to true distances; the last four surfaces have thin spots where it is worse.
FIT = {"gyroid": (6.75, .05), "schwarz": (3.25, 1.), "diamond": (8., .7), "iwp": (8.75, .05), "neovius": (8.75, 1.), "frd": (11.75, 1.), "lidinoid": (12.25, .5), "split_p": (11.25, .7)}


def _tpms_fn(kind):
    """Named function giving the value, its gradient, and the distance to the surface in cells."""
    if kind not in _FN:
        if kind not in TPMS: raise ValueError(f"unknown surface {kind!r}; choose from {', '.join(TPMS)}")
        v = TPMS[kind](sin(pos), cos(pos), pos); g = G.gradient(v); a, low = FIT[kind]; _FN[kind] = Function(kind, [("pos", G.V, None)], {"value": v, "gradient": g, "distance": G.atan(v / maximum(norm(g), low) * (a / PI2)) * (1 / a)}, f"{kind} surface for a position in radians")
    return _FN[kind]


def _space(space): return pos if space is None else space(pos) if callable(space) and not isinstance(space, Value) else vector(space)


def tpms(kind, cell=10., thickness=None, density=None, solid=None, space=None):
    """A periodic minimal surface: gyroid, schwarz, diamond, iwp, neovius, frd, lidinoid or split_p.

    cell       size of the repeating cell: a number, (x, y, z), a field for grading, or a cell map that follows CAD faces (cells_on, cells_between)
    thickness  wall thickness (number or field)
    density    instead of thickness: the filled fraction, 0..1; a number, or a field such as fk.zones(...)
    solid      instead of a wall: fill one side of the surface, moved outwards by this distance (0 gives two equal halves)
    space      a mapping of positions such as fk.cylindrical(24, 10)"""
    if sum(v is not None for v in (thickness, density, solid)) > 1: raise ValueError("choose one of thickness, density and solid")
    if isinstance(cell, CellMap):
        if space is not None: raise ValueError("a cell map already says where the cells are; leave out space")
        r = _tpms_fn(kind)(cell.uvw * PI2); L = cell.size; g, low = r["gradient"], FIT[kind][1]; d = (r["distance"] * (maximum(norm(g), low) / maximum(cell.slope(g), norm(lift((1., 1., 1.)) / L) * (low * 3 ** -.5)))).named(kind)
        if solid is not None: return cell.clip(Body(d - solid, name=kind))
        if density is not None: thickness = _thickness(kind, density) * G.power(L.x * L.y * L.z, 1 / 3)
        return cell.clip(Body(abs(d) - lift(1. if thickness is None else thickness) * .5, name=kind))
    q = _space(space); cv = isinstance(cell, (tuple, list)); r = _tpms_fn(kind)(q * (PI2 / lift(cell)) if not cv else q * lift([PI2 / float(c) for c in cell])); g, low = r["gradient"], FIT[kind][1]
    if num(cell) and space is None: d = r["distance"] * cell
    else:   # cells that are stretched differently in each direction: the size of a cell along the gradient
        if cv and space is None: k = maximum(norm(g * lift([1 / float(c) for c in cell])), low / max(cell))
        else: J = [G.gradient(c) for c in (q / lift(cell) if not cv else q * lift([1 / float(c) for c in cell]))]; k = maximum(norm(J[0] * g.x + J[1] * g.y + J[2] * g.z), norm(J[0]) * low)
        d = r["distance"] * (maximum(norm(g), low) / k)
    d = d.named(kind)
    if solid is not None: return Body(d - solid, name=kind)
    if density is not None: thickness = _thickness(kind, density) * (lift(cell) if not cv else float(np.prod(cell)) ** (1 / 3))
    return Body(abs(d) - lift(1. if thickness is None else thickness) * .5, name=kind)


@functools.cache
def _filled(kind): g = (np.arange(64) + .37) / 64; p = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3); return np.sort(np.abs(G.run(np, [_tpms_fn(kind).outputs["distance"]], {"pos": p * PI2})[0]))
@functools.cache
def _fit(kind): d = np.linspace(.03, .95, 60); t = 2 * np.quantile(_filled(kind), d); return tuple(np.linalg.lstsq(np.stack([d ** i for i in range(1, 7)], 1) / t[:, None], np.ones(60), rcond=None)[0])
def _thickness(kind, density):
    """Wall thickness, for a cell of size 1, that fills a fraction of space."""
    if isinstance(density, Value) and G._k(density) is None:   # a field or a parameter: a polynomial, within 4 %
        d, r = clip(density, .02, .95), lift(0.)
        for c in _fit(kind)[::-1]: r = (r + c) * d
        return r
    if not 0 < float(density) < 1: raise ValueError("density is a fraction between 0 and 1")
    return 2 * float(np.quantile(_filled(kind), float(density)))


def gyroid(cell=10., thickness=None, **k): """Gyroid wall; see tpms for the options."""; return tpms("gyroid", cell, thickness, **k)
def schwarz(cell=10., thickness=None, **k): """Schwarz P wall; see tpms."""; return tpms("schwarz", cell, thickness, **k)
def diamond(cell=10., thickness=None, **k): """Schwarz D wall; see tpms."""; return tpms("diamond", cell, thickness, **k)


# --- strut lattices. Cells with mirror planes are folded into one eighth, or into one 48th when the cell is a cube, so they stay cheap.
_h, _q, _c = .5, .25, 1 - .5 ** .5   # _c: where an edge of the cube is cut so that eight equal sides are left
FOLDED = {"cubic": [((0, 0, 0), (_h, 0, 0))], "bcc": [((0, 0, 0), (_h, _h, _h))], "fcc": [((0, 0, 0), (_h, _h, 0))], "octet": [((0, 0, 0), (_h, _h, 0)), ((_h, _h, 0), (_h, 0, _h))], "octahedron": [((_h, _h, 0), (_h, 0, _h))],
          "kelvin": [((_h, _q, 0), (_q, _h, 0)), ((_h, _q, 0), (_h, 0, _q))], "rhombic": [((_q, _q, _q), (_h, 0, 0)), ((_q, _q, _q), (_h, _h, _h))], "bcc_cubic": [((0, 0, 0), (_h, _h, _h)), ((0, 0, 0), (_h, 0, 0))], "fcc_bcc": [((0, 0, 0), (_h, _h, 0)), ((0, 0, 0), (_h, _h, _h))],
          "fluorite": [((0, 0, 0), (_q, _q, _q)), ((_h, _h, 0), (_q, _q, _q))], "truncated_cubic": [((_c, 0, 0), (_h, 0, 0)), ((_c, 0, 0), (0, _c, 0))], "cubic_double": [((0, 0, 0), (_h, 0, 0)), ((_h, _h, _h), (_h, _h, 0))], "isotruss": [((0, 0, 0), (_h, _h, _h)), ((0, 0, 0), (_h, 0, 0)), ((_h, _h, _h), (_h, _h, 0))]}
# mirror planes, but only the three turns about the diagonal: edges between the cells of the points (0,0,0), (1/2,1/2,1/2), (1/4,0,1/2) ... (A15), as a foam with flat walls has them
FOLDED["weaire_phelan"] = [((0, 0, .3125), (0, .15625, .3125)), ((0, .15625, .3125), (0, _q, _h)), ((0, .15625, .3125), (5 / 24,) * 3), ((0, _q, _h), (.1875, .34375, _h)), ((.1875, .34375, _h), (.1875, _h, _h)), ((.1875, .34375, _h), (7 / 24,) * 3), ((5 / 24,) * 3, (7 / 24,) * 3)]
def _turns(kind): return [(0, 1, 2), (1, 2, 0), (2, 0, 1)] if kind == "weaire_phelan" else list(permutations(range(3)))
OPEN = {"diamond": ([(0, 0, 0), (.5, .5, 0), (.5, 0, .5), (0, .5, .5), (.25, .25, .25), (.75, .75, .25), (.75, .25, .75), (.25, .75, .75)], [(4, 0), (4, 1), (4, 2), (4, 3), (5, 1), (6, 2), (7, 3), (5, (1, 1, 0)), (6, (1, 0, 1)), (7, (0, 1, 1)), (5, (1, .5, .5)), (5, (.5, 1, .5)), (6, (1, .5, .5)), (6, (.5, .5, 1)), (7, (.5, 1, .5)), (7, (.5, .5, 1))])}
def _reentrant(top=.85):
    """Columns at the corners and in the middle of the cell, others half a cell higher at the middles of its sides, and struts from the ends of the first back to the ends of the second."""
    A, B = [(0., 0.), (1., 0.), (0., 1.), (1., 1.), (.5, .5)], [(.5, 0.), (0., .5), (1., .5), (.5, 1.)]; low = round(1.5 - top, 9)
    return [], [((*a, 1 - top), (*a, top)) for a in A] + [((*b, z), (*b, e)) for b in B for z, e in ((0., 1 - low), (low, 1.))] + [((*a, z), (*b, e)) for a in A for b in B if abs(a[0] - b[0]) + abs(a[1] - b[1]) < .6 for z, e in ((top, low), (1 - top, 1 - low))]
OPEN["reentrant"] = _reentrant()


def _segments(q, segs):
    d = None
    for a, b in segs: a, b = np.asarray(a, float), np.asarray(b, float); e = b - a; v = q - lift(a.tolist()) if a.any() else q; t = clip(G.dot(v, lift((e / (e @ e)).tolist())), 0, 1); w = v - lift(e.tolist()) * t; f = G.dot(w, w); d = f if d is None else minimum(d, f)
    return sqrt(d)


def strut_lattice(kind="bcc", cell=10., radius=.5, node=None, space=None):
    """Round struts along the edges of a repeating cell.

    kind    cubic, bcc, fcc, octet, octahedron, kelvin, rhombic, bcc_cubic, fcc_bcc, fluorite, truncated_cubic, cubic_double, isotruss, reentrant, weaire_phelan, diamond, or your own cell as (points in 0..1, pairs)
    cell    a number, (x, y, z), a field, or a cell map (cells_on, cells_between), which gives straight beams between points of the true surface
    radius  a number or a field;  node: radius of a ball at every joint"""
    if isinstance(cell, CellMap):
        if space is not None or node is not None: raise ValueError("space and node cannot be combined with a cell map")
        return cell.clip(cell.struts(_unit(kind), radius).named(f"{kind if isinstance(kind, str) else 'strut'} lattice"))
    if space is None and isinstance(kind, str) and kind in FOLDED and kind != "weaire_phelan" and not isinstance(cell, (tuple, list)):
        q = pos / cell; f = abs(q - G.round_(q)); a, b, c = f; x, z = maximum(a, maximum(b, c)), minimum(a, minimum(b, c)); f = vector(x, a + b + c - x - z, z); segs = FOLDED[kind]; ends = [p for s in segs for p in s]; unit, size = f, cell
        d = _segments(unit, segs) * size
    else:
        size = 1.; c = np.array(cell, float) if isinstance(cell, (tuple, list)) else None; q = _space(space); q = q / (lift(c.tolist()) if c is not None else cell)
        if isinstance(kind, str) and kind in FOLDED:
            f = abs(q - G.round_(q)); segs = sorted({tuple(sorted((tuple(np.array(a)[list(p)].tolist()), tuple(np.array(b)[list(p)].tolist())))) for a, b in FOLDED[kind] for p in _turns(kind)})
        else:
            f = q - G.floor(q); P, E = OPEN[kind] if isinstance(kind, str) else kind; get = lambda i: np.asarray(P[i] if np.ndim(i) == 0 else i, float); segs = _around([(get(i), get(j)) for i, j in E], c)
        ends = [p for s in segs for p in s]
        if c is not None: d = _segments(f * lift(c.tolist()), [(np.array(a) * c, np.array(b) * c) for a, b in segs]); unit = f * lift(c.tolist()); ends = [np.array(p) * c for p in ends]
        else: d = _segments(f, segs) * cell; unit, size = f, cell
    d = d - radius
    if node is not None:
        for p in {tuple(np.asarray(p, float).tolist()) for p in ends}: d = minimum(d, norm(unit - lift(list(p))) * size - node)
    return Body(d.named(f"{kind if isinstance(kind, str) else 'strut'} lattice"), name=f"{kind if isinstance(kind, str) else 'strut'} lattice")


def _unit(kind):
    """All struts of one cell, as pairs of points in 0..1."""
    if not (isinstance(kind, str) and kind in FOLDED):
        P, E = OPEN[kind] if isinstance(kind, str) else kind; get = lambda i: tuple(float(c) for c in (P[i] if np.ndim(i) == 0 else i)); return [(get(i), get(j)) for i, j in E]
    from itertools import product
    r = set()
    for a, b in FOLDED[kind]:
        for p in _turns(kind):
            for f in product((0, 1), repeat=3): g = lambda q: tuple(1 - q[k] if f[i] else q[k] for i, k in enumerate(p)); r.add(tuple(sorted((g(a), g(b)))))
    r, ends = sorted(r), {}
    for s in r:   # halves that meet in the middle of a straight strut become one
        for e in s: ends.setdefault(e, []).append(s)
    for e, s in ends.items():
        if len(s) == 2 and all(q in r for q in s): a, b = (np.subtract(q[0] if q[1] == e else q[1], e) for q in s); m = tuple(sorted(tuple(np.add(e, d).tolist()) for d in (a, b)));
        else: continue
        if np.allclose(a, -b): r = [q for q in r if q not in s] + [m]
    return r


def _around(segs, c):
    """Struts of the neighbouring cells that can be nearest to a point of the unit cell."""
    A = [(a + o, b + o) for a, b in segs for o in np.stack(np.meshgrid(*[(-1, 0, 1)] * 3), -1).reshape(-1, 3)]; k = np.ones(3) if c is None else c; g = np.linspace(0, 1, 15); p = np.stack(np.meshgrid(g, g, g), -1).reshape(-1, 3); D = []
    for a, b in A: v, e = (p - a) * k, (b - a) * k; t = np.clip(v @ e / (e @ e), 0, 1); D.append(np.linalg.norm(v - t[:, None] * e, axis=1))
    D = np.array(D); keep = (D <= D.min(0) + .02 * k.min()).any(1); r = {tuple(sorted((tuple(np.round(a, 9).tolist()), tuple(np.round(b, 9).tolist())))) for (a, b), u in zip(A, keep) if u}; return sorted(r)


def honeycomb(cell=10., wall=1., space=None):
    """Hexagonal tubes along z. cell: distance between opposite walls (number or field), or a cell map, in which case one cell holds two staggered rows: make it about 1.73 times as long the second way.
    wall: thickness (number or field). space: a mapping of positions, such as fk.cylindrical(24, 10), whose z runs along the tubes."""
    R = 3 ** .5
    if isinstance(cell, CellMap): q, size = cell.uvw, cell.size.x; x, y = q.x, q.y * R
    else: q = _space(space); size = lift(cell); x, y = q[0] / size, q[1] / size
    near = lambda a, b: maximum(abs(a), abs(a) * .5 + abs(b) * (R / 2)); off = lambda a, p: a - G.floor(a / p + .5) * p; d = minimum(near(off(x, 1.), off(y, R)), near(off(x - .5, 1.), off(y - R / 2, R)))   # hexagonal distance to the nearer of two rectangular grids of centres
    b = Body((.5 - d) * size - lift(wall) * .5, name="honeycomb"); return cell.clip(b) if isinstance(cell, CellMap) else b


def auxetic(cell=10., wall=1., angle=30., space=None):
    """Walls along z that make a sheet grow in both directions when it is pulled in one: hexagons with two corners folded inwards. Such a sheet bends into a dome, where others
    bend into a saddle, so it lies smoothly on a knee, an elbow or a knuckle, and its tubes let air through.

    cell    width of a pair of tubes, 2 cos(angle) long legs: a number or field, or (width, height), or a cell map, in which case one cell holds one pair: give it auxetic_ratio(angle) = 1.73 times
            the length the second way
    wall    thickness (number or field)
    angle   how far the legs are folded in, in degrees: 30 gives a Poisson's ratio near -1 in both directions, 0 gives about 0, negative values ordinary hexagons
    space   a mapping of positions, such as fk.cylindrical(24, 10), whose z runs along the tubes"""
    if not -45 <= angle <= 45: raise ValueError("angle has to be between -45 and 45 degrees")
    r = auxetic_ratio(angle)
    if isinstance(cell, CellMap): x, y = cell.uvw.x, cell.uvw.y; a, b = cell.size.x, cell.size.y
    else:
        q = _space(space); two = isinstance(cell, (tuple, list)); a = lift(cell[0] if two else cell); b = lift(cell[1]) if two else a * r; x, y = q[0] / a, q[1] / b
    H = 1 / (2 - math.sin(math.radians(angle))); fold = lambda p: abs(p - G.floor(p + .5)); u, v = fold(x), fold(y)   # a quarter of the cell stands for all of it
    # upright at u = 0 for v < H / 2, another at u = 1/2 for v > 1/2 - H / 2, and the leg from (0, H / 2) to (1/2, 1/2 - H / 2)
    X = lambda o: (u - o) * a; first = _hyp(X(0.), maximum(v - H / 2, 0.) * b); second = _hyp(X(.5), maximum(.5 - H / 2 - v, 0.) * b); ex, ey = a * .5, b * (.5 - H); px, py = u * a, (v - H / 2) * b; t = clip((px * ex + py * ey) / (ex * ex + ey * ey), 0., 1.); leg = _hyp(px - ex * t, py - ey * t)
    r = Body(minimum(minimum(first, second), leg) - lift(wall) * .5, name="auxetic"); return cell.clip(r) if isinstance(cell, CellMap) else r


def pivot(radius=20., leaf=1.2, count=14, hub=None, rim=2.5, axis="y", at=(0., 0., 0.), turn=0., height=None, gaps=(), clear=1.5):
    """A hinge without moving parts: thin leaves point at an axis from a rim, and meet in a hub. Turning about the axis only bends them, which is easy; every other movement stretches
    or presses them, which is hard. Put the hinge where a wall crosses the axis, and separate the two parts along the gaps:

        hinge = fk.pivot(26, 2.4, 15, turn=94, gaps=[(94, 0), (190, 25)])       # turns by up to 25 degrees
        part = ((net - hinge.solid) | hinge) & skin - hinge.gap

    radius  inside the rim;  hub: its radius (default: where the leaves would meet)
    leaf    thickness of the leaves (number or parameter). The hinge gets stiffer with its third power
    count   leaves in the full circle; the first stands at `turn` degrees plus half a step, so a cut at `turn` lies between two leaves. Angles count from x to y for axis z, y to z for x, z to x for y
    height  along the axis; default endless, to be cut to the wall
    gaps    the cuts between the two parts, each as (direction, swing) in degrees. When the hinge turns, one of its cuts opens and the other one closes: that one needs a wedge as wide as the swing, from
            `direction` to `direction` + swing, or the parts run into each other after a few degrees. The part in front of the wedge is the one that turns, by up to +swing. Leaves that would end in a gap are left out
    clear   width in mm that stays free at each side of a cut, also at full swing
    The result has .disc (all within the rim), .solid (with the rim), .hub, .gap (the cuts outside the leaves, to be subtracted from the part), .leaves (their directions), and
    .turned(part, angle), the part with the hinge turned, to look at. fk.swing measures the room that is left."""
    i = "xyz".index(axis); q = pos - lift([float(c) for c in at]); a, b, t = q[(i + 1) % 3], q[(i + 2) % 3], q[i]; r = _hyp(a, b); thick = float(leaf if num(leaf) else leaf.node.attrs["value"]); hub = float(hub or max(count * thick / PI2 * 1.15, .15 * radius)); step = PI2 / count
    n = (atan2(b, a) - math.radians(turn)) / step; e = np.full(3, INF); lo, hi = np.full(3, -INF), np.full(3, INF); R = radius + rim; gaps = [(float(g), float(w)) for g, w in gaps]; most = thick if num(leaf) else G.param_info(leaf.node).get("max", thick)
    if any(not 0 <= w < 180 for _, w in gaps): raise ValueError("a gap is (direction, swing) with a swing from 0 to below 180 degrees")
    for k in range(3): w = R if k != i else INF if height is None else height / 2; lo[k], hi[k] = at[k] - w, at[k] + w
    cut = (lambda d: d) if height is None else lambda d: maximum(d, abs(t) - height / 2); make = lambda d, name: Body(cut(d), lo.copy(), hi.copy(), name=name); over = lambda g, a=a, b=b: (lambda c, z: b * c - a * z)(math.cos(math.radians(g)), math.sin(math.radians(g)))   # distance from the line at angle g
    leaves = maximum(abs(n - G.floor(n) - .5) * step * r - lift(leaf) * .5, r - radius - .01); have = [(turn + (k + .5) * 360 / count) % 360 for k in range(count)]; edge = math.degrees(math.asin(min((clear + most / 2) / radius, 1.))); wide = lambda g: [(d - g[0] - g[1] / 2 + 180) % 360 - 180 for d in have]
    lost = sorted({k for g in gaps for k, d in enumerate(wide(g)) if abs(d) < g[1] / 2 + edge})
    for k in lost: u = n - (k + .5); leaves = maximum(leaves, (.5 - abs(u - G.floor(u / count + .5) * count)) * step * r)
    if len(lost) > count - 4: raise ValueError(f"the gaps leave only {count - len(lost)} leaves")
    wedge = None
    for g, w in gaps: z = maximum(maximum(-over(g), over(g + w)) - clear, -over(g + w / 2 - 90)); wedge = z if wedge is None else minimum(wedge, z)
    ring = abs(r - radius - rim / 2) - rim / 2; p = make(minimum(minimum(leaves, r - hub), ring if wedge is None else maximum(ring, -wedge)), "pivot"); p.disc = make(r - radius, "disc"); p.solid = make(r - R, "disc"); p.hub = hub; p.leaves = [d for k, d in enumerate(have) if k not in lost]; p.gap = None if wedge is None else Body(maximum(wedge, radius - r), name="gap")
    def turned(part, angle):
        """`part` with the hinge turned by an angle (number or parameter): the part in front of the wedge as a whole, the leaves bent, the hub by half. For pictures and for checks; the shape to print is the one at 0."""
        if len(gaps) != 2: raise ValueError("a hinge that turns has two gaps")
        g1 = max(range(2), key=lambda k: gaps[k][1]); m0, m1 = [gaps[k][0] + gaps[k][1] / 2 for k in (1 - g1, g1)]; h = lift(angle) * (math.pi / 360); back = lambda u: (a * cos(u) + b * sin(u), b * cos(u) - a * sin(u)); sector = lambda x, y: (minimum if (m1 - m0) % 360 < 180 else maximum)(over(m0, x, y), -over(m1, x, y)); m = sector(*back(h)); s = clip((r - hub) / (radius - hub), 0, 1); s = s * s * (3 - 2 * s); x, y = back(h * where(m > 0, 1 + s, 1 - s)); other = where(m > 0, -1, 1) * sector(x, y)   # m > 0: in the part that turns, whose borders turn by half the angle; other > 0: came from the wrong side, as in a cut that has opened
        v = [None] * 3; v[i], v[(i + 1) % 3], v[(i + 2) % 3] = q[i] + float(at[i]), x + float(at[(i + 1) % 3]), y + float(at[(i + 2) % 3])
        free = min((abs((d - g[0] - g[1] / 2 + 180) % 360 - 180) for g in gaps for d in p.leaves), default=0.); room = abs(m) + clip(r * math.sin(math.radians(min(free, 90.))) - most / 2, 0, .9 * clear) + maximum(hub - r, 0.); lean = where(r < radius, 1 / (1 + abs(h) * (.75 * (radius + hub) / (radius - hub))), 1.)
        w = part.mesh(float(np.ptp(part.extent(), axis=0).max()) / 100, sharp=False).verts - np.asarray(at, float); A, B = w[:, (i + 1) % 3], w[:, (i + 2) % 3]; T = np.asarray(at, float)[i] + np.array([w[:, i].min(), w[:, i].max()]); far = 1.02 * float(np.hypot(A, B).max()); top = float(angle) if num(angle) else G.param_info(angle.node).get("max", 45.); C, D = [], []
        for d in np.radians(np.linspace(0, top, 9)): C.append(A * math.cos(d) - B * math.sin(d)); D.append(B * math.cos(d) + A * math.sin(d))
        l, u = np.empty(3), np.empty(3); pad = .02 * far; l[i], u[i] = T[0] - pad, T[1] + pad
        for k, z in (((i + 1) % 3, C), ((i + 2) % 3, D)): l[k], u[k] = at[k] + min(x.min() for x in z) - pad, at[k] + max(x.max() for x in z) + pad
        o = part.at(vector(*v), l, u); return o._with(minimum(maximum(o.field * lean, other), maximum(room, maximum(r - far, maximum(pos[i] - float(u[i]), float(l[i]) - pos[i])))))   # beyond a border lies the other part, at least that far away
    p.turned = turned; return p


_hyp = lambda a, b: sqrt(a * a + b * b)
def auxetic_ratio(angle=30.):
    """Height of a cell of fk.auxetic as a multiple of its width, for uprights twice as long as the legs"""
    a = math.radians(angle); return (2 - math.sin(a)) / math.cos(a)


# --- mappings of space for lattices that follow a round part
def cylindrical(cells, cell=10., axis="z"):
    """Mapping for lattices around an axis: `cells` cells of size `cell` make one turn. Use as space=cylindrical(24, 10)."""
    i = "xyz".index(axis)
    def f(p): c = list(p); a, b, z = c[(i + 1) % 3], c[(i + 2) % 3], c[i]; return vector(sqrt(maximum(a * a + b * b, 1e-12)), atan2(b, a) * (cells * cell / PI2), z)
    return f
def spherical(cells, cell=10.):
    """Mapping for lattices around the origin: radius, longitude and latitude."""
    def f(p): r = norm(p); return vector(r, atan2(p.y, p.x) * (cells * cell / PI2), G.asin(clip(p.z / maximum(r, 1e-9), -.999999, .999999)) * (cells * cell / PI2))
    return f


# --- fields for grading
def ramp(field, start, end, low=0., high=1., smooth=False):
    """`low` where the field is below start, `high` above end, and a straight or smooth transition between. field may be a body (its distance)."""
    t = clip((lift(field) - start) / (lift(end) - start), 0, 1); t = t * t * (3 - t * 2) if smooth else t; return lift(low) + (lift(high) - low) * t


def zones(parts, other=0., blend=0.):
    """A value for each region of a part, such as the density of a lattice, a wall thickness, a cell size or a colour.

    parts   list of (body, value). Where bodies overlap, the first one decides, as in fk.study(part, [(body, material), ...])
    other   value outside all of them
    blend   width of the change across the border of a body, in mm: 0 is a step"""
    r = lift(other)
    for b, v in list(parts)[::-1]: d, v = (b.field if hasattr(b, "field") else lift(b)), lift(v); r = where(d < 0, v, r) if num(blend) and blend == 0 else r + (v - r) * clip(.5 - d / blend, 0, 1)
    return r


def _permute(x): return op("mod", (x * 34 + 1) * x, 289.)
@function(name="noise")
def _noise(pos: Vec3):
    """Perlin gradient noise in -1..1 with features of size 1; the same numbers on every device."""
    i = G.floor(pos); f = pos - i; u = f * f * f * (f * (f * 6 - 15) + 10); a, b = op("mod", i, 289.), op("mod", i + 1, 289.); px = [_permute(a.x), _permute(b.x)]; r = []
    for z in (0, 1):
        for y in (0, 1):
            for x in (0, 1):
                h = _permute(_permute(px[x] + (b if y else a).y) + (b if z else a).z); t = h * (1 / 7); gx = G.fract(t) * 2 - 1; gy = G.fract(G.floor(t) * (1 / 7)) * 2 - 1; gz = 1 - abs(gx) - abs(gy); s = where(gz < 0, 1., 0.); gx, gy = gx - s * where(gx < 0, -1., 1.), gy - s * where(gy < 0, -1., 1.); n = 1 / sqrt(maximum(gx * gx + gy * gy + gz * gz, 1e-6)); r.append((gx * (f.x - x) + gy * (f.y - y) + gz * (f.z - z)) * n)
    m = G.mix; return m(m(m(r[0], r[1], u.x), m(r[2], r[3], u.x), u.y), m(m(r[4], r[5], u.x), m(r[6], r[7], u.x), u.y), u.z) * 1.6
def noise(size=10., octaves=1, seed=0., at=pos):
    """Smooth random field in about -1..1 with features of the given size."""
    q = vector(at) / size + lift((seed * 17.31, seed * 5.77 + .5, seed * 11.93 + .25)); r = _noise(q)
    for k in range(1, octaves): r = r + _noise(q * 2 ** k + k * 7.5) * .5 ** k
    return r


def colormap(t):
    """Blue-green-yellow colours (viridis) for a value in 0..1, for Body.color."""
    C = [(.2777273272, .0054073445, .3340998053), (.1050930431, 1.4046135299, 1.3845901624), (-.3308618287, .214847559, .0950951630), (-4.6342304983, -5.7991009734, -19.3324409563), (6.2282699369, 14.179933368, 56.6905526005), (4.7763849997, -13.7451453773, -65.3530326333), (-5.4354558559, 4.6458526122, 26.3124352495)]; t = clip(t, 0, 1); r = lift(C[-1])
    for c in C[-2::-1]: r = r * t + lift(c)
    r = clip(r, 0., 1.); return r * r * (r * .3 + .7)   # to linear light, close enough
