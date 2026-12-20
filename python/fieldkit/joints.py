"""Large parts made of several prints that fit together.

    skin = head.shell(8); part = skin & fk.honeycomb(fk.oriented_cells(skin, normal, 6), .5)
    s = fk.split(part, fk.plane("x", 0), within=skin)          # both sides of the seam become solid, one with a tongue, one with a groove
    s.check(); s.save("head.3mf"); front, back = s             # each piece is an ordinary body
    fk.split(part, bed=(250, 210, 220), within=skin, pins=(3, 6))   # as many pieces as the printer needs, with holes for 3 mm pins, and the pins

The pieces are cut from the same field, so the cells of a lattice run on across the seam. A cut need not be flat: any body can be one, and its surface becomes the seam."""
import itertools, math, warnings
import numpy as np
from . import graph as G
from .graph import lift, maximum, minimum, pos
from .body import Body, body, num
from .shapes import plane

KEYS = ("tongue", "puzzle", None)


def _grad(b, p, e): g = np.stack([b(p + o) - b(p - o) for o in np.eye(3) * e], 1).astype(float); return g / np.maximum(np.linalg.norm(g, axis=1, keepdims=True), 1e-9)
def _rod(p, d, r, back, ahead):
    """Cylinder through p along d, from -back to ahead"""
    p, d = np.asarray(p, float), np.asarray(d, float); q = pos - lift(p.tolist()); t = G.dot(q, lift(d.tolist())); w = q - lift(d.tolist()) * t; c = p + d * (ahead - back) / 2; e = np.abs(d) * (ahead + back) / 2 + r * np.sqrt(np.maximum(1 - d * d, 0)); return Body(maximum(G.norm(w) - r, maximum(t - ahead, -back - t)), c - e, c + e, name="pin")
def _any(bs): r = bs[0]; [r := r | b for b in bs[1:]]; return r


class Seam:
    """One cut. points: on the middle line of the wall, area: of the cut in mm2, filled: share of it that touched before the edges were made solid, half: half the thickness of the wall there"""
    def __init__(s, cut, within, part):
        s.cut = cut; m = (within & cut).mesh(); c = cut(m.verts).astype(float); f = m.tris[(np.abs(c[m.tris]) < .02 * m.h).all(1)]
        if not len(f): raise ValueError("a cut misses the body")
        v = m.verts.astype(float); t = v[f]; n = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]); a = np.linalg.norm(n, axis=1) / 2; s.area = float(a.sum()); mid = t.mean(1); gap = part(mid).astype(float); s.filled = float((a * (gap < 0)).sum() / a.sum())
        from scipy.spatial import cKDTree
        p = np.concatenate([v[np.unique(f)], mid]); p = p if len(p) < 4000 else p[np.random.default_rng(0).choice(len(p), 4000, replace=False)]; d = -within(p).astype(float); tree = cKDTree(p); reach = max(2.5 * float(np.quantile(d, .9)), 2 * m.h); k = tree.sparse_distance_matrix(tree, reach, output_type="ndarray"); top = d.copy(); np.maximum.at(top, k["i"], d[k["j"]]); s.half = float(np.quantile(top, .05)); s.p, s.d, s.top = p, d, top; s.normal = (lambda g: g / np.linalg.norm(g))(_grad(cut, p, 1e-3 * float(np.ptp(within.extent(), axis=0).max())).mean(0)); s.flat = bool(np.ptp(p @ s.normal) < .1 * m.h)
        x = np.random.default_rng(0).uniform(*within.extent(), (100000, 3)); x = x[within(x) < 0]; usual = float(np.quantile(np.maximum(part(x), 0), .75)) if len(x) else 0.; k = int(np.argmax(gap)); s.gap = float(gap[k]); s.open = float(a[gap > max(4 * usual, s.half)].sum())   # cells of a lattice are about as wide as elsewhere; an opening is much wider
        if s.open > 0: warnings.warn(f"the seam crosses an opening of the part: at {np.round(mid[k], 1).tolist()} there is no material within {s.gap:.3g} mm, but `within` contains that place, so the solid edge will close {s.open:.0f} mm2 of it. Subtract the openings from `within`: within=wall - openings", stacklevel=3)
    def spots(s, spacing, deep, away):
        """Points in the middle of the wall, about `spacing` apart, where it is thick enough"""
        k = np.where((s.d > .85 * s.top) & (s.d >= deep) & away(s.p))[0]; r = []
        if not len(k): return np.zeros((0, 3))
        q = s.p[k]; order = np.argsort(-s.d[k]); free = np.full(len(k), np.inf); i = int(order[0])
        while True:
            r.append(q[i]); free = np.minimum(free, np.linalg.norm(q - q[i], axis=1)); i = int(np.argmax(free))
            if free[i] < spacing: return np.array(r)


class Split(list):
    """The pieces, as bodies. pins: separate pins to print or buy; seams: what is known about each cut."""
    def __init__(s, pieces, pins, seams, clearance, whole, signs): super().__init__(pieces); s.pins, s.seams, s.clearance, s.whole, s.signs = pins, seams, clearance, whole, signs
    def exploded(s, gap=15., pins=True):
        """All pieces moved apart, as one body to look at"""
        r = []
        for b, g in zip(s, s.signs): m = sum((np.array(q.normal) * (.5 if k > 0 else -.5) * gap for q, k in zip(s.seams, g)), np.zeros(3)); r.append(b.move(*m))
        return _any(r + (s.pins if pins else [])).apart(len(r) + (len(s.pins) if pins else 0)).named("exploded view")
    def save(s, path, **k):
        """All pieces and pins in one 3MF file, each as an object of its own"""
        from .file import save
        return save(path, *s, *s.pins, **k)
    def check(s, h=None, travel=None):
        """How the pieces fit: smallest gap (0 where faces touch, below 0 they would collide), whether each seam opens by a straight pull, and the size of each piece."""
        r = {"pieces": [{"name": b.name, "size": [round(float(v), 2) for v in np.ptp(b.mesh(h).verts, axis=0)], "volume": b.mesh(h).measure()["volume"], "separate": _count(b.mesh(h))} for b in s], "seams": []}
        for k, q in enumerate(s.seams):
            A, B = [i for i, g in enumerate(s.signs) if g[k] < 0], [i for i, g in enumerate(s.signs) if g[k] > 0]; n = np.asarray(q.normal); far = travel or 3 * q.reach + 2; low = {}; t = [0, .25 * q.reach, .5 * q.reach, q.reach, far]
            for x in t:
                w = 0.
                for i, j in itertools.product(A, B):
                    a, b = s[i].mesh(h).verts.astype(float), s[j].mesh(h).verts.astype(float); a, b = a[np.abs(q.cut(a)) < 2 * q.reach + 1], b[np.abs(q.cut(b)) < 2 * q.reach + 1]
                    for m, o, own, d in ((a, s[j], s[i], -x), (b, s[i], s[j], x)):   # a vertex can lie a little outside its own body; that is not a collision
                        if len(m): w = min(w, float((o(m + d * n) + np.maximum(own(m), 0)).min()))
                low[x] = w
            tol = max(.02, .1 * s.clearance, .1 * max(b.mesh(h).h for b in s)); r["seams"].append({"gap": low[0] if low[0] < -tol else 0., "opens": all(v > -1.5 * tol for v in low.values()), "area": q.area, "touching_before": q.area * q.filled, "bond": q.bond, "pins": len(q.spots_)})
        return r
    def __repr__(s): return f"<{len(s)} pieces, {len(s.pins)} pins; " + ", ".join(f"seam of {q.area:.0f} mm2" + (f", of which {q.filled:.0%} was solid before" if q.filled < .99 else "") for q in s.seams) + ">"


def _count(m):
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    t = m.tris.astype(np.int64); lab = connected_components(coo_matrix((np.ones(2 * len(t), "i1"), (t[:, :2].T.ravel(), t[:, 1:].T.ravel())), (len(m.verts),) * 2), directed=False)[1]; f = m.verts[t].astype(float); v = np.bincount(lab[t[:, 0]], np.einsum("ij,ij->i", f[:, 0], np.cross(f[:, 1], f[:, 2]))); return int((v > 1e-5 * np.abs(v).max()).sum())


def split(part, cuts=None, within=None, rim=None, key="tongue", clearance=.15, bed=None, pins=None, magnets=None, spacing=40., height=None, taper=4.):
    """Cut a part into pieces that fit together again.

    cuts       a body or several: what lies inside goes to one piece, the rest to the other, such as fk.plane("z", 40). The field of a curved cut should be a distance
    bed        (x, y, z) that a piece may measure, instead of cuts: even slices by as many planes as that takes
    within     the space that a lattice fills, such as the shell around it, without the openings of the part: wall - openings. Its edge along the seam becomes solid, so that the pieces meet with full faces instead of foam on foam
    rim        thickness of that solid edge on each side; default 2 mm for lattices, 0 for solid parts
    key        "tongue": a tongue in the middle third of the wall, all along the seam, and a groove. It centres the pieces and more than doubles the face for glue
               "puzzle": round knobs every `spacing` mm, which cannot be pulled apart along the wall. The pieces go together across the wall, so this is for sheets, not for closed rings
               None: plain faces
    clearance  gap at each side of the key and around pins: about 0.1 for resin, 0.15 for a well tuned filament printer, 0.25 for others
    pins       (diameter, depth in each piece): holes on both sides, and pins as parts of their own
    magnets    (diameter, thickness): pockets on both sides that end flush with the faces
    spacing    distance between pins, magnets or knobs
    height     of the tongue, or radius of the knobs; default from the thickness of the wall
    taper      of the tongue in degrees, so that it finds its way in"""
    P = body(part); W = P if within is None else body(within); rim = float(rim if rim is not None else 0 if within is None else 2.)
    if key not in KEYS: raise ValueError(f"key is one of {', '.join(map(repr, KEYS))}, not {key!r}")
    if (cuts is None) == (bed is None): raise ValueError("give either cuts or bed")
    if bed is not None:
        lo, hi = P.extent(); cuts = []; room = np.broadcast_to(np.asarray(bed, float), 3) - (6. if key == "tongue" else 0.)
        for i in range(3):
            if hi[i] - lo[i] > bed[i] if np.ndim(bed) else hi[i] - lo[i] > bed: n = math.ceil((hi[i] - lo[i]) / room[i]); cuts += [plane("xyz"[i], float(lo[i] + (hi[i] - lo[i]) * k / n)) for k in range(1, n)]
        if not cuts: raise ValueError("the part fits as it is")
    cuts = [body(c) for c in (cuts if isinstance(cuts, (list, tuple)) else [cuts])]; seams = [Seam(c, W, P) for c in cuts]; solid, holes, loose, sides = [], [], [], []; e = 1e-3 * float(np.ptp(W.extent(), axis=0).max()); t = math.tan(math.radians(taper))
    drill = [(float(d), float(z), i) for i, v in enumerate((pins, magnets)) if v for d, z in [v]]
    for k, (c, q) in enumerate(zip(cuts, seams)):
        f = c.field; d = W.field; others = [o for o in cuts if o is not c]; low, high = rim, rim; q.reach = 0.; q.bond = q.area; q.spots_ = np.zeros((0, 3)); q.knobs = np.zeros((0, 3)); K = None
        away = lambda p, r: np.all([np.abs(o(p)) > r for o in others], axis=0) if others else np.ones(len(p), bool)
        if key == "tongue":
            inset = q.half * 2 / 3; z = float(height or min(q.half, 6.)); wide = q.half - inset - t * z
            if q.half - inset < .35: raise ValueError(f"the wall is only {2 * q.half:.2g} mm thick at the seam, too thin for a tongue; use key=None or thicken the wall there")
            if wide < .2: raise ValueError("the tongue would end in a point; use a smaller height or taper")
            n = q.normal.tolist(); foot = W.at(pos - lift(n) * f).field if q.flat else d   # the outline of the tongue is that of the wall in the seam, carried straight along: where the wall leans, a tongue that followed it could not be pulled out
            K = lambda g, foot=foot: Body(maximum(maximum(maximum(foot + inset + t * maximum(f, 0.) - g, d + inset * .4 - g), f - z - 1.5 * g), -f - max(rim, .5) * .5), *(np.array(x) for x in W.box())); high = rim + z if within is not None else 0.; q.reach = z; q.bond = q.area + 2 * z * q.area / (2 * q.half)
        if key == "puzzle":
            r = float(height or max(1.5 * q.half, 3.)); q.knobs = q.spots(max(spacing, 3 * r), .5 * q.half, lambda p: away(p, 2.5 * r)); m = _grad(c, q.knobs, e)
            if not len(q.knobs): raise ValueError("no room for a knob along the seam")
            n = _across(q, q.knobs, m); far = 6 * q.half + 2 * r; rods = lambda g: _any([_rod(x + .7 * r * a, b, r + g, far, far) for x, a, b in zip(q.knobs, m, n)]); K = lambda g: rods(g) & W.offset(g); q.reach = 1.7 * r
            if within is not None: solid.append(_any([_rod(x + .7 * r * a, b, r + rim, far, far) for x, a, b in zip(q.knobs, m, n)]) & W)
            q.normal = n.mean(0) / max(np.linalg.norm(n.mean(0)), 1e-9) if np.linalg.norm(n.mean(0)) > .9 else q.normal
        if low or high: solid.append(Body(maximum(d, maximum(-f - low, f - high)), *W.box()))
        for dia, deep, kind in drill:
            x = q.spots(spacing, dia / 2 + clearance + .6, lambda p: away(p, dia + deep) & (np.min(np.linalg.norm(p[:, None] - q.spots_[None], axis=2), axis=1) > 1.5 * dia + 4 if len(q.spots_) else np.ones(len(p), bool)))
            if not len(x): raise ValueError(f"the wall at the seam is {2 * q.half:.2g} mm thick, too thin for {'magnets' if kind else 'pins'} of {dia:g} mm")
            z0 = z if key == "tongue" else 0.; m = _grad(c, x, e); q.spots_ = np.concatenate([q.spots_, x]); q.reach = max(q.reach, deep)
            solid += [_rod(a, b, dia / 2 + clearance + 1.6, deep + 1.6, deep + 1.6 + z0) & W for a, b in zip(x, m)]
            holes.append((k, [_rod(a, b, dia / 2 + clearance, deep + clearance, 50 * e if key != "tongue" else z0 + 1.) for a, b in zip(x, m)], [_rod(a, b, dia / 2 + clearance, 1., z0 + deep + clearance) for a, b in zip(x, m)]))
            if not kind: loose += [_rod(a, b, dia / 2, deep, z0 + deep) for a, b in zip(x, m)]
        sides.append((c if K is None else c | K(0.), ~(c if K is None else c | K(clearance))))
    if solid: P = P | (_any(solid))
    r = np.random.default_rng(0); lo, hi = W.extent(); x = r.uniform(lo, hi, (200000, 3)); x = x[W(x) < 0]; S = np.stack([np.where(c(x) < 0, -1, 1) for c in cuts], 1); combos, n = np.unique(S, axis=0, return_counts=True); pieces, signs = [], []
    for g, m in zip(combos, n):
        if m < 2e-3 * len(x): continue
        b = P
        for v, (low, high) in zip(g, sides): b = b & (low if v < 0 else high)
        for k, a, o in holes: b = b - _any(a if g[k] < 0 else o)
        pieces.append(b.named(f"{part.name or 'part'} {len(pieces) + 1}" if isinstance(part, Body) else f"part {len(pieces) + 1}")); signs.append(tuple(int(v) for v in g))
    return Split(pieces, [b.named(f"pin {i + 1}") for i, b in enumerate(loose)], seams, clearance, P, signs)


def swing(moving, fixed, axis="y", at=(0., 0., 0.), angles=(0, 5, 10, 15, 20, 25), h=None):
    """Turn one body about an axis and measure the room to another at every angle: [{"angle", "gap", "at"}]. gap: smallest distance in mm, below 0 how deep they run into each other; at: where that is.

        jaw, head = part & side, part - side                      # without the hinge itself, whose leaves bend
        fk.swing(jaw - hinge.solid, head - hinge.solid, "y", (16, 0, -42), range(0, 26, 5))

    Angles are degrees, positive as in Body.rotate and in the gaps of fk.pivot. h: cell size of the meshes that are compared; by default fine enough for the thinnest walls"""
    from .native import Source
    own = [body(b) for b in (moving, fixed)]; m = [b.mesh(h) if h else b.print_mesh() for b in own]; v = [q.verts.astype(float) for q in m]; f = [Source.mesh(q.verts, q.tris) for q in m]; c = np.asarray(at, float); d = np.array({"x": (1, 0, 0), "y": (0, 1, 0), "z": (0, 0, 1)}.get(axis, axis) if isinstance(axis, str) else axis, float); d /= np.linalg.norm(d); K = np.array([[0, -d[2], d[1]], [d[2], 0, -d[0]], [-d[1], d[0], 0]]); r = []
    for x in angles:
        t = math.radians(float(x)); R = np.eye(3) + math.sin(t) * K + (1 - math.cos(t)) * K @ K; p = (v[0] - c) @ R.T + c; z = (v[1] - c) @ R + c; a, b = [np.copysign(np.abs(g(w)), o(w)) for g, w, o in ((f[1], p, own[1]), (f[0], z, own[0]))]; i, j = int(np.argmin(a)), int(np.argmin(b)); r.append({"angle": float(x), "gap": round(float(min(a[i], b[j])), 3), "at": [round(float(w), 1) for w in (p[i] if a[i] <= b[j] else v[1][j])]})
    return r


def _across(q, x, m):
    """Direction through the wall at points of a seam: across both the seam and the direction in which the cut looks"""
    from scipy.spatial import cKDTree
    k = q.d > .85 * q.top; p = q.p[k]; I = cKDTree(p).query_ball_point(x, 4 * q.half); r = []
    for a, b, i in zip(x, m, I): v = p[i] - a; v = v - np.outer(v @ b, b); u = np.linalg.eigh(v.T @ v)[1][:, 2]; n = np.cross(u, b); r.append(n / np.linalg.norm(n))
    r = np.array(r); s = np.sign(r @ r[0]); return r * np.where(s == 0, 1, s)[:, None]
