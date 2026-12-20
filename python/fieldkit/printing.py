"""Can it be printed without supports? Two checks for filament (FDM) printers, and the direction in which a part prints best.

    r = fk.printable(part, layer=.2, bridge=8); print(r)     # what starts in the air, hangs over too far, or bridges too long a gap, and where
    r = fk.printable(foam)                                   # a lattice that knows its struts is judged strut by strut, in milliseconds
    fk.orient(foam)[0].up                                    # the best direction

The reasons behind the rules, with numbers and sources, are in docs/printing.md."""
import math
import numpy as np
from .body import Body, body
from . import graph as G

KINDS = ("island", "overhang", "bridge", "thin")
STRUT = ("fine", "bridge", "thin", "long", "leans", "air")       # classes of struts, best first
NODE = ("fine", "bridge", "weak", "air")                         # and of nodes: held from below, held by a bridge, resting on a strut that is at fault, starting in the air
COLOURS = {"fine": (.62, .68, .76), "bridge": (.25, .55, .95), "thin": (.95, .85, .2), "long": (.75, .3, .9), "leans": (.98, .55, .1), "air": (.9, .1, .1)}
_WORDS = {"island": "starts in the air", "overhang": "hangs over too far, by", "bridge": "bridges", "thin": "is too thin:"}


def _up(up):
    """Unit vector of "+z", "-x" ... or any vector"""
    if isinstance(up, str):
        if len(up) not in (1, 2) or up[-1] not in "xyz" or up[:-1] not in ("", "+", "-"): raise ValueError(f"up is '+z', '-x' ... or a vector, not {up!r}")
        u = np.zeros(3); u["xyz".index(up[-1])] = -1 if up[0] == "-" else 1; return u
    u = np.asarray(up, float); n = np.linalg.norm(u)
    if u.shape != (3,) or not n > 0: raise ValueError("up is '+z', '-x' ... or a vector of three numbers")
    return u / n


def _name(up): return up if isinstance(up, str) else "(" + ", ".join(f"{c:.2f}" for c in up) + ")"


class Printable:
    """What a check found.

    ok       nothing found
    faults   rows (kind, x, y, z, length in mm, area in mm2, cut), worst first. cut: only there because the shape was cut (see within=)
    counts   number of faults of every kind;  bridges: length of the longest bridge that is within the limit
    marks()  coloured balls at the faults, to look at together with the part"""
    def __init__(s, faults, bridges, up, layer=.2, own=None): s.faults, s.bridges, s.up, s.layer, s.own = faults, bridges, up, layer, own; s.counts = {k: sum(f[0] == k for f in faults) for k in KINDS}
    @property
    def ok(s): return not s.faults
    @property
    def cut(s): return sum(bool(f[6]) for f in s.faults)
    @property
    def points(s): return np.array([f[1:4] for f in s.faults], float).reshape(-1, 3)
    def marks(s, size=1.):
        """Balls of radius `size` at the faults: red starts in the air, orange hangs over, violet too long a bridge, yellow too thin. Raises if there are none."""
        from .cad import beams
        if s.ok: raise ValueError("there are no faults to mark")
        r = None; name = {"island": "air", "overhang": "leans", "bridge": "long", "thin": "thin"}
        for k in KINDS:
            p = np.array([f[1:4] for f in s.faults if f[0] == k], float).reshape(-1, 3)
            if len(p): b = beams(np.concatenate([p, p + 1e-3 * size]), np.c_[np.arange(len(p)), np.arange(len(p)) + len(p)], float(size)).color(COLOURS[name[k]]); r = b if r is None else r | b
        return r
    def _head(s):
        if s.ok: return f"<prints without supports along {_name(s.up)}; longest bridge {s.bridges:.1f} mm>"
        return f"<needs supports along {_name(s.up)}: " + ", ".join(f"{n:,} {k}{'s' if n != 1 and k != 'thin' else ''}" for k, n in s.counts.items() if n) + (f"; {s.cut:,} of them where the shape is cut" if s.cut else "") + ">"
    def __repr__(s): return s._head() + "".join(f"\n  at ({x:.1f}, {y:.1f}, {z:.1f}): {_WORDS[k]}" + (f" {l:.1f} mm" if k != "island" else "") + (" (at the cut)" if c else "") for k, x, y, z, l, a, c in s.faults[:5]) + (f"\n  and {len(s.faults) - 5:,} more" if len(s.faults) > 5 else "")


# --- strut by strut
class StrutCheck(Printable):
    """The check of a lattice on its struts.

    strut, node   class of every strut and node, as an index into fk.printing.STRUT and NODE
    lean, gap     degrees from upright, and free length in mm, of every strut
    share         {class: share of the length of all struts}
    struts()      the lattice coloured by class: grey fine, blue level bridge, yellow too thin, violet bridge too long, orange leans too far, red starts in the air"""
    def __init__(s, lattice, strut, node, lean, gap, up, layer, bridges, faults): super().__init__(faults, bridges, up, layer, "struts"); s.lattice, s.strut, s.node, s.lean, s.gap = lattice, strut, node, lean, gap
    @property
    def share(s): l = s.lattice.length; n = np.bincount(s.strut, l, len(STRUT)) / max(l.sum(), 1e-30); return dict(zip(STRUT, n.tolist()))
    @property
    def number(s): return dict(zip(STRUT, np.bincount(s.strut, minlength=len(STRUT)).tolist())) | {"nodes in the air": int((s.node == 3).sum())}
    @property
    def score(s): """0 for a lattice without faults; grows with the length of struts at fault and with the nodes that start in the air"""; l = s.lattice.length; return float(l[s.strut > 1].sum() / l.sum() + (s.node == 3).sum() / len(s.node))
    def struts(s):
        r = None
        for k in np.unique(s.strut): b = s.lattice.body(s.strut == k).color(COLOURS[STRUT[k]]); r = b if r is None else r | b
        return r
    def _head(s):
        n, m = s.number, len(s.strut); good = n["fine"] + n["bridge"]; words = (("leans", "lean too far"), ("long", "bridge too far"), ("thin", "are too thin")); bad = [f"{n[k]:,} {w}" for k, w in words if n[k]] + ([f"{n['nodes in the air']:,} nodes start in the air"] if n["nodes in the air"] else [])
        if s.ok: return f"<prints without supports along {_name(s.up)}: {m:,} struts, {n['bridge']:,} of them level, longest bridge {s.bridges:.1f} mm>"
        return f"<{100 * good / m:.0f} % of {m:,} struts fine along {_name(s.up)}; " + ", ".join(bad) + (f"; {s.cut:,} of these where the lattice is cut" if s.cut else "") + ">"


def _spread(count):
    """For groups of `count` rows: (index of the group, index inside the group) of every row"""
    of = np.repeat(np.arange(len(count)), count); return of, np.arange(len(of)) - np.repeat(np.cumsum(count) - count, count)


class Struts:
    """The struts of a lattice as numbers: nodes (n, 3), pairs (m, 2), radius (m, 2) at both ends. cut: nodes where a strut was cut off in the open; held: nodes in or at other solid material, such as a skin; away: the direction from that material to the node (what hangs under a lid is not held by it)."""
    def __init__(s, nodes, pairs, radius, cut=None, held=None, base=None, away=None):
        s.nodes, s.pairs = np.asarray(nodes, float).reshape(-1, 3), np.asarray(pairs, int).reshape(-1, 2); r = np.asarray(radius, float); s.radius = np.full((len(s.pairs), 2), float(r)) if r.ndim == 0 else r[s.pairs] if r.ndim == 1 and len(r) == len(s.nodes) else np.repeat(r[:, None], 2, 1) if r.ndim == 1 else r; none = np.zeros(len(s.nodes), bool); s.cut, s.held, s.base = none if cut is None else np.asarray(cut, bool), none if held is None else np.asarray(held, bool), base; s.away = np.zeros((len(s.nodes), 3)) if away is None else np.asarray(away, float)
        if not len(s.pairs): raise ValueError("there are no struts")
    @property
    def length(s): return np.linalg.norm(s.nodes[s.pairs[:, 0]] - s.nodes[s.pairs[:, 1]], axis=1)
    def __repr__(s): return f"<{len(s.pairs):,} struts, {len(s.nodes):,} nodes, {2 * s.radius.min():.2g} to {2 * s.radius.max():.2g} mm thick>"
    def body(s, which=None):
        from .cad import beams
        q = slice(None) if which is None else which; return beams(s.nodes, s.pairs[q], s.radius[q], name="struts")
    def pick(s, keep):
        """Only some of the struts (a mask or indexes), without the nodes that nothing uses any more"""
        e = s.pairs[keep]; u, i = np.unique(e, return_inverse=True); return Struts(s.nodes[u], i.reshape(-1, 2), s.radius[keep], s.cut[u], s.held[u], s.base, s.away[u])

    def printable(s, angle=45., bridge=8., width=.42, up="+z", layer=.2, local=None, lines=1.5, skin=False, plate=None):
        """See fk.printable. skin: cut ends count as held, as if the lattice ended on a closed skin."""
        from scipy.sparse import csr_matrix
        from scipy.sparse.csgraph import breadth_first_order
        P, E, R, n = s.nodes, s.pairs, s.radius, len(s.nodes); u = _up(up); z = P @ u; turn = z[E[:, 0]] > z[E[:, 1]]; a, b = np.where(turn, E[:, 1], E[:, 0]), np.where(turn, E[:, 0], E[:, 1]); d = P[b] - P[a]; h = z[b] - z[a]; flat = d - h[:, None] * u; w = np.linalg.norm(flat, axis=1); L = np.hypot(w, h); lean = np.degrees(np.arctan2(w, h)); local = width if local is None else local; tan = math.tan(math.radians(angle)); m = len(E)
        ra, rb = np.where(turn, R[:, 1], R[:, 0]), np.where(turn, R[:, 0], R[:, 1]); rn = np.zeros(n); np.maximum.at(rn, a, ra); np.maximum.at(rn, b, rb); level = h <= layer * 1.001; free = np.maximum(L - rb, 0); over = np.where(level, w, free * (w - h * tan) / np.maximum(L, 1e-30)); steep = ~level & (over <= local)
        held = s.held & (s.away @ u > -.5); held = held | s.cut if skin else held; low = np.where(s.cut, z, z - rn); low = low.min() if s.base is None else min(low.min(), float((s.base @ u).min())); held = held | (np.where(s.cut, z - .3 * rn, z - rn) <= (low if plate is None else plate) + .5 * layer); first = held.copy()
        def climb(x, y, start):
            """Nodes that can be reached from `start` along x -> y"""
            f = np.where(start)[0]; g = csr_matrix((np.ones(len(x) + len(f), "i1"), (np.concatenate([x, np.full(len(f), n)]), np.concatenate([y, f]))), (n + 1, n + 1)); r = np.zeros(n + 1, bool); r[breadth_first_order(g, n, return_predecessors=False)] = True; return r[:n]
        near = level & (w <= local); x, y = np.concatenate([a[steep], a[near], b[near]]), np.concatenate([b[steep], b[near], a[near]]); held = climb(x, y, held); hung = np.zeros(n, bool)
        # level struts: free length from support to support. A support is as wide as the struts that come up to the node
        k = np.where(level)[0]; c = len(k); ha, hb = np.concatenate([a[k], b[k]]), np.concatenate([b[k], a[k]]); e = np.concatenate([flat[k], -flat[k]]) / np.maximum(np.concatenate([w[k]] * 2), 1e-30)[:, None]; rl = np.concatenate([ra[k], rb[k]]); wide = np.where(first[ha], np.minimum(rn[ha], np.concatenate([L[k]] * 2) / 2), 0.)   # half edges ha -> hb
        up_ = np.where(steep)[0]; up_ = up_[np.argsort(b[up_], kind="stable")]; cnt = np.bincount(b[up_], minlength=n); at = np.cumsum(cnt) - cnt
        if c and len(up_): of, j = _spread(cnt[ha]); q = up_[at[ha[of]] + j]; t = flat[q] / np.maximum(h[q], 1e-30)[:, None]; r_ = np.minimum(rb[q], rn[ha[of]]); along = (t * e[of]).sum(1); reach = -along * rl[of] + r_ * np.sqrt(1 + along ** 2); np.maximum.at(wide, of, np.where(first[ha[of]], 0, reach))
        span = np.concatenate([w[k]] * 2) if c else np.zeros(0); far = np.full(2 * c, np.inf)
        if c:
            back = np.concatenate([np.arange(c) + c, np.arange(c)]); mate = np.full(2 * c, -1)
            if not held[ha].all():   # level struts that go straight on through a node which nothing holds are one bridge
                o = np.argsort(hb, kind="stable"); cn = np.bincount(hb, minlength=n); st = np.cumsum(cn) - cn; g = np.where(~held[ha])[0]; of, j = _spread(cn[ha[g]]); q = o[st[ha[g[of]]] + j]; f = g[of]; co = (e[f] * e[q]).sum(1); ok = co > .966; f, q, co = f[ok], q[ok], co[ok]; o = np.argsort(co, kind="stable"); mate[f[o]] = q[o]
            for _ in range(60):
                far = np.where(held[ha], span - wide, np.inf)
                for _ in range(40):
                    new = np.where(held[ha] | (mate < 0), far, span + far[mate])
                    if np.array_equal(new, far): break
                    far = new
                total = np.where(mate >= 0, far[mate] + far[back], np.inf); t = (~held[ha]) & (total <= bridge)
                if not t.any(): break
                hung[ha[t]] = True; held[ha[t]] = True; held = climb(x, y, held)
        cls = np.zeros(m, int); gap = free.copy(); lower = (~level) & (over > local); cls[lower] = 4
        whole = held & ~hung
        if c:
            far = np.where(whole[ha], span - wide, np.inf)
            for _ in range(60):
                new = np.where(whole[ha] | (mate < 0), far, span + far[mate])
                if np.array_equal(new, far): break
                far = new
            A, B = far[:c], far[c:]; both = A + B - span[:c]; both = np.where(whole[ha[:c]] & whole[hb[:c]], span[:c] - wide[:c] - wide[c:], both); g = np.maximum(both, 0); one = np.isfinite(A) | np.isfinite(B); cls[k] = np.where(near[k] & one, 0, np.where(g <= local, 0, np.where(g <= bridge, 1, np.where(np.isfinite(g), 3, np.where(one, 4, 5))))); gap[k] = np.where(np.isfinite(g), g, span[:c])
        fine_ = held; every = climb(np.concatenate([a, b[level]]), np.concatenate([b, a[level]]), held); down = np.zeros(n, bool); down[b[~level]] = True; node = np.where(held, np.where(hung, 1, 0), np.where(every | down, 2, 3)); used = np.zeros(n, bool); used[E.ravel()] = True; node[~used] = 0
        cls = np.where((cls < 2) & (2 * np.minimum(ra, rb) < lines * width * (1 - 1e-6)), 2, cls); root = (node[a] == 3) & ~level; cls[root] = 5; cls[k] = np.where((cls[k] == 4) & (node[a[k]] == 3) & (node[b[k]] == 3), 5, cls[k])
        good = cls == 1; mid = (P[a] + P[b]) / 2; ends = (s.cut[a] | s.cut[b]) & ((cls == 5) | level & (cls == 4)); faults = [("island", *P[i], 0., math.pi * rn[i] ** 2, bool(s.cut[i])) for i in np.where(node == 3)[0].tolist()]
        for q, kind, l in ((4, "overhang", over), (3, "bridge", gap), (2, "thin", 2 * np.minimum(ra, rb))): i = np.where(cls == q)[0]; i = i[np.argsort(-l[i])]; faults += [(kind, *map(float, mid[j]), float(l[j]), float(2 * ra[j] * L[j]), bool(ends[j])) for j in i.tolist()]
        return StrutCheck(s, cls, node, lean, gap, up, layer, float(gap[good].max()) if good.any() else 0., faults)

    def orient(s, tries=200, best=5, **options):
        """The best directions of printing, best first: a list of checks (see `.up`, `.score`). It tries the axes, the diagonals and directions all round."""
        from itertools import product
        d = [np.array(v, float) for v in product((-1, 0, 1), repeat=3) if any(v)]; k = np.arange(tries) + .5; c = 1 - 2 * k / max(tries, 1); f = k * 2.399963; d = np.array([v / np.linalg.norm(v) for v in d] + list(np.c_[np.sqrt(1 - c * c) * np.cos(f), np.sqrt(1 - c * c) * np.sin(f), c])); names = {(0, 0, 1): "+z", (0, 0, -1): "-z", (1, 0, 0): "+x", (-1, 0, 0): "-x", (0, 1, 0): "+y", (0, -1, 0): "-y"}
        r = [s.printable(up=names.get(tuple(v.tolist()), v), **options) for v in d]; r.sort(key=lambda c: (round(c.score, 6), -abs(_up(c.up)[2]), -_up(c.up)[2])); top = _up(r[0].up)
        if r[0].score > 0:   # look closer around the best
            g = np.random.default_rng(0); near = top + g.normal(0, .12, (tries // 3, 3)); r += [s.printable(up=v / np.linalg.norm(v), **options) for v in near]; r.sort(key=lambda c: (round(c.score, 6), -abs(_up(c.up)[2])))
        return r[:best]


def _affine(q, values, lo, hi):
    """The matrix A and shift t of a position expression, q = A p + t, or None where space is bent"""
    p = np.concatenate([np.zeros((1, 3)), np.eye(3), np.random.default_rng(0).uniform(lo, hi, (12, 3))]); f = np.stack([Body(c, values=values)(p) if isinstance(c, G.Value) else np.full(len(p), float(c)) for c in (q.x, q.y, q.z)], 1).astype(float); t = f[0]; A = (f[1:4] - t).T; e = np.abs(f - (p @ A.T + t)).max(); return (A, t) if e < 1e-4 * (1 + np.abs(f).max()) and abs(np.linalg.det(A)) > 1e-12 else None


def struts(part, unit=None):
    """The struts of a body made of a lattice: from beams, voronoi, foam, cell maps, files with a beam lattice, and strut_lattice with even cells; also after move, rotate and scale, and cut by other bodies.

    Struts are trimmed to what is left of them: ends in the open are marked `cut`, ends in other solid material (a skin, a flange) `held`.
    unit: for a strut_lattice of your own cell, that cell again, (points in 0..1, pairs). Raises if the body has no struts, or if space is bent by a function: the check of layers works for those too."""
    from .lattice import FOLDED, OPEN, _unit
    b = body(part); lo, hi = (np.asarray(v, float) for v in b.extent()); v = G.inline(b.field); order = G.order([v]); users = {}
    for n in order:
        for i, x in enumerate(n.args): users.setdefault(id(x.node), []).append((n, i))
    has = {}   # nodes that depend on a lattice
    for n in order: has[id(n)] = n.op == "beamlattice" or (n.name or "").endswith(" lattice") or any(has[id(x.node)] for x in n.args)
    ev = lambda f, p: np.asarray(Body(f, values=b.values)(p), float); P, E, R, tops = [], [], [], {}; count = 0
    for n in order:
        kind = (n.name or "")[:-8] if (n.name or "").endswith(" lattice") else None
        if n.op == "beamlattice":
            s = n.args[1].node.attrs["value"]; f = _affine(n.args[0], b.values, lo, hi); top = G.Value(n, "distance", G.S)
            if f is None: continue
            A, t = f; B = np.linalg.inv(A); p = (s.nodes.astype(float) - t) @ B.T; e = s.beams.astype(int); r = s.radii.astype(float) / abs(np.linalg.det(A)) ** (1 / 3); m0 = p[e].mean(1); size = (r[:, 0] + r[:, 1]) / 2
        elif kind is not None and n.op != "beamlattice" and (kind in FOLDED or kind in OPEN or unit is not None):
            top = G.Value(n, n.outs[0][0], G.S); q = next((x.args[0] for x in G.order([top]) if x.op in ("round", "floor") and x.args[0].type == G.V), None); f = None if q is None else _affine(q, b.values, lo, hi)
            if f is None: continue
            A, t = f; B = np.linalg.inv(A); c = np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])]) @ A.T + t; i0, i1 = np.floor(c.min(0) - .01).astype(int), np.ceil(c.max(0) + .01).astype(int); k = i1 - i0
            if np.prod(k) > 2e6: raise ValueError("too many cells to list their struts")
            o = np.stack(np.meshgrid(*[np.arange(x, y) for x, y in zip(i0, i1)], indexing="ij"), -1).reshape(-1, 1, 1, 3); s = (np.asarray(_unit(kind if unit is None else unit), float)[None] + o).reshape(-1, 3); u, e = np.unique(np.round(s * 5040).astype(np.int64), axis=0, return_inverse=True); e = np.unique(np.sort(e.reshape(-1, 2), 1), axis=0); e = e[e[:, 0] != e[:, 1]]; p = (u / 5040 - t) @ B.T; r = np.zeros((len(e), 2)); m0 = p[e].mean(1); size = np.zeros(len(e))
        else: continue
        raw = top
        while len(users.get(id(top.node), [])) == 1 and top.node is not v.node:   # an offset, or a radius that is taken off later
            w, i = users[id(top.node)][0]
            if w.op not in ("subtraction", "addition") or any(has[id(x.node)] for j, x in enumerate(w.args) if j != i) or w.op == "subtraction" and i == 1: break
            top = G.Value(w, w.outs[0][0], G.S)
        r = r + (-ev(top, m0) if kind is not None and n.op != "beamlattice" else ev(raw, m0) - ev(top, m0))[:, None]; tops[id(top.node)] = 1; P.append(p); E.append(e + count); R.append(r); count += len(p)
    if not P: raise ValueError("this body has no struts that can be listed" + ("" if not any(has.values()) else ", because space is bent by a function") + "; fk.printable(part, how='layers') works for every body")
    P, E, R = np.concatenate(P), np.concatenate(E), np.concatenate(R); rest = Body(G.rebuild([v], lambda n, a: {n.outs[0][0]: G.const(1e6)} if id(n) in tops else None)[0], values=b.values)
    near = ((np.minimum(P[E[:, 0]], P[E[:, 1]]) < hi) & (np.maximum(P[E[:, 0]], P[E[:, 1]]) > lo)).all(1) & (R.min(1) > 0); gone = [E[~near]]; E, R = E[near], R[near]
    if not len(E): raise ValueError("no strut lies in the body")
    mid = P[E].mean(1); more = -np.asarray(b(mid), float) - R.mean(1); step = float(np.median(more)); R = R + step if abs(step) > 1e-3 and (np.abs(more - step) < 1e-3).mean() > .5 and R.min() + step > 0 else R   # the whole body was grown or shrunk afterwards
    T = np.linspace(0, 1, 9); r = R.mean(1); L = np.linalg.norm(P[E[:, 1]] - P[E[:, 0]], axis=1); on = lambda i, t: P[E[i, 0]] + (P[E[i, 1]] - P[E[i, 0]]) * t[:, None]; i = np.repeat(np.arange(len(E)), 9)
    def state(i, t): q = on(i, t); return np.where(ev(rest, q) < 0, 2, np.where(np.asarray(b(q), float) < .25 * r[i], 1, 0))   # 1 a free strut, 2 in other material, 0 cut away
    S = state(i, np.tile(T, len(E))).reshape(-1, 9); whole = (S == 1).all(1); n0 = len(P); held = np.zeros(n0, bool); base = None
    if (S == 2).any():
        try: base = Body(rest.field, lo, hi, values=b.values).mesh(float((hi - lo).max()) / 48, sharp=False).verts.astype(float); from scipy.spatial import ConvexHull; base = base[ConvexHull(base).vertices]
        except Exception: base = np.array([lo, hi])
    keep = S == 1; q = np.where(~whole & keep.any(1))[0]; K = keep[q]; first = K & ~np.c_[np.zeros(len(q), bool), K[:, :-1]]; last = K & ~np.c_[K[:, 1:], np.zeros(len(q), bool)]; fi, fj = np.nonzero(first); li, lj = np.nonzero(last)
    def border(i, j, side):
        """Where strut i leaves the free state next to sample j: (parameter, state beyond)"""
        out = (j == 0) if side < 0 else (j == 8); a, c = T[j].copy(), T[np.clip(j + side, 0, 8)].copy(); z = S[i, np.clip(j + side, 0, 8)]
        for _ in range(12): m = (a + c) / 2; f = state(i, m) == 1; a, c = np.where(f, m, a), np.where(f, c, m)
        end = 0. if side < 0 else 1.; return np.where(out, end, a), np.where(out, 1, z)
    t0, z0 = border(q[fi], fj, -1); t1, z1 = border(q[li], lj, 1); i = q[fi]; ok = (t1 - t0) * L[i] > r[i]; gone.append(E[i[~ok]]); solid = [E[:, k][~keep.any(1) & (S[:, 8 * k] == 2)] for k in (0, 1)] + [E[i, 0][~ok & (z0 == 2)], E[i, 1][~ok & (z1 == 2)]]; i, t0, t1, z0, z1 = i[ok], t0[ok], t1[ok], z0[ok], z1[ok]; X, ids, flags = [], [], []; cut = np.zeros(n0, bool); N = n0
    for t, z, side in ((t0, z0, 0), (t1, z1, 1)):   # next to a node: that node; otherwise a new one
        away = (t if side == 0 else 1 - t) * L[i]; same = away < .6 * r[i]; k = np.where(same, E[i, side], -1); new = np.where(~same)[0]; k[new] = N + np.arange(len(new)); N += len(new); X.append(on(i[new], t[new])); flags.append(z[new]); ids.append(k); np.logical_or.at(held, E[i[same], side], z[same] == 2); np.logical_or.at(cut, E[i[same], side], z[same] == 0)
    gone = np.concatenate(gone + [E[~keep.any(1)]]).ravel(); cut[gone] = True; held[np.concatenate(solid)] = True; cut &= ~held; flags = np.concatenate(flags); P = np.concatenate([P] + X); E2 = np.concatenate([E[whole], np.c_[ids[0], ids[1]]]).astype(int); R2 = np.concatenate([R[whole], np.stack([R[i, 0] + (R[i, 1] - R[i, 0]) * t for t in (t0, t1)], 1)]); cut = np.concatenate([cut, flags == 0]); held = np.concatenate([held, flags == 2])
    if not len(E2): raise ValueError("no strut is left in the open")
    u, i = np.unique(E2, return_inverse=True); i = i.reshape(-1, 2); P, cut, held = P[u], cut[u], held[u]
    if base is not None: rn = np.zeros(len(P)); np.maximum.at(rn, i, R2); held |= ev(rest, P) < .6 * rn; cut &= ~held   # a node whose ball reaches into other material
    away = np.zeros((len(P), 3)); k = np.where(held)[0]
    if len(k): d = ev(rest, np.concatenate([P[k] + s * 1e-2 * a for a in np.eye(3) for s in (1, -1)])).reshape(6, -1); g = np.stack([d[0] - d[1], d[2] - d[3], d[4] - d[5]], 1); away[k] = g / np.maximum(np.linalg.norm(g, axis=1), 1e-12)[:, None]
    return Struts(P, i, R2, cut, held, base, away)


# --- layer by layer
def _frame(u):
    k = int(np.argmax(np.abs(u)))
    if abs(u[k]) > 1 - 1e-12: a = [i for i in range(3) if i != k]; return np.eye(3)[a[0]], np.eye(3)[a[1]]
    e = np.cross(np.eye(3)[int(np.argmin(np.abs(u)))], u); e /= np.linalg.norm(e); return e, np.cross(u, e)


def _layers(b, layer, angle, bridge, width, up, local, pixel, lo, hi, within):
    from scipy import ndimage as nd
    u = _up(up); e1, e2 = _frame(u); e = b.extent(); lo, hi = (np.array(e[k] if v is None else v, float) for k, v in enumerate((lo, hi))); c = np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])]); a0, a1, az = c @ e1, c @ e2, c @ u
    size = max(np.ptp(a0), np.ptp(a1)); px = float(pixel or min(width / 2.5, size / 60)); step = layer * math.tan(math.radians(angle)); K = int((local + step) / px) + 1; pad = K + 1; T = 8; nt = [int(math.ceil((np.ptp(v) / px + 2 * pad + 2) / T)) for v in (a0, a1)]; n = [k * T for k in nt]
    if n[0] * n[1] > 6e7: raise ValueError(f"{n[0] * n[1]:,} pixels in a layer are too many; choose a larger pixel= or look at a piece of the part with lo= and hi=")
    x0, x1 = (a0.min() + a0.max() - (n[0] - 1) * px) / 2, (a1.min() + a1.max() - (n[1] - 1) * px) / 2; zs = np.arange(az.min() + layer / 2, az.max(), layer); at = lambda i, j, z: (x0 + i * px)[..., None] * e1 + (x1 + j * px)[..., None] * e2 + np.asarray(z, float)[..., None] * u
    ti, tj = (g.ravel() for g in np.meshgrid(np.arange(nt[0]), np.arange(nt[1]), indexing="ij")); fi, fj = (g.ravel() for g in np.meshgrid(np.arange(T), np.arange(T), indexing="ij")); reach = 1.5 * T * px * math.sqrt(.5); batch = max(1, min(64, int(4e5 / len(ti))))
    def masks():
        """The solid pixels of every layer. Tiles that are far from the surface are not looked at in detail."""
        for s in range(0, len(zs), batch):
            z = zs[s:s + batch]; d = b(at(np.tile(ti * T + (T - 1) / 2, len(z)), np.tile(tj * T + (T - 1) / 2, len(z)), np.repeat(z, len(ti)))).reshape(len(z), -1)
            for k, q in enumerate(z):
                m = np.repeat((d[k] < 0)[:, None], T * T, 1); act = np.where(np.abs(d[k]) < reach)[0]
                for r in range(0, len(act), 8192): t = act[r:r + 8192]; m[t] = (b(at((ti[t] * T)[:, None] + fi, (tj[t] * T)[:, None] + fj, np.full((len(t), T * T), q))) < 0)
                yield q, m.reshape(nt[0], nt[1], T, T).transpose(0, 2, 1, 3).reshape(n)
    oi, oj = np.meshgrid(np.arange(-K, K + 1), np.arange(-K, K + 1), indexing="ij"); od = np.hypot(oi, oj) * px; ok = od <= local + step + 1e-9; o = np.argsort(od[ok]); oi, oj, od = oi[ok][o], oj[ok][o], od[ok][o]; direct = od <= step * 1.001; debt = None; faults, longest, eight, slopes, tag, old = [], 0., np.ones((3, 3), bool), [], np.full(n, -1, 'i4'), []; same = []; wait, waited = np.zeros(n, bool), []
    def root(k):
        while same[k] != k: k = same[k]
        return k
    for z, m in masks():
        m[:pad], m[-pad:], m[:, :pad], m[:, -pad:] = False, False, False, False
        if debt is None:
            if m.any(): debt = np.where(m, np.float32(0), np.float32(np.inf))
            continue
        marked, again = [], []; zero = debt == 0; near = zero.copy()
        for i, j in zip(oi[direct][1:], oj[direct][1:]): near[pad:-pad, pad:-pad] |= zero[pad + i:n[0] - pad + i, pad + j:n[1] - pad + j]
        I, J = np.nonzero(m & ~near); new = np.where(m, np.float32(0), np.float32(np.inf))
        if len(I):
            v = np.full(len(I), np.inf, "f4")
            for i, j, l in zip(oi, oj, od): np.minimum(v, debt[I + i, J + j] + np.float32(l), out=v)
            v = np.maximum(v - np.float32(step), 0); new[I, J] = v; bad = v > local   # how far this pixel hangs over beyond the angle, added up over the layers
            if bad.any():
                Bi, Bj = I[bad], J[bad]; b0, b1 = Bi.min(), Bj.min(); loose = np.zeros((Bi.max() - b0 + 1, Bj.max() - b1 + 1), bool); loose[Bi - b0, Bj - b1] = True; lab, k = nd.label(loose, eight); debt_ = new.copy(); new[Bi, Bj] = local
                for j, q in enumerate(nd.find_objects(lab)):
                    c = lab[q] == j + 1; area = float(c.sum()) * px * px
                    if area < .25 * width * width: continue
                    w = tuple(slice(max(v_.start + o_ - 2 * pad, 0), v_.stop + o_ + 2 * pad) for v_, o_ in zip(q, (b0, b1))); C = np.zeros((w[0].stop - w[0].start, w[1].stop - w[1].start), bool); C[q[0].start + b0 - w[0].start:q[0].stop + b0 - w[0].start, q[1].start + b1 - w[1].start:q[1].stop + b1 - w[1].start] = c; C = C[:m[w].shape[0], :m[w].shape[1]]
                    if np.median(nd.maximum_filter(nd.distance_transform_edt(m[w]), 5)[C]) * 2 - 1 <= .5 * width / px: ci, cj = np.nonzero(C); new[ci + w[0].start, cj + w[1].start] = np.inf; m[ci + w[0].start, cj + w[1].start] = False; continue   # thinner than half a line: no slicer prints that, such as the lowest sliver of a round strut
                    other = m[w] & ~(debt_[w] > local); rim = nd.binary_dilation(C, eight) & other; far = nd.distance_transform_edt(~rim) * px + local + step - px if rim.any() else np.full(C.shape, 1e9);   # from the material that holds this piece
                    g = np.unravel_index(int(np.argmax(np.where(C, far, -1))), C.shape); deep = float(far[g]) if rim.any() else math.sqrt(area); spot = at(np.array(g[0] + w[0].start), np.array(g[1] + w[1].start), z)
                    if within is not None: ci, cj = np.nonzero(C); s = max(1, len(ci) // 200); cut = bool((within(at(ci[::s] + w[0].start, cj[::s] + w[1].start, np.full(len(ci[::s]), z))) > -1.5 * px - layer).any())
                    else: cut = False
                    ri, rj = np.nonzero(rim); ci, cj = np.nonzero(C); ci, cj = ci + w[0].start, cj + w[1].start
                    late = not wait[w][nd.binary_dilation(C, eight, 2 * K)].any()   # a shape that is held one layer further up only starts a layer too early: look again there
                    if late and not len(ri): new[ci, cj] = np.inf; m[ci, cj] = False; again.append((ci, cj)); continue
                    if not len(ri): new[ci, cj] = 0; faults.append(("island", *spot, math.sqrt(area), area, cut)); continue
                    angle_ = np.arctan2(rj - g[1], ri - g[0]); close = np.hypot(ri - g[0], rj - g[1]) * px <= 1.25 * (deep - local - step + px) + px; two = nd.label(rim, eight)[1] > 1
                    def gap(t): t = np.sort(t); return 2 * math.pi if len(t) < 2 else max(float(np.diff(t).max()), 2 * math.pi - float(t[-1] - t[0]))   # the widest angle without support, seen from the point farthest out
                    if gap(angle_[close]) < math.radians(220) or two and gap(angle_) < math.radians(220):   # held at opposite ends
                        new[ci, cj] = 0
                        if 2 * deep > bridge: faults.append(("bridge", *spot, 2 * deep, area, cut))
                        else: longest = max(longest, 2 * deep)
                    else:   # held at one side. One slope is found again in every layer, but counts once
                        f = tag[w][nd.binary_dilation(C, eight, K + 1)]; f = sorted({root(k_) for k_ in np.unique(f[f >= 0]).tolist()}); g = f[0] if f else len(slopes)
                        if late and not f: new[ci, cj] = np.inf; m[ci, cj] = False; again.append((ci, cj)); continue
                        marked.append((ci, cj, g))
                        v_ = debt_[w][C]; more = float(np.where(np.isfinite(v_), v_ - local, far[C] - local - step + px / 2).max())   # how much further it reaches than the layer below, beyond the angle
                        if not f: slopes.append([spot, spot, more, area, cut, z, more]); same.append(g); continue
                        for k_ in f[1:]: same[k_] = g; slopes[g][2] = max(slopes[g][2], slopes[k_][2]); slopes[g][3] += slopes[k_][3]; slopes[g][4] &= slopes[k_][4]
                        r = slopes[g]; had = r[6] if r[5] == z else 0.; r[1:] = spot, r[2] + max(more - had, 0), r[3] + area, r[4] and cut, z, max(more, had)
        for i, j, g in marked: tag[i, j] = g
        for i, j in waited: wait[i, j] = False
        for i, j in again: wait[i, j] = True
        old.append(marked); debt, waited = new, again
        if len(old) > 8:   # pixels make a slope just above the limit appear in some layers only
            for i, j, g in old.pop(0): tag[i, j] = -1
            for q in old:
                for i, j, g in q: tag[i, j] = g
    if debt is None: raise ValueError("the body is empty in this box")
    for k, (p, q, more, area, cut, _, _) in enumerate(slopes):
        if same[k] == k and more > px: faults.append(("overhang", *((p + q) / 2), local + step + more, area, cut))   # less than a pixel too far is within the error of the pixels
    faults = [(f[0], *map(float, f[1:6]), f[6]) for f in faults]; order = {k: j for j, k in enumerate(KINDS)}; faults.sort(key=lambda f: (order[f[0]], -f[5])); return Printable(faults, longest, up, layer, "layers")


def printable(part, layer=.2, angle=45., bridge=8., width=.42, up="+z", local=None, lines=1.5, how=None, within=None, skin=False, pixel=None, lo=None, hi=None):
    """What would fail if this body were printed without supports, by extrusion of filament.

    layer   height of a layer in mm
    angle   how far a wall or strut may lean from upright, in degrees
    bridge  longest straight gap in mm that the printer spans in the air between two supported ends
    width   of an extruded line
    up      direction of printing: "+z", "-x" ... or a vector
    local   how far material may hang over beyond the angle, added up along a slope, in mm: details of that size print at any angle (default: one line width)
    lines   thinnest strut, in line widths (only when struts are known)
    how     "struts": judge every strut and node of a lattice, in milliseconds. "layers": compare every layer with the one below, for any body.
            Default: struts if the body consists of nothing else, otherwise layers
    within  the body by which a lattice was cut: faults at its surface are then counted as `cut` (struts know this by themselves)
    skin    struts: take cut ends as held, as if the lattice ended on a closed skin
    pixel   layers: size of a pixel (default: 2/5 of a line);  lo, hi: a box to look at instead of the whole body

    Material counts as an island (it starts in the air), an overhang (held at one side only) or a bridge (held at opposite ends). The first layer with material lies on the plate."""
    if how not in (None, "struts", "layers"): raise ValueError("how is 'struts', 'layers' or None")
    if isinstance(part, Struts): return part.printable(angle, bridge, width, up, layer, local, lines, skin)
    b = body(part)
    if how != "layers" and lo is None and hi is None:
        try: s = struts(b)
        except ValueError:
            if how: raise
            s = None
        if s is not None and (how or s.base is None): return s.printable(angle, bridge, width, up, layer, local, lines, skin)
    return _layers(b, layer, angle, bridge, width, up, width if local is None else local, pixel, lo, hi, within)


def orient(part, how=None, tries=200, **options):
    """The directions in which a part prints best, best first: a list of checks with `.up`, `.ok` and `.faults`.

    A lattice of struts is tried in some hundred directions, any other body along the six axes. The options are those of printable."""
    if isinstance(part, Struts): return part.orient(tries, **options)
    b = body(part)
    if how != "layers":
        try: s = struts(b)
        except ValueError:
            if how: raise
            s = None
        if s is not None and (how or s.base is None): return s.orient(tries, **{k: v for k, v in options.items() if k not in ("pixel", "within", "lo", "hi")})
    r = [printable(b, up=u, how="layers", **options) for u in ("+z", "-z", "+x", "-x", "+y", "-y")]; return sorted(r, key=lambda c: (len(c.faults), sum(f[5] for f in c.faults)))
