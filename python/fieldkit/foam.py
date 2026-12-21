"""Foams that print without supports: the cells of a Voronoi foam, moved a little so that every strut can be laid down by a filament printer.

    f = fk.foam(fk.box(60, 40, 30), cell=9, radius=.6); print(f.check)      # every strut stands within 45 degrees of upright, or lies level as a short bridge

A Voronoi foam has one good property to begin with: from every inner node at least one strut leads down, so nothing starts in the air except where the foam is cut. What fails is the lean: in a random foam about six struts of ten lie between 45 degrees and level. So

 1. the cells are drawn out upwards by `stretch`, which makes all struts steeper,
 2. for every node the steepest strut below it is chosen to carry it, and the nodes are moved as little as needed until all of these stand within the angle; other struts are drawn towards upright or level, whichever is nearer,
 3. a strut that still leans too far gets a knee: it climbs at the limit angle and then runs level to its end, as a bridge between two held points,
 4. where the foam is cut, struts that would start in the air are left out, until fk.printable finds no fault."""
import math
import numpy as np
from .body import Body, body, num
from .graph import vector
from .printing import Struts, _frame, _up, struts
from .stochastic import _edges


def _points(b, size, cell, jitter, relax, seed):
    """Centres of the cells: random and evened out, or (jitter given) a body-centred arrangement shaken by jitter * cell"""
    r = np.random.default_rng(seed); lo, hi = b.extent()
    if jitter is not None:
        if not num(cell): raise ValueError("jitter needs one size of cell; leave it out for graded cells")
        a = float(cell) * 2 ** (1 / 3); n = np.ceil((hi - lo) / a).astype(int) + 3; o = (lo + hi) / 2 - n * a / 2; g = np.stack(np.meshgrid(*[np.arange(k) for k in n], indexing="ij"), -1).reshape(-1, 3); p = np.concatenate([g, g + .5]) * a + o; return p + r.uniform(-1, 1, p.shape) * jitter * cell
    if not num(cell):
        from .adaptive import pack
        return pack(b, size, seed, rounds=60 * relax)[0]
    from .stochastic import _seeds
    return _seeds(b, "volume", float(cell), size, relax, seed, None)


def _settle(P, E, tan, fixed, rounds=150, soft=.1, flatten=.3, onto=lambda X: X):
    """Moves nodes until the strut that carries each of them stands within the angle -> (points, the strut below every node or -1). onto: puts nodes that belong to the surface back on it"""
    X = P.copy(); n, m = len(P), len(E); c, s = 1 / math.hypot(1, tan), tan / math.hypot(1, tan)
    for k in range(rounds):
        a, b = E[:, 0], E[:, 1]; turn = X[a, 2] > X[b, 2]; a, b = np.where(turn, b, a), np.where(turn, a, b); d = X[b] - X[a]; w = np.hypot(d[:, 0], d[:, 1]); h = d[:, 2]; lean = np.arctan2(w, h)
        if k % 10 == 0 and k < rounds - 60:   # below every node, the strut that needs the least moving carries it
            o = np.lexsort((np.maximum(w * c - h * s, 0) + .1 * lean, b)); u, i = np.unique(b[o], return_index=True); carry = np.full(n, -1); carry[u] = o[i]; hard = np.zeros(m, bool); hard[carry[carry >= 0]] = True
        up = hard | (lean < math.radians(66)); bad = up & (w > h * tan); t = w * s + h * c; q = np.zeros((m, 3)); f = t * s / np.maximum(w, 1e-12); q[:, :2] = d[:, :2] * f[:, None]; q[:, 2] = t * c; q = q - d; flat = ~up; q[flat] = 0; q[flat, 2] = -h[flat]; q[~(bad | flat)] = 0; g = np.where(hard, 1., soft * (1 - k / rounds)); q *= g[:, None] / 2
        if not (bad & hard).any() and k > rounds - 40: break
        step = np.zeros((n, 3)); tot = np.zeros(n)
        for i, v in ((a, -q), (b, q)):
            tot += np.bincount(i, np.where((v != 0).any(1), g, 0), n)
            for j in range(3): step[:, j] += np.bincount(i, v[:, j], n)
        step *= (1.6 / np.maximum(tot, 1))[:, None]; step[fixed] = 0; X = onto(X + step + (.02 * (1 - k / rounds)) * (P - X))
    # struts that are nearly level become exactly level; after that nodes move sideways only
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    h = np.abs(X[E[:, 0], 2] - X[E[:, 1], 2]); w = np.hypot(*(X[E[:, 0]] - X[E[:, 1]])[:, :2].T); hard = np.zeros(m, bool); hard[carry[carry >= 0]] = True; flat = ~hard & (h < flatten) & (h < .2 * w); of = connected_components(coo_matrix((np.ones(int(flat.sum())), (E[flat, 0], E[flat, 1])), (n, n)), directed=False)[1]; cnt = np.bincount(of); z = np.bincount(of, X[:, 2]) / cnt; far = np.zeros(len(cnt)); np.maximum.at(far, of, np.abs(X[:, 2] - z[of])); X[:, 2] = np.where(far[of] < flatten, z[of], X[:, 2]); e = E[hard]
    for _ in range(80):
        X = onto(X); d = X[e[:, 1]] - X[e[:, 0]]; w = np.hypot(d[:, 0], d[:, 1]); over = w - np.abs(d[:, 2]) * tan; bad = over > 0
        if not bad.any(): break
        q = d[:, :2] * (np.where(bad, over + .01, 0) / np.maximum(w, 1e-12) / 2)[:, None]; tot = np.maximum(np.bincount(e.ravel(), np.repeat(bad, 2), n), 1)
        for j in range(2): X[:, j] += 1.3 * (np.bincount(e[:, 0], q[:, j], n) - np.bincount(e[:, 1], q[:, j], n)) / tot
    return X, carry


def _onto(g, Q, on):
    """Puts the nodes `on` back on the surface of g, at their height where the surface is steep enough for that. Q: the frame of the points"""
    def f(X):
        if not on.any(): return X
        X = X.copy(); q = X[on]
        for _ in range(2):
            p = q @ Q; d = g(np.concatenate([p] + [p + s * .01 * a for a in np.eye(3) for s in (1, -1)])).astype(float).reshape(7, -1); n = np.stack([d[1] - d[2], d[3] - d[4], d[5] - d[6]], 1) / .02 @ Q.T; steep = np.hypot(n[:, 0], n[:, 1]) > .5; n[steep, 2] = 0; q = q - n * np.clip(d[0] / np.maximum((n * n).sum(1), .2), -1, 1)[:, None]
        X[on] = q; return X
    return f


def _carry(P, z, nodes, held, tan, b, most):
    """Pairs (node below, node): the nearest held node inside the cone below each of `nodes`, reached through the body. z: the points with up as the last axis"""
    from scipy.spatial import cKDTree
    h = np.where(held)[0]; r = []
    if not len(h) or not len(nodes): return np.zeros((0, 2), int)
    D, near = cKDTree(z[h]).query(z[nodes], min(100, len(h)))
    for i, d, k, m in zip(nodes, np.atleast_2d(D.reshape(len(nodes), -1)), near.reshape(len(nodes), -1), most):
        v = z[i] - z[h[k]]; j = np.where((d < m) & (v[:, 2] > .3 * d) & (np.hypot(v[:, 0], v[:, 1]) <= v[:, 2] * tan))[0][:12]
        if len(j): q = P[h[k[j]]]; inside = (b((q[:, None] + (P[i] - q)[:, None] * np.linspace(.1, .9, 7)[:, None]).reshape(-1, 3)).reshape(len(j), 7) < 0).all(1); j = j[inside]
        if len(j): r.append((h[k[j[0]]], i))
    return np.array(r, int).reshape(-1, 2)


def foam(within, cell=10., radius=.6, seed=0, angle=45., bridge=8., up="+z", stretch=1.25, relax=2, jitter=None, ends="cut", skin=0., joins=None, width=.42, layer=.2):
    """A Voronoi-like foam in a body that prints without supports.

    cell     about the size of the cells: a number, or a field that makes them smaller in some places
    radius   of the struts: a number, or a field that is read at their ends
    seed     another number gives another arrangement
    angle, bridge, up, width, layer   what the printer can do, as in fk.printable
    stretch  how much longer the cells are upwards than sideways. More gives steeper struts that need less moving, and a foam that is stiffer upwards
    relax    how even the cells are: 0 purely random, 2 fairly even
    jitter   start from cells in rows (Kelvin cells, whose struts already are level or at 45 degrees) shaken by this share of their size, instead of from random cells: .1 looks regular, .35 random
    ends     "cut": struts end flush with the surface of the body, where they are held from below; "closed": no loose ends, the foam stops at its last whole struts, except for its feet on the plate
    skin     "net": struts also lie in the surface, where the walls between the cells meet it, so that the outline of the body stays visible and no strut ends free.
             Or the thickness of a closed skin around the foam: all ends grow into it, the body itself then has to be printable, and wide level ceilings rest on the foam.

    joins    another body, such as a base plate and a lid, that the foam grows into. Where they touch, the ends are held and stay

    What hangs below a surface that leans too far has nothing to stand on, so without a skin the foam ends there. The result has .graph (nodes, pairs), .struts, .check (see fk.printable) and .report."""
    if ends not in ("cut", "closed"): raise ValueError(f"ends is 'cut' or 'closed', not {ends!r}")
    if not stretch > 0: raise ValueError("stretch has to be positive")
    net = skin == "net"; skin = 0. if net else skin; b = body(within); u = _up(up); e1, e2 = _frame(u); e1 = e1 if np.dot(np.cross(e1, e2), u) > 0 else -e1; Q = np.array([e1, e2, u]); k = float(stretch); size = (lambda p: np.full(len(p), float(cell))) if num(cell) else (lambda p: np.maximum(Body(cell, values=b.values)(p).astype(float), 1e-6)); rad = (lambda p: np.full(len(p), float(radius))) if num(radius) else (lambda p: np.maximum(Body(radius, values=b.values)(p).astype(float), 1e-3))
    world = lambda q: (q * (1, 1, k)) @ Q; lo, hi = b.extent(); c = np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])]) @ Q.T / (1, 1, k); W = b.at(lambda p: vector(*[p.x * Q[0, i] + p.y * Q[1, i] + p.z * (k * Q[2, i]) for i in range(3)]), c.min(0), c.max(0))   # the body with up = z and squeezed, so that even cells there are drawn out here
    small = k ** (-1 / 3); p = _points(W, lambda q: size(world(q)) * small, cell if not num(cell) else float(cell) * small, jitter, relax, seed); lo, hi = W.extent(); join = None if joins is None else body(joins)
    if net:   # struts along the walls of the cells in the surface; not where another body closes it anyway
        from .stochastic import _straighten, voronoi
        g = b.offset(-float(np.min(rad(world(p))))); to = lambda B: B.at(lambda q: vector(*[q.x * Q[0, i] + q.y * Q[1, i] + q.z * (k * Q[2, i]) for i in range(3)]), c.min(0), c.max(0)); V, E = voronoi(to(g), float(size(world(p)).mean()), .1, seeds=p, clip="conforming", inset=0, prune=False).graph; E = _straighten(V, E, np.zeros(0, int), .8 * float(np.min(rad(world(p))))); outer = lambda X: np.abs(g(X)) < .1
        if join is not None: j = join.offset(1.5 * float(np.max(rad(world(p)))))(world(V)) < 0; E = E[~(j[E] & outer(world(V))[E]).all(1)]
    else: V, E, _ = _edges(p, lo, hi)
    pad = 1.2 * float(size(world(p[:50000])).max()); s = V[E]; E = E[((s.min(1) < hi + pad) & (s.max(1) > lo - pad)).all(1)]; far = (V < lo - 3 * pad) | (V > hi + 3 * pad); E = E[~far.any(1)[E].any(1)]; i, E = np.unique(E, return_inverse=True); P = V[i] * (1, 1, k); E = E.reshape(-1, 2)
    # nodes closer than the struts are thick become one
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    r = rad(P @ Q); l = np.linalg.norm(P[E[:, 0]] - P[E[:, 1]], axis=1); j = l < 1.2 * np.minimum(r[E[:, 0]], r[E[:, 1]]); of = connected_components(coo_matrix((np.ones(int(j.sum())), (E[j, 0], E[j, 1])), (len(P),) * 2), directed=False)[1]; n = np.bincount(of); P = np.stack([np.bincount(of, P[:, a]) / n for a in range(3)], 1); E = np.unique(np.sort(of[E], 1), axis=0); E = E[E[:, 0] != E[:, 1]]; first = P.copy(); tan = math.tan(math.radians(angle - .5)); deg = np.bincount(E.ravel(), minlength=len(P)); onto = _onto(g, Q, outer(P @ Q)) if net else lambda X: X; P, carry = _settle(P, E, tan, deg < 3, onto=onto); moved = np.linalg.norm(P - first, axis=1)
    # nodes that nothing carries, a handful, get a strut down to the nearest node inside the cone below them
    from scipy.spatial import cKDTree
    a, c = E[:, 0], E[:, 1]; turn = P[a, 2] > P[c, 2]; a, c = np.where(turn, c, a), np.where(turn, a, c); d = P[c] - P[a]; ok = (d[:, 2] > .02) & (np.hypot(d[:, 0], d[:, 1]) <= d[:, 2] * math.tan(math.radians(angle))); has = np.zeros(len(P), bool); has[c[ok]] = True; bare = np.where(~has & (deg >= 3))[0]; extra = []
    if len(bare):
        _, near = cKDTree(P).query(P[bare], min(80, len(P))); v = P[bare][:, None] - P[near]; good = (v[..., 2] > .8 * float(rad(P[:1] @ Q)[0])) & (np.hypot(v[..., 0], v[..., 1]) <= v[..., 2] * tan); j = np.argmax(good, 1); some = good.any(1); extra = np.c_[near[some, j[some]], bare[some]]; E = np.concatenate([E, extra])
    # knees
    a, c = E[:, 0], E[:, 1]; turn = P[a, 2] > P[c, 2]; a, c = np.where(turn, c, a), np.where(turn, a, c); d = P[c] - P[a]; w = np.hypot(d[:, 0], d[:, 1]); h = d[:, 2]; ok = w <= h * math.tan(math.radians(angle)); level = h <= .01; bent = ~ok & ~level; f = np.where(bent, h * tan / np.maximum(w, 1e-12), 0); q = np.where(bent)[0]; N = P[a[q]] + np.c_[d[q, :2] * f[q, None], h[q]]; ids = len(P) + np.arange(len(q)); keep = np.where(~bent)[0]; new = np.concatenate([np.c_[a[keep], c[keep]], np.c_[a[q], ids], np.c_[ids, c[q]]]); X = np.concatenate([P, N]) @ Q
    from .cad import beams
    raw = beams(X, new, float(radius) if num(radius) else rad(X), name="foam"); shell = b - b.offset(-skin) if skin else None; shell = shell if join is None else join if shell is None else shell | join; solid = raw & b if shell is None else (raw & b) | shell; S = struts(solid); opt = dict(angle=angle, bridge=bridge - .06 * bridge, width=width, up=up, layer=layer, lines=0, local=.5 * width); total = float(S.length.sum()); plate = None; added = len(extra)
    if S.base is None: z = S.nodes @ u; plate = float((np.array([[x, y, z_] for x in (b.lo[0], b.hi[0]) for y in (b.lo[1], b.hi[1]) for z_ in (b.lo[2], b.hi[2])]) @ u).min()) if np.isfinite(np.r_[b.lo, b.hi]).all() and np.abs(u).max() > 1 - 1e-9 else float(z.min()); foot = S.cut & (z < plate + 2 * layer); plate = plate if foot.any() else float(z.min())
    tried = set()
    while True:   # leave out what cannot stand: first the struts that begin at the cut, then a new strut for the nodes they carried, and only then the rest
        c = S.printable(plate=plate, **opt); air = c.node == 3; bad = (air & S.cut)[S.pairs].any(1)
        if not bad.any():
            z = S.nodes @ Q.T; go = [i for i in np.where(air)[0].tolist() if tuple(S.nodes[i]) not in tried]; tried |= {tuple(S.nodes[i]) for i in go}; new = _carry(S.nodes, z, go, c.node < 2, tan, b, 1.6 * size(S.nodes[go]) if go else None)
            if len(new): S = Struts(S.nodes, np.concatenate([S.pairs, new]), np.concatenate([S.radius, np.stack([rad(S.nodes[new[:, k]]) for k in (0, 1)], 1)]), S.cut, S.held, S.base, S.away); added += len(new); continue
            bad = (c.strut > 2) | air[S.pairs].any(1)
        if ends == "closed":
            z = S.nodes @ u; foot = S.cut & (z < plate + 2 * layer) if plate is not None else np.zeros(len(z), bool); near = (b(S.nodes) > -.9 * np.bincount(S.pairs.ravel(), S.radius.ravel(), len(S.nodes)) / np.maximum(np.bincount(S.pairs.ravel(), minlength=len(S.nodes)), 1)) & ~foot & ~S.held; bad |= near[S.pairs].any(1); deg = np.bincount(S.pairs.ravel(), minlength=len(S.nodes)); bad |= ((deg == 1) & ~foot & ~S.held)[S.pairs].any(1)
        if not bad.any():
            g = connected_components(coo_matrix((np.ones(len(S.pairs)), (S.pairs[:, 0], S.pairs[:, 1])), (len(S.nodes),) * 2), directed=False)[1]
            if S.held.any(): g[np.isin(g, g[S.held])] = g[S.held][0]   # the skin or the other body joins them
            t = np.bincount(g[S.pairs[:, 0]], S.length); bad = g[S.pairs[:, 0]] != np.argmax(t)
            if not bad.any(): break
        if bad.all(): raise ValueError("nothing is left that can stand: use smaller cells, a longer bridge, or a skin")
        S = S.pick(~bad)
    r = beams(S.nodes, S.pairs, S.radius, name="foam"); r = r & b if shell is None else (r & b) | shell; r = r.named("foam"); r.graph, r.seeds, r.struts, r.check = (S.nodes, S.pairs), world(p), S, S.printable(plate=plate, **(opt | {"lines": 1.5, "bridge": bridge, "local": width}))
    r.report = {"moved": float(np.sqrt((moved ** 2).mean())), "knees": len(q) / len(E), "added": added, "left_out": 1 - float(S.length.sum()) / total, "level": r.check.share["bridge"]}; return r
