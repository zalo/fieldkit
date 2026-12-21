"""Stochastic lattices: struts along the edges of Voronoi cells, and a net of struts where the walls of the cells meet the surface of the part.

    scan  = fk.mesh("armadillo.obj")
    inner = fk.voronoi(scan, cell=8, radius=.5, clip="conforming")                    # struts inside, closed by a net that lies on the surface
    fan   = fk.voronoi(scan, cell=8, radius=.5, clip="conforming", seeds="surface")   # one cell for each patch of the surface: large open patches, long struts inside
    net   = fk.voronoi(scan, cell=8, radius=.5, clip="surface")                       # the net alone

The result is a graph of struts that share their end points. It is stored as a 3MF beam lattice, and `.graph` holds its nodes and pairs."""
import math
import numpy as np
from .body import Body, body, num
from .graph import Value

CLIP = ("cut", "trimmed", "conforming", "surface", "unconstrained")


def _seeds(b, how, cell, size, relax, seed, count):
    r = np.random.default_rng(seed); lo, hi = b.extent()
    if isinstance(how, Body):
        from .pattern import scatter
        return scatter(how, size, seed, rounds=30 * relax, where=b.offset(cell if num(cell) else float(size(b.mesh(sharp=False).verts[:20000]).max())))[0]
    if not isinstance(how, str):
        p = np.asarray(how, float)
        if p.ndim != 2 or p.shape[1] != 3 or len(p) < 4: raise ValueError("seeds is 'volume', 'surface', a body or an array (n, 3) of at least four points")
        return p
    if how == "surface":
        from .pattern import scatter
        return scatter(b, size, seed, rounds=30 * relax)[0]
    if how != "volume": raise ValueError(f"seeds is 'volume', 'surface', a body or an array of points, not {how!r}")
    if not num(cell):
        from .adaptive import pack
        return pack(b, size, seed, rounds=60 * relax)[0]
    from scipy.spatial import cKDTree
    pad = 1.5 * float(cell); lo, hi = lo - pad, hi + pad; n = int(np.prod((hi - lo) / cell))
    if n > 400000: raise ValueError(f"{n:,} cells are too many; use a larger cell")
    p = r.uniform(lo, hi, (max(n, 8), 3))
    for _ in range(relax): q = r.uniform(lo, hi, (len(p) * 24, 3)); i = cKDTree(p).query(q, workers=-1)[1]; w = np.bincount(i, minlength=len(p)); s = np.stack([np.bincount(i, q[:, k], len(p)) for k in range(3)], 1); p = np.where(w[:, None] > 0, s / np.maximum(w, 1)[:, None], p)
    return p


def _edges(p, lo, hi):
    """Edges of the Voronoi cells: (points, pairs, the three seeds around each edge). Far guards make every edge near the box finite."""
    from scipy.spatial import Voronoi
    m, R = (lo + hi) / 2, 12 * float(np.linalg.norm(hi - lo)); k = np.arange(24) + .5; z = 1 - k / 12; a = k * 2.399963; guard = m + R * np.c_[np.sqrt(1 - z * z) * np.cos(a), np.sqrt(1 - z * z) * np.sin(a), z]; v = Voronoi(np.concatenate([p, guard]))
    n = np.array([len(f) for f in v.ridge_vertices]); f = np.concatenate([np.asarray(f) for f in v.ridge_vertices]); start = np.concatenate([[0], np.cumsum(n)[:-1]]); nxt = np.arange(len(f)) + 1; nxt[start + n - 1] = start; e = np.sort(np.c_[f, f[nxt]], 1); of = np.repeat(np.arange(len(n)), n); ok = e[:, 0] >= 0; e, of = e[ok], of[ok]; o = np.lexsort((e[:, 1], e[:, 0])); e, of = e[o], of[o]
    first = np.concatenate([[True], (e[1:] != e[:-1]).any(1)]); at = np.where(first)[0]; q = v.ridge_points[of]; a, c = q.min(1), q.max(1); low = np.minimum.reduceat(a, at); high = np.maximum.reduceat(c, at); s = np.add.reduceat(a + c, at); mid = s // np.maximum(np.diff(np.concatenate([at, [len(e)]])), 1); k = np.diff(np.concatenate([at, [len(e)]])); mid = np.where(k == 3, s // 2 - low - high, -1); return v.vertices, e[first], np.c_[low, mid, high]


def _net(m, p):
    """Curves in which the walls of the cells cross a mesh: (points, pairs, {three seeds: points where three cells meet})"""
    from scipy.spatial import cKDTree
    V, T = m.verts.astype(float), m.tris.astype(np.int64); L = cKDTree(p).query(V, workers=-1)[1]; l = L[T]; hit = (l[:, 0] != l[:, 1]) | (l[:, 1] != l[:, 2]); T, l = T[hit], l[hit]
    if not len(T): return np.zeros((0, 3)), np.zeros((0, 2), int), np.zeros((0, 3), int), np.zeros(0, int)
    i, j = T[:, [0, 1, 2]].ravel(), T[:, [1, 2, 0]].ravel(); a, c = np.minimum(i, j), np.maximum(i, j); cut = L[a] != L[c]; key = a * len(V) + c; u, back = np.unique(key[cut], return_inverse=True); a, c = u // len(V), u % len(V); f = lambda x: ((x - p[L[a]]) ** 2).sum(1) - ((x - p[L[c]]) ** 2).sum(1); fa, fc = f(V[a]), f(V[c]); t = np.clip(fa / np.where(fa == fc, 1, fa - fc), 0, 1); X = V[a] + (V[c] - V[a]) * t[:, None]
    node = np.full(len(cut), -1); node[cut] = back; node = node.reshape(-1, 3); three = cut.reshape(-1, 3).all(1); two = ~three; q = np.sort(node[two], 1)[:, 1:]; t3, l3, n3 = T[three], l[three], node[three]
    if len(t3):   # the point of the triangle that is equally far from three seeds
        A, B, C = V[t3[:, 0]], V[t3[:, 1]], V[t3[:, 2]]; s = [p[l3[:, k]] for k in range(3)]; row = lambda k: (2 * ((s[k] - s[0]) * (B - A)).sum(1), 2 * ((s[k] - s[0]) * (C - A)).sum(1), (s[k] ** 2).sum(1) - (s[0] ** 2).sum(1) - 2 * ((s[k] - s[0]) * A).sum(1)); (a1, b1, c1), (a2, b2, c2) = row(1), row(2); d = a1 * b2 - a2 * b1; d = np.where(np.abs(d) < 1e-12, 1e-12, d); x, y = np.clip((c1 * b2 - c2 * b1) / d, .02, .96), np.clip((a1 * c2 - a2 * c1) / d, .02, .96); k = np.maximum(x + y, .98) / .98; Y = A + (B - A) * (x / k)[:, None] + (C - A) * (y / k)[:, None]
        o = len(X) + np.arange(len(Y)); return np.concatenate([X, Y]), np.concatenate([q] + [np.c_[n3[:, k], o] for k in range(3)]), np.sort(l3, 1), o
    return X, q, np.zeros((0, 3), int), np.zeros(0, int)


def _straighten(P, E, hold, tol):
    """Fewer, longer pieces along the curves of a graph, within a tolerance. hold: points that stay."""
    n = len(P); deg = np.bincount(E.ravel(), minlength=n); i = np.concatenate([E[:, 0], E[:, 1]]); j = np.concatenate([E[:, 1], E[:, 0]]); o = np.argsort(i, kind="stable"); to = j[o].tolist(); at = np.concatenate([[0], np.cumsum(deg)]).tolist(); stop = (deg != 2); stop[hold] = True; stop = stop.tolist(); seen = bytearray(n); out = []
    def walk(a, b):
        c = [a, b]
        while not stop[b]:
            seen[b] = 1; k = at[b]; q = to[k] if to[k] != a else to[k + 1]; a, b = b, q; c.append(b)
            if b == c[0]: break
        return c
    def thin(c):
        q = P[c]; keep = {0, len(c) - 1}; todo = [(0, len(c) - 1)]
        if c[0] == c[-1]: k = int(np.argmax(((q - q[0]) ** 2).sum(1))); keep.add(k); todo = [(0, k), (k, len(c) - 1)]
        while todo:
            s, e = todo.pop()
            if e - s < 2: continue
            d = q[e] - q[s]; r = q[s + 1:e] - q[s]; h = np.clip(r @ d / max(d @ d, 1e-30), 0, 1); w = ((r - h[:, None] * d) ** 2).sum(1); k = int(np.argmax(w))
            if w[k] > tol * tol: k += s + 1; keep.add(k); todo += [(s, k), (k, e)]
        k = sorted(keep); out.extend(zip([c[x] for x in k[:-1]], [c[x] for x in k[1:]]))
    for s in np.where(np.array(stop) & (deg > 0))[0].tolist():
        for k in range(at[s], at[s + 1]):
            b = to[k]
            if stop[b]:
                if s < b: out.append((s, b))
            elif not seen[b]: thin(walk(s, b))
    for s in np.where(deg == 2)[0].tolist():
        if not stop[s] and not seen[s]: seen[s] = 1; thin(walk(s, to[at[s]]))   # closed curves without a junction
    return np.array(out, int).reshape(-1, 2)


def voronoi(within, cell=10., radius=.5, seed=0, relax=2, clip="cut", seeds="volume", inset=None, prune=True, h=None):
    """A stochastic lattice: struts along the edges of Voronoi cells, bounded by a body.

    cell     about the size of the cells: a number, or a field that makes them smaller in some places
    radius   of the struts: a number, a parameter, or a field that is read at their ends
    seed     another number gives another arrangement
    relax    how even the cells are: 0 purely random, 2 fairly even, 10 nearly regular
    clip     "cut": struts end flush with the surface of the body
             "trimmed": struts end at the surface
             "conforming": and a net of struts lies on the surface where the walls between cells meet it, so that no strut ends free
             "surface": the net alone
             "unconstrained": every strut in the box of the body
    seeds    "volume": cells all through the body
             "surface": one cell for each patch of the surface. Struts below it stand upright on it, which cushions well.
             another body: cells on its surface. With the middle of a thin wall, all struts run straight across the wall: voronoi(wall, 7, .5, clip="conforming", seeds=skin.offset(3))
             or your own points (n, 3)
    inset    how far below the surface the middle of the net lies. Default: the radius, so that the struts touch the surface from inside; -radius puts them on the outside, 0 half in.
    prune    leave out struts that are not connected to the largest part
    h        size of the triangles on which the net is found (default: a twelfth of the smallest cell)"""
    from .cad import beams
    b = body(within); live = radius if isinstance(radius, Value) and (radius.node.tag or "").startswith("param") else None; radius = radius if live is None else float(b.values.get(live.node.name, live.node.attrs["value"]))
    if clip not in CLIP: raise ValueError(f"clip is one of {', '.join(CLIP)}, not {clip!r}")
    size = (lambda p: np.full(len(p), float(cell))) if num(cell) else (lambda p: np.maximum(Body(cell, values=b.values)(p).astype(float), 1e-6)); rad = (lambda p: np.full(len(p), float(radius))) if num(radius) else (lambda p: np.maximum(Body(radius, values=b.values)(p).astype(float), 1e-3))
    deep = clip in ("trimmed", "conforming", "surface"); g = b.offset(-(radius if inset is None else inset)) if deep and not (num(inset) and inset == 0) else b; lo, hi = b.extent(); p = _seeds(g if isinstance(seeds, str) and seeds == "surface" else b, seeds, cell, size, relax, seed, None); span = float((hi - lo).max())
    P = np.zeros((0, 3)); E = np.zeros((0, 2), int); hold = np.zeros(0, int); K3 = np.zeros((0, 3), int); lone = 0
    if deep:
        q = g.mesh(span / 60, sharp=False).verts; small = float(size(q).min()); h = float(h or min(small / 12, span / 60)); m = g.mesh(h, sharp=False)
        if clip != "trimmed":
            P, E, K3, hold = _net(m, p); lone = len(P); e = .05 * h
            for _ in range(2): d = g(np.concatenate([P] + [P + s * e * a for a in np.eye(3) for s in (1, -1)])).astype(float).reshape(7, -1); n = np.stack([d[1] - d[2], d[3] - d[4], d[5] - d[6]], 1) / (2 * e); P = P - n * np.clip(d[0] / np.maximum((n * n).sum(1), .3), -.5 * h, .5 * h)[:, None]   # from the triangles to the surface itself
    if clip != "surface":
        V, e, key = _edges(p, lo, hi); pad = float(size(p[:50000]).max()); s = V[e]; near = ((s.min(1) < hi + pad) & (s.max(1) > lo - pad)).all(1); e, key, s = e[near], key[near], s[near]
        if clip == "unconstrained": near = ((s > lo) & (s < hi)).all((1, 2)); u, i = np.unique(e[near], return_inverse=True); P, E = V[u], i.reshape(-1, 2)
        elif clip == "cut": near = b(s.mean(1)) < np.linalg.norm(s[:, 0] - s[:, 1], axis=1) / 2 + rad(s.mean(1)); u, i = np.unique(e[near], return_inverse=True); P, E = V[u], i.reshape(-1, 2)
        else:   # follow each edge through the body
            keep = g(s.mean(1)) < np.linalg.norm(s[:, 0] - s[:, 1], axis=1) / 2; e, key, s = e[keep], key[keep], s[keep]; l = np.linalg.norm(s[:, 1] - s[:, 0], axis=1); k = np.clip(np.ceil(l / (1.5 * h)).astype(int), 2, 4000); of = np.repeat(np.arange(len(e)), k + 1); a = np.cumsum(k + 1) - (k + 1); t = (np.arange(len(of)) - a[of]) / k[of]; on = lambda i, t: s[i, 0] + (s[i, 1] - s[i, 0]) * t[:, None]; d = g(on(of, t)).astype(float); step = np.where((of[1:] == of[:-1]) & ((d[1:] < 0) != (d[:-1] < 0)))[0]; i, x0, x1, f0 = of[step], t[step].copy(), t[step + 1].copy(), d[step] < 0
            for _ in range(16): x = (x0 + x1) / 2; w = (g(on(i, x)) < 0) == f0; x0, x1 = np.where(w, x, x0), np.where(w, x1, x)
            X = on(i, (x0 + x1) / 2); id = len(P) + np.arange(len(X))
            if len(K3) and len(X):   # an edge leaves the body where three patches of the net meet: use the same point
                from scipy.spatial import cKDTree
                D, near = cKDTree(P[hold]).query(X, 4); near = np.minimum(near, len(hold) - 1); same = (K3[near] == key[i][:, None]).all(2) & (D < 6 * h); any_ = same.any(1); j = np.argmax(same, 1); id = np.where(any_, hold[near[np.arange(len(X)), j]], id); P[id[any_]] = X[any_]; far = ~any_; w = cKDTree(P[:lone]).query(X[far])[1] if far.any() else np.zeros(0, int); E = np.concatenate([E, np.c_[id[far], w]]); hold = np.concatenate([hold, w])   # no such point where cells barely touch: a short strut leads to the net
            u, w = np.unique(e, return_inverse=True); w = w.reshape(-1, 2); o = len(P) + len(X); P = np.concatenate([P, X, V[u]]); inside = d[a] < 0; end = [[] for _ in range(len(e))]
            for q, n in zip(i.tolist(), id.tolist()): end[q].append(n)
            new = []
            for q in range(len(e)):
                c = ([o + w[q, 0]] if inside[q] else []) + end[q]
                if len(c) % 2: c.append(o + w[q, 1])
                new += [(c[z], c[z + 1]) for z in range(0, len(c), 2)]
            E = np.concatenate([E, np.array(new, int).reshape(-1, 2)])
    E = E[E[:, 0] != E[:, 1]]
    if not len(E): raise ValueError("no strut lies in the body; use smaller cells or a smaller inset")
    if lone: E = np.unique(np.sort(E, 1), axis=0); E = _straighten(P, E, hold, .12 * float(rad(P[:lone]).min()))
    if prune and clip not in ("cut", "unconstrained"):
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        c = connected_components(coo_matrix((np.ones(len(E)), (E[:, 0], E[:, 1])), (len(P),) * 2), directed=False)[1]; w = np.bincount(c[E[:, 0]], np.linalg.norm(P[E[:, 0]] - P[E[:, 1]], axis=1)); E = E[c[E[:, 0]] == np.argmax(w)]
    u, i = np.unique(E, return_inverse=True); P, E = P[u], i.reshape(-1, 2); thin = 1e-3 * radius if live is not None else 0; r = beams(P, E, thin or (float(radius) if num(radius) else rad(P)), name="voronoi"); r = Body(r.field + thin - live, name="voronoi") if thin else r; r = r & b if clip == "cut" else r; r.graph, r.seeds = (P, E), p; return r
