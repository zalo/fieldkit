"""From a person to a part (beta): anchor points that set a size around them, bodies from measured points, and a change of shape that carries points of one body to points of another."""
import numpy as np
from . import graph as G
from .graph import Value, pos, vector, norm, maximum
from .body import Body, body, num


def anchors(points, other, name="anchors"):
    """A field for a cell size, a radius or a wall that is set at points and fades to `other` around them.

    points   rows (x, y, z, value, range): the value at the point, and the distance in mm at which nothing of it is left
    other    the value far from all points: a number, a parameter or a field

        cell = fk.anchors([(25, 0, 0, 6, 45), (190, 5, 0, 7, 50)], 14)       # small cells under heel and ball
        sole = fk.voronoi(body, cell, .9, clip="conforming")"""
    top, low = 0., 0.
    for r in points:
        if len(r) != 5: raise ValueError("a row of points is (x, y, z, value, range)")
        x, y, z, v, far = r
        if num(far) and far <= 0: raise ValueError("a range has to be larger than 0")
        d = pos - vector(x, y, z); w = maximum(1 - G.dot(d, d) / (G.lift(far) * far), 0.); w = w * w; w = w / (1.000001 - w); top, low = top + w * v, low + w   # at a point its own weight outdoes all others
    f = (top + other) / (low + 1) if len(points) else G.lift(other); return f.named(name) if isinstance(f, Value) else f


class Morph:
    """A smooth change of shape that takes the points `a` exactly to the points `b` (thin-plate spline). Far away it goes over into a straight stretch and turn.

        m = fk.morph(last_marks, foot_marks);  wider = m(last)                # a body
        shoe = m.struts(standard)                                            # a body of struts, which keep their thickness;  m.points(P) for points

    smooth   for marks that are not exact: larger numbers follow them less closely (0: exactly)
    Changing a body stretches everything in it, walls too. Distances stay on the safe side: offsets of the result are a little smaller than asked for, by the stretch (`.stretch`)."""
    def __init__(s, a, b, smooth=0.):
        s.a, s.b = np.array(a, float).reshape(-1, 3), np.array(b, float).reshape(-1, 3); s.smooth = float(smooth)
        if len(s.a) != len(s.b) or len(s.a) < 4: raise ValueError("a and b need the same number of points, at least four")
        s.mid, s.size = s.b.mean(0), max(float(np.ptp(s.b, axis=0).max()), 1e-9); s._solve(s.a, s.b); s.w = s._solve(s.b, s.a); s.stretch = None
    def _solve(s, x, y):
        x = (x - s.mid) / s.size; n = len(x); K = np.linalg.norm(x[:, None] - x[None], axis=2)
        if (K + np.eye(n)).min() < 1e-9: raise ValueError("two marks lie in one place")
        q = np.c_[np.ones(n), x]
        if np.linalg.svd(q, compute_uv=False)[-1] < 1e-4 * n ** .5: raise ValueError("the marks lie in one plane; add one off it")
        M = np.block([[K - s.smooth * np.eye(n), q], [q.T, np.zeros((4, 4))]]); return np.linalg.solve(M, np.r_[y, np.zeros((4, 3))])
    def back(s, p, slope=False):
        """Where points of the new shape came from; with slope also the derivative (n, 3, 3)"""
        p = np.asarray(p, float).reshape(-1, 3); r = []; J = []; n = len(s.b)
        for q in np.array_split((p - s.mid) / s.size, max(len(p) // 20000, 1)):
            d = q[:, None] - ((s.b - s.mid) / s.size)[None]; k = np.linalg.norm(d, axis=2); r.append(k @ s.w[:n] + s.w[n] + q @ s.w[n + 1:])
            if slope: J.append(np.einsum("nmi,mj->nji", d / np.maximum(k, 1e-12)[..., None], s.w[:n]) + s.w[n + 1:].T)
        return (np.concatenate(r), np.concatenate(J) / s.size) if slope else np.concatenate(r)
    def points(s, p):
        """Points of the old shape carried to the new one"""
        p = np.asarray(p, float).reshape(-1, 3); n = len(s.a); q = (s.a - s.mid) / s.size; w = s._solve(s.a, s.b)   # first guess: the spline the other way round
        x = np.concatenate([np.linalg.norm(u[:, None] - q[None], axis=2) @ w[:n] + w[n] + u @ w[n + 1:] for u in np.array_split((p - s.mid) / s.size, max(len(p) // 20000, 1))])
        for _ in range(60):
            y, J = s.back(x, True); e = p - y; d = np.linalg.solve(J, e[..., None])[..., 0]; l = np.linalg.norm(d, axis=1, keepdims=True); x = x + d * np.minimum(1, .2 * s.size / np.maximum(l, 1e-30))
            if float(np.abs(e).max()) < 1e-7 * s.size: break
        else: raise ValueError("the change of shape folds; move the marks less, or raise smooth")
        return x
    def struts(s, part):
        """A body made of struts (voronoi, wrap(...).lattice, beams), carried over by its nodes: cells stretch, struts keep their thickness. Colour, offsets and everything that is not a strut are left behind."""
        from .cad import beams, sources
        q = [x for x in sources(body(part)) if x.kind == "beamlattice"]
        if not q: raise ValueError("this body has no struts with nodes; use the change of shape on the body itself")
        o = np.cumsum([0] + [len(x.nodes) for x in q]); return beams(s.points(np.concatenate([x.nodes for x in q])), np.concatenate([x.beams.astype(np.int64) + k for x, k in zip(q, o)]), np.concatenate([x.radii for x in q]), name=part.name)
    def __call__(s, part):
        b = body(part); lo, hi = b.extent(); g = [np.linspace(l, h, 9) for l, h in zip(lo, hi)]; g = np.stack(np.meshgrid(*g, indexing="ij"), -1).reshape(-1, 3); x = s.points(g); pad = .02 * s.size; l, h = x.min(0) - pad, x.max(0) + pad
        t = np.stack(np.meshgrid(*[np.linspace(u, v, 25) for u, v in zip(l, h)], indexing="ij"), -1).reshape(-1, 3); y, J = s.back(t, True); near = ((y >= lo - pad) & (y <= hi + pad)).all(1); J = J[near]
        if np.linalg.det(J).min() <= 0: raise ValueError("the change of shape folds inside the body; move the marks less, or raise smooth")
        s.stretch = float(np.linalg.svd(J, compute_uv=False)[:, 0].max()); n = len(s.b)
        if n <= 40:
            q = (pos - s.mid.tolist()) / s.size; f = None; W = s.w
            for c, w in zip(((s.b - s.mid) / s.size).tolist(), W[:n].tolist()): k = norm(q - G.lift(c)); k = vector(k * w[0], k * w[1], k * w[2]); f = k if f is None else f + k
            for i, c in enumerate((q.x, q.y, q.z)): w = W[n + 1 + i].tolist(); f = f + vector(c * w[0], c * w[1], c * w[2])
            f = f + G.lift(W[n].tolist())
        else:   # many marks: the shift on a grid
            from .points import field_from_grid
            c = float((h - l).max()) / 90; k = np.maximum(np.ceil((h - l) / c).astype(int) + 1, 2); g = np.stack(np.meshgrid(*[np.linspace(u, v, m) for u, v, m in zip(l, h, k)], indexing="ij"), -1); f = pos + field_from_grid((s.back(g) - g.reshape(-1, 3)).reshape(*k, 3), l, h, "shift")
        return b.at(f, l, h, scale=1 / s.stretch)


def morph(a, b, smooth=0.): return Morph(a, b, smooth)
morph.__doc__ = Morph.__doc__


def read_points(path):
    """Points of a scan and their normals, or None: PLY, OBJ, or text with x y z (nx ny nz) in columns"""
    q = str(path).lower()
    if q.endswith(".ply"):
        from .source import read_ply
        d = read_ply(path)[2]; return np.stack([d[k] for k in "xyz"], 1).astype(float), np.stack([d[k] for k in ("nx", "ny", "nz")], 1).astype(float) if "nx" in d else None
    if q.endswith(".obj"):
        from .source import read_obj
        return read_obj(path)[0].astype(float), None
    rows = []
    for l in open(path, errors="replace"):
        try: r = [float(x) for x in l.replace(",", " ").replace(";", " ").split()]
        except ValueError: continue
        if len(r) >= 3: rows.append(r)
    if not rows: raise ValueError(f"no points in {path}")
    n = min(map(len, rows)); t = np.array([r[:n] for r in rows]); N = t[:, 3:6] if n >= 6 else None; return t[:, :3], N if N is not None and np.allclose(np.linalg.norm(N, axis=1), 1, atol=.02) else None


def _normals(P, tree, near=12):
    """Normals from the neighbours, all pointing out: signs are handed on from the highest point, first where neighbours are nearly parallel"""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import minimum_spanning_tree, breadth_first_order, connected_components
    I = tree.query(P, near, workers=-1)[1]; d = P[I] - P[I].mean(1, keepdims=True); N = np.linalg.eigh(np.einsum("nki,nkj->nij", d, d))[1][:, :, 0]; i, j = np.repeat(np.arange(len(P)), near - 1), I[:, 1:].ravel(); w = 1.0001 - np.abs((N[i] * N[j]).sum(1)); t = minimum_spanning_tree(coo_matrix((w, (np.minimum(i, j), np.maximum(i, j))), (len(P),) * 2).tocsr()); k, lab = connected_components(t, directed=False)
    for c in range(k):   # every piece from its own highest point
        m = np.flatnonzero(lab == c); top = m[np.argmax(P[m, 2])]; N[top] *= 1 if N[top, 2] >= 0 else -1; order, pre = breadth_first_order(t, top, directed=False)
        flip = np.ones(len(P)); q = np.sign((N[order[1:]] * N[pre[order[1:]]]).sum(1)); q[q == 0] = 1
        for a, b, s in zip(order[1:].tolist(), pre[order[1:]].tolist(), q.tolist()): flip[a] = flip[b] * s
        N[m] *= flip[m, None]
    return N


def from_points(points, normals=None, detail=None, stray=4., name="scan"):
    """A closed body from the points of a scan (Poisson reconstruction). Gaps are closed smoothly, also a large one such as the cut through a leg: cut the body there with a plane.

    points   (n, 3), or a file: PLY, OBJ, or text with columns x y z
    normals  (n, 3), pointing out of the body. Without them they are worked out from the neighbours; the scan must then be free of large gaps between its parts
    detail   mm: size of the smallest details to keep; default: 1.5 times the usual distance between points, at least 1/160 of the size
    stray    leave out points that lie this many times farther from their neighbours than usual (0: keep all)"""
    from scipy.spatial import cKDTree
    from .cad import mesh
    if isinstance(points, (str, bytes)) or hasattr(points, "__fspath__"): P, N = read_points(points); normals = N if normals is None else normals
    else: P = np.array(points, float).reshape(-1, 3)
    N = None if normals is None else np.array(normals, float).reshape(-1, 3); ok = np.isfinite(P).all(1); P, N = P[ok], None if N is None else N[ok]; _, i = np.unique(P, axis=0, return_index=True); P, N = P[i], None if N is None else N[i]
    if len(P) < 100: raise ValueError(f"{len(P)} points are too few for a body")
    if stray:
        d = cKDTree(P).query(P, 9, workers=-1)[0][:, 1:].mean(1); ok = d < stray * np.median(d); P, N = P[ok], None if N is None else N[ok]
    tree = cKDTree(P); D = tree.query(P, 9, workers=-1)[0]; gap = float(np.median(D[:, 1:5].mean(1))); size = float(np.ptp(P, axis=0).max()); h = max(float(detail or 1.5 * gap), size / 400 if detail else size / 160)
    N = _normals(P, tree) if N is None else N / np.maximum(np.linalg.norm(N, axis=1, keepdims=True), 1e-30); area = np.pi * D[:, 8] ** 2 / 8.5
    pad = .2 * size + 4 * h; lo = P.min(0) - pad; from scipy.fft import next_fast_len, rfftn, irfftn, fftfreq, rfftfreq
    n = [next_fast_len(int(np.ceil((s + pad - l) / h)) + 1, True) for s, l in zip(P.max(0), lo)]; q = (P - lo) / h; c = np.floor(q).astype(int); f = q - c; V = np.zeros((3, *n)); at = lambda g: sum(g[tuple((c + o).T)] * np.prod(np.where(o, f, 1 - f), 1) for o in np.ndindex(2, 2, 2) for o in [np.array(o)])
    for o in np.ndindex(2, 2, 2):
        o = np.array(o); w = np.prod(np.where(o, f, 1 - f), 1) * area; k = np.ravel_multi_index((c + o).T, n)
        for a in range(3): V[a] += np.bincount(k, w * N[:, a], int(np.prod(n))).reshape(n)
    K = [2 * np.pi * fftfreq(n[0]), 2 * np.pi * fftfreq(n[1]), 2 * np.pi * rfftfreq(n[2])]; K = np.meshgrid(*K, indexing="ij", sparse=True); k2 = sum(k * k for k in K); k2[0, 0, 0] = 1; X = sum(1j * k * rfftn(v, workers=-1) for k, v in zip(K, V)) * np.exp(-.5 * k2) / -k2; X[0, 0, 0] = 0; x = irfftn(X, n, workers=-1); x -= np.median(at(x))   # its slope is the normal field: larger outside or inside, by the sign below
    if x[0, 0, 0] < 0: x = -x
    from .points import field_from_grid
    top = float(np.abs(x).max()) or 1.; g = Body(field_from_grid(x / top * h, lo, lo + (np.array(n) - 1) * h, name), lo + h, lo + (np.array(n) - 2) * h); m = g.mesh(h, sharp=False)
    v = m.verts.astype(float)   # and from the smooth level to the points themselves, where there are any
    for _ in range(2):
        d, i = tree.query(v, 12, workers=-1); w = np.exp(-(d / np.maximum(d[:, 5:6], .7 * h)) ** 2); w /= w.sum(1, keepdims=True); c = (w[..., None] * P[i]).sum(1); nn = (w[..., None] * N[i]).sum(1); l = np.linalg.norm(nn, axis=1); nn /= np.maximum(l, 1e-9)[:, None]; e = ((c - v) * nn).sum(1); trust = np.clip(2 - d[:, 0] / (1.5 * max(h, gap)), 0, 1) * (l > .7); v += nn * (np.clip(e, -h, h) * trust)[:, None]
    r, lab = m.shells(); lab = np.asarray(lab); t = m.tris
    if len(r) > 1: t = t[lab[t[:, 0]] == 0]   # the largest piece
    u, i = np.unique(t, return_inverse=True); return mesh(v[u].astype("f4"), i.reshape(-1, 3).astype("u4"), name=name)


def edges(part, radius=1., angle=40., h=None, inset=None, name="edges"):
    """Struts along the sharp edges of a body, as a frame for a lattice such as voronoi(..., clip="conforming").

    angle   an edge counts as sharp when the surface turns by more than this many degrees
    h       size of the triangles on which edges are found (default: 1/150 of the size)
    inset   how far below the surface the middle of the struts lies (default: the radius)"""
    from .cad import beams
    b = body(part); inset = radius if inset is None else inset; lo, hi = b.extent(); h = float(h or (hi - lo).max() / 150); m = b.mesh(h); V, T = m.verts.astype(float), m.tris.astype(np.int64); n = np.cross(V[T[:, 1]] - V[T[:, 0]], V[T[:, 2]] - V[T[:, 0]]); n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-30)
    e = np.sort(T[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), 1); o = np.lexsort(e.T); e, f = e[o], (o // 3); two = np.flatnonzero((e[1:] == e[:-1]).all(1)); hit = (n[f[two]] * n[f[two + 1]]).sum(1) < np.cos(np.radians(angle)); E = e[two[hit]]
    if len(E):   # no crumbs: chains shorter than eight cells are noise of the mesh
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        l = connected_components(coo_matrix((np.ones(len(E)), E.T), (len(V),) * 2), directed=False)[1]; w = np.bincount(l[E[:, 0]], np.linalg.norm(V[E[:, 0]] - V[E[:, 1]], axis=1), l.max() + 1); E = E[w[l[E[:, 0]]] > 8 * h]
    if not len(E): raise ValueError(f"no edge turns by more than {angle:g} degrees")
    u, i = np.unique(E, return_inverse=True); E = i.reshape(-1, 2); P = V[u]; k = np.bincount(E.ravel(), minlength=len(P)); d = np.zeros((len(V), 3)); np.add.at(d, T.ravel(), np.repeat(n, 3, 0)); d = d[u] / np.maximum(np.linalg.norm(d[u], axis=1, keepdims=True), 1e-9); P = P - d * inset * 2 ** .5
    for _ in range(12): s = np.zeros_like(P); np.add.at(s, E[:, 0], P[E[:, 1]]); np.add.at(s, E[:, 1], P[E[:, 0]]); P = np.where((k == 2)[:, None], .5 * P + .25 * s, P)
    r = beams(P, E, float(radius), name=name); r.graph = P, E; return r
