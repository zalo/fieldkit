"""One cell map across several CAD faces. The faces are meshed together and rolled out flat with as little stretch as possible, so rows and columns of cells run on from one face
to the next. Straight borders and sharp edges are moved onto the nearest row or column, and around a closed ring of faces the number of cells is whole."""
import math, warnings
import numpy as np
from . import native as N
from .body import Body
from .mesh import Mesh
from .source import Source

N.L.fk_locate.restype = N.U64
SHARP = math.cos(math.radians(20))   # normals that differ more make an edge
_unit = lambda v: v / np.maximum(np.linalg.norm(v, axis=-1, keepdims=True), 1e-300)
_xyz = lambda p: "(" + ", ".join(f"{c:.4g}" for c in p) + ")"


# --- one mesh of all faces, with even triangles
def _mesh(faces, size, tol):
    """Points, triangles, unit normals per corner."""
    from nanocct.BRep import BRep_Builder, BRep_Tool
    from nanocct.BRepMesh import BRepMesh_IncrementalMesh
    from nanocct.BRepTools import BRepTools
    from nanocct.IMeshTools import IMeshTools_Parameters
    from nanocct.TopLoc import TopLoc_Location
    from nanocct.TopoDS import TopoDS_Compound
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree
    b, whole = BRep_Builder(), TopoDS_Compound(); b.MakeCompound(whole)
    for f in faces: b.Add(whole, f.occ)
    BRepTools.Clean_s(whole); q = IMeshTools_Parameters(); q.Deflection, q.DeflectionInterior, q.Angle, q.AngleInterior, q.InParallel = tol, max(tol, .1 * size), .15, .5, True; BRepMesh_IncrementalMesh(whole, q); V, C, own, o = [], [], [], 0   # meshed together, so that shared edges get the same points
    for i, f in enumerate(faces):
        L = TopLoc_Location(); m = BRep_Tool.Triangulation_s(f.occ, L)
        if m is None or not m.HasUVNodes(): raise ValueError(f"face {i} could not be meshed")
        g = L.Transformation(); n = m.NbNodes(); p = [m.Node(k + 1).Transformed(g) for k in range(n)]; p = np.array([(q.X(), q.Y(), q.Z()) for q in p]); uv = np.array([(m.UVNode(k + 1).X(), m.UVNode(k + 1).Y()) for k in range(n)]); t = np.array(m.InternalTriangles()).reshape(-1, 3) - 1
        n = np.cross(p[t[:, 1]] - p[t[:, 0]], p[t[:, 2]] - p[t[:, 0]]); j = np.argsort(-(n * n).sum(1))[:200]; t = t[:, ::-1] if (n[j] * f.raw(*uv[t[j]].mean(1).T)[3]).sum() < 0 else t; n = len(p); V.append(p); C.append(np.concatenate([(t + o)[..., None], uv[t]], 2)); own.append(np.full(len(t), i)); o += n
    V, C, own = np.concatenate(V), np.concatenate(C), np.concatenate(own); d = float(np.ptp(V, axis=0).max()); pr = cKDTree(V).query_pairs(2e-6 * d, output_type="ndarray"); k, lab = connected_components(coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(len(V),) * 2), directed=False)
    W = np.zeros((k, 3)); W[lab] = V; V = W; C[..., 0] = lab[C[..., 0].astype(int)]; ok = lambda c: (c[:, 0, 0] != c[:, 1, 0]) & (c[:, 1, 0] != c[:, 2, 0]) & (c[:, 2, 0] != c[:, 0, 0]); q = ok(C); C, own = C[q], own[q]
    for _ in range(20):   # halve long edges, in both triangles at once, then swap edges for the shorter diagonals
        T, uv, o = np.ascontiguousarray(C[..., 0], "u4"), np.ascontiguousarray(C[..., 1:]), np.ascontiguousarray(own, "i4"); N.L.fk_flips(N.ptr(V), N.U64(len(V)), N.ptr(T), N.ptr(uv), N.ptr(o), N.U64(len(T))); C = np.concatenate([T[..., None], uv], 2); T = T.astype(int)
        D = np.roll(C, -1, 1); a, z = np.minimum(T, D[..., 0]), np.maximum(T, D[..., 0]); key, first, inv, cnt = np.unique((a * len(V) + z).astype(np.int64).ravel(), return_index=True, return_inverse=True, return_counts=True); ends = np.stack([key // len(V), key % len(V)], 1); P = V[T]; n = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]); high = np.linalg.norm(n, axis=1); n = _unit(n)
        length = np.linalg.norm(V[ends[:, 0]] - V[ends[:, 1]], axis=1); M = (C + D) / 2; last = np.zeros(len(key), int); last[inv] = np.arange(len(inv)); fl = M.reshape(-1, 3); inner = (cnt == 2) & (own[first // 3] == own[last // 3]) & (np.abs(fl[first, 1:] - fl[last, 1:]).max(1) < 1e-9 * (1 + np.abs(fl[first, 1:]).max(1)))   # not a seam of the surface
        flat = inner & ((n[first // 3] * n[last // 3]).sum(1) > .9998); long = np.where(flat, (length > 1.4 * size) & (np.minimum(high[first // 3], high[last // 3]) > .3 * size * length), length > size)   # inside flat, narrow strips a new point would only make thinner triangles
        mid = V[ends].mean(1)
        for i, f in enumerate(faces):
            if f.kind != "Plane": j = np.where(inner & (own[first // 3] == i) & (long | (length > .3 * size) & ~flat))[0]; q = f.raw(*fl[first[j], 1:].T)[0] if len(j) else mid[j]; long[j] |= np.linalg.norm(q - mid[j], axis=1) > 3.3 * tol; mid[j] = q   # or where the surface bulges out between the ends
        if not long.any() or len(C) > 160000: break
        num = np.full(len(key), -1); num[long] = len(V) + np.arange(int(long.sum())); V = np.concatenate([V, mid[long]]); m = long[inv].reshape(-1, 3); M[..., 0] = num[inv].reshape(-1, 3); c = m.sum(1)
        turn = np.where(c == 1, m.argmax(1), np.where(c == 2, ((~m).argmax(1) + 1) % 3, 0)); R = (np.arange(3) + turn[:, None]) % 3; A, B = (np.take_along_axis(q, R[..., None], 1) for q in (C, M)); (x, y, w), (p, q, r) = ([k[:, i] for i in range(3)] for k in (A, B)); tri = lambda i, *q: np.stack([c[i] for c in q], 1); none, i, j, k = (c == n for n in range(4))
        out = [C[none], tri(i, x, p, w), tri(i, p, y, w), tri(j, p, y, q), tri(j, x, p, q), tri(j, x, q, w), tri(k, x, p, r), tri(k, p, y, q), tri(k, r, q, w), tri(k, p, q, r)]; own = np.concatenate([own[c] for c in (none, i, i, j, j, j, k, k, k, k)]); C = np.concatenate(out)
    nrm = np.empty((len(C), 3, 3))
    for i, f in enumerate(faces): j = own == i; nrm[j] = f.raw(C[j, :, 1], C[j, :, 2])[3]
    used, T = np.unique(C[..., 0].astype(int), return_inverse=True); return V[used], T.reshape(-1, 3), nrm


# --- the flat layout
class _Edges:
    """Edges of a mesh: ends, the triangle on their left (l) and right (r, or -1), and for the sides of each triangle their number and direction."""
    def __init__(s, T, n):
        a, b = T.ravel(), np.roll(T, -1, 1).ravel(); key, inv = np.unique(np.minimum(a, b) * n + np.maximum(a, b), return_inverse=True); s.a, s.b = key // n, key % n; s.of = inv.reshape(-1, 3); s.sign = np.where(a < b, 1, -1).reshape(-1, 3); s.l, s.r = np.full(len(key), -1), np.full(len(key), -1); f = np.repeat(np.arange(len(T)), 3); up = s.sign.ravel() > 0
        cnt = np.bincount(inv, minlength=len(key)); twice = max(np.bincount(inv[up], minlength=len(key)).max(), np.bincount(inv[~up], minlength=len(key)).max())
        if cnt.max() > 2: raise ValueError("more than two of these faces meet at one edge")
        if twice > 1: raise ValueError("some of these faces point inwards and some outwards; take them all from the same solid")
        s.l[inv[up]] = f[up]; s.r[inv[~up]] = f[~up]; s.border = (s.l < 0) | (s.r < 0)


def _loops(T, E, n):
    """The ways around holes and rings: for each, a count per edge that adds up to zero around every triangle. (tests, edges)"""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import breadth_first_order
    ne, nt = len(E.a), len(T); g = coo_matrix((np.ones(ne), (E.a, E.b)), (n, n)).tocsr(); order, before = breadth_first_order(g, 0, directed=False)
    if len(order) < n: raise ValueError("these faces do not all touch each other; make one map for each group")
    at = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(E.a, E.b))}; tree = np.zeros(ne, bool); tree[[at[min(v, p), max(v, p)] for v, p in zip(order[1:].tolist(), before[order[1:]].tolist())]] = True
    e = np.where(~tree)[0]; x, y = (np.where(q[e] < 0, nt, q[e]) for q in (E.l, E.r)); lo, hi = np.minimum(x, y), np.maximum(x, y); _, i = np.unique(lo * (nt + 1) + hi, return_index=True); pair = {(int(lo[k]), int(hi[k])): int(e[k]) for k in i}; g = coo_matrix((np.ones(len(i)), (lo[i], hi[i])), (nt + 1,) * 2).tocsr()
    root = nt if E.border.any() else 0; order, before = breadth_first_order(g, root, directed=False); order = order[1:]; par = np.array([pair[min(v, p), max(v, p)] for v, p in zip(order.tolist(), before[order].tolist())], int); rest = np.setdiff1d(e, par); H = np.zeros((len(rest), ne)); H[np.arange(len(rest)), rest] = 1
    if len(rest):
        depth = np.zeros(nt + 1, int)
        for v, p in zip(order.tolist(), before[order].tolist()): depth[v] = depth[p] + 1
        for d in range(int(depth.max()), 0, -1): i = np.where(depth[order] == d)[0]; f, p = order[i], par[i]; own = E.of[f] == p[:, None]; H[:, p] = 0; H[:, p] = -(H[:, E.of[f]] * E.sign[f]).sum(2) * (own * E.sign[f]).sum(1)
    return H


class _Flat:
    def __init__(s, V, T):
        from scipy.sparse import coo_matrix
        s.V, s.T, s.n = V, T, len(V); s.E = _Edges(T, s.n); p = V[T]; a, b = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]; n = np.cross(a, b); d = np.linalg.norm(n, axis=1); s.A = np.maximum(d / 2, 1e-12 * d.max()); s.N = _unit(n); s.X = _unit(a); s.Y = np.cross(s.N, s.X); z = np.stack([np.zeros(len(T)), np.linalg.norm(a, axis=1), (b * s.X).sum(1) + 1j * (b * s.Y).sum(1)], 1); s.z = z
        s.G = 1j * (np.roll(z, -2, 1) - np.roll(z, -1, 1)) / (2 * s.A[:, None]); k = (s.G[:, :, None] * s.G[:, None].conj()).real * s.A[:, None, None]; i, j = np.repeat(T[:, :, None], 3, 2), np.repeat(T[:, None], 3, 1); s.K = coo_matrix((k.ravel(), (i.ravel(), j.ravel())), (s.n,) * 2).tocsc(); s.big = float(s.K.diagonal().max())
        s.H = _loops(T, s.E, s.n); q = s.H[:, s.E.of] * s.E.sign; s.S = np.stack([0 * q[..., 0], q[..., 0], q[..., 0] + q[..., 1]], 2); s.B = (s.S * s.G).sum(2); s.R = np.array([s.div(b) for b in s.B]).reshape(-1, s.n)   # tests x triangles x corners
        s.at = [np.zeros(s.n), np.zeros(s.n)]; s.c = [np.zeros(len(s.H)), np.zeros(len(s.H))]; s.held = [None, None]; s.solver = [None, None]; s.fixed = False
    def div(s, g): return np.bincount(s.T.ravel(), ((s.G.conj() * g[:, None]).real * s.A[:, None]).ravel(), s.n)
    def corners(s, k): return s.at[k][s.T] + np.einsum("j,jtc->tc", s.c[k], s.S)
    def grad(s, k): return (s.corners(k) * s.G).sum(1)
    def along(s, k): return s.at[k][s.E.b] - s.at[k][s.E.a] + s.c[k] @ s.H   # change over every edge
    def hold(s, k, where, value): s.held[k] = (np.asarray(where, int), np.asarray(value, float)); s.solver[k] = None
    def solve(s, k, g):
        from scipy.sparse import diags
        from scipy.sparse.linalg import splu
        if s.solver[k] is None:
            d = np.zeros(s.n); d[0] = s.big
            if s.held[k] is not None: d[0] = 0; d[s.held[k][0]] = 1e4 * s.big
            f = splu((s.K + diags(d)).tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0., options=dict(SymmetricMode=True)); W = np.array([f.solve(r) for r in s.R]).reshape(-1, s.n); s.solver[k] = f, W, (s.B[:, None] * s.B[None].conj()).real @ s.A - s.R @ W.T
        f, W, Q = s.solver[k]; b = s.div(g)
        if s.held[k] is not None: b[s.held[k][0]] += 1e4 * s.big * s.held[k][1]
        x = f.solve(b)
        if len(s.H) and not s.fixed: s.c[k] = np.linalg.solve(Q + 1e-12 * np.trace(Q) * np.eye(len(Q)), (s.B.conj() * g).real @ s.A - s.R @ x)
        s.at[k] = x - s.c[k] @ W if len(s.H) else x
    def turned(s): q = s.grad(0) - 1j * s.grad(1); return q / np.maximum(np.abs(q), 1e-30)
    def relax(s, steps, g=None):
        """Turns every triangle as it lies now, then fits the layout to those; the least stretch follows from repeating it."""
        for _ in range(steps):
            q, g = s.turned() if g is None else g, None
            for k in range(2): s.solve(k, q if k == 0 else 1j * q)
    def frames(s, up, reach):
        """Unit directions of u per triangle, as complex numbers, such that v runs along `up` where the face allows it and turns as little as possible elsewhere; and the flaws: (vertex, turns)."""
        from scipy.sparse import coo_matrix
        from scipy.sparse.linalg import splu
        v = (s.X @ up) + 1j * (s.Y @ up); size = np.abs(v); sure = np.clip((size - .2) / .6, 0, 1) ** 2
        if not (sure > 0).any(): return None, None
        E = s.E; i = np.where(~E.border)[0]; l, r = E.l[i], E.r[i]; d = s.V[E.b[i]] - s.V[E.a[i]]; ang = lambda f: np.arctan2((d * s.Y[f]).sum(1), (d * s.X[f]).sum(1)); R = np.exp(1j * (ang(r) - ang(l))); w = 3 * (d * d).sum(1) / (s.A[l] + s.A[r]); nt = len(s.T); lam = s.A * sure / reach ** 2 + 1e-9
        M = coo_matrix((np.concatenate([w, w, -w * R, -w * R.conj(), lam]), (np.concatenate([l, r, r, l, np.arange(nt)]), np.concatenate([l, r, l, r, np.arange(nt)]))), (nt, nt)).tocsc(); x = splu(M, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0., options=dict(SymmetricMode=True)).solve(lam * v / np.maximum(size, 1e-30)); x = x / np.maximum(np.abs(x), 1e-30)
        turn = np.angle(x[l] * (x[r] * R.conj()).conj()); z = s.z; e = np.roll(z, -1, 1) - z; c = np.angle(np.roll(-e, 1, 1) / e); idx = 2 * np.pi - np.bincount(s.T.ravel(), c.ravel(), s.n); idx += np.bincount(E.a[i], turn, s.n) - np.bincount(E.b[i], turn, s.n); idx[np.concatenate([E.a[E.border], E.b[E.border]])] = 0; idx = np.round(idx / (2 * np.pi)).astype(int); return -1j * x, [(int(j), int(idx[j])) for j in np.where(idx)[0]]


def _chains(E, which, V, turn=35.):
    """Edges joined to lines, which end at corners and branches: lists of vertices."""
    import collections
    near = collections.defaultdict(list)
    for i in np.where(which)[0].tolist(): a, b = int(E.a[i]), int(E.b[i]); near[a].append(b); near[b].append(a)
    c = math.cos(math.radians(turn))
    def through(v): return len(near[v]) == 2 and float(_unit(V[v] - V[near[v][0]]) @ _unit(V[near[v][1]] - V[v])) > c
    out, seen = [], set()
    for start in [v for v in near if not through(v)] + list(near):
        for q in near[start]:
            if (start, q) in seen: continue
            line = [start, q]; seen |= {(start, q), (q, start)}
            while through(line[-1]) and line[-1] != start: a = near[line[-1]]; q = a[0] if a[1] == line[-2] else a[1]; seen |= {(line[-1], q), (q, line[-1])}; line.append(q)
            out.append(np.array(line))
    return out


def _directions(V, T, nrm, flat, thick):
    """Way from each point to the last layer, per unit of depth: along the normal, and halfway between both sides at sharp edges. Sharp edges tilt the cells next to them, evenly over the face."""
    from scipy.sparse import coo_matrix, diags
    from scipy.sparse.csgraph import connected_components
    from scipy.sparse.linalg import splu
    n, E = len(V), flat.E; p = V[T]; e = _unit(np.roll(p, -1, 1) - p); w = np.arccos(np.clip(-(e * np.roll(e, 1, 1)).sum(2), -1, 1)); idx = T.ravel(); W = np.bincount(idx, w.ravel(), n); N3 = nrm.reshape(-1, 3); ww = w.ravel() / W[idx]
    mean = np.stack([np.bincount(idx, ww * N3[:, k], n) for k in range(3)], 1); A = np.stack([np.bincount(idx, ww * N3[:, i] * N3[:, j], n) for i in range(3) for j in range(3)], 1).reshape(-1, 3, 3) + 1e-6 * np.eye(3); m = np.linalg.solve(A, (mean + 1e-6 * _unit(mean))[..., None])[..., 0]
    i = np.where(~E.border)[0]; side = lambda f: (E.of[f] == i[:, None]).argmax(1); l, r = E.l[i], E.r[i]; sl, sr = side(l), side(r); c1, c2 = (nrm[l, sl] * nrm[r, (sr + 1) % 3]).sum(1), (nrm[l, (sl + 1) % 3] * nrm[r, sr]).sum(1); sharp = np.zeros(len(E.a), bool); sharp[i] = np.minimum(c1, c2) < SHARP
    if np.linalg.norm(m, axis=1).max() > 4: raise ValueError(f"two faces meet at too sharp an angle near {_xyz(V[np.linalg.norm(m, axis=1).argmax()])} for cells that go around the edge")
    if not sharp.any(): return m, sharp
    for c in _chains(E, sharp, V):   # where three edges meet, points also move along the edges; that fades evenly towards the other end
        if c[0] == c[-1] or len(c) < 3: continue
        d = np.diff(V[c], axis=0); L = np.concatenate([[0], np.cumsum(np.linalg.norm(d, axis=1))]); t = _unit(d); a, b = float(m[c[0]] @ t[0]), float(m[c[-1]] @ t[-1]); m[c[1:-1]] += (a + (b - a) * L[1:-1] / L[-1])[:, None] * _unit(t[1:] + t[:-1])
    j = ~sharp[i]; a = np.concatenate([3 * l[j] + sl[j], 3 * l[j] + (sl[j] + 1) % 3]); b = np.concatenate([3 * r[j] + (sr[j] + 1) % 3, 3 * r[j] + sr[j]]); k, lab = connected_components(coo_matrix((np.ones(len(a)), (a, b)), (3 * len(T),) * 2), directed=False); of = np.zeros(k, int); of[lab] = idx; q = np.zeros((k, 3)); np.add.at(q, lab, w.reshape(-1, 1) * N3); q = _unit(q)
    on = np.zeros(n, bool); on[E.a[sharp]] = on[E.b[sharp]] = True; still = on.copy(); lines = [np.linalg.norm(np.diff(V[c], axis=0), axis=1).sum() for c in _chains(E, sharp, V)]
    for c in _chains(E, E.border, V):   # a border that does not meet the edges keeps upright cells, except around small holes
        if not on[c].any() and (c[0] != c[-1] or np.linalg.norm(np.diff(V[c], axis=0), axis=1).sum() > .5 * max(lines)): still[c] = True
    g, t = flat.G, lab.reshape(-1, 3); K = (g[:, :, None] * g[:, None].conj()).real * flat.A[:, None, None]; K = coo_matrix((K.ravel(), (np.repeat(t[:, :, None], 3, 2).ravel(), np.repeat(t[:, None], 3, 1).ravel())), (k, k)); big = K.tocsr().diagonal().max(); s = still[of]; rhs = np.where((on[of])[:, None], m[of] - q, 0) * 1e6 * big * s[:, None]
    f = splu((K + diags(np.where(s, 1e6 * big, 1e-12 * big))).tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0., options=dict(SymmetricMode=True)); tilt = np.stack([f.solve(rhs[:, k]) for k in range(3)], 1); tilt -= (tilt * q).sum(1)[:, None] * q; D = m.copy(); one = ~on[of]; D[of[one]] = (q + tilt)[one]; return D, sharp


def _layout(flat, up, cell, sharp):
    """Counts cells over the faces: u, v per corner of every triangle, and the number of cells after which they repeat (0: never)."""
    g, bad = flat.frames(up, 2 * max(cell)); V, E = flat.V, flat.E
    if g is None: raise ValueError("along is perpendicular to all of these faces")
    total = sum(k for _, k in bad)
    if bad: raise _Flaw(f"the rows of cells cannot run over all of these faces without a flaw: near {_xyz(V[bad[0][0]])} they would have to end or meet in a star. Leave out the face there (the closed end of a pipe, the top of a box), give another direction with along=, or make a map for each group of faces")
    flat.fixed = False; flat.held = [None, None]; flat.solver = [None, None]; flat.relax(1, g); flat.relax(12); period = [0, 0]
    if len(flat.H):   # around rings: whole numbers of cells
        g = flat.turned(); c = np.stack([flat.c[k] / cell[k] for k in range(2)]); r = np.zeros_like(c)
        for j in range(c.shape[1]):
            k = int(np.abs(c[1, j]) > np.abs(c[0, j])); a, b = abs(c[k, j]), abs(c[1 - k, j]) * cell[1 - k] / cell[k]
            if a > .6 and b > .35 * a: raise _Flaw("the rows would run around these faces like a thread and not close; give another direction with along=, such as the axis of the ring")
            r[k, j] = c[k, j]
        for k in range(2):
            m = np.abs(r[k]).max(); size = _extent(flat, k) / cell[k]
            if m > max(.6, .05 * size): period[k] = max(1, round(m)); r[k] = np.round(r[k] / period[k]) * period[k]
            else: r[k] = 0
            flat.c[k] = r[k] * cell[k]
        flat.fixed = True; flat.relax(6, g)
    lines = _lines(flat, cell, sharp); start = [q.copy() for q in flat.at]
    for least in (.25, .6, 2.):   # fewer lines if they get in each other's way
        flat.at = [q.copy() for q in start]; flat.held = [None, None]; flat.solver = [None, None]; _snap(flat, cell, period, lines, least); flat.relax(8)
        J = np.stack([flat.grad(k) for k in range(2)]); det = (J[0].conj() * J[1]).imag; s2 = (np.abs(J) ** 2).sum(0); root = np.sqrt(np.maximum(s2 * s2 / 4 - det * det, 0)); big, small = np.sqrt(s2 / 2 + root), np.sqrt(np.maximum(s2 / 2 - root, 1e-30)); worst = np.maximum(big, 1 / small); o = np.argsort(worst); stretch = float(worst[o][np.searchsorted(np.cumsum(flat.A[o]) / flat.A.sum(), .98)])
        if (det > 0).all(): break
    else: raise _Flaw(f"these faces cannot be rolled out together: the cells would fold over near {_xyz(V[flat.T[det.argmin()]].mean(0))}. Use fewer faces for one map, or smaller cells")
    return np.stack([flat.corners(k) / cell[k] for k in range(2)], 2), period, stretch


def _lines(flat, cell, sharp):
    """Straight pieces of borders and sharp edges that run along u or v: for each coordinate that stays the same on them, (length, vertices, whole cells passed, length with the pieces that go on from it)."""
    V, E = flat.V, flat.E; length = np.linalg.norm(V[E.b] - V[E.a], axis=1); number = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(E.a, E.b))}; runs = [[], []]; d = np.abs(np.stack([flat.along(k) for k in range(2)])) / length
    for c in _chains(E, E.border | sharp, V):
        e = np.array([number[min(a, b), max(a, b)] for a, b in zip(c[:-1].tolist(), c[1:].tolist())]); sg = np.where(c[:-1] < c[1:], 1, -1)
        for k in range(2):
            cut = np.flatnonzero(np.diff(np.concatenate([[0], (d[k][e] < .15).astype(int), [0]])))
            for a, b in zip(cut[::2], cut[1::2]):
                L = float(length[e[a:b]].sum())
                if L > .75 * cell[1 - k]: runs[k].append((L, c[a:b + 1], np.concatenate([[0], np.cumsum(sg[a:b] * (flat.c[k] @ flat.H[:, e[a:b]] if len(flat.H) else np.zeros(b - a)))])))
    for r in runs:   # pieces that go on from each other count together
        whole = {}
        for i, (_, c, _) in enumerate(r): whole.setdefault(int(c[0]), []).append(i); whole.setdefault(int(c[-1]), []).append(i)
        group = list(range(len(r)))
        def root(i):
            while group[i] != i: i = group[i]
            return i
        for q in whole.values():
            for i in q[1:]: group[root(i)] = root(q[0])
        total = [sum(r[j][0] for j in range(len(r)) if root(j) == root(i)) for i in range(len(r))]; r[:] = [(L, c, j, t) for (L, c, j), t in zip(r, total)]; r.sort(key=lambda r: (-r[3], -r[0]))
    return runs


def _snap(flat, cell, period, lines, least):
    """Moves these lines onto whole numbers of cells, the longest first. Those shorter than a share of the faces follow only if they lie close already."""
    size = [_extent(flat, k) for k in range(2)]; narrow = [size[k] / cell[k] < 1.2 for k in range(2)]; short = [[r for r in lines[k] if r[3] <= least * size[1 - k]] for k in range(2)]; runs = [[r for r in lines[k] if r[3] > least * size[1 - k]] for k in range(2)]; done, where = [[], []], [[], []]; late = least > .5
    for k in range(2):
        if runs[k]: _, c, jump, _ = runs[k][0]; flat.at[k] -= float((flat.at[k][c] + jump).mean())
    while any(runs) or not late:
        if not any(runs): late = True; runs = [[r for r in short[k] if abs((x := float((flat.at[k][r[1]] + r[2]).mean()) / cell[k]) - round(x)) < .1] for k in range(2)]
        for k in range(2):
            here = [(float((flat.at[k][c] + jump).mean()) / cell[k], c, jump) for _, c, jump, _ in runs[k]]; near = [i for i, h in enumerate(here) if abs(h[0] - round(h[0])) < .2] or ([0] if here else [])
            for i in near:
                x, c, jump = here[i]; to = round(x); ok = True; P = period[k]; ends = {round((t[np.flatnonzero(q == v)[0]] + jump[j]) / cell[k], 6) for j, v in ((0, c[0]), (-1, c[-1])) for q, t in where[k] if v in q}
                if ends: to = round(ends.pop()); ok = all(abs(e - to) < 1e-6 for e in ends)   # goes on from a line that is already in place
                else:
                    for y, z in done[k]:
                        a, b = x - y, to - z
                        if P: s = round(a / P) * P; a -= s; b -= s
                        if narrow[k] and abs(a) > .05 and b == 0: to += 1 if a > 0 else -1; b = 1
                        elif abs(a) < 1.5 and abs(a) > .08 and not .55 < b / a < 1.8: ok = False
                if ok: done[k].append((x, to)); where[k].append((c, to * cell[k] - jump))
            runs[k] = [r for i, r in enumerate(runs[k]) if i not in near]
            if near and where[k]: v = np.concatenate([c for c, _ in where[k]]); t = np.concatenate([t for _, t in where[k]]); v, i = np.unique(v, return_index=True); flat.hold(k, v, t[i])
        flat.relax(3); done = [[(float((flat.at[k][c] + (t[0] - t)).mean()) / cell[k], round(t[0] / cell[k])) for c, t in where[k]] for k in range(2)]


def _extent(flat, k): q = flat.corners(k); return float(np.ptp(q))


class _Flaw(ValueError): pass


def across(faces, cell, layers, depth, side, along, tol):
    """See cells_on."""
    from .conform import _fit, _solid
    cu, cv, cw = cell; T = float(depth) if depth is not None else layers * float(cw); size = min(cu, cv) / 3; area = sum(_area(f) for f in faces); size = max(size, math.sqrt(area / 30000)); acc = tol or .01 * min(cu, cv, T / layers)
    V, F, nrm = _mesh(faces, size, .3 * acc); flat = _Flat(V, F); D, sharp = _directions(V, F, nrm, flat, T); D = D * (-T if side == "in" else T)
    if along is not None:
        a = np.asarray(along, float).ravel()
        if a.shape != (3,) or not np.linalg.norm(a) > 0: raise ValueError("along is a direction: three numbers")
        tries = [a / np.linalg.norm(a)]
    else: w, q = np.linalg.eigh(np.einsum("i,ij,ik->jk", flat.A, flat.N, flat.N)); q = q * np.where(q[np.abs(q).argmax(0), range(3)] < 0, -1, 1); q[np.abs(q) < 1e-9] = 0; tries = list(q.T)   # the direction that the faces share, like the axis of a tube
    best = err = None
    for a in tries:
        try: r = _layout(flat, a, (cu, cv), sharp)
        except _Flaw as e: err = err or e; continue
        if best is None or r[2] < best[2]: best = r
        if r[2] < 2: break
    if best is None: raise ValueError(str(err)) from None
    uv, period, stretch = best
    if stretch > 1.8: warnings.warn(f"some cells are stretched or squeezed by a factor of {stretch:.2g}, because these faces do not roll out flat; fewer faces for one map would give more even cells", stacklevel=3)
    closed = [p > 0 for p in period]; count = [0, 0, layers]
    for k in range(2):
        if closed[k]: count[k] = period[k]
        else: uv[..., k] -= math.floor(uv[..., k].min() + 1e-3); count[k] = max(1, math.ceil(uv[..., k].max() - 1e-3))
    # does it fold over with depth?
    P, Q = V[F], D[F]; up = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]); W = np.linspace(0, 1, 101)[1:]
    for w in W:
        R = P + w * Q
        if (np.einsum("ij,ij->i", np.cross(R[:, 1] - R[:, 0], R[:, 2] - R[:, 0]), up) <= 0).any(): raise ValueError(f"cells {T:.4g} deep do not fit: the faces curve so tightly, or lie so close to an edge, that they would overlap beyond a depth of about {T * w:.3g}")
    # layout copies for looking up points
    U = uv.copy()
    for k in range(2):
        if closed[k]: U[..., k] -= (np.floor(U[..., k].mean(1) / count[k]) * count[k])[:, None]
    ids = np.arange(len(F))
    for k in range(2):
        if closed[k]:
            lo, hi = U[..., k].min(1) < 0, U[..., k].max(1) > count[k]; s = np.zeros(2); s[k] = count[k]; U, ids = np.concatenate([U, U[lo] + s, U[hi] - s]), np.concatenate([ids, ids[lo], ids[hi]])
    E = flat.E; t, c = np.where(E.border[E.of]); rim = np.stack([t, c], 1).astype("u4"); rim = rim[np.argsort(t)] if len(rim) else rim; U = np.ascontiguousarray(U)
    def find(q):
        q = np.ascontiguousarray(q, float); i, b = np.empty(len(q), "u4"), np.empty((len(q), 3)); twice = N.L.fk_locate(N.U64(len(U)), N.ptr(U), N.U64(len(rim)), N.ptr(rim), N.U64(len(q)), N.ptr(q), N.ptr(i), N.ptr(b)); return ids[i], b, int(twice)
    if find(U[:len(F)].mean(1))[2] > .01 * len(F): raise ValueError("rolled out flat, these faces lie over each other, as a spiral does; use fewer faces for one map")
    def forward(q):
        x = np.array(q[:, :2], float)
        for k in range(2):
            if closed[k]: x[:, k] = np.mod(x[:, k], count[k])
        i, b, _ = find(x); return np.einsum("ij,ijk->ik", b, V[F[i]]) + np.einsum("ij,ijk->ik", b, D[F[i]]) * (q[:, 2:] / layers)
    s = _solid(None, F, V, V + D, "cells"); src = s.field.node; body = _light(s, .2 * acc)
    def table(b, dims, h):
        from scipy.ndimage import distance_transform_edt
        o = np.empty((*dims[::-1], 12), "f4"); known = np.empty(dims[::-1], "u1"); e = 2.5 * h / T; N.L.fk_prisms(N.U64(len(F)), N.ptr(np.ascontiguousarray(V)), N.ptr(np.ascontiguousarray(D)), N.ptr(np.ascontiguousarray(F, "u4")), N.ptr(np.ascontiguousarray(uv)), N.ptr(b), N.ptr(dims.astype("i4")), N.C.c_double(-e), N.C.c_double(1 + e), N.ptr(o), N.ptr(known))
        far, near = distance_transform_edt(known == 0, return_indices=True); i = np.nonzero((far > 0) & (far <= 3.5)); j = tuple(q[i] for q in near); step = (np.stack(i[::-1], 1) - np.stack(j[::-1], 1)) * h; v = o[j]; v[:, :3] += np.einsum("ijk,ik->ij", v[:, 3:].reshape(-1, 3, 3), step); o[i] = v; known[i] = 1; o[known == 0] = 1   # goes on straight beyond the border
        a = o[..., 3:].reshape(*o.shape[:3], 3, 3); g = np.linalg.norm(a, axis=-1); cs = lambda i, j: (a[..., i, :] * a[..., j, :]).sum(-1) / np.maximum(g[..., i] * g[..., j], 1e-30); return [o[..., k] / count[k] for k in range(2)], o[..., 2], [g[..., k] / (count[k] if k < 2 else 1) for k in range(3)], np.stack([cs(0, 1), cs(0, 2), cs(1, 2)], -1), known
    r = np.random.default_rng(0); i = r.choice(len(F), 6000, p=flat.A / flat.A.sum()); b = r.dirichlet((1, 1, 1), 6000); w = r.uniform(0, 1, 6000); q = np.concatenate([np.einsum("ij,ijk->ik", b, uv[i]) / count[:2], w[:, None]], 1); p = np.einsum("ij,ijk->ik", b, P[i] + w[:, None, None] * Q[i])
    m = _fit(table, p, q, closed, tuple(count), body, forward, acc, T, True, 1.5e6, .05 * min(cu, cv, T / layers)); m.mean = (cu, cv, T / layers); m.stretch = stretch; return m


def _area(f):
    from nanocct.BRepGProp import BRepGProp
    from nanocct.GProp import GProp_GProps
    g = GProp_GProps(); BRepGProp.SurfaceProperties_s(f.occ, g); return float(g.Mass())


def _light(s, tol):
    """The same closed mesh with fewer triangles."""
    from .cad import sources
    q = sources(s)[0]; v, t = N.simplify(q.verts, q.tris, tol); m = Source(v, t, name="cells"); return Body(m.field(), *m.box, name="cells")
