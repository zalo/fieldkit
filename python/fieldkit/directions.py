"""Lattices that follow directions on a surface, turned by points you place. Beta: names and defaults may change, and nothing was printed yet.

    d = fk.steer(sole, [(40, 0, 20, 1), (190, 20, 20, -.25)], where=top)     # struts fan out from the heel; one corner with five rows under the ball
    net = d.net(9)                                                           # four-sided cells of about 9 mm along these directions
    part = net.lattice(-18, radius=.8)

A direction field on a surface can only turn fully around points, its singularities. Each has an index: how many turns the directions make on one walk around the point. On a closed body the indices always add up to 2 (a ball), 0 (a ring) and so on; what the given points leave over is placed where it bends the field least."""
import warnings
import numpy as np
from . import native as N
from .body import body
from .phasor import _values
from .quads import Quads

N.L.fk_cells.restype = None
_HOLD = .6   # cells: how far around it a corner or a point decides alone
_wrap = lambda a: (a + np.pi) % (2 * np.pi) - np.pi
_unit = lambda v: v / np.maximum(np.linalg.norm(v, axis=-1, keepdims=True), 1e-12)
_dot = lambda a, b: (a * b).sum(-1, keepdims=True)


def _cut(v, t, d, snap=.3):
    """The part of a triangle mesh where d < 0, cut along d = 0; points close to the cut move onto it, so that no slivers are left"""
    d = np.array(d, float); v = np.array(v, float); e = np.unique(np.sort(t[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1), axis=0); x = e[d[e[:, 0]] * d[e[:, 1]] < 0]; f = d[x[:, 0]] / (d[x[:, 0]] - d[x[:, 1]]); p = v[x[:, 0]] + f[:, None] * (v[x[:, 1]] - v[x[:, 0]])
    best = np.full(len(v), snap); a, w = np.r_[x[:, 0], x[:, 1]], np.r_[f, 1 - f]; p = np.r_[p, p]; o = np.argsort(-w); o = o[w[o] < snap]; v[a[o]] = p[o]; d[a[o]] = 0
    x = e[d[e[:, 0]] * d[e[:, 1]] < 0]; f = d[x[:, 0]] / (d[x[:, 0]] - d[x[:, 1]]); new = {(int(i), int(j)): len(v) + k for k, (i, j) in enumerate(x)}; v = np.r_[v, v[x[:, 0]] + f[:, None] * (v[x[:, 1]] - v[x[:, 0]])]; m = d[t]; keep = (m <= 0).all(1) & (m < 0).any(1); out = [t[keep]]; mixed = ((m < 0).any(1) & (m > 0).any(1)); tri = []
    for q, w in zip(t[mixed].tolist(), m[mixed].tolist()):
        r = []
        for k in range(3):
            i, j = q[k], q[(k + 1) % 3]
            if w[k] <= 0: r.append(i)
            if w[k] * w[(k + 1) % 3] < 0: r.append(new[min(i, j), max(i, j)])
        tri += [[r[0], r[k], r[k + 1]] for k in range(1, len(r) - 1)]
    t = np.concatenate(out + ([np.array(tri)] if tri else [])); u, i = np.unique(t, return_inverse=True); return v[u], i.reshape(-1, 3)


class _factor:
    """Solves with a symmetric (or complex, Hermitian) positive matrix. Complex ones as real ones of twice the size: the complex kernels of SuperLU take 100 times longer when BLAS has many threads"""
    def __init__(s, A):
        from scipy.sparse import bmat
        from scipy.sparse.linalg import splu
        s.n = A.shape[0] if np.iscomplexobj(A) else 0; s.f = splu((bmat([[A.real, -A.imag], [A.imag, A.real]]) if s.n else A).tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0., options=dict(SymmetricMode=True))
    def solve(s, b):
        if not s.n: return s.f.solve(b)
        x = s.f.solve(np.r_[b.real, b.imag]); return x[:s.n] + 1j * x[s.n:]


class Directions:
    """Directions on a surface, from steer(). verts, tris, normals; dirs (n, 3) unit directions, each standing for `ways` equal ones; points: all singular points, rows of x, y, z, index; added: how many of them (the last ones) were not given.

    d(P)          the direction at the nearest point of the surface, for fibres(...) and oriented_cells(...)
    d.net(size)   four-sided cells along the directions (ways=4)"""
    def __repr__(s): return f"<directions on a surface, {s.ways} ways, singular points: " + (", ".join(f"{i:+.3g}" for i in s.points[:, 3]) or "none") + f"; {s.added} not given (beta)>"
    def _near(s, P): return s._tree.query(np.asarray(P, float), workers=-1)[1]
    def __call__(s, P): return s.dirs[s._near(P)]

    def _index(s, ph, turn, k):
        """Index of every triangle, in 1/ways: k where the field only turns as told, plus what it adds"""
        d = _wrap(ph[s._e[:, 1]] - ph[s._e[:, 0]] - s._r - turn) + turn; return np.rint(((d[s._fe] * s._fs).sum(1) + s.ways * s._hol) / (2 * np.pi)).astype(int)

    def _build(s, v, t, n, ways):
        from scipy.sparse import coo_matrix
        s.verts, s.tris, s.normals, s.ways = v, t, n, ways; a = np.zeros_like(n); a[np.arange(len(n)), np.abs(n).argmin(1)] = 1; s._x = _unit(np.cross(n, a)); s._y = np.cross(n, s._x)
        h = t[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2); s._e, inv, cnt = np.unique(np.sort(h, axis=1), axis=0, return_inverse=True, return_counts=True); s._fe = inv.reshape(-1, 3); s._fs = np.where(h[:, 0] < h[:, 1], 1, -1).reshape(-1, 3); s.border = s._e[cnt == 1]
        if cnt.max() > 2: raise ValueError("more than two triangles meet at an edge of this surface")
        i, j = s._e.T; c = np.cross(n[i], n[j]); k = 1 / (1 + np.maximum(_dot(n[i], n[j]), -.99)); x = s._x[i]; x = x + np.cross(c, x) + np.cross(c, np.cross(c, x)) * k   # the shortest turn from one tangent plane to the next
        rho = np.arctan2((x * s._y[j]).sum(1), (x * s._x[j]).sum(1)); s._hol = _wrap((rho[s._fe] * s._fs).sum(1)); s._r = ways * rho
        p = v[t]; w = np.zeros(len(s._e))
        for k in range(3): a, b = p[:, k] - p[:, (k + 2) % 3], p[:, (k + 1) % 3] - p[:, (k + 2) % 3]; np.add.at(w, s._fe[:, k], .5 * (a * b).sum(1) / np.maximum(np.linalg.norm(np.cross(a, b), axis=1), 1e-12))
        s._w = np.clip(w, .05, 5); s._area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1) / 2; s._mass = np.bincount(t.ravel(), np.repeat(s._area / 3, 3), len(v)); s._d = coo_matrix((s._fs.ravel(), (np.repeat(np.arange(len(t)), 3), s._fe.ravel())), (len(t), len(s._e))).tocsr()

    def _flat(s, k, rest):
        """Turns along the edges, as small as possible, that leave exactly the index k in every triangle, up to a rest that is spread"""
        return (s._d.T @ s._pull(2 * np.pi * k - s.ways * s._hol + rest)) / s._w

    def _pull(s, b):
        """The potential whose slope gives those turns"""
        if not hasattr(s, "_lu"):
            from scipy.sparse import diags
            from scipy.sparse.csgraph import connected_components
            A = (s._d @ diags(1 / s._w) @ s._d.T).tocsc(); c, lab = connected_components(A, directed=False); open_ = np.zeros(c, bool); cnt = np.asarray(abs(s._d).sum(0)).ravel(); open_[lab[np.flatnonzero((cnt[s._fe] == 1).any(1))]] = True; pin = np.zeros(len(s.tris)); s._closed = [np.flatnonzero(lab == q) for q in np.flatnonzero(~open_)]
            for m in s._closed: pin[m[0]] = 1
            s._lu = _factor((A + diags(pin)).tocsc())
        b = np.array(b, float)
        for m in s._closed: b[m] -= b[m].mean()
        return s._lu.solve(b)

    def _apart(s, k, idx, given, far):
        """Points that were added keep at least `far` away from the given ones, which they would cancel otherwise: they move to the best place outside"""
        c = s.verts[s.tris].mean(1); d = np.linalg.norm(c[:, None] - given[None, :, :3], axis=2).min(1); ex = idx - k; idx = idx.copy()
        for f in np.flatnonzero((ex != 0) & (d < far)):
            q = ex[f]; idx[f] -= q; u = np.sign(q) * s._pull(2 * np.pi * idx - s.ways * s._hol); u[(d < far) | (idx != 0)] = np.inf; g = int(u.argmin())
            if np.isfinite(u[g]): idx[g] += q
            else: idx[f] += q
        return idx

    def _whole(s):
        """log of the cell size that would keep every row whole, at the points: it falls towards points with a positive index and rises towards negative ones"""
        from scipy.sparse import diags
        from scipy.sparse.csgraph import connected_components
        m = np.bincount(s._fe.ravel(), minlength=len(s._e)) == 2; d = s._d[:, m]; A = (d @ diags(1 / s._w[m]) @ d.T).tocsc(); _, i = np.unique(connected_components(A, directed=False)[1], return_index=True); pin = np.zeros(len(s.tris)); pin[i] = 1; l = -_factor((A + diags(pin)).tocsc()).solve(d @ s._turn[m]) / s.ways
        a = np.repeat(s._area, 3); return np.bincount(s.tris.ravel(), a * np.repeat(l, 3), len(s.verts)) / np.bincount(s.tris.ravel(), a, len(s.verts))

    def _solve(s, turn, at, want, hard, split):
        """The smoothest unit field with the turns `turn`, held to `want` at the points `at`"""
        from scipy.sparse import coo_matrix, diags
        n = len(s.verts); i, j = s._e.T; g = s._w * np.exp(1j * (s._r + turn)); L = coo_matrix((np.r_[s._w, s._w, -g, -g.conj()], (np.r_[i, j, j, i], np.r_[i, j, i, j])), (n, n)).tocsc(); M = s._mass; h = np.zeros(n); q = np.zeros(n, complex); h[at] = hard; q[at] = hard * want
        A = _factor((L + diags(1e-6 * M / M.mean() + h)).tocsc()); u = np.random.default_rng(1).normal(size=(n, 2)) @ [1, 1j]
        if len(at): u = A.solve(q)
        else:
            for _ in range(30): u = A.solve(M * u); u /= np.abs(u).max()
        if split:   # points that belong to one another apart: unit length everywhere, spread a little, again
            A = _factor((diags(M + 0j) + split * L + diags(h)).tocsc())
            for _ in range(40): u = A.solve(M * u / np.maximum(np.abs(u), 1e-12) + q)
        return u

    def finer(s):
        """The same directions on triangles half as large"""
        r = Directions(); i, j = s._e.T; a, b = s.dirs[i], s.dirs[j]; n = _unit(s.normals[i] + s.normals[j]); a = a - _dot(a, n) * n; b = b - _dot(b, n) * n; t = np.arctan2((np.cross(a, b) * n).sum(1), (a * b).sum(1)); f = 2 * np.pi / s.ways; t = (t + f / 2) % f - f / 2; a = _unit(a); q = a * np.cos(t / 2)[:, None] + np.cross(n, a) * np.sin(t / 2)[:, None]
        k = len(s.verts); m = s._fe + k; t = s.tris; v = np.r_[s.verts, (s.verts[i] + s.verts[j]) / 2]; r.part = s.part; own = np.zeros(len(s._e), bool); key = lambda e: e.min(1) * k + e.max(1); own[np.isin(key(s._e), key(s._seg))] = True
        r._build(v, np.concatenate([np.stack([t[:, 0], m[:, 0], m[:, 2]], 1), np.stack([t[:, 1], m[:, 1], m[:, 0]], 1), np.stack([t[:, 2], m[:, 2], m[:, 1]], 1), m]), np.r_[s.normals, n], s.ways); r.dirs = np.r_[s.dirs, q]; r.points, r.given, r.added, r.h, r._stay = s.points, s.given, s.added, s.h / 2, s._stay; h = np.flatnonzero(own); r._seg = np.r_[np.c_[i[h], k + h], np.c_[k + h, j[h]]]
        line = np.full((len(h), 3), np.nan); held = ~np.isnan(s._line).all(); line[:] = _unit(s.verts[j[h]] - s.verts[i[h]]) if held else np.nan; r._line = np.r_[s._line, np.full((len(s._e), 3), np.nan)]; r._line[k + h] = line; from scipy.spatial import cKDTree; r._tree = cKDTree(v); r._size = np.r_[s._size, (s._size[i] + s._size[j]) / 2]; return r

    def net(s, size=8., stretch=1.6, rounds=30, tries=4):
        """A net of four-sided cells along the directions, about `size` mm wide: a number, or a function of points. 

        stretch   cells may get this many times smaller or larger, so that rows need to start or end less often: around a fan they grow outwards. 1: as even as possible
        tries     nets made in different orders at the same time, of which the most regular is kept"""
        if s.ways != 4: raise ValueError("a net of four-sided cells needs directions with ways=4")
        
        if stretch < 1: raise ValueError("stretch is at least 1")
        g = s._whole() if stretch > 1 else np.zeros(len(s.verts)); M = s._mass / s._mass.sum(); g = g - g @ M; a = np.log(stretch); c = 0.
        for _ in range(20): c += np.clip(g - c, -a, a) @ M   # the usual size stays the one asked for
        s._size = np.exp(np.clip(g - c, -a, a)); h = _values(size, s.verts, "size") * s._size; d = s
        if h.min() <= 0: raise ValueError("the size of the cells has to be larger than 0")
        while 2 * h.min() < 4.5 * d.h:
            if len(d.verts) > 4e5: raise ValueError(f"cells of {h.min():.2g} mm are too small for a surface of this size")
            d = d.finer()
        from concurrent.futures import ThreadPoolExecutor
        L = _levels(d, size)
        with ThreadPoolExecutor(tries) as ex: r = list(ex.map(lambda k: _net(d, *L, rounds, k), range(max(int(tries), 1))))
        bad, net = min(r, key=lambda x: x[0]); bad = int(bad // 1000)
        if bad: warnings.warn(f"{bad} cells of the net are folded: the points lie too close to one another, to a border or to a sharp edge for cells of this size", stacklevel=2)
        return net


def steer(part, points=(), guides=(), where=None, align=True, ways=4, detail=None):
    """Directions on the surface of a body that turn around the points you give, and are as smooth as possible elsewhere.

    points   rows (x, y, z, index). 1: rows fan out from the point, with rings around it; .25: a corner where three rows meet; -.25: one where five meet; .5 and -.5: twice that. Multiples of 1 / ways
    guides   rows (x, y, z, dx, dy, dz): the direction wanted near a place, without a singular point
    where    only a part of the surface: a body, or a function of points that is below 0 inside, cuts it cleanly; a function that returns True and False picks triangles by their middle, for whole flat faces
    align    follow open borders and sharp edges
    ways     equal directions at each place: 4 for nets, 2 for fibres (then .5 and -.5 are the smallest), 1 for arrows
    detail   mm, triangle size of the surface; default 1/80 of the body"""
    from scipy.spatial import cKDTree
    b = body(part); lo, hi = (np.asarray(x, float) for x in b.extent()); h = float(detail or (hi - lo).max() / 80); m = b.mesh(h); v, t = m.verts.astype(float), m.tris.astype(np.int64)
    if where is not None: k = np.asarray(where(v[t].mean(1))); v, t = _cut(v, t, np.asarray(where(v), float)) if k.dtype != bool else (lambda u, i: (v[u], i.reshape(-1, 3)))(*np.unique(t[k], return_inverse=True))
    if not len(t): raise ValueError("nothing is left of the surface")
    p = v[t]; fn = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]); n = np.zeros_like(v)
    for k in range(3): np.add.at(n, t[:, k], fn)
    s = Directions(); s.part = b; s._build(v, t, _unit(n), ways); s._tree = cKDTree(v); s.h = h; F = cKDTree(p.mean(1)); k = np.zeros(len(t)); given = np.asarray(points, float).reshape(-1, 4)
    if len(given):
        i = given[:, 3] * ways
        if np.abs(i - np.rint(i)).max() > 1e-6: raise ValueError(f"an index has to be a multiple of 1/{ways}")
        f = F.query(given[:, :3])[1]; np.add.at(k, f, np.rint(i))
    # what the field has to follow
    at, to = [], []; fn = _unit(fn); s._line = np.full((len(v), 3), np.nan); s._seg, s._stay = s.border, np.zeros(0, int)
    e = s.border; cnt = np.bincount(s._fe.ravel(), minlength=len(s._e)); o = np.argsort(s._fe.ravel(), kind="stable"); fo = np.repeat(np.arange(len(t)), 3)[o]; st = np.r_[0, np.cumsum(cnt)][:-1]; two = np.flatnonzero(cnt == 2); sharp = (fn[fo[st[two]]] * fn[fo[st[two] + 1]]).sum(1) < np.cos(np.radians(50)); e = np.r_[e, s._e[two[sharp]]]
    if len(e):
        dd = _unit(v[e[:, 1]] - v[e[:, 0]]); T = np.zeros((len(v), 3, 3)); q = dd[:, :, None] * dd[:, None, :]; np.add.at(T, e[:, 0], q); np.add.at(T, e[:, 1], q); u = np.unique(e); w, V = np.linalg.eigh(T[u]); deg = np.bincount(e.ravel(), minlength=len(v))[u]; ok = (w[:, 2] > .8 * deg) & (deg == 2); s._seg, s._stay = e, u[~ok]
        if align: at.append(u[ok]); to.append(V[ok, :, 2]); s._line[u[ok]] = V[ok, :, 2]
    g = np.asarray(guides, float).reshape(-1, 6)
    if len(g): at.append(s._tree.query(g[:, :3])[1]); to.append(_unit(g[:, 3:]))
    at = np.concatenate(at).astype(int) if at else np.zeros(0, int); to = np.concatenate(to) if len(at) else np.zeros((0, 3)); want = np.exp(1j * ways * np.arctan2((to * s._y[at]).sum(1), (to * s._x[at]).sum(1)))
    # first with the given points only: the rest finds its own places
    tot = ways * s._hol.sum() / (2 * np.pi); left = tot - k.sum(); rest = np.zeros(len(t)); cells = float(s._area.sum())
    if not len(s.border) and abs(left) > .5:
        far = 1. if not len(given) else np.clip(np.linalg.norm(p.mean(1)[:, None] - given[None, :, :3], axis=2).min(1) / (.15 * cells ** .5), 0, 1); q = (s._area / cells + np.abs(s._hol) / np.abs(s._hol).sum()) * far; rest = 2 * np.pi * left * q / q.sum()
    x = s._flat(k, rest); ph = np.angle(s._solve(x, at, want, 1e3, .002 * cells)); idx = s._index(ph, x, k)
    if len(given) and (idx != k).any():
        g = np.linalg.norm(given[:, None, :3] - given[None, :, :3], axis=2) + 1e9 * np.eye(len(given)); idx = s._apart(k, idx, given, min(.15 * cells ** .5, .45 * g.min()))
    if (idx != k).any(): k0, k = k, idx; x = s._flat(k, 0); ph = np.angle(s._solve(x, at, want, 1e3, 0)); idx = s._index(ph, x, k); k = k0
    s._turn = _wrap(ph[s._e[:, 1]] - ph[s._e[:, 0]] - s._r - x) + x; extra = idx - k; j = np.flatnonzero(extra); s.added = len(j); s.given = len(given); s.points = np.r_[given, np.c_[p.mean(1)[j], extra[j] / ways]]; s.phase = ph / ways; s.dirs = s._x * np.cos(s.phase)[:, None] + s._y * np.sin(s.phase)[:, None]; return s


class _Level:
    """Points with normal, direction and cell size, on which the cells find their places; coarser levels come first"""
    def __init__(s, v, n, q, h, line, stay, e, w): s.v, s.n, s.q, s.h, s.line, s.stay, s.e, s.w = v, n, q, h, line, stay, e, w; s.t = np.cross(n, q); s.c = np.cross(n, line)
    def coarser(s):
        n = len(s.v); mate = np.full(n, -1); e = s.e; r = np.random.default_rng(n).random(len(e)) * .5 + (s.n[e[:, 0]] * s.n[e[:, 1]]).sum(1)
        for _ in range(6):
            ok = (mate[e[:, 0]] < 0) & (mate[e[:, 1]] < 0); e, r = e[ok], r[ok]
            if not len(e): break
            b = np.full(n, -9.); np.maximum.at(b, e[:, 0], r); np.maximum.at(b, e[:, 1], r); m = (r >= b[e[:, 0]]) & (r >= b[e[:, 1]]); mate[e[m, 0]], mate[e[m, 1]] = e[m, 1], e[m, 0]
        mate = np.where(mate < 0, np.arange(n), mate); a = np.minimum(mate, np.arange(n)); u, s.up = np.unique(a, return_inverse=True); s.up = s.up.ravel(); b = mate[u]; fix = ~np.isnan(s.line[:, 0]) + 2 * ~np.isnan(s.stay[:, 0]); a = np.where(fix[b] > fix[u], b, u); b = np.where(a == u, b, u); both = ((fix[a] == fix[b]) & (fix[a] < 2))[:, None]; w0, w1 = s.w[a][:, None], s.w[b][:, None]   # points on an edge stay on it
        v = np.where(both, (w0 * s.v[a] + w1 * s.v[b]) / (w0 + w1), s.v[a]); m = _unit(np.where(both, w0 * s.n[a] + w1 * s.n[b], s.n[a])); q = s.q[a]; q = _unit(q - _dot(q, m) * m); e = np.sort(s.up[s.e], axis=1); e = np.unique(e[e[:, 0] != e[:, 1]], axis=0); return _Level(v, m, q, (s.h[a] + s.h[b]) / 2, s.line[a], s.stay[a], e, (w0 + w1 * (a != b)[:, None])[:, 0])
    def middle(s, i, j):
        a, b = s.v[i], s.v[j]; m, k = s.n[i], s.n[j]; c = _dot(m, k); d = 1 / (1 - c * c + 1e-4); x, y = _dot(m, b - a), _dot(k, a - b); return (a + b) / 2 - ((x + c * -y) * m + (y + c * -x) * k) * d / 2
    def near(s, i, o, p): d = p - o; h = s.h[i][:, None]; return o + (s.q[i] * np.rint(_dot(d, s.q[i]) / h) + s.t[i] * np.rint(_dot(d, s.t[i]) / h)) * h
    def corners(s, i, o, p):
        """the four corners of the cell around p, and their numbers"""
        h = s.h[i][:, None]; a, b = np.floor(_dot(p - o, s.q[i]) / h), np.floor(_dot(p - o, s.t[i]) / h); g = np.stack([np.concatenate([a + x, b + y], 1) for x in (0, 1) for y in (0, 1)], 1); return o[:, None] + (g[..., :1] * s.q[i][:, None] + g[..., 1:] * s.t[i][:, None]) * h[:, None], g
    def meet(s, i, oi, j, oj):
        """the two closest corners of the cells of i and j between them, with their numbers"""
        m = s.middle(i, j); (A, a), (B, b) = s.corners(i, oi, m), s.corners(j, oj, m); k = ((A[:, :, None] - B[:, None]) ** 2).sum(-1).reshape(len(i), -1).argmin(1); r = np.arange(len(i)); return A[r, k // 4], B[r, k % 4], a[r, k // 4], b[r, k % 4]
    def hold(s, i, o): c = s.c[i]; m = ~np.isnan(c[:, 0]); o[m] -= _dot(o[m] - s.v[i[m]], c[m]) * c[m]; t = s.stay[i]; m = ~np.isnan(t[:, 0]); o[m] = t[m]; return o
    def relax(s, o, rounds, seed=0):
        i, j = np.r_[s.e[:, 0], s.e[:, 1]], np.r_[s.e[:, 1], s.e[:, 0]]; k = np.argsort(i, kind="stable"); at = np.r_[0, np.cumsum(np.bincount(i, minlength=len(s.v)))]; o = np.array(o, float); f = lambda a: N.ptr(np.ascontiguousarray(a, float)); u = lambda a: N.ptr(np.ascontiguousarray(a, "u4"))
        N.L.fk_cells(N.U64(len(s.v)), f(s.v), f(s.n), f(s.q), f(s.h), f(s.c), f(s.stay), u(at), u(j[k]), u(np.random.default_rng(seed).permutation(len(s.v))), N.ptr(o), int(rounds)); return o


def _graph(l, o):
    """Points whose cells agree on a place become one node; neighbours one step apart get an edge. Faces follow by walking around them."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    i, j = l.e.T; _, _, a, b = l.meet(i, o[i], j, o[j]); x, y = _dot(l.q[j], l.q[i])[:, 0], _dot(l.q[j], l.t[i])[:, 0]; k = np.rint(np.arctan2(y, x) / (np.pi / 2)).astype(int) % 4; c, s = np.array([1, 0, -1, 0])[k], np.array([0, 1, 0, -1])[k]
    d = a - np.c_[c * b[:, 0] - s * b[:, 1], s * b[:, 0] + c * b[:, 1]]; step = np.abs(d).sum(1); n = len(l.v); m = step == 0; cnt, lab = connected_components(coo_matrix((np.ones(m.sum()), (i[m], j[m])), (n, n)), directed=False); m = step == 1; e = np.sort(lab[l.e[m]], axis=1); e, w = np.unique(e[e[:, 0] != e[:, 1]], axis=0, return_counts=True)
    W = np.bincount(lab, minlength=cnt); mean = lambda x: np.stack([np.bincount(lab, x[:, k], cnt) for k in range(3)], 1) / W[:, None]; return mean(o), _unit(mean(l.n)), e, w, lab, W


def _faces(p, n, e):
    """Closed walks around the faces of a net of edges on a surface, seen from outside"""
    a = np.zeros_like(n); a[np.arange(len(n)), np.abs(n).argmin(1)] = 1; x = _unit(np.cross(n, a)); y = np.cross(n, x); u, v = np.r_[e[:, 0], e[:, 1]], np.r_[e[:, 1], e[:, 0]]; d = p[v] - p[u]; an = np.arctan2((d * y[u]).sum(1), (d * x[u]).sum(1)); o = np.lexsort((an, u)); u, v = u[o], v[o]; c = np.bincount(u, minlength=len(p)); st = np.r_[0, np.cumsum(c)[:-1]]
    at = {(i, j): k for k, (i, j) in enumerate(zip(u.tolist(), v.tolist()))}; back = np.array([at[j, i] for i, j in zip(u.tolist(), v.tolist())]); nxt = st[v] + (back - st[v] - 1) % c[v]   # turn right-most at every node
    seen = np.zeros(len(u), bool); out = []; nx = nxt.tolist(); ul = u.tolist()
    for k in range(len(u)):
        if seen[k]: continue
        f = []
        while not seen[k]: seen[k] = True; f.append(ul[k]); k = nx[k]
        out.append(f)
    return out


def _onto(p, a, b):
    """The nearest points on the line pieces a-b"""
    from scipy.spatial import cKDTree
    i = cKDTree((a + b) / 2).query(p, min(8, len(a)))[1].reshape(len(p), -1); u, d = a[i], (b - a)[i]; q = u + d * np.clip(((p[:, None] - u) * d).sum(-1) / np.maximum((d * d).sum(-1), 1e-12), 0, 1)[..., None]; k = ((q - p[:, None]) ** 2).sum(-1).argmin(1); return q[np.arange(len(p)), k]


def _split(f, p, most=6):
    """Large faces cut in two along short lines until none has more than `most` sides"""
    todo, out = [f], []
    while todo:
        f = todo.pop(); n = len(f)
        if n <= most: out.append(f); continue
        q = p[f]; best = min(((np.linalg.norm(q[i] - q[j]) / min(j - i, n - j + i), i, j) for i in range(n) for j in range(i + 3, n) if n - j + i >= 3))[1:]; todo += [f[best[0]:best[1] + 1], f[best[1]:] + f[:best[0] + 1]]
    return out


def _round(f, p, c, h, most=8):
    """A face around the hub c, made rounder: corners that stick in or out are cut off as faces of their own"""
    rest = []
    while len(f) > 5:
        n = len(f); best = (.8 * h if len(f) <= most else 1.7 * h, None)
        for w in (2, 3):
            for i in range(n):
                a, b = p[f[i]], p[f[(i + w) % n]]; d = b - a; t = np.clip((c - a) @ d / max(d @ d, 1e-12), 0, 1); l = np.linalg.norm(d)
                if np.linalg.norm(a + t * d - c) > .5 * h and l < best[0]: best = (l, i, w)
        if best[1] is None: break
        i, w = best[1:]; f = f[i:] + f[:i]; rest.append(f[:w + 1]); f = [f[0]] + f[w:]
    return f, rest


def _flat_cells(P, Q, N): q = P[Q]; return (np.cross(q[:, 2] - q[:, 0], q[:, 3] - q[:, 1]) * N[Q].mean(1)).sum(1)


def _unfold(P, Q, b, H, still, tries=6):
    """Moves single points of folded cells to the place nearby where all cells around them open best"""
    for _ in range(tries):
        N = np.asarray(b.normals(P), float); bad = np.unique(Q[_flat_cells(P, Q, N) <= 0])
        if not len(bad): break
        for i in bad[~still[bad]]:
            q = Q[(Q == i).any(1)]; k = (q == i).argmax(1); r = np.arange(len(q)); A, B, C = (P[q[r, (k + j) % 4]] for j in (1, 2, 3)); m = N[i]; x = _unit(np.cross(m, A[0] - P[i])); y = np.cross(m, x); a = np.arange(16) * np.pi / 8; c = np.concatenate([[P[i]]] + [P[i] + H[i] * l * (np.cos(a)[:, None] * x + np.sin(a)[:, None] * y) for l in (.15, .3, .5, .8)])
            area = lambda u, v, w: (np.cross(v - u, w - u) @ m); X = c[:, None]; low = np.minimum(np.minimum(area(X, A, B), area(X, B, C)), np.minimum(area(X, A, C), area(A, B, C)[None] + 1e9)).min(1); P[i] = c[int(low.argmax())]
        i = bad[~still[bad]]; P[i] -= np.asarray(b.normals(P[i]), float) * np.clip(np.asarray(b(P[i]), float), -1, 1)[:, None]
    return P


def _levels(s, size):
    """The surface from fine to coarse, with what is held in place, and the first rings around full turns"""
    v, n = s.verts, s.normals; h = 2 * _values(size, v, "size") * s._size   # twice as large: every face is split at the end
    stay = np.full((len(v), 3), np.nan); g = s.points[:s.given]; held = np.r_[v[s._stay], g[g[:, 3] < .3, :3]]
    if len(held): from scipy.spatial import cKDTree; f, i = cKDTree(held).query(v); f = f < _HOLD * h; stay[f] = held[i[f]]   # everything near a corner, or a point that gets a node, belongs to it
    rings = []
    for q in g[g[:, 3] >= .9]:   # around a full turn the first ring is laid by hand: six nodes, one cell away
        i = s._near(q[:3]); r = h[i]; d = v - q[:3]; l = np.linalg.norm(d, axis=1); a = np.arctan2(d @ np.cross(n[i], s.dirs[i]), d @ s.dirs[i]); k = np.rint(a / (np.pi / 3)).astype(int) % 6; at = np.pi / 3 * np.arange(6); at = q[:3] + r * (np.cos(at)[:, None] * s.dirs[i] + np.sin(at)[:, None] * np.cross(n[i], s.dirs[i])); at = v[s._near(at)]; m = (l < 1.4 * r) & (n @ n[i] > 0); stay[m] = at[k[m]]; rings.append([np.flatnonzero(m & (k == j) & (l > .6 * r)) for j in range(6)])
    L = [_Level(v, n, s.dirs, h, s._line, stay, s._e, s._mass / s._mass.mean())]
    while len(L[-1].v) > 40:
        c = L[-1].coarser()
        if len(c.v) > .9 * len(L[-1].v): break
        L.append(c)
    return L, rings


def _net(s, L, rings, rounds, seed):
    v, h = s.verts, L[0].h
    o = L[-1].relax(L[-1].v.copy(), 3 * rounds, seed)
    for l in L[-2::-1]: o = o[l.up]; o = o - _dot(o - l.v, l.n) * l.n; i = np.arange(len(l.v)); o = l.relax(l.hold(i, l.near(i, o, l.v)), rounds if len(l.v) < 8000 else max(rounds // 4, 4), seed)
    p, m, e, _, lab, W = _graph(L[0], o); H = np.bincount(lab, h) / W; hubs = [q for q in s.points[:s.given] if q[3] >= .3]; dead = np.zeros(len(p), bool)
    for q in hubs: dead |= np.linalg.norm(p - q[:3], axis=1) < 1. * H
    for q in rings:
        if min(map(len, q)): r = [int(np.bincount(lab[k]).argmax()) for k in q]; dead[r] = False; e = np.r_[e[np.isin(e, r).sum(1) < 2], np.sort(np.c_[r, r[1:] + r[:1]], axis=1)]
    e = e[~dead[e].any(1)]; to = np.arange(len(p))   # nodes much closer than a cell become one
    for i, j in e[np.linalg.norm(p[e[:, 0]] - p[e[:, 1]], axis=1) < .45 * H[e].mean(1)].tolist():
        if to[i] == i and to[j] == j: i, j = (i, j) if W[i] >= W[j] else (j, i); to[j] = i
    e = to[to[e]]; e = np.unique(np.sort(e[e[:, 0] != e[:, 1]], axis=1), axis=0); edge = np.zeros(len(p), bool); near = edge
    if len(s.border): a, b = v[s.border].transpose(1, 0, 2); d = np.linalg.norm(_onto(p, a, b) - p, axis=1); edge, near = d < .3 * H, d < .7 * H
    while True:   # loose ends go; a node between only two edges is passed over
        d = np.bincount(e.ravel(), minlength=len(p)); one = d[e] == 1
        if one.any(): e = e[~one.any(1)]; continue
        two = np.flatnonzero((d == 2) & ~edge)
        if not len(two): break
        k = (e == two[0]).any(1); q = e[k].ravel(); q = np.sort(q[q != two[0]]); e = np.unique(np.r_[e[~k], [q]] if q[0] != q[1] else e[~k], axis=0)
    if not len(e): raise ValueError("no cells of this size fit on the surface")
    def outside(f):
        """Is this walk the rim of an opening? A walk around a cell turns once; around an opening it does not, or it is long and close to the border"""
        if not len(s.border): return False
        q = p[f]; k = m[f]; a, b = q - np.roll(q, 1, 0), np.roll(q, -1, 0) - q; return np.arctan2((np.cross(a, b) * k).sum(1), (a * b).sum(1)).sum() < np.pi or len(f) > 6 and near[f].mean() > .7
    F = _faces(p, m, e); faces, mid, pin = [], [], {}; count = len(p)
    for f in F:
        if outside(f): continue
        c = p[f].mean(0)
        hub = [k for k, x in enumerate(hubs) if np.linalg.norm(c - x[:3]) < 1. * H[f].mean()]
        core, cut = _round(f, p, hubs[hub[0]][:3], H[f].mean()) if hub else (None, _split(f, p))
        for g in cut + [core] * bool(hub):
            if len(set(g)) < 3: continue
            if g is core: pin[count + len(e) + len(faces)] = hubs[hub[0]][:3]
            faces.append(g); mid.append(p[g].mean(0))
    # every face into four-sided ones: around its middle, from the middles of its edges
    ed = {}; quads = []
    def half(i, j): return ed.setdefault((min(i, j), max(i, j)), len(ed))
    pairs = [[half(f[k], f[(k + 1) % len(f)]) for k in range(len(f))] for f in faces]; ne = len(ed); em = np.array([(p[i] + p[j]) / 2 for i, j in ed]); pin = {k - len(e) + ne: x for k, x in pin.items()}
    for c, (f, g) in enumerate(zip(faces, pairs)): quads += [[f[k], count + g[k], count + ne + c, count + g[k - 1]] for k in range(len(f))]
    P = np.r_[p, em, np.array(mid)]; Q = np.array(quads); u, i = np.unique(Q, return_inverse=True); Q = i.reshape(-1, 4); new = np.full(len(P), -1); new[u] = np.arange(len(u)); P = P[u]; b = s.part; net = Quads(P, Q, np.zeros_like(P), b); E = net._pairs()[0]; val = np.bincount(E.ravel(), minlength=len(P)); near = np.linalg.norm(P[E[:, 0]] - P[E[:, 1]], axis=1); H = np.bincount(E.ravel(), np.repeat(near, 2), len(P)) / val; fixed = {int(new[k]): x for k, x in pin.items() if new[k] >= 0}
    rim = np.zeros(len(P), bool); rim[net.border.ravel()] = True
    for q in s.points[:s.given]:   # the corner of the net that belongs to a given point moves onto it
        if q[3] < .3: d = np.linalg.norm(P - q[:3], axis=1) / H + 1.5 * (val != 4 - round(4 * q[3])) + 9 * rim; k = int(d.argmin()); fixed.update({k: q[:3]} if d[k] < 3 else {})
        elif not any((x == q[:3]).all() for x in fixed.values()): d = np.linalg.norm(P - q[:3], axis=1) + 1e9 * rim; d[list(fixed)] = 1e9; fixed[int(d.argmin())] = q[:3]
    on = rim.copy()
    if len(s._seg):
        a, c = v[s._seg].transpose(1, 0, 2); on |= np.linalg.norm(_onto(P, a, c) - P, axis=1) < .2 * H
        for x in v[s._stay]: d = np.where(rim if rim.any() else on, np.linalg.norm(P - x, axis=1) / H, 9); k = int(d.argmin()); fixed.update({k: x} if d[k] < 1.3 else {})
    line = E[on[E].all(1)] if len(s._seg) else E[:0]; deg = np.bincount(line.ravel(), minlength=len(P)); fk, fx = np.array(list(fixed), int), np.array(list(fixed.values())).reshape(-1, 3); start = P[fk].copy()
    def mean(e, d): a = np.zeros_like(P); np.add.at(a, e[:, 0], P[e[:, 1]]); np.add.at(a, e[:, 1], P[e[:, 0]]); return a / np.maximum(d, 1)[:, None] - P
    for r in range(80):   # even out a little, on the surface and along its edges
        N = np.asarray(b.normals(P), float); d = mean(E, val); l = mean(line, deg); d[on] = np.where((deg == 2)[on, None], l[on], 0); d -= _dot(d, N) * N; P = P + .5 * d; P[fk] = start + (fx - start) * min((r + 1) / 12, 1); P = P - N * np.clip(np.asarray(b(P), float), -1, 1)[:, None]
        if on.any(): P[on] = _onto(P[on], a, c)
        P[fk] = start + (fx - start) * min((r + 1) / 12, 1)
        if r >= 23 and not r % 4:   # longer only while cells are folded
            q = P[Q]
            if (_dot(np.cross(q[:, 2] - q[:, 0], q[:, 3] - q[:, 1]), N[Q].mean(1)) > 0).all(): break
    P = _unfold(P, Q, b, H, on | np.isin(np.arange(len(P)), fk)); net.verts, net.normals = P, np.asarray(b.normals(P), float); bad = int((_flat_cells(P, Q, net.normals) <= 0).sum())
    wrong = sum(val[int(np.linalg.norm(P - q[:3], axis=1).argmin())] != 4 - round(4 * q[3]) for q in s.points[:s.given] if q[3] < .3); return 1000 * bad + 5 * wrong + int(((val != 4) & ~rim).sum()), net
