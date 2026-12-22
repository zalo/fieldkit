"""Lattices around a whole body: a net of four-sided cells on its surface, and layers of struts on that net. Beta: names and defaults may change, and nothing was printed yet.

    net = fk.wrap(foot, 9)                                   # four-sided cells of about 9 mm all around, without a pole
    shoe = net.pick(lambda p: p[:, 2] < 60).lattice(lambda p, n: 4 + 16 * (n[:, 2] < -.5), radius=.8, layers=lambda p, n: 1 + 2 * (n[:, 2] < -.5), rim=1.8)

Cell maps (cells_on, cells_between) need a face with two directions. A helmet, a shoe or a grip closes on itself, and rows on it would run together in a point. The net is a box whose six sides shrink onto the body, so that rows only turn at its eight corners."""
import numpy as np
from .body import body
from .cad import beams


class Quads:
    """Four-sided cells on a surface. verts (n, 3), quads (m, 4), normals (n, 3) pointing outwards.

    pick(keep)     only the cells whose middle passes: a body (what lies inside it; the border then follows its surface) or a function of points
    lattice(...)   struts in one or more layers between the net and a second surface
    border         edges at which cells are missing"""
    def __init__(s, verts, quads, normals, part=None): s.part = part; s.verts, s.quads, s.normals = np.asarray(verts, float), np.asarray(quads, int), np.asarray(normals, float)
    def __repr__(s): return f"<net of {len(s.quads):,} four-sided cells, edges {np.percentile(s.edges, 5):.1f} to {np.percentile(s.edges, 95):.1f} mm (beta)>"
    @property
    def edges(s): e = s._pairs()[0]; return np.linalg.norm(s.verts[e[:, 0]] - s.verts[e[:, 1]], axis=1)
    def _pairs(s): return np.unique(np.sort(s.quads[:, [0, 1, 1, 2, 2, 3, 3, 0]].reshape(-1, 2), axis=1), axis=0, return_counts=True)
    @property
    def border(s): e, n = s._pairs(); return e[n == 1]
    def pick(s, keep, smooth=True):
        """Part of the net. smooth: with a body, the points of the new border move onto its surface, so that an opening gets a clean edge instead of steps"""
        c = s.verts[s.quads].mean(1); k = np.asarray(keep(c)); edge = smooth and k.dtype != bool; old = np.zeros(len(s.verts), bool); old[s.border.ravel()] = True; k = k if k.dtype == bool else k < 0; u, i = np.unique(s.quads[k], return_inverse=True)
        if not len(u): raise ValueError("no cell of the net is left")
        r = Quads(s.verts[u], i.reshape(-1, 4), s.normals[u], s.part)
        if not edge or s.part is None: return r
        b = np.zeros(len(u), bool); b[r.border.ravel()] = True; b &= ~old[u]; p = r.verts; e = r._pairs()[0]; be = r.border; be = be[b[be].all(1)]; near = np.bincount(e.ravel(), minlength=len(p)) * 1.; deg = np.bincount(be.ravel(), minlength=len(p)) * 1.; free = ~b & ~old[u]
        def mean(e, d): a = np.zeros_like(p); np.add.at(a, e[:, 0], p[e[:, 1]]); np.add.at(a, e[:, 1], p[e[:, 0]]); return a / np.maximum(d, 1)[:, None] - p
        for _ in range(40):
            m = np.asarray(s.part.normals(p), float); d, on = mean(e, near), mean(be, deg); d[b] = 0; q = b & (deg == 2); d[q] = on[q]; d -= (d * m).sum(1, keepdims=True) * m; p = p + .5 * np.where((free | b)[:, None], d, 0)
            g = np.asarray(keep.normals(p[b]), float); g -= (g * m[b]).sum(1, keepdims=True) * m[b]; l = np.maximum((g * g).sum(1, keepdims=True), .05); p[b] -= g / l * np.clip(np.asarray(keep(p[b]), float), -3, 3)[:, None]; p = p - np.asarray(s.part.normals(p), float) * np.asarray(s.part(p), float)[:, None]
        r.verts, r.normals = p, np.asarray(s.part.normals(p), float); return r
    def outer(s, depth): """Points of the second surface: depth in mm along the normals, a number, one per point, or a function of (points, normals) that may also return whole points (n, 3)."""; d = depth(s.verts, s.normals) if callable(depth) else depth; d = np.asarray(d, float); return d if d.ndim == 2 else s.verts + s.normals * np.broadcast_to(d, len(s.verts))[:, None]

    def struts(s, depth, unit="bcc", layers=1, skin="grid", posts=False):
        """The struts as numbers: nodes (n, 3), pairs (m, 2) and layer 0..1 of every node, 0 on the net. See lattice."""
        from .lattice import _unit
        P, Q = s.verts, s.outer(depth); K = layers(P, s.normals) if callable(layers) else layers; K = np.maximum(np.rint(np.broadcast_to(np.asarray(K, float), len(P))[s.quads].mean(1)), 1).astype(int); pts, prs, lev, n = [], [], [], 0
        def add(p, e, w): nonlocal n; pts.append(p.reshape(-1, 3)); prs.append(np.asarray(e, int).reshape(-1, 2) + n); lev.append(np.asarray(w, float).ravel()); n += len(pts[-1])
        corner = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)
        def place(q, uvw):   # points of the unit cell (k, 3), with w through all layers, in every cell
            u, v, w = uvw.T; f = np.stack([(u if c[0] else 1 - u) * (v if c[1] else 1 - v) for c in corner]); a, b = (np.einsum("ck,qcx->qkx", f, X[q]) for X in (P, Q)); return a + (b - a) * w[:, None]
        if unit is not None:
            nodes = np.array(_unit(unit), float).reshape(-1, 3); pairs = np.arange(len(nodes)).reshape(-1, 2)
            for k in np.unique(K):
                q = s.quads[K == k]
                for l in range(k): t = nodes.copy(); t[:, 2] = (t[:, 2] + l) / k; add(place(q, t), (pairs[None] + np.arange(len(q))[:, None, None] * len(t)), np.tile(t[:, 2], len(q)))
        if skin:   # both faces: the edges of the net, and one or both diagonals
            e = s._pairs()[0]; i, j = s.quads[:, [0, 2]], s.quads[:, [1, 3]]; e = np.r_[e, i, j] if skin == "cross" else np.r_[e, i] if skin == "x" else e
            for X, w in ((P, 0.), (Q, 1.)): add(X, e, np.full(len(X), w))
        lo, hi = np.full(len(P), 99), np.zeros(len(P), int); np.minimum.at(lo, s.quads.ravel(), np.repeat(K, 4)); np.maximum.at(hi, s.quads.ravel(), np.repeat(K, 4)); edge = np.zeros(len(P), bool); edge[s.border.ravel()] = True
        i = np.where((lo != hi) | edge | posts)[0]   # where the number of layers changes, posts hold the ends of the struts
        if len(i):
            m = 12; w = np.arange(m + 1) / m; add(P[i, None] + (Q - P)[i, None] * w[:, None], np.arange(len(i))[:, None, None] * (m + 1) + np.c_[np.arange(m), np.arange(1, m + 1)], np.tile(w, len(i)))
        p, e, w = np.concatenate(pts), np.concatenate(prs), np.concatenate(lev); r, at, inv = np.unique(np.rint(p / 1e-3).astype(np.int64), axis=0, return_index=True, return_inverse=True); e = np.sort(inv.ravel()[e], axis=1); e = np.unique(e[e[:, 0] != e[:, 1]], axis=0); return p[at], e, w[at]

    def lattice(s, depth, radius=.8, unit="bcc", layers=1, skin="grid", posts=False, rim=None, name="net"):
        """Struts between the net and a second surface.

        depth    how far away that is, in mm: a number, or a function of (points, normals), which may also return the points themselves
        radius   of the struts: a number, or a function of (points, layer), with layer from 0 on the net to 1 outside
        unit     a kind of strut_lattice, such as "bcc" (gives way) or "octet" (stiff), your own (nodes in 0..1, pairs), or None for the skins only
        layers   of cells: a number, or a function of (points, normals), so that a sole gets more than an upper
        skin     net on both faces: "grid", "x" with one diagonal, "cross" with both, or None
        posts    struts straight through at every node of the net: much stiffer when pressed
        rim      radius of the band along open borders"""
        if skin not in (None, "grid", "x", "cross"): raise ValueError("skin is 'grid', 'x', 'cross' or None")
        p, e, w = s.struts(depth, unit, layers, skin, posts); r = radius(p, w) if callable(radius) else radius; b = beams(p, e, np.broadcast_to(np.asarray(r, float), len(p)).copy() if np.ndim(r) else float(r), name=name)
        if rim and len(s.border): m = (s.verts + s.outer(depth)) / 2; b = b | beams(m, s.border, float(rim), name=name + " rim")
        return b


def wrap(part, size=8., rounds=80):
    """A net of four-sided cells, about `size` mm wide, around a body: a box that shrinks onto it. For shapes like a foot, a head or a grip; a body with holes or thin arms gets folds, which is an error. Beta."""
    b = body(part); lo, hi = (np.asarray(v, float) for v in b.extent()); n = np.maximum(np.rint((hi - lo) * .85 / size).astype(int), 2); pts, quads, k = [], [], 0
    for a in range(3):
        for end in (0, 1):
            i, j = (a + 1) % 3, (a + 2) % 3; u, v = np.meshgrid(np.arange(n[i] + 1), np.arange(n[j] + 1), indexing="ij"); g = np.zeros((u.size, 3), int); g[:, i], g[:, j], g[:, a] = u.ravel(), v.ravel(), end * n[a]; pts.append(g); q = np.arange(u.size).reshape(u.shape) + k; f = np.stack([q[:-1, :-1], q[1:, :-1], q[1:, 1:], q[:-1, 1:]], -1).reshape(-1, 4); quads.append(f if end else f[:, ::-1]); k += u.size
    g, inv = np.unique(np.concatenate(pts), axis=0, return_inverse=True); f = inv.ravel()[np.concatenate(quads)]; c = 2 * g / n - 1; x, y, z = c.T; c = np.c_[x * np.sqrt(1 - y * y / 2 - z * z / 2 + y * y * z * z / 3), y * np.sqrt(1 - z * z / 2 - x * x / 2 + z * z * x * x / 3), z * np.sqrt(1 - x * x / 2 - y * y / 2 + x * x * y * y / 3)]   # onto a ball first: no corner sticks out
    p = (lo + hi) / 2 + c * (hi - lo) * .5; e = np.unique(np.sort(f[:, [0, 1, 1, 2, 2, 3, 3, 0]].reshape(-1, 2), axis=1), axis=0); deg = np.bincount(e.ravel(), minlength=len(p)).astype(float)[:, None]
    def onto(p, times=3):
        for _ in range(times): m = b.normals(p); p = p - m * np.clip(np.asarray(b(p), float), -size, size)[:, None]
        return p
    p = onto(p, 6)
    for k in range(rounds):   # even out the cells within the surface, and go back to it
        a = np.zeros_like(p); np.add.at(a, e[:, 0], p[e[:, 1]]); np.add.at(a, e[:, 1], p[e[:, 0]]); d = a / deg - p; m = b.normals(p); p = onto(p + .6 * (d - (d * m).sum(1, keepdims=True) * m), 1)
    p = onto(p); m = np.asarray(b.normals(p), float); q = p[f]; across = np.cross(q[:, 2] - q[:, 0], q[:, 3] - q[:, 1]); fold = float(((across * m[f].mean(1)).sum(1) <= 0).mean()); off = float(np.abs(np.asarray(b(p), float)).max())
    if fold > .002 or off > .1 * size: raise ValueError(f"the net does not fit this body: {100 * fold:.1f} % of its cells are folded, and it is up to {off:.2g} mm away from the surface. Take smaller cells or a simpler body")
    return Quads(p, f, m, b)
