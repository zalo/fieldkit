"""An irregular minimal surface that fills a body: the same in all directions, with cells as small or large as a field says, and two separate channel systems.

    s = fk.adaptive_surface(part, cell=fk.ramp(fk.z, 0, 40, 5, 12))
    light = part.shell(1) | s.wall(0.8)          # a wall along the surface
    hot, cold = s.side(0, gap=.5), s.side(1, gap=.5)   # the two spaces it separates

Surfaces of this kind are known as spherenes, from the company of that name, which builds them from the edges of Voronoi cells and holds patents on that (US 12427722). This module does not
use that construction: it packs soft balls of the wanted sizes, lets neighbours grow together, and relaxes the skin of the result until its mean curvature vanishes. The link between
packed spheres and space-filling minimal surfaces is older (Elser, J. Phys. I 4, 1994)."""
import ctypes as C
import numpy as np
from . import native as N
from .body import Body, body, num
from .graph import lift
from .pattern import scatter
from .samples import distances, fill, grid

N.L.fk_relax.restype = None


def pack(b, size, seed=0, rounds=250, margin=.7):
    """Centres of balls packed at random in and just around a body, with about the distance size(points) between neighbours -> (points, sizes)"""
    from scipy.spatial import cKDTree
    r = np.random.default_rng(seed); lo, hi = b.extent(); probe = r.uniform(lo, hi, (20000, 3)); big = float(size(probe).max()); lo, hi = lo - margin * big, hi + margin * big; p = r.uniform(lo, hi, (200000, 3)); s = size(p); q = 1.2 / s ** 3; n = int(q.mean() * float(np.prod(hi - lo)))
    if n > 300000: raise ValueError(f"about {n:,} cells would be needed; use larger cells")
    m = p[r.random(len(p)) < q / q.max()]
    while len(m) < n: p = r.uniform(lo, hi, (200000, 3)); m = np.concatenate([m, p[r.random(len(p)) < 1.2 / size(p) ** 3 / q.max()]])
    p = m[:n]; s = size(p); near = b(p) < margin * s; p, s = p[near], s[near]
    for k in range(rounds):   # push overlapping balls apart
        t = cKDTree(p); q = t.query_pairs(float(s.max()), output_type="ndarray"); d = p[q[:, 0]] - p[q[:, 1]]; l = np.linalg.norm(d, axis=1); w = (s[q[:, 0]] + s[q[:, 1]]) / 2; hit = l < w; q, d, l, w = q[hit], d[hit], l[hit], w[hit]; f = (.3 * (w - l) / np.maximum(l, 1e-9))[:, None] * d; step = np.zeros_like(p)
        for a, g in ((q[:, 0], f), (q[:, 1], -f)):
            for c in range(3): step[:, c] += np.bincount(a, g[:, c], len(p))
        p = p + step; out = b(p) > margin * s
        if out.any(): p[out] -= step[out]   # the crowd does not leave the body
        if k % 10 == 9: s = size(p)
    return p, s


class AdaptiveSurface:
    """See fk.adaptive_surface. distance: field of signed distances to the surface, negative on the side of the balls. cells: centres and sizes of the packed balls. curvature: see check()."""
    def __init__(s, within, cell, seed, quality, seeds=None):
        s.within = b = body(within); f = lift(cell); low = 1e-9; size = (lambda p: np.full(len(p), float(cell))) if num(cell) else (lambda p: Body(f, values=b.values)(p).astype(float)); lo, hi = b.extent(); probe = size(np.random.default_rng(1).uniform(lo, hi, (50000, 3))[b(np.random.default_rng(1).uniform(lo, hi, (50000, 3))) < 0]) if not num(cell) else np.array([float(cell)])
        if not len(probe) or not probe.min() > low: raise ValueError("cell has to be positive everywhere in the body")
        s.low, s.high = float(probe.min()), float(probe.max()); clipped = lambda p: np.clip(size(p), s.low, s.high); s.cells = p, q = pack(b, clipped, seed) if seeds is None else scatter(body(seeds), clipped, seed)[:2]; h = s.low / (10 * quality); pad = max(1.2 * h * 3, .35 * s.high); lo, hi = lo - pad, hi + pad; count = float(np.prod((hi - lo) / h))
        if count > 6e7: raise ValueError(f"cells of {s.low:g} mm in this body need {count / 1e6:.0f} million samples; use larger cells")
        P = grid(lo, hi, h); n = np.array(P.shape[:3])[::-1]; H = (hi - lo) / n; ax = [lo[i] + (np.arange(n[i]) + .5) * H[i] for i in range(3)]; m = np.zeros(P.shape[:3], "f4")
        for c, w in zip(p, q * .26):   # soft balls that grow together where they are close
            i = np.maximum(np.floor((c - 3.4 * w - lo) / H).astype(int), 0); j = np.minimum(np.ceil((c + 3.4 * w - lo) / H).astype(int), n)
            if (j > i).all(): e = [np.exp(-.5 * ((ax[k][i[k]:j[k]] - c[k]) / w) ** 2).astype("f4") for k in range(3)]; m[i[2]:j[2], i[1]:j[1], i[0]:j[0]] += e[2][:, None, None] * e[1][:, None] * e[0]
        d = b(P.reshape(-1, 3)).reshape(m.shape); mask = np.ascontiguousarray(d < .5 * h, "f4"); mid = float(np.median(m[mask > 0])); u = m - mid; g = np.sqrt(sum(np.gradient(u, axis=k) ** 2 for k in range(3))); u = np.ascontiguousarray(np.tanh(u / np.maximum(g, .3 * float(np.median(g[mask > 0]))) / 1.1), "f4")
        N.L.fk_relax(N.ptr(n.astype("i4")), N.ptr(np.zeros(3, "i4")), N.ptr(mask), N.ptr(u), C.c_double(1.1), int(600 * quality ** 2)); v = -np.arctanh(np.clip(u, -.997, .997)) * 1.1 * float(H.mean()); v = fill(v, mask > 0); s.samples = v, lo, hi; s.step = h; s.distance, s._d = distances(v, lo, hi, .5 * h, .75 * h, rounds=12, bits=12, name="adaptive_surface", near=b.offset(.35 * s.high)); s._in = b(grid(lo, hi, .75 * h).reshape(-1, 3)).reshape(s._d.shape) < 0
    def thickness(s, density): """Wall thickness that fills a share of the body"""; return 2 * float(np.quantile(np.abs(s._d[s._in]), density))
    def wall(s, thickness=None, density=None):
        """A wall along the surface, within the body. thickness: number, parameter or field; density: the filled share instead"""
        if (thickness is None) == (density is None): raise ValueError("give thickness or density")
        t = s.thickness(density) if thickness is None else thickness; return Body(abs(s.distance) - lift(t) * .5, *s.samples[1:], name="adaptive surface") & s.within
    def side(s, which, gap=0.):
        """One of the two spaces that the surface separates: 0 the balls and their necks, 1 the rest. gap: distance kept to the surface, half the wall thickness for the space beside a wall."""
        return Body((s.distance if which == 0 else -s.distance) + gap, *s.samples[1:], name=f"side {which}") & s.within
    def check(s):
        """How good the surface is: curvature (root mean square of the mean curvature times the cell size: 0 for a minimal surface, 2 for balls), even (sum of the fourth powers of the
        normals' parts: 0.6 when all directions are equally frequent), and for both spaces the number of separate pieces and the share of the largest one"""
        from scipy.ndimage import label
        v, lo, hi = s.samples; h = float(((hi - lo) / v.shape[::-1]).mean()); P = grid(lo, hi, (hi - lo) / v.shape[::-1]); deep = s.within(P.reshape(-1, 3)).reshape(v.shape); D = lambda a, k: np.gradient(a, h, axis=k); g = [D(v, k) for k in range(3)]; l = np.sqrt(sum(q * q for q in g)) + 1e-9; m = [q / l for q in g]
        H = (sum(np.roll(v, -1, k) + np.roll(v, 1, k) - 2 * v for k in range(3)) / h ** 2 - sum(q * D(l, k) for k, q in enumerate(m))) / l / 2; c = np.clip(Body(s._size())(P.reshape(-1, 3)).reshape(v.shape), s.low, s.high); n4, n1 = sum(q ** 4 for q in m), sum(abs(q) for q in m); curved = even = total = 0.
        for k in range(3):   # where edges of the grid cross the surface, away from the border of the body; an area is crossed |nx| + |ny| + |nz| times
            o = np.roll(v, -1, k); e = ((v < 0) != (o < 0)) & (deep < -.3 * s.low); t = v[e] / (v[e] - o[e]); on = lambda a: a[e] * (1 - t) + np.roll(a, -1, k)[e] * t; w = 1 / on(n1); total += w.sum(); curved += (w * on(H * c) ** 2).sum(); even += (w * on(n4)).sum()
        r = {"curvature": float(np.sqrt(curved / max(total, 1e-9))), "even": float(even / max(total, 1e-9))}
        for i, w in enumerate((v < 0, v > 0)): a, k = label(w & (deep < 0)); z = np.bincount(a.ravel())[1:]; r[f"side {i}"] = (int((z > 20).sum()), float(z.max() / z.sum()))
        return r
    def _size(s): from .points import field_from_points; return field_from_points(s.cells[0], s.cells[1], method="average", near=4) if s.high > s.low * 1.001 else lift(s.low)
    def __repr__(s): return f"<adaptive surface: {len(s.cells[0]):,} cells of {s.low:g}" + (f" to {s.high:g}" if s.high > s.low * 1.001 else "") + " mm>"


def adaptive_surface(within, cell=10., seed=0, quality=1., seeds=None):
    """An irregular minimal surface that fills a body (a spherene-like structure). Use .wall(thickness) or .side(0 or 1) of the result.

    cell     distance between neighbouring cells in mm, a number or a field: small cells where the part has to be dense
    seed     another number gives another arrangement
    quality  samples per cell relative to the usual 10; time grows with about its fifth power
    seeds    a body whose surface carries the centres of the cells, evenly spread, instead of filling space with them. For the wall of a shell give its middle, such as part.offset(-wall / 2), and cells
             about as wide as the wall is thick or a little wider: then every cell opens to both sides"""
    return AdaptiveSurface(within, cell, seed, quality, seeds)
