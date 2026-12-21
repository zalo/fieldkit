"""Patterns that lie on a surface: rounded openings that let air through a wall, and ribs along the same lines.

    holes = fk.openings(outside, cell=12, bar=2.5)      # outside: the body whose surface carries the pattern
    light = wall - holes                                # wider bars mean smaller holes; bar can be a field, so holes can close where the wall has to be solid
    stiff = wall | fk.ribs(outside, cell=20, width=2, height=4)"""
import math
import numpy as np
from . import native as N_
from .body import Body, body, num
from . import graph as G
from .graph import lift, minimum, maximum, pos
from .samples import grid
from .source import volume


_TETRA = np.array([(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)], "f4")
def _steps(b, p, e):
    """Distance and outward direction at points near a surface"""
    p = np.asarray(p); n = len(p); q = np.empty((5, n, 3), "f4"); q[0] = p
    for i in range(4): q[i + 1] = q[0] + _TETRA[i] * (e / 3 ** .5)
    d = b(q.reshape(-1, 3)).reshape(5, -1); g = np.stack([d[1] + d[2] - d[3] - d[4], d[1] - d[2] + d[3] - d[4], d[1] - d[2] - d[3] + d[4]], 1); g /= np.maximum(np.sqrt(np.einsum("ij,ij->i", g, g)), 1e-9)[:, None]; return d[0].astype(float), g.astype(float)


def scatter(on, size, seed=0, rounds=120, where=None):
    """Points spread evenly over the surface of a body, with about the distance size(points) between neighbours -> (points, sizes, outward directions)"""
    from scipy.spatial import cKDTree
    e = on.extent(); big = float((e[1] - e[0]).max()); m = on.mesh(big / 160); f = m.verts[m.tris].astype(float); a = np.linalg.norm(np.cross(f[:, 1] - f[:, 0], f[:, 2] - f[:, 0]), axis=1) / 2; c = f.mean(1)
    if where is not None: a = a * (where(c) < 0)
    w = a * 1.155 / size(c) ** 2; n = int(round(w.sum()))
    if n < 4: raise ValueError("cell is too large for this surface")
    if n > 200000: raise ValueError(f"about {n:,} openings; use a larger cell")
    r = np.random.default_rng(seed); i = r.choice(len(w), n, p=w / w.sum()); u = r.random((n, 2)); u = np.where(u.sum(1, keepdims=True) > 1, 1 - u, u); t = f[i]; p = t[:, 0] + u[:, :1] * (t[:, 1] - t[:, 0]) + u[:, 1:] * (t[:, 2] - t[:, 0]); s = size(p); fd = .02 * float(s.min()); N = _steps(on, p, fd)[1]
    for k in range(rounds):
        q = cKDTree(p).query_pairs(float(s.max()) * 1.05, output_type="ndarray"); q = q[(N[q[:, 0]] * N[q[:, 1]]).sum(1) > .1]; d = p[q[:, 0]] - p[q[:, 1]]; l = np.linalg.norm(d, axis=1); g = (s[q[:, 0]] + s[q[:, 1]]) / 2 * 1.05; h = l < g; q, d, l, g = q[h], d[h], l[h], g[h]; v = (.3 * (g - l) / np.maximum(l, 1e-9))[:, None] * d; step = np.zeros_like(p)
        for a, z in ((q[:, 0], v), (q[:, 1], -v)):
            for c in range(3): step[:, c] += np.bincount(a, z[:, c], len(p))
        x = p + step; d, n = _steps(on, x, fd); x = x - n * d[:, None]
        if where is not None: ok = (where(x) < 0)[:, None]; x, n = np.where(ok, x, p), np.where(ok, n, N)
        p, N = x, n
        if k % 10 == 9: s = size(p)
    return p, s, N


def _region(on, within):
    """A side of a body as the prism that stands on it; other regions as they are"""
    if not isinstance(within, str): return within
    from .study import side
    i, up = side(within); b = body(on); lo, hi = b.extent(); size = float((hi - lo).max()); q = [pos[0], pos[1], pos[2]]; level = up * float((hi if up > 0 else lo)[i]); e = 1e-3 * size; q[i] = up * (level - e); make = lambda deep: Body(maximum(b.at(q).field, level - e - deep - up * pos[i]), lo - size, hi + size, name="side"); r = make(0.); r.below = make; r.flat = i, up * level; return r   # .below(deep): the prism goes on into the body


def _width(w):
    """Present and largest value of a number or parameter; None for fields"""
    if num(w): return float(w), float(w)
    n = w.node; return (n.attrs["value"], G.param_info(n).get("max", 2 * n.attrs["value"])) if n.op == "constant" and n.tag else (None, None)


def _edges(on, cell, seed, depth, soft, step, within, closed=None, kind="cells", thin=None, wide=None, side="both"):
    """Field with the distance to the lines halfway between neighbouring cells, near the surface. thin: width of the bars that the samples have to show, wide: beyond this distance only "far" matters"""
    from scipy.spatial import cKDTree
    b = body(on); f = lift(cell); e = b.extent(); probe = lambda p: np.full(len(p), float(cell)) if num(cell) else np.maximum(Body(f, values=b.values)(p).astype(float), 1e-6); keep = None if within is None else body(within); p, s, N = scatter(b, probe, seed, where=None if keep is None else keep if keep.name == "side" or not num(cell) else keep.offset(.8 * float(cell))); small, big = float(s.min()), float(s.max()); depth = depth or .7 * big; step = step or min(small / 14, (thin or small) / 1.6)   # the distance has a crease in the middle of a bar: with samples further apart than this, bars get thin and torn
    seat = keep; keep = keep.below(depth) if keep is not None and keep.name == "side" and side != "out" else keep; lo, hi = e if keep is None else (keep & b.offset(depth)).extent(); lo, hi = lo - 2 * step, hi + 2 * step; count = float(np.prod((hi - lo) / step)); step *= max(1., (count / 4e7) ** (1 / 3)); P = grid(lo, hi, step); shape = P.shape[:3]; P = P.reshape(-1, 3); up, down = [(depth if side != q else 0) + 2 * step for q in ("in", "out")]
    c = [(n + 3) // 4 + 1 for n in shape]; I = np.stack(np.meshgrid(*[np.minimum(np.arange(n) * 4, m - 1) for n, m in zip(c, shape)], indexing="ij"), -1).reshape(-1, 3) @ np.array([shape[1] * shape[2], shape[2], 1]); d = b(P[I]).reshape(c); g = 4 * step; may = (d < up + g) & (d > -down - g); far = may.copy()   # first every fourth sample: most of the box is far from the surface
    for i in range(3): q = np.moveaxis(far, i, 0); z = q.copy(); z[1:] |= q[:-1]; z[:-1] |= q[1:]; far = np.moveaxis(z, 0, i)
    near = far.repeat(4, 0).repeat(4, 1).repeat(4, 2)[:shape[0], :shape[1], :shape[2]].reshape(-1).copy(); d = b(P[near]); near[near] = (d < up) & (d > -down)
    if keep is not None: near[near] = keep(P[near]) < 3 * step
    x = P[near].astype(float)
    if keep is not seat: x[:, seat.flat[0]] = seat.flat[1]; n_ = np.zeros_like(x); n_[:, seat.flat[0]] = np.sign(seat.flat[1] - (e[0] + e[1])[seat.flat[0]] / 2)   # under a flat side, straight below it
    else:
      for i in range(2): q, n_ = _steps(b, x, .02 * small); x = x - n_ * q[:, None]   # the pattern runs straight into the surface: each sample counts as its nearest point there
    t = cKDTree(p); k = min(12, len(p)); D, I = t.query(x, k, workers=-1)
    if len(p) > k and len(x) and (np.einsum("ij,ikj->ik", n_, N[I]) < .1).mean() > .2:   # a thin part: many of the nearest centres sit on its other side. Take the nearest ones on the side of each sample
        D, I = t.query(x, min(3 * k, len(p)), workers=-1); D[np.einsum("ij,ikj->ik", n_, N[I]) < .1] += 1e3 * big; o = np.argsort(D, axis=1, kind="stable")[:, :k]; D, I = np.take_along_axis(D, o, 1), np.take_along_axis(I, o, 1)
    a = p[I[:, 0]]; r = np.full(len(x), np.inf); acc = np.zeros(len(x)); w = np.maximum(s[I[:, 0]] * .1 * soft, 1e-6); E = np.empty((k - 1, len(x) if kind == "cells" else 0))
    for j in range(1, k) if kind == "cells" else (): o = p[I[:, j]]; l = np.linalg.norm(o - a, axis=1); E[j - 1] = np.where((N[I[:, 0]] * N[I[:, j]]).sum(1) > .1, (D[:, j] ** 2 - D[:, 0] ** 2) / np.maximum(2 * l, 1e-9), 1e3 * big)   # distance to the plane halfway between two centres; those on the other side of a wall do not count
    # Beyond the band the surface alone decides; the constant there keeps the field of ribs and of openings at or below the true distance, and costs no space in files
    if kind == "triangles":   # lines between neighbours: two cells are neighbours if an edge of the mesh leads from one to the other, so that lines never cross
        n = len(p); key = lambda i, j: np.minimum(i, j) * n + np.maximum(i, j); M = b.mesh(small / 24, sharp=False); V = M.verts.astype(float); q, L = t.query(V, min(6, len(p)), workers=-1); w = (N[L] * _steps(b, V, .02 * small)[1][:, None]).sum(2) > .1; L = np.where(w.any(1) & (True if keep is None else keep(V) < .05 * small), L[np.arange(len(L)), np.argmax(w, 1)], -1); T = L[M.tris.astype(int)]; T = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]); T = T[(T[:, 0] != T[:, 1]) & (T.min(1) >= 0)]; pairs = np.unique(key(T[:, 0], T[:, 1])); i, j = np.divmod(pairs, n); i, j = np.r_[i, j], np.r_[j, i]; o = np.argsort(i, kind="stable"); at = np.r_[0, np.cumsum(np.bincount(i, minlength=n))]; r = np.empty(len(x), "f4")
        a = [np.ascontiguousarray(v, t) for v, t in ((x, "f4"), (n_, "f4"), (I, "u4"), (p, "f4"), (N, "f4"), (at, "u4"), (j[o], "u4"))]; N_.L.fk_ribs(N_.U64(len(x)), k, *[N_.ptr(v) for v in a], N_.ptr(r))   # nearest line between two of the nearest centres
        r = np.minimum(r, wide or big); v = np.full(len(P), 0. if wide else big, "f4"); v[near] = r; v = v.reshape(shape); return volume(v[..., None], lo, hi, "pattern", bits=[10 if wide else 12], sure=near.reshape(shape))[0], (lo, hi), p, depth, b
    r = E.min(0); r = np.minimum(r, wide) if wide else r; acc = np.exp(-(E - r) / w).sum(0); r = r - w * np.log(acc) if soft else r; r = r if closed is None else np.where(closed(p, s)[I[:, 0]], -1., r); v = np.full(len(P), 0. if wide else big, "f4"); v[near] = r; v = v.reshape(shape); return volume(v[..., None], lo, hi, "pattern", bits=[10], sure=near.reshape(shape))[0], (lo, hi), p, depth, b


def openings(on, cell=12., bar=2.5, round=1., seed=0, depth=None, within=None, least=0., step=None):
    """Rounded openings through a wall, spread evenly over the surface of a body: subtract them from the wall.

    on       body whose surface carries the pattern; the openings go straight in from there
    cell     distance between openings, a number or a field
    bar      width of the bars between them: number, parameter or field. Where it reaches about the cell size, the openings close.
    round    how round the openings are: 0 polygons, 1 soft corners, 2 nearly circles
    depth    how far below and above the surface the pattern reaches; default 0.7 cells. It has to be more than the wall.
    within   body that limits where openings are made, or one side of `on`: "+z", "top", ...
    least    openings narrower than this are closed (decided for the present values of parameters)"""
    within = _region(on, within); closed = lambda p, s: .92 * s - (float(bar) if num(bar) else Body(lift(bar))(p)) < least
    f, e, p, depth, b = _edges(on, cell, seed, depth, round, step, within, closed if least > 0 else None, thin=_width(lift(bar) if not num(bar) else bar)[0]); r = Body(maximum(lift(bar) * .5 - f, abs(b.field) - depth), *e, name="openings"); r = r if within is None else r & (within.below(depth) if within.name == "side" else within); r.centres = p; return r


def ribs(on, cell=20., width=2., height=4., side="out", seed=0, within=None, step=None, kind="cells"):
    """Ribs on the surface of a body, along the lines between evenly spread cells. side: "out", "in" or "both". within: body that limits them, or one side of `on`: "+z", "top", ...
    kind: "cells", or "triangles" for ribs between the middles of neighbouring cells, which are stiffer against shear."""
    within = _region(on, within); h = float(height) if num(height) else None; now, most = _width(width if num(width) else lift(width)); f, e, p, depth, b = _edges(on, cell, seed, (h or 0) * 1.2 or None, 0., step, within, kind=kind, side=side, thin=now, wide=most and most / 2 + .2 * (float(cell) if num(cell) else most)); d = b.field; t = lift(height); lay = maximum(d - t, -d - .05) if side == "out" else maximum(-d - t, d - .05) if side == "in" else abs(d) - t; g = h or depth; r = Body(maximum(f - lift(width) * .5, lay), e[0] - (g if side != "in" else 0), e[1] + (g if side != "in" else 0), name="ribs"); return r if within is None else r & (within.below(g) if within.name == "side" and side != "out" else within)
