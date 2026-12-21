"""Hollow shapes from a topology optimisation: walls that follow the outside, thicker where the stress is high, and drain holes where it is low. See TopologyResult.hollow."""
import numpy as np
from . import native as N
from .body import Body
from .optimize import AXIS, _Outcome
from .samples import grid
from .shapes import capsule
from .source import volume as _volume
from .study import von_mises

PASS = 1.5   # mm: powder does not get through a narrower passage, so what lies behind it counts as another space


class Hollow(_Outcome):
    """body: the finished part. core: the hollow space alone. mass (g). peak: highest stress of all load cases, away from supports and loads (MPa), and stress: the same as a field.
    spaces: volume of every hollow space (mm3). holes: (point, outward direction) of every drain hole. history: (mass, peak) after every round."""
    def __init__(s, found, wall, stress, most, holes, rounds, h, outside):
        from scipy.ndimage import label, maximum_filter
        from scipy.spatial import cKDTree
        if not 0 < wall <= most: raise ValueError("wall is a thickness above 0, and most is at least as much")
        s.design = D = found.design; s.wall, s.symmetry, s.outside, s.history, s.holes, s.peak, s.stress = wall, found.symmetry, outside, [], [], None, None; s.name = f"{D.space.name or 'part'}, optimised and hollow"
        # samples of the depth below the surface and of what has to stay solid; the hollow space is where both allow it
        m = outside.mesh(.6 * wall); a, b = m.verts.min(0).astype(float), m.verts.max(0).astype(float); s.step = step = max(.8 * wall, float(np.prod(b - a) / 3e7) ** (1 / 3)); lo, hi = a - 2 * step, b + 2 * step; P = grid(lo, hi, step); shape = P.shape[:3]; s.lo, s.cell = lo, (hi - lo) / shape[::-1]; P = P.reshape(-1, 3); k = np.flatnonzero(outside(P) < 0); p = P[k]; del P
        depth = -N.Source.mesh(m.verts, m.tris)(p); skin = D._surface(found.h); s.mid = (skin.lo + skin.hi) / 2; s.held = cKDTree(np.concatenate([skin.p[D._pick(skin, w)] for w in [q[0] for q in D.supports] + [l[1] for _, c in D._cases for l in c]]))
        solid = 3 * wall - s.held.query(p, distance_upper_bound=3 * wall + 2 * step)[0]
        for b in D.keeps: solid = np.maximum(solid, min(wall, 1.) - b(p))
        extra = np.zeros(len(p))
        def carve():
            s.v = v = np.full(shape, 1.5 * step, "f4"); v.reshape(-1)[k] = np.clip(np.maximum(wall + extra - depth, solid), -4 * step, 1.5 * step); l, n = label(v < -PASS / 2)
            for _ in range(3): l = np.where((v < 0) & (l == 0), maximum_filter(l, 3), l)   # up to its walls
            size = np.bincount(l.ravel(), minlength=n + 1) * float(np.prod(s.cell)); size[0] = 0; big = size > max((4 * wall) ** 3, .002 * size.sum())   # small bubbles save nothing, and powder never leaves them
            if not big.any(): raise ValueError(f"no bar is thick enough for walls of {wall:g} mm; use a larger member or a thinner wall")
            s.cavity = np.where(big, np.cumsum(big), 0)[l]; s._shut(0)
        carve(); rounds = rounds if stress else 0
        for i in range(rounds):
            more = Body(s._most(s._solved(h), lambda v: (most - wall) / rounds * np.clip((v - stress) / (.8 * stress), 0, 1))); extra = np.minimum(extra + more(p), most - wall); carve()
        if holes: s._drain(s._solved(h), holes, wall + float(extra.max()))
        if holes or stress: s.stress = s._most(s._solved(h), lambda v: v)
        s.mass = s._mass(); del s.v, s.cavity, s.held, s.numbers
    def _shut(s, *which):
        """Fill these hollow spaces and take the others out of the body"""
        s.cavity[np.isin(s.cavity, which)] = 0; s.v[(s.v < 0) & (s.cavity == 0)] = .5 * s.step; here = s.cavity > 0
        for _ in range(3): here[1:] |= here[:-1]; here[:-1] |= here[1:]; here = here.transpose(1, 2, 0)   # with the layer around them
        s.v[~here] = 1.5 * s.step; s.numbers = np.unique(s.cavity[s.cavity > 0]); s.spaces = np.array([(np.clip(.5 - s.v / s.step, 0, 1) * (s.cavity == z)).sum() for z in s.numbers]) * float(np.prod(s.cell)); s.core = Body(_volume(s.v[..., None], s.lo, s.lo + s.cell * s.v.shape[::-1], "hollow", bits=[13])[0], s.lo, s.lo + s.cell * s.v.shape[::-1]); s.body = s._known(s.outside & ~s.core)
    def _known(s, b): b = b.named(s.name); b._cell = .7 * s.wall; return b   # cells that show walls this thin, for files and pictures
    def _mass(s): return s.body.mesh(min(s.wall, 1.)).measure()["volume"] * s.design.material.density * 1e-3
    def _solved(s, h): r = s.design._solved(s.body, h, check=False); s.peak = max(q.free_stress for q in r); s.history.append((s._mass(), s.peak)); return r
    @staticmethod
    def _most(rs, f):
        """f of the highest stress of all load cases, as a field"""
        def at(p): v = np.array([von_mises(r._at(p)[1]) for r in rs]); out = ~np.isfinite(v).any(0); return np.where(out, np.nan, f(np.nan_to_num(v, nan=0.).max(0)))[:, None]
        return rs[0]._sample(at, 1, "stress")
    def _drain(s, rs, size, deep):
        """At least two holes into every hollow space, far apart, where the stress is low, on faces without edges near by. With symmetry they come in pairs. Where no hole fits, the space is filled."""
        from scipy.spatial import cKDTree
        k = rs[0].skin; r, fine = size / 2, .5 * s.step; o = (np.abs(s.outside(k.p)) < .3 * s.wall) & (s.held.query(k.p)[0] > 2 * size); p, n, vm = k.p[o], k.n[o], np.max([q._vm for q in rs], 0)[o]; tree = cKDTree(p); c, far = np.zeros(len(p), int), np.zeros(len(p))
        def inside(q): i = np.floor((q - s.lo) / s.cell).astype(int); ok = ((i >= 0) & (i < s.cavity.shape[::-1])).all(1); i[~ok] = 0; return np.where(ok, s.cavity[tuple(i[:, ::-1].T)], 0)   # number of the hollow space at points
        for z in np.arange(s.wall, deep + 3 * s.step, fine): l = inside(p - z * n); new = (c == 0) & (l > 0); far[new] = z; c[new] = l[new]
        c[inside(p - (far + r + fine)[:, None] * n) != c] = 0; found, done, shut = [], set(), []   # room for the round end of the drill
        for z in s.numbers:
            if z in done: continue   # drilled as the mirror image of another one
            i = np.flatnonzero(c == z); i = i[np.argsort(vm[i])[:6000]]; near = tree.query_ball_point(p[i], r + max(1.5 * s.wall, r)) if len(i) else []; flat = np.array([(n[j] @ n[a]).min() > .5 for a, j in zip(i, near)], bool)
            if not flat.any(): shut.append(z); continue
            worst = np.array([vm[j].max() for j in near])[flat]; i = i[flat]; a = i[np.argmin(worst)]; away = np.linalg.norm(p[i] - p[a], axis=1); f = away > .6 * away.max()
            for a in [a] + ([i[f][np.argmin(worst[f])]] if away.max() > 3 * size else []):
                spots = [(p[a], n[a])]
                for x in s.symmetry or "": e = np.arange(3) == AXIS[x]; spots += [(np.where(e, 2 * s.mid - y, y), np.where(e, -w, w)) for y, w in spots if abs(y - s.mid)[e][0] > size]
                found += [(y, w, far[a]) for y, w in spots]; done |= {int(inside((y - (far[a] + fine) * w)[None])[0]) for y, w in spots}
        if shut: s._shut(*shut)
        if not len(s.numbers): raise ValueError(f"no hollow space has a face for drain holes of {size:g} mm; use smaller ones, or holes=0 for sealed spaces")
        s.holes = [(y, w) for y, w, _ in found]; b = s.body
        for y, w, f in found: b = b - capsule(tuple((y + (r + 1) * w).tolist()), tuple((y - (f + .5 * fine) * w).tolist()), r)
        s.body = s._known(b)
    def __repr__(s): return f"<hollow: {s.mass:.4g} g, walls from {s.wall:g} mm, {len(s.spaces)} hollow space{'s' * (len(s.spaces) != 1)}, {len(s.holes)} drain holes" + (f", stress up to {s.peak:.4g} MPa away from supports and loads" if s.peak else "") + ">"
