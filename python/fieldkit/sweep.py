"""A profile that moves along a curve, and can change on the way.

    path  = [(0, 0, 0), (30, 0, 10), (50, 20, 10), (50, 50, 30)]                  # points of a smooth curve, or a build123d edge or wire
    pipe  = fk.sweep(path, fk.circle(4)) - fk.sweep(path, fk.circle(3))
    horn  = fk.sweep(path, lambda t: fk.circle(fk.ramp(t, 0, 1, 3, 9)))           # t runs from 0 to 1 along the curve
    blend = fk.sweep(path, fk.rectangle(8, 8, round=1), end=fk.circle(6), twist=90)

The coordinates across and along the curve are sampled once and stored as an image; the profile itself stays an exact formula, so its parameters can change."""
import math
import numpy as np
from .body import Body, body
from .graph import Value, atan2, clip, cos, maximum, mix, pos, sin, vector
from .samples import fill, grid
from .source import volume


class Path:
    """A smooth curve by length: points, directions, and a frame that does not turn more than the curve makes it"""
    def __init__(s, path, up=None):
        from scipy.interpolate import CubicSpline
        if hasattr(path, "wrapped") or hasattr(path, "edges"):
            n = 400; L = float(path.length); q = [path.position_at(k / n) for k in range(n + 1)]; p = np.array([tuple(v) for v in q], float); t = np.array([tuple(path.tangent_at(k / n)) for k in range(n + 1)], float); turn = np.degrees(np.arccos(np.clip((t[1:] * t[:-1]).sum(1), -1, 1))).max(); s.closed = np.linalg.norm(p[0] - p[-1]) < 1e-6 * L
            if turn > 20: raise ValueError(f"the path has a corner of {turn:.0f} degrees; round it with a fillet")
        else:
            p = np.asarray(path, float)
            if p.ndim != 2 or p.shape[1] != 3 or len(p) < 2: raise ValueError("a path is a build123d edge or wire, or a list of points (x, y, z)")
            s.closed = len(p) > 3 and np.linalg.norm(p[0] - p[-1]) < 1e-9 * np.ptp(p, axis=0).max()
        d = np.linalg.norm(np.diff(p, axis=0), axis=1)
        if not d.min() > 0: raise ValueError("two points of the path are the same")
        kind = "periodic" if s.closed else "natural" if len(p) > 2 else "not-a-knot"; x = np.concatenate([[0], np.cumsum(np.sqrt(d) if len(p) < 400 else d)])
        if s.closed: p = p.copy(); p[-1] = p[0]
        for _ in range(4): c = CubicSpline(x, p, bc_type=kind); u = np.linspace(x[0], x[-1], max(4001, 20 * len(p))); v = np.linalg.norm(c(u, 1), axis=1); l = np.concatenate([[0], np.cumsum((v[1:] + v[:-1]) / 2 * np.diff(u))]); m = np.linspace(0, l[-1], max(401, 4 * len(p))); p, x = c(np.interp(m, l, u)), m; p[-1] = p[0] if s.closed else p[-1]
        s.c = CubicSpline(x, p, bc_type=kind); s.length = float(x[-1]); n = 2001; s.x = np.linspace(0, s.length, n); P, T = s.c(s.x), s.c(s.x, 1); T /= np.linalg.norm(T, axis=1)[:, None]; s.bend = float(np.linalg.norm(s.c(s.x, 2), axis=1).max())
        if up is not None: r = np.asarray(up, float) - (T @ np.asarray(up, float))[:, None] * T; k = np.linalg.norm(r, axis=1); R = r / np.maximum(k, 1e-12)[:, None]
        if up is not None and k.min() < 1e-3 * np.linalg.norm(up): raise ValueError("the path runs along `up` somewhere; choose another direction")
        if up is None:   # Wang et al. 2008, double reflection
            R = np.empty_like(P); a = np.eye(3)[np.argmin(np.abs(T[0]))]; R[0] = np.cross(a, T[0]); R[0] = np.cross(T[0], R[0] / np.linalg.norm(R[0]))
            for i in range(n - 1): v = P[i + 1] - P[i]; k = v @ v; r = R[i] - 2 / k * (v @ R[i]) * v; t = T[i] - 2 / k * (v @ T[i]) * v; w = T[i + 1] - t; k = w @ w; R[i + 1] = r - (2 / k * (w @ r) * w if k > 1e-24 else 0)
            if s.closed: B = np.cross(T[0], R[0]); a = math.atan2(R[-1] @ B, R[-1] @ R[0]); g = -a * s.x / s.length; R = R * np.cos(g)[:, None] + np.cross(T, R) * np.sin(g)[:, None]
        s.R = CubicSpline(s.x, R)
    def at(s, x): """Point, direction and first cross direction at a length; straight on beyond the ends"""; y = np.mod(x, s.length) if s.closed else np.clip(x, 0, s.length); T = s.c(y, 1); T /= np.linalg.norm(T, axis=-1)[..., None]; R = s.R(y); R -= (R * T).sum(-1)[..., None] * T; return s.c(y) + T * (x - y)[..., None] * (not s.closed), T, R / np.linalg.norm(R, axis=-1)[..., None]
    def nearest(s, p, k0):
        """Lengths of the nearest points, starting from samples k0"""
        x = s.x[k0]; step = s.length / (len(s.x) - 1)
        for _ in range(5):
            y = np.mod(x, s.length) if s.closed else np.clip(x, 0, s.length); d = p - s.c(y); T = s.c(y, 1); g = (d * T).sum(1); h = (T * T).sum(1) - (d * s.c(y, 2)).sum(1); over = x - y if not s.closed else 0.; x = y + np.clip(g / np.maximum(h, .2), -step, step) if s.closed else np.where((x <= 0) & (g < 0), g / 1., np.where((x >= s.length) & (g > 0), s.length + g, y + np.clip(g / np.maximum(h, .2), -step, step)))
        return x


def _reach(f):
    """How far from the curve a profile f(u, v, t) goes"""
    a, r, t = np.meshgrid(np.arange(48) * math.pi / 24, np.geomspace(1e-3, 1e4, 500), np.linspace(0, 1, 13), indexing="ij"); d = f(np.stack([r * np.cos(a), r * np.sin(a), t], -1).reshape(-1, 3)).reshape(r.shape) < 0
    if not d.any(): raise ValueError("the profile is empty")
    m = float(r[d].max())
    if m > 9e3: raise ValueError("the profile has no end; use a closed one such as fk.circle, fk.rectangle or fk.polygon")
    return m * 1.034


def sweep(path, profile, end=None, twist=0., up=None, tol=None, reach=None):
    """Move a flat profile (fk.circle, fk.rectangle, fk.polygon ...) along a curve.

    path      points (x, y, z) of a smooth curve, closed if the last is the first, or a build123d edge or wire without corners
    profile   flat body around the origin, or a function of t (0 at the start, 1 at the end) that returns one
    end       another profile that the first one turns into on the way
    twist     degrees by which the profile turns from start to end
    up        direction the y axis of the profile keeps facing; without it the profile turns no more than the curve makes it
    tol       how far the surface may be off, in mm (default: 1/2000 of the profile, at least 0.001)
    reach     farthest distance of the profile from the curve; found by itself for the present values of parameters, so give it when parameters can make the profile larger"""
    P = Path(path, up); one = (lambda t: body(profile(t))) if callable(profile) and not isinstance(profile, (Body, Value)) and not hasattr(profile, "wrapped") else (lambda t, b=body(profile): b); last = None if end is None else body(end); a = math.radians(twist)
    def shape(u, v, t):
        if twist: c, s = cos(t * a), sin(t * a); u, v = u * c + v * s, v * c - u * s
        q = vector(u, v, t); d = one(pos[2]).at(q).field; return d if last is None else mix(d, last.at(q).field, t)   # a flat profile does not use z, so z carries the place along the curve
    R = float(reach or _reach(Body(shape(pos[0], pos[1], pos[2]))))
    if P.bend * R > .98: raise ValueError(f"the profile reaches {R:.3g} mm from the curve, but the curve bends with a radius of {1 / P.bend:.3g} mm: the inside would fold. Use a wider bend or a smaller profile")
    tol = float(tol or max(1e-3, R / 2000)); h = min(R / 2.5, math.sqrt(8 * tol * max(1 / max(P.bend, 1e-9) - R, .15 / max(P.bend, 1e-9)))) if P.bend > 1e-9 else R / 2.5; pad = R + 2.5 * h; c = P.at(np.linspace(0, P.length, 400))[0]; lo, hi = c.min(0) - pad, c.max(0) + pad; count = float(np.prod((hi - lo) / h))
    if count > 3e7: h *= (count / 3e7) ** (1 / 3)
    from scipy.spatial import cKDTree
    G = grid(lo, hi, h); shape_ = G.shape[:3]; G = G.reshape(-1, 3).astype(float); D, k = cKDTree(P.c(P.x)).query(G, distance_upper_bound=pad + P.length / 2000 + 1.8 * h, workers=-1); near = np.isfinite(D); x = P.nearest(G[near], k[near]); C, T, U = P.at(x); d = G[near] - C; V = np.cross(T, U); o = np.zeros((len(G), 4), "f4"); o[near] = np.c_[(d * U).sum(1), (d * V).sum(1), x, np.linalg.norm(d, axis=1)]; near = near.reshape(shape_); o = o.reshape(*shape_, 4)
    far = ~near
    for i in range(4): o[..., i] = fill(np.where(far, 0, o[..., i]), near)
    o[..., 3] = np.where(far, pad, o[..., 3])
    if P.closed: w = 2 * math.pi / P.length; s0 = o[..., 2] * w; o = np.concatenate([o[..., :2], np.cos(s0)[..., None], np.sin(s0)[..., None], o[..., 3:]], -1)   # the length jumps at the seam, its direction does not
    f = volume(o, lo, hi, "sweep", bits=[16, 16, 15, 15, 12][:o.shape[-1]] if P.closed else [16, 16, 15, 12], sure=near)
    if P.closed: u, v, cs, sn, d = f; t = atan2(sn, cs) / (2 * math.pi); t = t + clip(-t * 1e9, 0, 1)
    else: u, v, s, d = f; t = clip(s / P.length, 0, 1)
    b = maximum(shape(u, v, t), d - R * 1.02)
    if not P.closed: b = maximum(b, maximum(-s, s - P.length))
    from .shapes import box
    r = Body(maximum(b, box(*(hi - lo - .2 * h).tolist()).move(*((lo + hi) / 2).tolist()).field), lo, hi, name="sweep"); r.path = P; return r   # the box keeps the ends findable after a parameter has changed
