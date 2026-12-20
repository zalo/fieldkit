"""Primitive solids and flat profiles, centred on the origin. Every size may be a number, a parameter or a field."""
import math
import numpy as np
from . import graph as G
from .graph import function, lift, op, pos, sqrt, maximum, minimum, norm, vector, where, clip, atan2, sin, cos, Vec3
from .body import Body, INF, num, _hint


def _r(v): return float(v) if num(v) else INF


@function(name="box")
def _box(pos: Vec3, half: Vec3, round: float): q = abs(pos) - half + round; return minimum(maximum(q.x, maximum(q.y, q.z)), 0) + norm(maximum(q, 0)) - round
@function(name="cylinder")
def _cylinder(pos: Vec3, radius: float, half: float, round: float): u, v = norm(pos[:2]) - radius + round, abs(pos.z) - half + round; a, b = maximum(u, 0), maximum(v, 0); return minimum(maximum(u, v), 0) + sqrt(a * a + b * b) - round
@function(name="cone")
def _cone(pos: Vec3, bottom: float, top: float, half: float):
    x, y = norm(pos[:2]), pos.z; cx = x - minimum(x, where(y < 0, bottom, top)); cy = abs(y) - half; ex, ey = top - bottom, half * 2; t = clip(((top - x) * ex + (half - y) * ey) / (ex * ex + ey * ey), 0, 1); bx, by = x - top + ex * t, y - half + ey * t
    return where((bx < 0) & (cy < 0), -1., 1.) * sqrt(minimum(cx * cx + cy * cy, bx * bx + by * by))
@function(name="capsule")
def _capsule(pos: Vec3, a: Vec3, b: Vec3, ra: float, rb: float): d, v = b - a, pos - a; t = clip(G.dot(v, d) / G.dot(d, d), 0, 1); return norm(v - d * t) - ra - (rb - ra) * t
@function(name="torus")
def _torus(pos: Vec3, radius: float, tube: float): u = norm(pos[:2]) - radius; return sqrt(u * u + pos.z * pos.z) - tube
@function(name="ellipsoid")
def _ellipsoid(pos: Vec3, radii: Vec3): a, b = norm(pos / radii), norm(pos / (radii * radii)); return where(a < 1e-6, -minimum(radii.x, minimum(radii.y, radii.z)), a * (a - 1) / maximum(b, 1e-12))
@function(name="rectangle")
def _rect(pos: Vec3, x: float, y: float, round: float): u, v = abs(pos.x) - x + round, abs(pos.y) - y + round; a, b = maximum(u, 0), maximum(v, 0); return minimum(maximum(u, v), 0) + sqrt(a * a + b * b) - round


def _size(s, y, z): return (s, y, z) if y is not None else tuple(s) if isinstance(s, (tuple, list, np.ndarray)) else tuple(lift(s)) if isinstance(s, G.Value) and s.type == G.V else (s, s, s)


def box(size, y=None, z=None, round=0.):
    """box(20), box(20, 10, 5) or box((20, 10, 5)); round is the radius of all edges"""
    s = _size(size, y, z); h = _hint(s) / 2; return Body(_box(pos, vector(tuple(c / 2 for c in s)) if all(map(num, s)) else op("composevector", *(lift(c) * .5 for c in s)), round), -h, h, name="box")
def sphere(radius): r = _r(radius); return Body((norm(pos) - radius).named("sphere"), [-r] * 3, [r] * 3, name="sphere")
def cylinder(radius, height, round=0.): r, h = _r(radius), _r(height) / 2; return Body(_cylinder(pos, radius, lift(height) * .5, round), (-r, -r, -h), (r, r, h), name="cylinder")
def cone(bottom, top, height): r, h = max(_r(bottom), _r(top)), _r(height) / 2; return Body(_cone(pos, bottom, top, lift(height) * .5), (-r, -r, -h), (r, r, h), name="cone")
def capsule(a, b, radius, end_radius=None):
    """A round bar from a to b, tapered when end_radius is given."""
    e = radius if end_radius is None else end_radius; r = max(_r(radius), _r(e)); return Body(_capsule(pos, vector(a), vector(b), radius, e), np.minimum(_hint(a), _hint(b)) - r if all(map(num, [*a, *b])) else None, np.maximum(_hint(a), _hint(b)) + r if all(map(num, [*a, *b])) else None, name="capsule")
def torus(radius, tube): r, t = _r(radius) + _r(tube), _r(tube); return Body(_torus(pos, radius, tube), (-r, -r, -t), (r, r, t), name="torus")
def ellipsoid(x, y, z): h = _hint((x, y, z)); return Body(_ellipsoid(pos, op("composevector", x, y, z)), -h, h, name="ellipsoid")
def plane(normal="z", at=0.):
    """Half space on the lower side of a plane: plane("z", 5) is everything below z = 5. normal is an axis or a direction."""
    if isinstance(normal, str): i = "xyz".index(normal); hi = np.full(3, INF); hi[i] = _r(at); return Body(pos[i] - at, None, hi, name="plane")
    n = np.asarray(normal, float); n /= np.linalg.norm(n); return Body(G.dot(pos, lift(n.tolist())) - at, name="plane")
def slab(axis="z", lo=-.5, hi=.5):
    """Everything between two parallel planes."""
    i = "xyz".index(axis); a, b = np.full(3, -INF), np.full(3, INF); a[i], b[i] = (_r(lo) if num(lo) else -INF), _r(hi); return Body(maximum(lift(lo) - pos[i], pos[i] - hi), a, b, name="slab")


# --- flat profiles in x and y; continue with .extrude(height) or .revolve()
def circle(radius): r = _r(radius); return Body((norm(pos[:2]) - radius).named("circle"), (-r, -r, -INF), (r, r, INF), name="circle")
def rectangle(x, y, round=0.): return Body(_rect(pos, lift(x) * .5, lift(y) * .5, round), (-_r(x) / 2, -_r(y) / 2, -INF), (_r(x) / 2, _r(y) / 2, INF), name="rectangle")
def polygon(points):
    """Closed outline from a list of (x, y); may be concave. For outlines with many curves, extrude in build123d and import with cad()."""
    P = np.asarray(points, float); n = len(P); x, y = pos.x, pos.y; d = None; s = lift(1.)
    for i in range(n):
        a, b = P[i], P[i - 1]; e = b - a; wx, wy = x - a[0], y - a[1]; t = clip((wx * e[0] + wy * e[1]) / float(e @ e), 0, 1); u, v = wx - t * e[0], wy - t * e[1]; q = u * u + v * v; d = q if d is None else minimum(d, q)
        lo, hi = (a[1], b[1]) if a[1] < b[1] else (b[1], a[1])
        if hi > lo: side = (wx * e[1] - wy * e[0]) * (1. if e[1] > 0 else -1.); s = s * where((~(y < lo)) & (y < hi) & (side < 0), -1., 1.)
    return Body((sqrt(d) * s).named("polygon"), (*P.min(0), -INF), (*P.max(0), INF), name="polygon")
def ngon(sides, radius):
    """Regular polygon; radius is measured to the corners."""
    if num(radius): t = np.arange(sides) * 2 * math.pi / sides; return polygon(np.c_[np.cos(t), np.sin(t)] * radius)
    w = 2 * math.pi / sides; a = atan2(pos.y, pos.x) + math.pi / sides * 0; k = G.round_(a / w - .5) + .5; r = norm(pos[:2]); return Body(r * cos(a - k * w) - lift(radius) * math.cos(w / 2), name="ngon")
