"""What a bicycle needs besides its frame, to show how the frame of examples/bike.py is used: wheels, fork, cranks and pedals, chain, saddle and handlebars.

Simple shapes at true size, only for looking at: no brakes, cables or bearings. mm; x points forward, y to the left, z up, and the middle of the bottom bracket is the origin."""
import math
import sys
from pathlib import Path
import numpy as np
import fieldkit as fk

sys.path.insert(0, str(Path(__file__).parent)); import bike as B   # noqa: E402
import saddle as S   # noqa: E402

RUBBER, METAL, BLACK, CHAIN = (.045, .047, .05), (.50, .52, .55), (.10, .105, .115), (.40, .33, .20)
both = lambda b: b.mirror("y", both=True); add = lambda *b: b[0].union(*b[1:]); disc = lambda r, wide, at, y: fk.cylinder(r, wide).rotate(90, "x").move(float(at[0]), y, float(at[2]))   # a disc across the bicycle, in the middle of y


def around(outline, at):
    """A round part whose axis lies across the bicycle, from half its section: (radius, distance to the left)"""
    q = np.array(outline, float); return fk.polygon(outline).revolve().rotate(-90, "x").move(float(at[0]), 0, float(at[2])) & disc(q[:, 0].max() + 1, 2 * abs(q[:, 1]).max() + 2, at, 0)


def spokes(n, hub, rim, left, right, at):
    """n spokes from the edges of the hub, left and right, to the rim. They leave the hub along its edge, forwards and backwards in turn, and cross on their way"""
    x, y, z = fk.pos - tuple(map(float, at)); r = fk.sqrt(x * x + z * z + 1e-6); a = fk.atan2(z, x); L = math.sqrt(rim * rim - hub * hub); far = fk.atan2(fk.sqrt(fk.maximum(r * r - hub * hub, 1e-6)), hub); step = 8 * math.pi / n; d = None
    for k, (wide, way) in enumerate(((left, 1), (-right, 1), (left, -1), (-right, -1))):
        first = k * 2 * math.pi / n - way * math.acos(hub / rim); q = a - first; q = q - fk.round_((q - far * way) / step) * step   # the angle to the nearest spoke of this kind
        u, v = r * fk.cos(q) - hub, r * fk.sin(q) * way; t = fk.clip(v / L, 0, 1); e = (u * u + (v - t * L) ** 2 + (y - wide * (1 - t)) ** 2); d = e if d is None else fk.minimum(d, e)
    return fk.Body((fk.sqrt(d) - 1.1) * .95) & disc(rim, 2 * max(left, right) + 4, at, 0)


def wheel(at, rear=False):
    """700 x 26 on a rim 40 mm deep. The hub fills the space between the ends of frame or fork"""
    R, half, l, r = 340., 71. if rear else 50., 34, 20 if rear else 34; tyre = fk.torus(R - 13, 13).rotate(90, "x").move(*map(float, at)); rim = around([(R - 23, -10.5), (R - 15, -11.5), (R - 15, 11.5), (R - 23, 10.5), (R - 46, 9), (R - 61, 3), (R - 61, -3), (R - 46, -9)], at)
    hub = around([(0, -half), (9, -half), (9, -r - 4), (25, -r - 2), (25, -r + 2), (12, -r + 7), (12, l - 7), (25, l - 2), (25, l + 2), (9, l + 4), (9, half), (0, half)], at); return tyre.color(RUBBER) | (rim | hub).color(BLACK) | (spokes(28 if rear else 24, 23, R - 58, l, r, at) | disc(5.9, 2 * half + 26, at, 0)).color(METAL)


def belt(wheels, y, thick):
    """A chain around wheels (middle, radius, 1 or -1 for the side on which it runs): straight between them, and round where it lies on"""
    ends = []; n = len(wheels)
    for i in range(n):
        (p, r, s), (q, k, o) = wheels[i], wheels[(i + 1) % n]; d = (np.array(q) - p)[[0, 2]]; l = np.hypot(*d); e = d / l; c = (s * r - o * k) / l; m = c * e + math.sqrt(1 - c * c) * np.array([e[1], -e[0]]); ends.append((np.array(p)[[0, 2]] + s * r * m, np.array(q)[[0, 2]] + o * k * m))
    parts = [fk.capsule((a[0], y, a[1]), (b[0], y, b[1]), thick) for a, b in ends]
    for i, (p, r, s) in enumerate(wheels): a, b = ends[i - 1][1], ends[i][0]; d = b - a; m = np.array([d[1], -d[0]]) * s / np.hypot(*d); parts.append(fk.torus(r, thick).rotate(90, "x").move(float(p[0]), y, float(p[2])) & ~fk.plane((m[0], 0, m[1]), float(m @ a)))   # only the side of the wheel that the chain lies on
    return add(*parts)


def drive():
    """Cranks of 172.5 mm, a ring with 50 teeth, a cassette, and the chain with the two small wheels that keep it tight. The right pedal is down in front, where the first load of the frame acts"""
    c, y, mid, hub = 172.5 / 2 ** .5, -43.5, np.zeros(3), B.REAR; upper, lower = hub + [6, 0, -72], hub + [44, 0, -128]
    arm = lambda s: fk.capsule((0, s * 68, 0), (-s * c, s * 68, s * c), 15, 11) & fk.slab("y", *sorted((s * 60, s * 76))); pedal = lambda s: ((fk.box(76, 62, 15, round=5) - fk.box(48, 40, 30, round=4)) | fk.box(9, 60, 12, round=3) | fk.cylinder(5, 100).rotate(90, "x").move(0, -s * 8, 0)).move(-s * c, s * 114, s * c)
    ring = (disc(100, 3, mid, y) - disc(82, 9, mid, y)) | add(*[fk.capsule((0, y - 3, 0), (88 * math.cos(a), y - 1, 88 * math.sin(a)), 13, 8) for a in np.radians([45, 135, 225, 315])]) & fk.slab("y", y - 8, y + 1.5); cogs = add(*[disc(r, 2.4, hub, y - 6.4 * k) for r, k in ((56, -2), (48, -1), (39, 0), (34, 1), (29, 2), (25, 3))], disc(17, 36, hub, y - 3))
    cage = fk.capsule(tuple(upper + [0, y - 7, 0]), tuple(lower + [0, y - 7, 0]), 10) & fk.slab("y", y - 9, y - 6); arm2 = fk.capsule((hub[0] - 2, -91, hub[2] - 14), (upper[0], y - 14, upper[2]), 8, 9); small = disc(17, 5, upper, y) | disc(17, 5, lower, y)
    return (disc(12, 136, mid, 0) | ring | cogs).color(METAL) | (arm(1) | arm(-1) | cage | arm2 | small | pedal(1) | pedal(-1)).color(BLACK) | belt([(mid, 102, 1), (hub, 41, 1), (upper, 19, -1), (lower, 19, 1)], y, 3.4).color(CHAIN)


def front():
    """Fork, headset, stem and handlebars"""
    along = lambda s, y=0.: np.array(B.TOP + s * B.down) + [0, y, 0]; crown = both(fk.capsule(tuple(along(158)), tuple(along(160, 36)), 15, 13)); legs = both(fk.capsule(tuple(along(162, 37)), (*B.FRONT[[0]], 57., B.FRONT[2]), 13, 7) | disc(10, 10, B.FRONT, 56))
    post = B.rod(14.3, along(150), along(-84)); rings = B.rod(21.7, along(2), along(14)) | B.rod(21.7, along(126), along(138)) | B.rod(24, along(-9), along(-.5), 2) | B.rod(17.5, along(-40), along(-9)) | B.rod(25, along(140.5), along(147), 2)
    p, c = along(-60), along(-60) + [100, 0, 9]; stem = B.rod(20, along(-80), along(-41), 3) | fk.capsule(tuple(p), tuple(c), 16, 15) | disc(21, 46, c, 0); q = lambda *v: tuple(np.add(c, v)); y = S.tube([q(0, 0, 0), q(0, 40, 0), q(0, 110, 0), q(2, 165, 0), q(15, 197, 0), q(46, 208, -3), q(74, 211, -22), q(85, 213, -54), q(72, 214, -92), q(38, 215, -117), q(0, 216, -126), q(-42, 217, -130)], 14.5, 90)
    hood = both(fk.capsule(q(62, 210, -8), q(108, 212, 16), 14, 12) | fk.capsule(q(110, 212, 10), q(100, 216, -78), 6, 5)); return (crown | legs | stem | y | hood | disc(15.9, 100, c, 0)).color(BLACK) | (rings | post | disc(5.9, 128, B.FRONT, 0)).color(METAL)


def seat():
    """The saddle of examples/saddle.py on its post"""
    at = B.SADDLE - [10, 0, 0]; clamp = at + [62, 0, -44.5]; top = B.up * ((clamp[2] - 14) / B.up[2]); post = B.rod(13.4, B.up * 440, top) | fk.capsule(tuple(top), tuple(clamp - [0, 0, 11]), 13.4, 11); hold = fk.box(42, 56, 9, round=3).move(*(clamp - [0, 0, 5.5])) | fk.box(34, 56, 7, round=3).move(*(clamp + [0, 0, 5]))
    return (S.outline().color(S.GREY) | S.base()).move(*at) | (post | hold | B.rod(19, B.up * 510, B.up * 521, 2)).color(BLACK)


def parts(): return (wheel(B.REAR, True) | wheel(B.FRONT) | drive() | front() | seat()).named("Rest of the bicycle")


if __name__ == "__main__":
    import time; t = time.time(); f = fk.load("examples/assets/bike.3mf")[0]
    for q in (lambda: wheel(B.REAR, True), lambda: wheel(B.FRONT), drive, front, seat): b = q(); print(b.box().round(1).tolist())
    b = parts(); print(time.time() - t); (f | b).preview("/tmp/parts.png", size=1100, h=2., views=("iso", "front", "top", "right")); print(time.time() - t)
