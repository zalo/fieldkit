"""The frame of a road bicycle, found by the solver from a block and its mounts:   PYTHONPATH=python python examples/bike.py examples/assets/bike.3mf

Takes about 11 minutes on an RTX 4090 (pip install wgpu) and much longer without a graphics card, so the result is kept in examples/assets. mm, N, N mm; x points forward, y to the
left, z up, and the middle of the bottom bracket is the origin. Calculated only: no fatigue, no joints, no brake mounts or cable guides. Do not ride it."""
import functools
import math
import operator
import sys
import time
import numpy as np
import fieldkit as fk

NAME, METAL = "Bicycle frame shaped by its loads", "AlSi10Mg"; both = lambda b: b.mirror("y", both=True); every = lambda bodies: functools.reduce(operator.or_, bodies)
across = lambda r, lo, hi, at=(0, 0, 0), round=0.: fk.cylinder(r, hi - lo, round=round).rotate(90, "x").move(at[0], (lo + hi) / 2, at[2])   # a disc across the bicycle, between two values of y
side = lambda outline, width=400: fk.polygon(outline).extrude(width).rotate(90, "x")   # an outline as seen from the side: x, z


def rod(r, a, b, round=0.):
    """A cylinder with flat ends from a to b, both in the middle plane"""
    a, b = np.asarray(a, float), np.asarray(b, float); d = b - a; return fk.cylinder(r, float(np.linalg.norm(d)), round=round).rotate(math.degrees(math.atan2(d[0], d[2])), "y").move(*((a + b) / 2).tolist())


# --- a medium road bicycle: stack 565, reach 385, chain stays 415, bottom bracket 70 below the axles, wheels of 340 mm radius
REAR = np.array([-math.sqrt(415 ** 2 - 70 ** 2), 0, 70]); head, seat = math.radians(73), math.radians(73.5); down = np.array([math.cos(head), 0, -math.sin(head)]); ahead = np.array([math.sin(head), 0, math.cos(head)]); up = np.array([-math.cos(seat), 0, math.sin(seat)])
TOP = np.array([385., 0, 565]); LOW = TOP + 140 * down; FRONT = LOW + (LOW[2] + 45 * ahead[2] - 70) / -down[2] * down + 45 * ahead; HEAD, SEAT, SADDLE = (TOP + LOW) / 2, up * 462.5, up * 700 + [-70, 0, 0]; GROUND = 70 - 340
LO, HI = np.array([-436., -80, -46]), np.array([462., 80, 604]); BLOCK = fk.box(*(HI - LO).tolist()).move(*((LO + HI) / 2).tolist()).named("block")

MOUNTS = dict(head=rod(26.5, TOP, LOW), crank=across(22, -34, 34), seat=rod(17.6, up * 420, up * 505), axle=both(across(16, 71, 80, REAR)))   # always solid
BORES = dict(steerer=rod(22, TOP - 60 * down, LOW + 10 * down), stem=rod(40, TOP, TOP - 60 * down), crown=rod(46, LOW, LOW + 70 * down, 12), spindle=across(17.4, -200, 200), post=rod(13.6, up * 414, up * 800), axle=across(6.1, -200, 200, REAR))
_legs = both(fk.polygon([(700, 37), (-70, 37), (-285, 64), (-345, 90), (-345, 300), (700, 300)]).extrude(3000)); _rider = side([(-600, 492), (-150, 492), (345, 552.8), (700, 661.3), (700, 900), (-600, 900)])
_chain = both((side([(20, 86), (20, 112), (-409, 150), (-409, 92)]) | side([(20, -88), (20, -112), (-300, -112), (-409, -60), (-409, -4), (-300, -60)])) & fk.slab("y", 30, 64))
ROOMS = dict(rear=across(352, -26, 26, REAR) | across(76, -71, 71, REAR, 8), front=across(356, -200, 200, FRONT), cranks=both(across(186, 56, 200)), ring=both(across(109, 36, 200, round=6)), chain=_chain, legs=_legs)   # edges are rounded, or they would cut sharp inside corners into the frame
TOUCH = dict(head=rod(22.6, TOP + down, LOW - down), crank=across(18, -33.5, 33.5), seat=rod(14.2, up * 421, up * 504), axle=both(across(13, 70.5, 71.5, REAR) | across(6.7, 71, 79.5, REAR)))   # the surfaces that carry the loads lie in these


def loads():
    """Name -> {mount: (force, moment about its middle)}. The rear axle holds the frame. About the forces of the tests for road bicycles, applied once"""
    turn = lambda at, f, about: np.cross(np.asarray(at, float) - about, np.asarray(f, float)); base = FRONT[0] - REAR[0]
    foot, F = np.array([122., -150, -122]), 1100.; T = F * foot[0] / 101; m = turn(foot, (0, 0, -F), 0) + turn((0, -43.5, 101), (-T, 0, 0), 0); f = np.array([0, 0, F * -REAR[0] / base]); g = turn(FRONT, f, HEAD); g[0] -= m[0]
    r = dict(pedal=dict(crank=((-T, 0, -F), m), head=(f, g)))   # standing on the right pedal, with the pull of the chain; the hands hold against the roll
    f, g = np.array([0, 0, -1200.]), np.array([0, 0, 1200 * (SADDLE[0] - REAR[0]) / base]); r["saddle"] = dict(seat=(f, turn(SADDLE, f, SEAT)), head=(g, turn(FRONT, g, HEAD)))
    f = np.array([-600., 0, 0]); r["front"] = dict(head=(f, turn(FRONT, f, HEAD))); f = np.array([0., 200, 0]); r["sideways"] = dict(head=(f, turn((FRONT[0], 0, GROUND), f, HEAD))); return r


USUAL = dict(pedal=8306., saddle=1238., front=2627., sideways=4933.)   # work of the loads in a frame of plain tubes that weighs 1.45 kg: every load counts as much as it does there


def task():
    t = fk.topology(BLOCK, METAL, keep=MOUNTS.values(), avoid=[*ROOMS.values(), *BORES.values(), _rider]).fix(TOUCH["axle"])
    for name, case in loads().items():
        t.case(1 / USUAL[name])
        for k, (f, m) in case.items():
            t.load(TOUCH[k], force=tuple(f))
            if np.abs(m).max() > 1: t.load(TOUCH[k], moment=tuple(m))
    return t


def dressed(shape):
    """The shape as the solver left it -> round edges where it met the walls of the space, and mounts that flow into it"""
    walls = every(ROOMS.values()); rings = every(v for k, v in MOUNTS.items() if k != "axle"); b = shape.offset(-fk.ramp(rings.field, 1, 6, 1.8, 0)).intersect(~walls.offset(.2), round=2.5).union(rings, smooth=7) | MOUNTS["axle"]
    return (b & BLOCK & ~every([*BORES.values(), _rider]) & ~walls).named(NAME)


def frame(log=print):
    said = lambda i, work, grey: log(f"  {i + 1:3} work {work:.3f}, undecided {grey:.3f}") if i % 10 == 9 else None; t = time.time()
    r = task().solve(mass=4700, h=(5.5, 3.5, 3.2, 3.2), member=14, symmetry="y", progress=said); log(f"{r}\n{r.body.connections()} after {time.time() - t:.0f} s")
    q = r.hollow(1.3, stress=70, h=2., body=dressed(r.shape)); log(f"{q}\n{q.history}\n{q.body.connections()} after {time.time() - t:.0f} s"); return r, q


def shown(b, stress):
    """The frame coloured by stress, and a slider that brings the block back"""
    part = LO[0] - 1 + (HI[0] - LO[0] + 1) / 100 * fk.param("block", 0, min=0, max=100, unit="%"); rest = BLOCK & ~every([*ROOMS.values(), *BORES.values()]) & fk.plane("x", part)
    return b.union(rest).color(fk.where(b.field < .05, fk.stress_colour(stress / 100), (.42, .45, .48))).attribute("stress", stress).named(NAME)


if __name__ == "__main__":
    log = lambda s: print(s, flush=True); r, q = frame(log); to = sys.argv[1] if len(sys.argv) > 1 else "bike.3mf"; b = shown(q.body, q.stress)
    print(f"{b.save(to, mesh=False, title=NAME, metadata={'material': METAL}):,} bytes"); b.preview(to.replace(".3mf", ".png"))
    for name, c in zip(loads(), q.check(h=1.4, check=False)): print(name, f"work {2 * c.energy:.0f} N mm", c)
