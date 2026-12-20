import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import math
import numpy as np
from build123d import *
from common import finish

WIRE, MEAN_D, FREE_L = 3.0, 22.0, 58.0
ACTIVE, DEAD, BLEND = 5.0, 1.0, 0.75                 # active, closed (per end) and pitch-transition (per end) turns
P_DEAD = WIRE * 1.04                                 # closed coils keep a 0.12 mm gap (touching would self-intersect)

# axial advance per turn: dead pitch -> smooth C2 blend -> active pitch -> blend -> dead pitch
turns = 2 * (DEAD + BLEND) + ACTIVE
z_dead = P_DEAD * (2 * DEAD + BLEND)
P_ACT = (FREE_L - z_dead) / (ACTIVE + BLEND)


def z_of(u):
    """Closed form centreline height after u turns; smoothstep pitch blend integrates to h*(w^3 - w^4/2)."""
    if u > turns / 2: return FREE_L - z_of(turns - u)
    z = P_DEAD * u; v = u - DEAD
    if v <= 0: return z
    w = min(v / BLEND, 1.0)
    return z + (P_ACT - P_DEAD) * (BLEND * (w ** 3 - w ** 4 / 2) + max(v - BLEND, 0.0))


# interpolate the centreline one turn per edge so every coil is its own exact canal surface with shared tangents
R, knots, edges = MEAN_D / 2, np.linspace(0, turns, math.ceil(turns) + 1), []
pt = lambda u: Vector(R * math.cos(2 * math.pi * u), R * math.sin(2 * math.pi * u), z_of(u))
tg = lambda u: Vector(-2 * math.pi * R * math.sin(2 * math.pi * u), 2 * math.pi * R * math.cos(2 * math.pi * u), (z_of(u + 1e-5) - z_of(u - 1e-5)) / 2e-5)
for a, b in zip(knots[:-1], knots[1:]):
    us = np.linspace(a, b, 41)
    edges.append(Edge.make_spline([pt(u) for u in us], tangents=[tg(a), tg(b)], parameters=[float(u - a) for u in us], scale=False))
path = Wire(edges)
sec = Plane(origin=pt(0), z_dir=tg(0)) * Circle(WIRE / 2)
coil = Solid.sweep(sec.face(), path, frame=SweepFrame.CORRECTED)
# grind both ends flat, taking half the wire at its free end
spring = coil & Pos(0, 0, FREE_L / 2) * Box(60, 60, FREE_L)
finish(spring, "compression_spring_ground", category="periodic",
       notes="canal surface on a variable pitch helix: 0.12 mm gaps between closed end coils vs 5.6 mm active gaps, feather edges at the ground ends")
