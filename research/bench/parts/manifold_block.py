"""Hydraulic manifold block with intersecting cross-drillings."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import cos, sin, tan, radians, sqrt
from build123d import *
from common import finish

C, MIN, MAX = Align.CENTER, Align.MIN, Align.MAX
LX, LY, LZ = 120, 80, 60
TIP = tan(radians(59))                                  # 118 degree drill point


def rev(pts):
    """Tool revolved about local Z from (r, z) points; z is negative going into the block."""
    return revolve(Plane.XZ * make_face(Polyline(*pts, close=True)), Axis.Z)


def drill(d, depth, over=1.0):
    r = d / 2
    return rev([(0, over), (r, over), (r, -depth), (0, -depth - r / TIP)])


def port(d_thread, l_thread, d_spot, d_hole, depth, spot=1.0):
    """Spotfaced threaded port with 45 deg lead-in and 118 deg step down to the drilling."""
    rt, rs, r = d_thread / 2, d_spot / 2, d_hole / 2
    return rev([(0, 1), (rs, 1), (rs, -spot), (rt + 1.2, -spot), (rt, -spot - 1.2), (rt, -l_thread),
                (r, -l_thread - (rt - r) / TIP), (r, -depth), (0, -depth - r / TIP)])


part = chamfer(Box(LX, LY, LZ, align=(C, C, MIN)).edges(), 1.5)
left = lambda y, z: Pos(-LX / 2, y, z) * Rot(0, -90, 0)     # local +Z points out of the block
right = lambda y, z: Pos(LX / 2, y, z) * Rot(0, 90, 0)
front = lambda x, z: Pos(x, -LY / 2, z) * Rot(90, 0, 0)
top = lambda x, y: Pos(x, y, LZ)

tools = [
    left(-12, 20) * port(18, 15, 28, 14, 105),           # P gallery
    right(12, 20) * port(18, 15, 28, 14, 105),           # T gallery, parallel, opposite hand
    top(-30, -12) * port(16.5, 14, 24, 9, 38),           # A port, centred on P
    top(-4, 12) * port(16.5, 14, 24, 9, 38),             # B port, centred on T
    front(25, 26) * drill(8, 38),                        # gauge drilling, 6 mm off the P axis: partial break-through
    # stepped cartridge-valve cavity landing in T
    top(30, 12) * rev([(0, 1), (12, 1), (12, -10), (10, -12), (10, -24), (8, -27), (8, -40), (0, -40 - 8 / TIP)]),
]
# angled pilot drilling from the top face down into P, with a spotface square to its axis
ang = 24.2277
tools.append(Pos(-8, -30, LZ) * Rot(ang, 0, 0) * (drill(6, sqrt(18**2 + 40**2), over=8) + Pos(0, 0, -2.5) * Cylinder(5.5, 12, align=(C, C, MIN))))
for sx in (-1, 1):
    for sy in (-1, 1):
        tools.append(Pos(sx * 50, sy * 30, -1) * Cylinder(4.5, LZ + 2, align=(C, C, MIN)))
        tools.append(Pos(sx * 50, sy * 30, LZ - 9) * Cylinder(7.5, 10, align=(C, C, MIN)))
for t in tools:
    part -= t

finish(part, "manifold_block", category="prismatic",
       notes="Internal negative space: intersecting cross-drillings give cylinder-cylinder saddle edges (centred, offset partial and oblique), "
             "118-degree drill cones and stepped bores; most of the detail is hidden inside a plain grid-aligned box.")
