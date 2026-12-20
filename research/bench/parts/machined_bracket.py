"""Machined L-bracket: ribbed, bored, pocketed, with real blends."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import cos, sin, tan, radians, sqrt
from build123d import *
from common import finish

C, MIN, MAX = Align.CENTER, Align.MIN, Align.MAX
W, D, H, T = 92, 66, 74, 12            # width X, depth Y, height Z, wall
RIB_X, RIB_T, RIB_Y, RIB_Z = 31, 7, 44, 58   # rib centre, thickness, toe, top
BORE_Z, BORE_D, PCD = 45, 26, 45

part = Box(W, D, T, align=(C, MIN, MIN)) + Box(W, T, H, align=(C, MIN, MIN))
part = fillet(part.edges().filter_by(Axis.Z).group_by(Axis.Y)[-1], 13)       # front base corners
part = fillet(part.edges().filter_by(Axis.Y).group_by(Axis.Z)[-1], 16)       # upright top corners

rib = Plane.YZ * make_face(Polyline((T - 1, T - 1), (RIB_Y, T - 1), (RIB_Y, T + 5), (T + 5, RIB_Z), (T - 1, RIB_Z), close=True))
for sx in (-1, 1):
    part += Pos(sx * RIB_X, 0, 0) * extrude(rib, RIB_T / 2, both=True)


def concave_root(e):
    """Edges where ribs/upright meet the base top or the upright front."""
    c, b = e.center(), e.bounding_box()
    on_base = abs(b.min.Z - T) < 1e-4 and abs(b.max.Z - T) < 1e-4 and T - 1e-4 < c.Y < RIB_Y + 1e-4
    on_wall = abs(b.min.Y - T) < 1e-4 and abs(b.max.Y - T) < 1e-4 and T < c.Z < RIB_Z + 1e-4 and abs(c.X) < RIB_X + RIB_T
    return (on_base or on_wall) and abs(c.X) < W / 2 - 1e-3


part = fillet(part.edges().filter_by(concave_root), 3)

# underside weight-relief pocket, end-milled: R6 corners, R2 floor blend
pocket = Pos(0, 29, 0) * extrude(RectangleRounded(62, 28, 6), 5)
pocket = fillet(pocket.edges().group_by(Axis.Z)[-1], 2)
part -= pocket

# bearing bore through the upright, counterbored from the back, 4 tapped-size holes
def y_cyl(d, y0, y1, x, z):
    return Pos(x, y0, z) * Rot(-90, 0, 0) * Cylinder(d / 2, y1 - y0, align=(C, C, MIN))

part -= y_cyl(BORE_D, -1, T + 1, 0, BORE_Z) + y_cyl(BORE_D + 8, -1, 3.5, 0, BORE_Z)
for a in (45, 135, 225, 315):
    part -= y_cyl(5, -1, T + 1, PCD / 2 * cos(radians(a)), BORE_Z + PCD / 2 * sin(radians(a)))

# counterbored foot bolts and an adjustment slot
for sx in (-1, 1):
    part -= Pos(sx * 33, 54, -1) * Cylinder(3.3, T + 2, align=(C, C, MIN)) + Pos(sx * 33, 54, T - 6.5) * Cylinder(5.5, 10, align=(C, C, MIN))
part -= Pos(0, 54, -1) * extrude(SlotOverall(22, 7), T + 2)

# 1 mm deburr chamfer around the foot outline and the bore mouth
part = chamfer(part.faces().sort_by(Axis.Z)[0].outer_wire().edges(), 1)
part = chamfer(part.edges().filter_by(GeomType.CIRCLE).filter_by(lambda e: abs(e.radius - BORE_D / 2) < 1e-4 and abs(e.center().Y - T) < 1e-3), 1)

finish(part, "machined_bracket", category="prismatic",
       notes="Baseline mixed part: grid-aligned planes with sharp convex edges next to small constant-radius concave blends (R2-R3) and "
             "vertex blend patches; interior medial axis branches at the ribs, pocket and counterbores.")
