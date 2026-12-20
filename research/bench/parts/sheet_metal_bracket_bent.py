"""Bent sheet-metal bracket: 2 mm sheet, base + upright + return flange, two bent side tabs with bend reliefs, slots and holes."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build123d import *
from common import finish

T, RI = 2.0, 2.5                                   # sheet thickness, inside bend radius
RO = RI + T
W, BASE, UP, RET = 64.0, 80.0, 58.0, 22.0          # strip width, base length, upright height, return flange length
TAB_X, TAB_W, TAB_H, RELIEF = 48.0, 34.0, 20.0, 1.6


def bent(points, bends):
    """Sheet profile from its sharp polygon; bends = {corner: radius} gives concentric inside/outside arcs."""
    sk = make_face(Polyline(*points, close=True))
    for (u, v), r in bends.items():
        sk = fillet([p for p in sk.vertices() if abs(p.X - u) + abs(p.Y - v) < 1e-6], r)
    return sk


strip = bent([(BASE, 0), (0, 0), (0, UP - T), (-RET, UP - T), (-RET, UP), (T, UP), (T, T), (BASE, T)],
             {(0, 0): RO, (T, T): RI, (0, UP - T): RI, (T, UP): RO})
part = extrude(Plane.XZ * strip, W / 2, both=True)
# round the free corners of the base and the return flange
free = [e for e in part.edges().filter_by(Axis.Z) if abs(e.length - T) < 1e-6]
part = fillet(free, 6)

# side tabs: notch the base edge (leaves relief slots beside the bend), then add the bent-up tab
y0 = W / 2 - RO - 1.0
tab = bent([(y0 - 0.5, 0), (W / 2, 0), (W / 2, TAB_H), (W / 2 - T, TAB_H), (W / 2 - T, T), (y0 - 0.5, T)],
           {(W / 2, 0): RO, (W / 2 - T, T): RI})
tab = Pos(TAB_X, 0, 0) * extrude(Plane.YZ * tab, TAB_W / 2, both=True)
tab = fillet([e for e in tab.edges().filter_by(Axis.Y) if e.center().Z > TAB_H - 1], 5)
tab -= Pos(TAB_X - 7, W / 2, 12) * Rot(90, 0, 0) * Cylinder(2.6, 20)
tab -= Pos(TAB_X + 5, W / 2, 12) * extrude(Plane.XZ * SlotOverall(13, 4.4), 10, both=True)
for t in (tab, mirror(tab, about=Plane.XZ)):
    s = 1 if t.center().Y > 0 else -1
    part -= Pos(TAB_X, s * (y0 + 10), 0) * Box(TAB_W + 2 * RELIEF, 20, 20)
    part += t

# base: slotted mounting holes and a lightening window
part -= [Pos(x, y, 0) * extrude(SlotOverall(14, 5.5), 10, both=True) for x in (17, 68) for y in (-15, 15)]
part -= Pos(42.5, 0, 0) * extrude(RectangleRounded(22, 26, 4), 10, both=True)
# upright: large bore with bolt circle, vertical adjustment slots
up = lambda y, z, sk: Pos(0, y, z) * extrude(Plane.YZ * sk, 10, both=True)
part -= up(0, 30, Circle(11) + PolarLocations(15.5, 4, start_angle=45) * Circle(1.7))
part -= [up(s * 25, 30, Rot(0, 0, 90) * SlotOverall(24, 4.5)) for s in (-1, 1)]
# return flange: three fixing holes
part -= [Pos(-12, y, UP) * Cylinder(2.25, 10) for y in (-22, 0, 22)]
finish(part, "sheet_metal_bracket_bent", category="thinwall",
       notes="Constant 2 mm sheet (1.5% of diagonal) folded in three directions: parallel planar skins joined by concentric small-radius "
             "bends, 1.6 mm relief notches, slots and holes; field is a thin plateau along bent mid-surfaces in mostly empty space.")
