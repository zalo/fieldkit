"""Injection-moulded enclosure base: 2 mm walls, stiffening ribs, screw bosses, PCB standoffs, side and floor vents, connector cut-outs."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build123d import *
from common import finish

LX, LY, H, T, RC = 130.0, 86.0, 34.0, 2.0, 7.0     # outer size, wall, corner radius
RIB = 1.2                                          # rib thickness
UP = (Align.CENTER, Align.CENTER, Align.MIN)

part = extrude(RectangleRounded(LX, LY, RC), H)
part = fillet(part.faces().sort_by(Axis.Z)[0].edges(), 2.5)
cavity = Pos(0, 0, T) * extrude(RectangleRounded(LX - 2 * T, LY - 2 * T, RC - T), H)
part -= fillet(cavity.faces().sort_by(Axis.Z)[0].edges(), 1.0)
part -= Pos(0, 0, H - 2) * extrude(RectangleRounded(LX - T, LY - T, RC - T / 2), 5)          # lid locating step

ix, iy = LX / 2 - T, LY / 2 - T
# corner screw bosses tied to both walls by ribs
bx, by = ix - 6.5, iy - 6.5
add = Part() + [Pos(x, y, 1) * Cylinder(3.6, H - 6, align=UP) for x in (-bx, bx) for y in (-by, by)]
for sx in (-1, 1):
    for sy in (-1, 1):
        add += Pos(sx * (bx + 3.65), sy * by, 1) * Box(7.3, RIB, H - 9, align=UP)
        add += Pos(sx * bx, sy * (by + 3.65), 1) * Box(RIB, 7.3, H - 9, align=UP)
# PCB standoffs with four gussets each
SO = [(x, y) for x in (-38, 38) for y in (-22, 22)]
for x, y in SO:
    add += Pos(x, y, 1) * Cylinder(3.0, 7, align=UP)
    add += Pos(x, y, 1) * (Box(11, RIB, 4, align=UP) + Box(RIB, 11, 4, align=UP))
# wall ribs and a low floor grid
for x in (-33, -11, 11, 33):
    for s in (-1, 1):
        add += Pos(x, s * (iy - 1.0), 1) * Box(RIB, 3.0, H - 8, align=UP)
add += [Pos(0, y, 1) * Box(2 * ix + 1, RIB, 3, align=UP) for y in (-31, 31)]
add += [Pos(x, 0, 1) * Box(RIB, 2 * iy + 1, 3, align=UP) for x in (-50, 50)]
part += add
part -= [Pos(x, y, 6) * Cylinder(1.3, H, align=UP) for x in (-bx, bx) for y in (-by, by)]
part -= [Pos(x, y, 2.5) * Cylinder(1.1, H, align=UP) for x, y in SO]

# vents: vertical slots between the wall ribs, long slots in the floor
slot = extrude(Plane.XZ * (Rot(0, 0, 90) * SlotOverall(16, 2)), 60, both=True)
part -= [Pos(c + d, 0, 17) * slot for c in (-22, 0, 22) for d in (-7.5, -3.75, 0, 3.75, 7.5)]
part -= [Pos(0, y, 0) * extrude(SlotOverall(44, 2.2), 10, both=True) for y in (-12, -8, -4, 0, 4, 8, 12)]
# connectors: USB-C, RJ45 and barrel jack on one end, cable gland on the other
end = lambda y, z, sk: Pos(LX / 2, y, z) * extrude(Plane.YZ * sk, 6, both=True)
part -= [end(-20, 14, SlotOverall(9.6, 3.8)), end(0, 16, RectangleRounded(16.2, 13.6, 0.6)), end(20, 14, Circle(4.2))]
part -= Pos(-LX / 2, 0, 17) * Rot(0, 90, 0) * Cylinder(6.2, 12)
finish(part, "electronics_enclosure_vented", category="thinwall",
       notes="2 mm walls and 1.2 mm ribs (1.25% / 0.75% of diagonal) meeting in T-junctions, blind and through holes, rows of 2 mm vents: "
             "many parallel close walls, high genus and an open cavity whose field is dominated by medial-axis creases.")
