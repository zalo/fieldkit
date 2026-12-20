import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import math
from build123d import *
from common import finish

R, KN_Z0, KN_H = 16.0, 5.0, 14.0           # knurl crest radius, band start, band height
N, DEPTH, LEAD = 32, 0.9, 30.0             # starts per hand, groove depth, helix angle from the axis [deg]
NECK, TOP = R - 1.4, KN_Z0 + KN_H + 3.0
PITCH = 2 * math.pi * R / math.tan(math.radians(LEAD))

# knurl band alone, with 45 deg end chamfers so the grooves run out on the cones
band = Pos(0, 0, KN_Z0 + KN_H / 2) * chamfer(Cylinder(R, KN_H).edges(), 1.0)


def groove(sign):
    """90 deg V groove swept on a helix; section is square to the helix tangent, so flanks are true helicoids."""
    a = math.radians(LEAD); z0 = KN_Z0 - 1.5; h = KN_H + 3
    path = Edge.make_helix(PITCH, h, R, center=(0, 0, z0), lefthand=sign < 0)
    pl = Plane(origin=(R, 0, z0), x_dir=(1, 0, 0), z_dir=(0, sign * math.sin(a), math.cos(a)))
    up = 0.25
    sec = pl * make_face(Polyline((-DEPTH, 0), (up, DEPTH + up), (up, -DEPTH - up), close=True))
    return Solid.sweep(sec.face(), path, frame=SweepFrame.FRENET)


for s in (1, -1):
    g = groove(s)
    band = band.cut(*[g.rotate(Axis.Z, 360 / N * i) for i in range(N)])

# turned core: skirt, neck lands either side of the knurl, crowned top
prof = Polyline((0, 0), (NECK - 2, 0), (NECK, 2), (NECK, TOP), (0, TOP), close=True)
core = revolve(Plane.XZ * make_face(prof), Axis.Z)
core = fillet(core.faces().sort_by(Axis.Z)[-1].edges(), 1.5)
crown = Pos(0, 0, TOP + 60 - 1.0) * Sphere(60)       # shallow spherical dish in the top face
knob = band + core - crown
# D-shaft bore, counterbore and M4 set screw hole through the neck land
bore = extrude(Circle(3.0) & Pos(-0.5, 0) * Rectangle(6, 6), 15)
knob -= bore
knob -= Cylinder(5, 1.2 * 2)
knob -= Pos(0, 0, 3.4) * Rot(0, 90, 0) * Cylinder(1.25, 20, align=(Align.CENTER, Align.CENTER, Align.MIN))
finish(knob, "diamond_knurled_knob", category="periodic",
       notes="two opposed families of 32 helical V grooves crossing into a doubly periodic field of sub-mm pyramids on a cylinder")
