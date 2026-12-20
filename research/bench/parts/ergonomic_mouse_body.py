"""Computer mouse body: spline-lofted waisted sides, crowned B-spline top, button split, scroll wheel in its slot, glide-pad recesses."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import pi, cos, sin, exp
from build123d import *
from common import finish

L, W = 118.0, 64.0
# plan outline as half-widths (thumb side, finger side) at stations along Y, per height level
Y = [-0.36, -0.18, 0.0, 0.18, 0.36]


def plan(z, left, right, front, back):
    """Closed smooth outline at height z: left/right half-widths at stations Y, front/back tips."""
    pts = [Vector(0, back * L, z)] + [Vector(r * W, y * L, z) for r, y in zip(right, Y)] + [Vector(0, front * L, z)]
    pts += [Vector(-l * W, y * L, z) for l, y in zip(left[::-1], Y[::-1])]
    n = len(pts)
    ring = Edge.make_spline(pts, periodic=True, parameters=[k / n for k in range(n + 1)])
    return Face(Wire([ring.trim(k / 4, (k + 1) / 4) for k in range(4)]))      # four C2-joined quadrants


sides = loft([
    plan(0,  (.40, .455, .43, .425, .42), (.40, .46, .455, .44, .42), .50, -.50),
    plan(12, (.395, .445, .405, .40, .41), (.40, .455, .44, .43, .415), .50, -.505),
    plan(26, (.41, .47, .43, .415, .41), (.40, .46, .445, .43, .41), .495, -.50),
    plan(48, (.43, .51, .48, .45, .42), (.40, .47, .455, .435, .41), .485, -.48),
])


def top_z(x, y):
    """Hump peaking behind the middle, crowned across, lower on the finger side."""
    u, v = x / W, y / L
    return 14 + 27 * exp(-((v + 0.08) / 0.40) ** 2) - 16 * u * u - 5 * u - 3.0 * v


def top_surface(dz=0.0, nx=9, ny=13):
    return Face.make_surface_from_array_of_points(
        [[Vector(x, y, top_z(x, y) + dz) for y in (L * (-0.62 + 1.24 * j / (ny - 1)) for j in range(ny))]
         for x in (W * (-0.65 + 1.3 * i / (nx - 1)) for i in range(nx))], tol=1e-3, min_deg=3, max_deg=5)


above = lambda dz: Solid.extrude(top_surface(dz), Vector(0, 0, 70))      # everything over the (shifted) top surface
part = (sides - above(0)).solids().sort_by(lambda q: q.volume)[-1]
part = fillet(part.faces().sort_by(lambda q: q.center().Z)[-1].edges(), 5.0)

# button split line (1 mm wide, 1.5 mm deep) from the nose to the wheel, then the wheel slot with a wheel on its axle
WY, WR = 33.0, 11.0
part -= (Pos(0, 50, 30) * Box(1.0, 34, 60)) & above(-1.5)
wz = top_z(0, WY) - WR + 3.0
part -= Pos(0, WY, wz) * extrude(Rot(0, 0, 90) * SlotOverall(2 * WR + 4, 8), 40) + Pos(0, WY, wz) * Rot(0, 90, 0) * Cylinder(WR + 2, 8)
wheel = Pos(0, WY, wz) * Rot(0, 90, 0) * Cylinder(WR, 5.6)
wheel = fillet(wheel.edges().filter_by(GeomType.CIRCLE), 1.2)
part += wheel + Pos(0, WY, wz) * Rot(0, 90, 0) * Cylinder(1.8, 9)

# underside: glide-pad recesses, sensor window
for y, w in ((46, 24), (-46, 28)):
    part -= extrude(Pos(0, y) * SlotOverall(w, 7), 0.8)
part -= extrude(Pos(0, 4) * RectangleRounded(12, 9, 2), 5)
part = chamfer(part.faces().sort_by(Axis.Z)[0].outer_wire().edges(), 0.8)
finish(part, "ergonomic_mouse_body", category="freeform",
       notes="Bulky hand-shaped solid bounded by doubly curved B-spline sides and top (smooth, low-frequency field) interrupted by a 1 mm "
             "button groove following the surface and a wheel with 1.2 mm side gaps.")
