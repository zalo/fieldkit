import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import math
from build123d import *
from common import finish

L, RO, RI = 160.0, 1.05, 0.80                       # overall length, 14G tube outer / inner radius (0.25 mm wall)
HUB_R, HUB_L = 1.8, 14.0                            # slim hub keeps the aspect ratio at 160 / 3.6 = 44
BEVEL, LANCET, ROLL = 14.0, 21.0, 42.0              # primary bevel, side bevel angle, side bevel roll about the axis
MARK_W, MARK_D = 0.2, 0.05                          # depth mark grooves every 10 mm

# outer profile (x along the needle, y radius), including hub, strain-relief cone and depth marks
pts = [(0, 0), (0, HUB_R), (HUB_L, HUB_R), (HUB_L + 4, RO)]
for k in range(12):
    x = 30 + 10 * k
    pts += [(x, RO), (x, RO - MARK_D), (x + MARK_W, RO - MARK_D), (x + MARK_W, RO)]
pts += [(L, RO), (L, 0)]
body = revolve(make_face(Polyline(*pts, close=True)), Axis.X)
rim = [e for e in body.edges().filter_by(GeomType.CIRCLE) if abs(e.radius - HUB_R) < 1e-6]
body = fillet(rim, 0.3)
# grip flutes on the hub, then bore with a 6 % Luer-style taper at the back
for k in range(8):
    body -= Rot(45 * k, 0, 0) * Pos(HUB_L / 2 + 0.5, 0, HUB_R + 0.25) * Rot(0, 90, 0) * (Cylinder(0.5, 7) + Pos(0, 0, 3.5) * Sphere(0.5) + Pos(0, 0, -3.5) * Sphere(0.5))
body -= Pos(L / 2, 0, 0) * Rot(0, 90, 0) * Cylinder(RI, L + 2)
body -= Pos(4, 0, 0) * Rot(0, 90, 0) * Cone(1.2, 1.2 - 0.03 * 8, 8)

# lancet point: one primary bevel and two rolled side bevels, all through the sharp tip on the lower wall
tip = (L, 0, -RO)
def bevel(angle, roll):
    a, r = math.radians(angle), math.radians(roll)
    n = (math.sin(a), math.cos(a) * math.sin(r), math.cos(a) * math.cos(r))
    return Plane(origin=tip, z_dir=n) * Box(60, 60, 20, align=(Align.CENTER, Align.CENTER, Align.MIN))
for b in (bevel(BEVEL, 0), bevel(LANCET, ROLL), bevel(LANCET, -ROLL)):
    body -= b
# staggered side ports through one wall, and echogenic dimples (0.3 mm wide, 0.06 mm deep) behind the bevel
for x, roll in ((L - 14, 90), (L - 16, -90), (L - 18, 0)):
    body -= Rot(roll, 0, 0) * Pos(x, 0, RO) * Cylinder(0.3, 1.0)
rs = (0.15 ** 2 + 0.06 ** 2) / 0.12
for i in range(4):
    for k in range(6):
        body -= Rot(60 * k + 30 * (i % 2), 0, 0) * Pos(L - 20.5 - 0.6 * i, 0, RO + rs - 0.06) * Sphere(rs)
finish(body, "side_port_biopsy_needle", category="multiscale",
       notes="aspect ratio 44:1 thin tube (0.25 mm wall) with a three-facet lancet tip, 0.05 mm depth marks and 0.06 mm dimples: nearly all of the box is empty")
