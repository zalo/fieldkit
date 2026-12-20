"""Domed suction strainer: 1.5 mm spherical shell with ~380 radially drilled holes and a bolted flange."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import pi, sin, cos, radians, degrees
from build123d import *
from common import finish

R, T, HOLE, PITCH = 60.0, 1.5, 4.6, 7.4            # outer sphere radius, wall, hole diameter, hole pitch
FLANGE_R, FLANGE_T, LAST = 80.0, 2.5, 81.0         # flange radius/thickness, polar angle of the last hole ring

# dome + flange as one revolved section, so the 2 mm root fillet is an exact torus
sec = (Circle(R) - Circle(R - T)) & Pos(R, R) * Rectangle(2 * R, 2 * R)
sec += Pos((FLANGE_R + R - T) / 2, FLANGE_T / 2) * Rectangle(FLANGE_R - R + T, FLANGE_T)
sec -= Circle(R - T)
corner = [v for v in sec.vertices() if abs(v.Y - FLANGE_T) < 1e-6 and v.X < R + 0.5]
assert len(corner) == 1, len(corner)
part = revolve(Plane.XZ * fillet(corner, 2.0), Axis.Z)
part -= [loc * Cylinder(3.3, 20) for loc in PolarLocations(71, 8)]

# rings of radial holes; the pole gets one, each ring is offset half a step so none lies on the sphere seam
rings = round(LAST / degrees(PITCH / R * 0.92))
# drill axis starts at the sphere centre and is only ever rotated, so hole/sphere intersections stay exact circles
drill = Solid.make_cylinder(HOLE / 2, R + 6, Plane.XY) & Pos(0, 0, R) * Box(20, 20, 12)
tools = [drill]
for k in range(1, rings + 1):
    polar = LAST * k / rings
    n = int(2 * pi * R * sin(radians(polar)) / PITCH)
    tools += [Rot(0, 0, 360 * (j + 0.5) / n) * Rot(0, polar, 0) * drill for j in range(n)]
print(len(tools), "holes")
part -= tools
finish(part, "domed_strainer_sieve", category="thinwall",
       notes=f"{len(tools)} radial 4.6 mm holes through a 1.5 mm spherical shell (0.65% of diagonal): genus in the hundreds, ligaments "
             "of about 2.5 mm, and hole axes in every direction so nothing repeats along the grid.")
