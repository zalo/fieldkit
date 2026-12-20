"""Blow-moulded squeeze bottle: superelliptic lofted body with grip waist, punt, uniform shelled wall, threaded neck."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import pi, cos, sin
from build123d import *
from common import finish

WALL, NECK_R, NECK_H, N = 1.3, 13.0, 20.0, 32
#        z    half-x half-y exponent
SECT = [(0, 35.5, 25.5, 3.0), (22, 37.5, 27.0, 3.0), (44, 36.0, 26.0, 2.9), (66, 32.0, 23.0, 2.7), (88, 31.5, 22.8, 2.6), (110, 35.0, 25.5, 2.6),
        (130, 34.0, 25.5, 2.4), (145, 26.0, 21.5, 2.2), (155, 17.5, 16.3, 2.05), (161, 13.6, 13.5, 2.0), (165, NECK_R, NECK_R, 2.0)]


def section(z, a, b, n):
    """Superellipse sampled uniformly in polar angle, with the same uniform knots at every height."""
    pts = []
    for k in range(N):
        c, s = cos(2 * pi * k / N), sin(2 * pi * k / N)
        r = (abs(c / a) ** n + abs(s / b) ** n) ** (-1 / n)
        pts.append(Vector(r * c, r * s, z))
    return Face(Wire([Edge.make_spline(pts, periodic=True, parameters=[k / N for k in range(N + 1)])]))


ztop = SECT[-1][0]
BASE = (Align.CENTER, Align.CENTER, Align.MIN)
body = loft([section(*s) for s in SECT])
punt_r, punt_h = 19.0, 5.0                                      # concave spherical base
rs = (punt_r**2 + punt_h**2) / (2 * punt_h)
body -= Pos(0, 0, punt_h - rs) * Rot(90, 0, 0) * Sphere(rs)    # sphere poles kept off the punt
body = fillet(body.edges().filter_by_position(Axis.Z, -0.01, 0.01), 3.5)
part = offset(body, amount=-WALL, openings=body.faces().sort_by(Axis.Z)[-1])
part += extrude(part.faces().sort_by(Axis.Z)[-1], NECK_H)      # neck tube grown from the open annular rim

# neck finish: transfer ring and 1.5 turns of trapezoidal thread
part += Pos(0, 0, ztop + 2) * (Cylinder(NECK_R + 2.6, 1.6, align=BASE) - Cylinder(NECK_R - 0.5, 1.6, align=BASE))
pitch = 4.0
helix = Pos(0, 0, ztop + 7.5) * Helix(pitch, 1.5 * pitch, NECK_R)
prof = Plane(origin=(NECK_R, 0, ztop + 7.5), x_dir=(1, 0, 0), z_dir=(0, -1, 0)) * make_face(Polyline((-0.3, -1.1), (1.2, -0.5), (1.2, 0.5), (-0.3, 1.1), close=True))
part += sweep(prof, path=helix, binormal=(0, 0, 1))
rim = part.faces().sort_by(Axis.Z)[-1]
part = fillet(rim.outer_wire().edges(), 0.5)
finish(part, "contoured_bottle_shelled", category="freeform",
       notes="Double-curved B-spline body with its true offset surface 1.3 mm inside (0.6% of diagonal): two near-parallel freeform sheets "
             "with a constant gap, a deep open cavity, and a fine helical thread on an otherwise smooth low-frequency shape.")
