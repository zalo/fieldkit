"""Gearbox shaft: seats, shoulders, DIN 509 style undercuts, keyways, circlip grooves, centre holes."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import cos, sin, tan, radians, sqrt, atan2, degrees
from build123d import *
from common import finish

C, MIN = Align.CENTER, Align.MIN
RAMP = 0.3 / tan(radians(15))          # undercut run-in at 15 deg, 0.3 deep
pts, rounds = [], []                   # (x, r) profile, and vertices to round


def p(x, r, fil=None):
    pts.append((x, r))
    if fil:
        rounds.append(((x, r), fil))


def undercut_before(x, r, w=2.5):      # relief on radius r, ending at a shoulder at x
    p(x - w - RAMP, r); p(x - w, r - 0.3); p(x, r - 0.3, 0.8)


def undercut_after(x, r, w=2.5):       # relief on radius r, starting at a shoulder at x
    p(x, r - 0.3, 0.8); p(x + w, r - 0.3); p(x + w + RAMP, r)


def circlip(x, r, w, d):
    p(x, r); p(x, r - d); p(x + w, r - d); p(x + w, r)


p(0, 0); p(0, 11); p(1, 12)                                     # coupling seat dia 24
p(40, 12, 1.2); p(40, 14.2); p(40.8, 15)                        # bearing seat dia 30
undercut_before(62, 15); p(62, 18.5); p(62.5, 19)               # shoulder dia 38
p(70, 19); p(70, 17, 1.0)                                       # gear seat dia 34
circlip(74, 17, 1.6, 0.9)
undercut_before(126, 17); p(126, 21.5); p(126.5, 22)            # collar dia 44
p(133.5, 22); p(134, 21.5); undercut_after(134, 15)             # second bearing seat dia 30
circlip(152, 15, 1.3, 0.7); p(156.2, 15); p(157, 14.2)
p(157, 8.2, 0.8); p(161, 8.2, 0.8); p(162.8, 10)                # thread relief, M20 blank
p(188.5, 10); p(190, 8.5); p(190, 0)

prof = make_face(Polyline(*pts, close=True))
for rad in sorted({f for _, f in rounds}):
    vs = [min(prof.vertices(), key=lambda v: (v.X - x) ** 2 + (v.Y - r) ** 2) for (x, r), f in rounds if f == rad]
    prof = fillet(vs, rad)
part = revolve(prof, Axis.X)


def keyway(x0, x1, w, r, depth):       # end-milled closed keyway from +Z
    return Pos((x0 + x1) / 2, 0, r - depth) * extrude(SlotOverall(x1 - x0, w), depth + 5)


part -= keyway(6, 36, 8, 12, 4)
part -= keyway(80, 120, 10, 17, 5)
# ISO 6411 type B style centre holes: pilot, 60 deg cone, 120 deg guard
centre = revolve(Plane.XZ * make_face(Polyline((0, 0.5), (5.4, 0.5), (5.0, 0), (3.35, -0.95), (1.575, -0.95 - 1.775 * sqrt(3)), (1.575, -7), (0, -7.95), close=True)), Axis.Z)
part -= Rot(0, -90, 0) * centre
part -= Pos(190, 0, 0) * Rot(0, 90, 0) * centre
part -= Pos(182, 0, 0) * Rot(90, 0, 0) * Cylinder(2, 40)        # split-pin hole through the threaded end

finish(part, "stepped_shaft", category="turned",
       notes="Slender coaxial cylinders with tiny axisymmetric detail: 0.3 mm deep undercuts with 0.8 mm tori, 1.3-1.6 mm circlip grooves and "
             "chamfers against a 190 mm length, plus keyways that break the rotational symmetry; medial axis lies on the rotation axis.")
