"""6205 deep groove ball bearing: two rings, nine balls, riveted ribbon cage, as separate solids."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import cos, sin, tan, radians, sqrt, atan2, degrees
from build123d import *
from common import finish

from itertools import combinations
C, MIN = Align.CENTER, Align.MIN
D_IN, D_OUT, B = 25.0, 52.0, 15.0
BALL, NB, RP = 7.938, 9, 19.25                                  # ball diameter (5/16 in), count, pitch radius
CLR = 0.01                                                      # radial running clearance per side (C0/CN fit)
RG = 0.52 * BALL                                                # groove conformity 52 %
SH_IN, SH_OUT = 17.2, 21.5                                      # shoulder radii
rb = BALL / 2


def ring(r_edge, r_shoulder, groove_c, corner):
    """Section between a mounting surface and a shoulder, minus the ball groove circle."""
    a, b = sorted((r_edge, r_shoulder))
    s = Pos((a + b) / 2, 0) * Rectangle(b - a, B)
    s = fillet(s.vertices().filter_by(lambda v: abs(v.X - r_edge) < 1e-6), corner)
    s = chamfer(s.vertices().filter_by(lambda v: abs(v.X - r_shoulder) < 1e-6), 0.4)
    return revolve(Plane.XZ * (s - Pos(groove_c, 0) * Circle(RG)), Axis.Z)


inner = ring(D_IN / 2, SH_IN, RP - rb - CLR + RG, 1.0)
outer = ring(D_OUT / 2, SH_OUT, RP + rb + CLR - RG, 1.0)

at = [Rot(0, 0, 360 / NB * k + 11) * Pos(RP, 0, 0) * Rot(0, 90, 0) for k in range(NB)]   # sphere poles point radially
balls = [loc * Sphere(rb) for loc in at]

# pressed-steel ribbon cage: flat webs plus spherical pockets, 0.8 mm sheet per half, joined by domed rivets
SHEET, POCKET = 0.8, rb + 0.12
band = Cylinder(20.7, B) - Cylinder(18.0, B)
cage = Cylinder(20.7, 2 * SHEET) - Cylinder(18.0, 2 * SHEET)
cage += [band & (loc * Sphere(POCKET + SHEET)) for loc in at]
for loc in at:
    cage -= loc * Sphere(POCKET)
for k in range(NB):
    for s in (0, 180):
        dome = Pos(0, 0, SHEET - 0.35) * Sphere(1.0) & Pos(0, 0, SHEET - 0.1) * Cylinder(2, 2, align=(C, C, MIN))
        cage += Rot(0, 0, 360 / NB * (k + 0.5) + 11) * Pos(RP + 0.1, 0, 0) * Rot(s, 0, 0) * dome
assert len(cage.solids()) == 1, f"cage fell apart into {len(cage.solids())}"

solids = [inner.solids()[0], outer.solids()[0], cage.solids()[0]] + [b.solids()[0] for b in balls]
gap = min(a.distance_to(b) for a, b in combinations(solids, 2))
for a, b in combinations(solids, 2):
    if a.distance_to(b) < 1e-6:
        raise AssertionError("touching or overlapping solids")
print(f"{len(solids)} solids, smallest gap {gap:.4f} mm")

finish(Compound(children=solids), "deep_groove_ball_bearing", category="turned",
       notes="Multi-solid assembly of tori, spheres and cylinders: 10 micron ball-to-race running clearance (52 % conformity, near-osculating "
             "surfaces) and 0.12 mm cage pockets are far below voxel size, so nearby surfaces merge; 9-fold symmetry, 12 disjoint solids.")
