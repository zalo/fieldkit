"""Additive strut lattice block: 3x3x3 body-centred cells with cube edges, cylindrical struts, spherical nodes, one solid."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import pi, sqrt
from build123d import *
from common import finish

CELL, NC, RS = 14.0, 3, 0.8                        # cell size, cells per side, strut radius
RN = 2.3 * RS                                      # node radius: big enough that struts only meet inside nodes


def strut(a, b):
    a, b = Vector(*a) * CELL, Vector(*b) * CELL
    return Solid.make_cylinder(RS, (b - a).length, Plane(origin=a, z_dir=b - a))


corner = [(i, j, k) for i in range(NC + 1) for j in range(NC + 1) for k in range(NC + 1)]
centre = [(i + .5, j + .5, k + .5) for i in range(NC) for j in range(NC) for k in range(NC)]
struts = [strut(p, (p[0] + d[0], p[1] + d[1], p[2] + d[2])) for p in corner for d in ((1, 0, 0), (0, 1, 0), (0, 0, 1))
          if max(p[0] + d[0], p[1] + d[1], p[2] + d[2]) <= NC]
struts += [strut(c, (c[0] + a, c[1] + b, c[2] + d)) for c in centre for a in (-.5, .5) for b in (-.5, .5) for d in (-.5, .5)]
nodes = [Pos(*(Vector(*p) * CELL)) * Solid.make_sphere(RN) for p in corner + centre]
print(len(nodes), "nodes", len(struts), "struts")
part = Part() + nodes + struts

# exact volume: spheres + strut lengths outside the spheres - the spherical caps swallowed by each strut end
h = sqrt(RN**2 - RS**2)
cap = pi * (RN - h) ** 2 * (3 * RN - (RN - h)) / 3
ideal = len(nodes) * 4 / 3 * pi * RN**3 + sum(pi * RS**2 * (s.volume / (pi * RS**2) - 2 * h) - 2 * cap for s in struts)
assert len(part.solids()) == 1 and abs(part.volume / ideal - 1) < 1e-4, (len(part.solids()), part.volume, ideal)
assert len(part.faces()) == len(nodes) + len(struts), len(part.faces())
finish(part, "strut_lattice_bcc_cubic", category="thinwall",
       notes="91 spherical nodes and 360 struts of 1.6 mm diameter (2% of diagonal) in 7 directions: genus 270, all-analytic curved faces, "
             "triply periodic, thin features everywhere and no large flat region.")
