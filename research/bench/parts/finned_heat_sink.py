"""Extruded and cross-cut plate-fin heat sink with tapered fins."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import cos, sin, tan, radians, sqrt
from build123d import *
from common import finish

C, MIN = Align.CENTER, Align.MIN
N, PITCH, ROOT_T, TIP_T = 19, 5.0, 1.5, 0.9
BASE, FIN_H, L = 7.0, 30.0, 90.0
W = (N - 1) * PITCH + 8

fins = Sketch() + [Pos(PITCH * (i - (N - 1) / 2), BASE) * make_face(Polyline(
    (-ROOT_T / 2, -1), (-ROOT_T / 2, 0), (-TIP_T / 2, FIN_H), (TIP_T / 2, FIN_H), (ROOT_T / 2, 0), (ROOT_T / 2, -1), close=True)) for i in range(N)]
prof = Pos(0, BASE / 2) * Rectangle(W, BASE) + fins
prof = fillet(prof.vertices().filter_by(lambda v: abs(v.Y - BASE) < 1e-6 and abs(v.X) < W / 2 - 1e-3), 0.6)   # die radii at the roots
prof = fillet(prof.vertices().group_by(Axis.Y)[-1], 0.3)                                                      # die radii at the tips
part = extrude(Plane.XZ * prof, L / 2, both=True)

# spring-clip channel milled across all fins, and four screw wells milled around a fin
part -= Pos(0, 0, BASE) * Box(W + 2, 11, FIN_H + 1, align=(C, C, MIN))
for sx in (-1, 1):
    for sy in (-1, 1):
        part -= Pos(sx * 7 * PITCH, sy * 32, BASE) * Cylinder(7.4, FIN_H + 1, align=(C, C, MIN))
        part -= Pos(sx * 7 * PITCH, sy * 32, -1) * Cylinder(2.2, BASE + 2, align=(C, C, MIN))
# raised, chamfered die contact pad underneath
pad = Pos(0, 0, -1.5) * Box(38, 38, 2.0, align=(C, C, MIN))
part += chamfer(pad.edges().group_by(Axis.Z)[0], 0.5)

finish(part, "finned_heat_sink", category="prismatic",
       notes="Periodic thin walls: 19 fins tapering 1.5 -> 0.9 mm at 5 mm pitch, so the SDF is a dense comb of medial-axis creases in both "
             "solid and air, with 0.3-0.6 mm die radii far below the voxel size of a coarse grid.")
