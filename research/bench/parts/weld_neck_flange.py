"""EN 1092-1 type 11 weld-neck flange, DN80 PN16, raised face with gasket water-line grooves."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import cos, sin, tan, radians, sqrt, atan2, degrees
from build123d import *
from common import finish

C, MIN = Align.CENTER, Align.MIN
OD, K, THK, RF_D, RF_H = 200, 160, 20, 138, 3
NECK, PIPE, WALL, H, H3, R1 = 105, 88.9, 3.2, 50, 10, 6
BOLT, NB = 18, 8
bore = PIPE / 2 - WALL
bev = (WALL - 1.6) * tan(radians(37.5))                        # weld preparation, 1.6 mm land

pts = [(bore, 0)]
for i in range(6):                                             # 90 deg V grooves, 0.8 deep, on the sealing face
    g = 48.5 + 3 * i
    pts += [(g - 0.8, 0), (g, 0.8), (g + 0.8, 0)]
pts += [(RF_D / 2, 0), (RF_D / 2, RF_H), (OD / 2 - 1, RF_H), (OD / 2, RF_H + 1), (OD / 2, THK - 1), (OD / 2 - 1, THK),
        (NECK / 2, THK), (PIPE / 2, H - H3), (PIPE / 2, H - bev), (bore + 1.6, H), (bore, H)]
prof = make_face(Polyline(*pts, close=True))
near = lambda x, y: min(prof.vertices(), key=lambda v: (v.X - x) ** 2 + (v.Y - y) ** 2)
prof = fillet(near(NECK / 2, THK), R1)
prof = fillet(near(PIPE / 2, H - H3), 8)
prof = fillet(near(RF_D / 2, RF_H), 0.5)                       # stays clear of the bolt-hole chamfers
part = revolve(Plane.XZ * prof, Axis.Z)

hole = revolve(Plane.XZ * make_face(Polyline((0, RF_H - 1), (BOLT / 2 + 2, RF_H - 1), (BOLT / 2, RF_H + 1), (BOLT / 2, THK - 1), (BOLT / 2 + 2, THK + 1), (0, THK + 1), close=True)), Axis.Z)
for loc in PolarLocations(K / 2, NB, start_angle=360 / NB / 2):
    part -= loc * hole

finish(part, "weld_neck_flange", category="turned",
       notes="Wide disc plus thin conical neck: large flat faces beside a 3.2 mm wall, 8-hole bolt circle straddling the axes, "
             "tori at the hub, and 0.8 mm concentric V-grooves that need fine near-surface resolution on an otherwise smooth face.")
