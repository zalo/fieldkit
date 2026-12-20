import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import math
from build123d import *
from common import finish

D, P, L, THREAD = 16.0, 2.0, 60.0, 38.0            # M16 x 2, length under head, thread length including relief
AF, HEAD_H, WASHER_D, WASHER_T = 24.0, 10.0, 22.5, 0.6
H = P * math.sqrt(3) / 2; R_MIN = D / 2 - 17 / 24 * H; R_ROOT = H / 6   # ISO 68 rounded root
NECK_D, NECK_W = 13.0, 5.0

# turned body: tip at z=0, head on top
z_neck = THREAD - NECK_W
prof = Polyline((0, 0), (D / 2 - 1.5, 0), (D / 2, 1.5), (D / 2, z_neck), (NECK_D / 2, z_neck + (D - NECK_D) / 2 * math.tan(math.radians(30))),
                (NECK_D / 2, THREAD), (D / 2, THREAD), (D / 2, L), (0, L), close=True)
body = revolve(Plane.XZ * make_face(prof), Axis.Z)
neck_top = [e for e in body.edges().filter_by(GeomType.CIRCLE) if abs(e.center().Z - THREAD) < 1e-6 and abs(e.radius - NECK_D / 2) < 1e-6]
body = fillet(neck_top, 0.8)

# head: hexagon with the 30 deg turned chamfer, plus washer face and under-head fillet
head = Pos(0, 0, L + WASHER_T) * extrude(RegularPolygon(AF / 2, 6, major_radius=False), HEAD_H - WASHER_T)
rc = AF / 2 / math.cos(math.pi / 6)
cone_prof = Polyline((0, L), (rc + 1, L), (rc + 1, L + HEAD_H - (rc + 1 - 0.95 * AF / 2) * math.tan(math.radians(30))),
                     (0.95 * AF / 2, L + HEAD_H), (0, L + HEAD_H), close=True)
head &= revolve(Plane.XZ * make_face(cone_prof), Axis.Z)
head += Pos(0, 0, L + WASHER_T / 2) * Cylinder(WASHER_D / 2, WASHER_T)
bolt = body + head
under = [e for e in bolt.edges().filter_by(GeomType.CIRCLE) if abs(e.center().Z - L) < 1e-6 and abs(e.radius - D / 2) < 1e-6]
bolt = fillet(under, 0.6)

# thread cutter: 60 deg groove with rounded root in an axial plane, swept along the helix (Frenet keeps it axial)
t30 = math.radians(30); rc_root = R_MIN + R_ROOT                      # centre of the root arc
tx, tz = rc_root - R_ROOT * math.sin(t30), R_ROOT * math.cos(t30)     # tangency with the flanks (cutter must stay narrower than P)
out = D / 2 + 0.12; zo = tz + (out - tx) * math.tan(t30)
z0 = -1.5 * P
sec = Wire([Edge.make_three_point_arc((tx, 0, z0 - tz), (R_MIN, 0, z0), (tx, 0, z0 + tz)), Edge.make_line((tx, 0, z0 + tz), (out, 0, z0 + zo)),
            Edge.make_line((out, 0, z0 + zo), (out, 0, z0 - zo)), Edge.make_line((out, 0, z0 - zo), (tx, 0, z0 - tz))])
turns = round((z_neck + 2.6 - z0) / P)          # one helix edge per turn: single multi-turn faces defeat the OCCT boolean
helix = Wire([Edge.make_helix(P, P, D / 2, center=(0, 0, z0 + i * P)) for i in range(turns)])
cutter = Solid.sweep(Face(sec), helix, frame=SweepFrame.FRENET)
bolt -= cutter
finish(bolt, "hex_bolt_m16_threaded", category="periodic",
       notes="single continuous ISO metric helicoid (P=2) wound 17 turns: screw symmetric field, sharp crest edges, rounded root")
