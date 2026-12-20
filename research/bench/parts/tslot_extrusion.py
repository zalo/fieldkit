"""40x40 slot-8 aluminium T-slot extrusion, cut to length."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from math import cos, sin, tan, radians, sqrt
from build123d import *
from common import finish

S, L = 40.0, 120.0
OPEN, LIP, IN_W, IN_D, FLOOR_W, DEPTH = 8.2, 4.5, 20.0, 7.5, 11.0, 12.25
h = S / 2

slot = make_face(Polyline((OPEN / 2, h + 1), (OPEN / 2, h - LIP), (IN_W / 2, h - LIP), (IN_W / 2, h - IN_D), (FLOOR_W / 2, h - DEPTH),
                          (-FLOOR_W / 2, h - DEPTH), (-IN_W / 2, h - IN_D), (-IN_W / 2, h - LIP), (-OPEN / 2, h - LIP), (-OPEN / 2, h + 1), close=True))
slot = fillet(slot.vertices().filter_by(lambda v: v.Y < h - LIP + 1e-6 and abs(v.X) > OPEN / 2 + 1e-3), 0.6)
prof = RectangleRounded(S, S, 2.0)
for k in range(4):
    prof -= Rot(0, 0, 90 * k) * slot
    prof -= Rot(0, 0, 90 * k) * Pos(15.1, 15.1) * RectangleRounded(6.2, 6.2, 1.2)      # hollow corner chambers
prof -= Circle(3.4)                                                                    # M8 core bore
# extrusion-die radii on the slot lips
lips = prof.vertices().filter_by(lambda v: (abs(abs(v.X) - OPEN / 2) < 1e-4 and abs(v.Y) > h - LIP - 1e-3) or (abs(abs(v.Y) - OPEN / 2) < 1e-4 and abs(v.X) > h - LIP - 1e-3))
prof = fillet(lips, 0.4)
part = extrude(prof, L)

finish(part, "tslot_extrusion", category="prismatic",
       notes="Pure 2.5D prism: field is exactly translation-invariant along Z away from the ends (tests Z-prediction), with a busy "
             "cross-section of re-entrant undercuts, closed-section cavities, thin 45-degree webs and 0.4-0.6 mm radii.")
