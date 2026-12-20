import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build123d import *
from common import finish
from involute import gear_wire

M, Z, WIDTH = 2.5, 32, 22.0            # module, teeth, face width
BORE, HUB_D, HUB_L = 20.0, 36.0, 30.0
WEB_T, RIM_D = 9.0, 64.0               # web thickness, inner diameter of the rim
RA = M * Z / 2 + M

outline = gear_wire(M, Z, ha=M, hf=1.25 * M, r_root=0.38 * M, thin=0.08)
teeth = Pos(0, 0, -WIDTH / 2) * extrude(Face(outline), WIDTH, dir=(0, 0, 1))
# 45 deg tip chamfer on both ends of the teeth: intersect with a chamfered turned blank
blank = chamfer(Cylinder(RA + 0.5, WIDTH).edges(), 1.1)
gear = teeth & blank
# turned web recesses between rim and hub, with cast fillets in the corners
for s in (1, -1):
    d = (WIDTH - WEB_T) / 2
    ring = Cylinder(RIM_D / 2, d) - Cylinder(HUB_D / 2, d)
    ring = fillet(ring.faces().sort_by(Axis.Z)[0].edges(), 2.0)
    gear -= Pos(0, 0, WEB_T / 2 + d / 2) * ring if s > 0 else Rot(180, 0, 0) * Pos(0, 0, WEB_T / 2 + d / 2) * ring
hub = chamfer(Cylinder(HUB_D / 2, HUB_L).edges(), 1.0)
gear += hub
gear -= PolarLocations(25, 6) * Cylinder(4.5, WIDTH)
bore = Cylinder(BORE / 2, HUB_L) + Pos(BORE / 2, 0, 0) * Box(2 * 2.8, 6, HUB_L)     # DIN 6885 keyway
gear -= bore
for z in (HUB_L / 2, -HUB_L / 2):
    gear -= Pos(0, 0, z) * Rot(0 if z > 0 else 180, 0, 0) * Pos(0, 0, -0.5) * Cone(BORE / 2, BORE / 2 + 1, 1)
finish(gear, "involute_spur_gear", category="periodic",
       notes="32-fold rotational repetition of true involute flanks and tight root fillets; medial axis fans out from every tooth and gap")
