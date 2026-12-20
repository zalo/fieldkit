import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import math
from build123d import *
from common import finish
from involute import gear_wire

MN, Z, HELIX, HALF = 3.0, 20, 28.0, 16.0          # normal module, teeth, helix angle, half face width
MT = MN / math.cos(math.radians(HELIX)); RP = MT * Z / 2
AT = math.degrees(math.atan(math.tan(math.radians(20)) / math.cos(math.radians(HELIX))))
TWIST = math.degrees(HALF * math.tan(math.radians(HELIX)) / RP)

face = Face(gear_wire(MT, Z, ha=MN, hf=1.25 * MN, r_root=0.3 * MN, alpha=AT, thin=0.1))
upper = Solid.extrude_linear_with_rotation(face, (0, 0, 0), (0, 0, HALF), TWIST)
lower = upper.mirror(Plane.XY)
gear = upper.fuse(lower)
gear = Part() + gear & chamfer(Cylinder(RP + MN + 0.5, 2 * HALF).edges(), 1.4)
gear += chamfer(Cylinder(17, 2 * HALF + 12).edges(), 1.0)
gear -= Cylinder(11, 100)
gear -= Pos(11, 0, 0) * Box(2 * 3.3, 6, 100)
finish(gear, "herringbone_gear", category="periodic",
       notes="double helicoidal involute flanks meeting in a sharp V at mid width: periodic but never axis aligned, crease follows the apex")
