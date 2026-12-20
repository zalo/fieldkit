import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import math
from build123d import *
from common import finish
from involute import gear_wire

M, ZS, ZP = 1.0, 18, 18; ZR = ZS + 2 * ZP; NP = 3         # (ZS + ZR) / NP = 24: assembles with equal spacing
W, CD, THIN = 10.0, M * (ZS + ZP) / 2, 0.06              # face width, centre distance, tooth thinning (0.12 mm backlash)
PIN_R, ROLLER_R, N_ROLL, GAP = 2.5, 0.75, 12, 0.02       # needle bearing: pin, roller, count, radial clearance
UP = (0, 0, 1)
ext = lambda z, phase: Face(gear_wire(M, z, ha=M, hf=1.25 * M, r_root=0.3 * M, thin=THIN, phase=phase))

# sun gear on its input shaft, with a hex drive socket
sun = extrude(ext(ZS, 0), W, dir=UP)
sun += Pos(0, 0, W) * Cylinder(6.5, 3, align=(Align.CENTER, Align.CENTER, Align.MIN))
sun += Pos(0, 0, W + 3) * chamfer(Cylinder(5, 14, align=(Align.CENTER, Align.CENTER, Align.MIN)).edges().sort_by(Axis.Z)[-1], 0.6)
sun -= Pos(0, 0, W + 17) * extrude(RegularPolygon(2.5, 6, major_radius=False), 8, dir=(0, 0, -1))
sun -= Pos(0, 0, -0.01) * Cylinder(2, 12, align=(Align.CENTER, Align.CENTER, Align.MIN))

# ring gear: external-gear shaped space cutter (addendum and dedendum swapped, rounded ring roots and tips)
space = Face(gear_wire(M, ZR, ha=1.25 * M, hf=M, r_root=0.12, r_tip=0.25, thin=-THIN, phase=180 / ZR))
ring_sk = Circle(34) - PolarLocations(31.4, 6) * Circle(1.6)
ring = extrude(ring_sk, W, dir=UP)
ring = chamfer([e for e in ring.edges().filter_by(GeomType.CIRCLE) if abs(e.radius - 34) < 1e-6], 0.5)
ring -= Pos(0, 0, -1) * extrude(space, W + 2, dir=UP)

solids = [sun.solid(), ring.solid()]
# carrier: three-armed plate, output shaft and pins carrying C-clip grooves
Z_C = -0.8                                                 # carrier face; 0.4 mm thrust washers rest on it
carrier = Pos(0, 0, Z_C) * extrude(Circle(24.5), 4, dir=(0, 0, -1))
carrier -= Pos(0, 0, Z_C) * PolarLocations(17, 3, start_angle=60) * Cylinder(5, 20)
carrier = fillet([e for e in carrier.edges().filter_by(GeomType.CIRCLE) if abs(e.radius - 24.5) < 1e-6], 0.6)
carrier += Pos(0, 0, Z_C - 4) * Cylinder(8, 12, align=(Align.CENTER, Align.CENTER, Align.MAX))
carrier -= Pos(0, 0, Z_C) * Cylinder(4, 60)
bore_r = PIN_R + 2 * ROLLER_R + 2 * GAP
for i in range(NP):
    at = Rot(0, 0, 360 / NP * i) * Pos(CD, 0, 0)
    pin_top = W + 2.2
    pin = Pos(0, 0, Z_C - 1) * Cylinder(PIN_R, pin_top - Z_C + 1, align=(Align.CENTER, Align.CENTER, Align.MIN))
    pin = chamfer(pin.edges().sort_by(Axis.Z)[-1], 0.3)
    pin -= Pos(0, 0, W + 1.0) * (Cylinder(4, 0.5) - Cylinder(2.0, 0.5))
    carrier += at * pin
    # planet: a gap must face both the sun tooth and the ring tooth on the line of centres
    planet = extrude(ext(ZP, 180 / ZP) - Circle(bore_r), W, dir=UP)
    solids.append((at * planet).solid())
    for k in range(N_ROLL):
        roller = Rot(0, 0, 360 / N_ROLL * k) * Pos(PIN_R + GAP + ROLLER_R, 0, 0.3) * Cylinder(ROLLER_R, W - 0.6, align=(Align.CENTER, Align.CENTER, Align.MIN))
        solids.append((at * roller).solid())
    washer = Pos(0, 0, Z_C) * extrude(Circle(6) - Circle(PIN_R + 0.1), 0.4, dir=UP)
    solids.append((at * washer).solid())
    clip = extrude(Circle(3.9) - Circle(2.05) - Pos(3, 0) * Rectangle(6, 3.0), 0.4, dir=UP)
    solids.append((at * Pos(0, 0, W + 0.8) * clip).solid())
solids.append(carrier.solid())

# interference check between every pair whose boxes meet
for i, a in enumerate(solids):
    for b in solids[i + 1:]:
        A, B = a.bounding_box(), b.bounding_box()
        if all(getattr(A.min, c) < getattr(B.max, c) and getattr(B.min, c) < getattr(A.max, c) for c in "XYZ"):
            v = a.intersect(b); v = sum(s.volume for s in v.solids()) if v else 0
            assert v < 1e-6, f"solids overlap by {v}"
finish(Compound(children=solids), "planetary_gear_set", category="multiscale",
       notes=f"{len(solids)}-solid assembly: 0.02 mm needle roller clearance and 0.1 mm tooth backlash inside a 68 mm gear set; many near-contact gaps")
