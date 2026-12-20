import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build123d import *
from common import finish

BORE, SPACING, DECK, LEN = 84.0, 94.0, 215.0, 420.0      # bore, bore pitch, crank axis to deck, block length
LINER, JACKET = 7.0, 10.0                                # siamesed liner wall, water jacket width
JZ0, JZ1 = 100.0, 201.0                                  # jacket floor and roof (14 mm closed deck)
SAD_R, BULK = 28.0, 22.0                                 # main bearing saddle radius, bulkhead thickness
CX = [SPACING * (i - 1.5) for i in range(4)]             # cylinder axes; crank axis is X through the origin
BX = [SPACING * (i - 2) for i in range(5)]               # bulkheads and head bolt planes
def xcyl(r, l, x=0, y=0, z=0): return Pos(x, y, z) * Rot(0, 90, 0) * Cylinder(r, l)
def ycyl(r, l, x=0, y=0, z=0): return Pos(x, y, z) * Rot(90, 0, 0) * Cylinder(r, l)

# outer casting: cross-section in YZ swept along the crank axis, plus end flanges
half = [(0, DECK), (76, DECK), (76, 92), (104, 52), (104, -44), (118, -44), (118, -56), (0, -56)]
sec = make_face(Polyline(*half, *[(-y, z) for y, z in half[-2:0:-1]], close=True))
sec = fillet([v for v in sec.vertices() if abs(v.Y - 92) < 1 or abs(v.Y - 52) < 1], 14)
sec = fillet([v for v in sec.vertices() if abs(v.Y + 44) < 1 and abs(abs(v.X) - 104) < 1], 5)
yz = Plane((0, 0, 0), x_dir=(0, 1, 0), z_dir=(1, 0, 0))
block = extrude(yz * sec, LEN / 2, both=True)
bell = make_face(Polyline((-128, -56), (128, -56), (128, 40), (92, 150), (-92, 150), (-128, 40), close=True))
bell = fillet(bell.vertices().group_by(Axis.Y)[1] + bell.vertices().group_by(Axis.Y)[2], 25)
block += Pos(LEN / 2 - 14, 0, 0) * extrude(yz * bell, 14, dir=(1, 0, 0))
# stiffening ribs on both skirts, engine mount bosses, oil filter pad, knock sensor bosses
for s in (1, -1):
    for x in BX[1:4]:
        block += extrude(Plane.YZ.offset(x - 4) * make_face(Polyline((s * 75, 185), (s * 86, 150), (s * 109, 60), (s * 109, -44), (s * 75, -44), close=True)), 8, dir=(1, 0, 0))
    for x in (CX[1] - 26, CX[1] + 26, CX[2] - 26, CX[2] + 26):
        block += ycyl(13, 40, x, s * 97, 20)
    block += ycyl(26, 24, CX[0], s * 72, 150)                    # core plug bosses
    block += ycyl(26, 24, CX[3] - 6, s * 72, 150)
    block += ycyl(11, 24, 0 + 22, s * 72, 178)
block += ycyl(42, 30, CX[0] + 8, 100, 14)                        # oil filter pad

# crankcase bays between bulkheads, open to the sump
bay = make_face(Polyline((-94, -57), (94, -57), (94, 46), (62, 84), (-62, 84), (-94, 46), close=True))
bay = fillet(bay.vertices().group_by(Axis.Y)[1] + bay.vertices().group_by(Axis.Y)[2], 18)
for x in CX:
    w = SPACING - BULK
    b = extrude(yz * bay, w / 2, both=True)
    b = fillet(b.edges().filter_by(Axis.Z), 6)
    block -= Pos(x, 0, 0) * b
# main bearing line: saddles stop at the crank axis, clearance below for the caps
block -= xcyl(SAD_R, LEN + 10)
block -= Pos(0, 0, -30) * Box(LEN + 10, 118, 60)
for x in BX:
    block -= xcyl(SAD_R + 1.5, 4, x)                             # bearing shell oil groove
    for s in (1, -1):
        block -= Pos(x, s * 44, 0) * Cylinder(5.1, 28, align=(Align.CENTER, Align.CENTER, Align.MIN))

# closed-deck water jacket around the siamesed liners, hollow inside the casting
z = JZ1 - JZ0
jo = Sketch() + [Pos(x, 0) * Circle(BORE / 2 + LINER + JACKET) for x in CX]
ji = Sketch() + [Pos(x, 0) * Circle(BORE / 2 + LINER) for x in CX]
jacket = Pos(0, 0, JZ0) * extrude(jo - ji, z, dir=(0, 0, 1))
block -= jacket
bores = [Pos(x, 0, 60) * Cylinder(BORE / 2, 200, align=(Align.CENTER, Align.CENTER, Align.MIN)) for x in CX]
block -= bores
block -= [Pos(x, 0, DECK - 0.8) * Cone(BORE / 2, BORE / 2 + 0.8, 0.8, align=(Align.CENTER, Align.CENTER, Align.MIN)) for x in CX]
for s in (1, -1):
    block -= [ycyl(18, 40, x, s * 76, 150) for x in (CX[0], CX[3] - 6)]                   # core plug bores into the jacket
    block -= ycyl(4.2, 26, 22, s * 78, 178)                                              # knock sensor, blind
    for x in CX:                                                                         # coolant transfer holes through the deck
        for dx, d in ((-22, 7), (0, 9), (22, 7)):
            y = ((BORE / 2 + LINER + JACKET / 2) ** 2 - dx ** 2) ** 0.5
            block -= Pos(x + dx, s * y, JZ1 - 5) * Cylinder(d / 2, 30, align=(Align.CENTER, Align.CENTER, Align.MIN))
block -= xcyl(17, 40, -LEN / 2 - 2, 0, 150)                                              # water pump inlet

# deck: M10 head bolts, dowels, oil drains, one 1.5 mm metered oil feed
for x in BX:
    for s in (1, -1):
        block -= Pos(x, s * 55, DECK - 85) * Cylinder(4.25, 90, align=(Align.CENTER, Align.CENTER, Align.MIN))
        block -= Pos(x, s * 55, DECK - 1) * Cone(4.25, 5.25, 1, align=(Align.CENTER, Align.CENTER, Align.MIN))
for x, y in ((BX[0] + 20, 69), (BX[4] - 20, -69)):
    block -= Pos(x, y, DECK - 10) * Cylinder(4, 12, align=(Align.CENTER, Align.CENTER, Align.MIN))
# oil system: main gallery, drillings to each main bearing, piston cooling jets, metered head feed
GY, GZ = 76.0, 72.0
block += xcyl(13, LEN, 0, GY, GZ)
block -= xcyl(6, LEN + 10, 0, GY, GZ)
for x in BX:
    a, b = Vector(x, 0, 0), Vector(x, GY, GZ); d = (b - a).normalized()
    block -= Plane(origin=a + d * 20, z_dir=d) * Cylinder(3, (b - a).length - 20, align=(Align.CENTER, Align.CENTER, Align.MIN))
for x in CX:
    a, b = Vector(x + 25, 40, 66), Vector(x + 25, GY, GZ); d = (b - a).normalized()
    block -= Plane(origin=a, z_dir=d) * Cylinder(1.0, (b - a).length, align=(Align.CENTER, Align.CENTER, Align.MIN))
block -= Pos(BX[2] + 9, GY - 4, GZ) * Cylinder(0.75, 160, align=(Align.CENTER, Align.CENTER, Align.MIN))

# bolt patterns: sump rail M6, front cover M6, bellhousing M10, mounts M10, filter pad
UPA = (Align.CENTER, Align.CENTER, Align.MIN)
for s in (1, -1):
    block -= [Pos(-LEN / 2 + 15 + 52 * i, s * 111, -57) * Cylinder(3.3, 14, align=UPA) for i in range(8)]
    block -= [ycyl(4.25, 20, x, s * 109.5, 20) for x in (CX[1] - 26, CX[1] + 26, CX[2] - 26, CX[2] + 26)]
    block -= [xcyl(2.5, 36, -LEN / 2, s * y, zz) for y, zz in ((68, 205), (68, 170), (68, 130), (98, 40), (98, 0), (98, -36))]
    block -= [xcyl(5.25, 60, LEN / 2, s * y, zz) for y, zz in ((84, 138), (103, 86), (119, 30), (119, -36))]
block -= ycyl(10, 20, CX[0] + 8, 109, 14)
block -= ycyl(34, 4, CX[0] + 8, 115, 14) - ycyl(30, 6, CX[0] + 8, 115, 14)
finish(block, "inline4_engine_block", category="multiscale",
       notes="420 mm casting with 84 mm bores, enclosed water jacket, oil gallery, 60+ bolt holes and 1.5 mm oil drillings: internal cavities at every scale")
