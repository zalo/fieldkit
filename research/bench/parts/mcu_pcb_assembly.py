import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import math
from build123d import *
from common import finish

BW, BH, BT = 64.0, 42.0, 1.6                         # board; top copper surface is z = 0
UP, BOT = (0, 0, 1), (Align.CENTER, Align.CENTER, Align.MIN)
solids = []
def put(shape, x=0, y=0, rot=0): solids.extend((Pos(x, y, 0) * Rot(0, 0, rot) * shape).solids())


def gull_lead(x0, z_out, reach, foot, t, w):
    """Formed gull-wing lead in XZ, leaving the package at x0 and height z_out, foot flat on z = 0."""
    x3 = x0 + reach; x2 = x3 - foot; x1 = x0 + 0.25 * (reach - foot) + t
    mid = FilletPolyline((x0 - 0.15, z_out), (x1, z_out), (x2, t / 2), (x3, t / 2), radius=t)
    return extrude(Plane.XZ * trace(mid, t), w / 2, both=True)


def moulded_body(lx, ly, h, z0, parting):
    """Package body with drafted upper and lower halves, meeting at the lead plane, and a pin-1 dimple."""
    lo = extrude(Pos(0, 0, parting) * Rectangle(lx, ly), parting - z0, dir=(0, 0, -1), taper=7)
    hi = extrude(Pos(0, 0, parting) * Rectangle(lx, ly), z0 + h - parting, dir=UP, taper=7)
    return lo + hi - Pos(-lx / 2 + 1.0, -ly / 2 + 1.0, z0 + h) * Cylinder(0.3, 0.2)


# board: rounded outline, mounting holes, header holes, 0.3 mm vias
hdr = [(-22.86 / 2 + 2.54 * i, -17.0 + 2.54 * j) for i in range(10) for j in range(2)]
vias = [(-6.6 + 1.2 * i, y) for i in range(12) for y in (-6.3, 6.3)] + [(27.5, -8 + 1.0 * i) for i in range(16)]
sk = RectangleRounded(BW, BH, 3)
sk -= [Pos(x * (BW / 2 - 3.5), y * (BH / 2 - 3.5)) * Circle(1.6) for x in (-1, 1) for y in (-1, 1)]
sk -= [Pos(*p) * Circle(0.5) for p in hdr] + [Pos(*p) * Circle(0.15) for p in vias]
board = extrude(sk, BT, dir=(0, 0, -1))
# 35 um raised copper: meander antenna and a differential pair from the USB connector
def track(pts, w): return extrude(trace(Polyline(*pts), w), 0.035, dir=UP)
m = [(24.0, 16.0)]
for i in range(6):
    x = 22.5 - 1.5 * i
    m += [(24.0 - 1.5 * i, 19.5 if i % 2 == 0 else 16.0), (x, 19.5 if i % 2 == 0 else 16.0)]
m += [(15.0, 12.5)]
put(track(m, 0.5))
for s in (1, -1):
    put(track([(-24.2, 0.3 * s), (-14, 0.3 * s), (-12, 0.3 * s + 1.5), (-6.2, 0.3 * s + 1.5)], 0.2))

# LQFP-48: 7 x 7 body, 0.5 mm pitch, 0.22 x 0.15 mm leads, 0.1 mm stand-off
qfp = moulded_body(7, 7, 1.4, 0.1, 0.8)
lead = gull_lead(3.5, 0.8, 1.0, 0.55, 0.15, 0.22)
qfp += [Rot(0, 0, 90 * q) * Pos(0, -2.75 + 0.5 * i, 0) * lead for q in range(4) for i in range(12)]
put(qfp)
# SOIC-8 flash
soic = moulded_body(3.9, 4.9, 1.45, 0.15, 0.85)
lead = gull_lead(1.95, 0.85, 1.05, 0.6, 0.2, 0.42)
soic += [Rot(0, 0, 180 * q) * Pos(0, -1.905 + 1.27 * i, 0) * lead for q in range(2) for i in range(4)]
put(soic, 14, -3)
# 2 x 10 pin header: housing with chamfered cells, 0.64 mm square pins with pyramidal points
cell = extrude(chamfer(Rectangle(2.54, 5.08).vertices(), 0.4), 2.5, dir=UP)
house = Part() + [Pos(-22.86 / 2 + 2.54 * i, 0, 0) * cell for i in range(10)]
pin = Pos(0, 0, -3.0) * extrude(Rectangle(0.64, 0.64), 11.0, dir=UP)
pin = chamfer(pin.faces().sort_by(Axis.Z)[-1].edges() + pin.faces().sort_by(Axis.Z)[0].edges(), 0.5, 0.18)
pins = [Pos(x, y + 17.0 - 1.27, 0) * pin for x, y in hdr]
put(house + pins, 0, -17.0 + 1.27)
# 0402 chips: ceramic body with slightly proud wrap-around terminations
chip = Pos(0, 0, 0.02) * Box(0.6, 0.46, 0.31, align=BOT) + [Pos(s * 0.375, 0, 0) * Box(0.25, 0.5, 0.35, align=BOT) for s in (1, -1)]
for i in range(6):
    put(chip, -5 + 2 * i, 8.2, 90); put(chip, -5 + 2 * i, -8.2, 90)
for i in range(4): put(chip, 8.2, -3 + 2 * i, 0)
# aluminium electrolytics: base with two chamfered corners, can with a rolled groove and filleted top
base = Rectangle(6.6, 6.6); base = extrude(chamfer(base.vertices().sort_by(Axis.X)[-2:], 1.4), 0.9, dir=UP)
prof = Polyline((0, 0.9), (3.0, 0.9), (3.0, 1.6), (2.7, 1.9), (2.7, 2.2), (3.0, 2.5), (3.0, 7.7), (0, 7.7), close=True)
can = revolve(Plane.XZ * make_face(prof), Axis.Z); can = fillet(can.faces().sort_by(Axis.Z)[-1].edges(), 0.5)
put(base + can, -14, 11.5); put(base + can, -22, 11.5)
# USB-C receptacle: 0.3 mm sheet shell, tongue, back block
mouth = Plane((0, 0, 1.6), x_dir=(0, 1, 0), z_dir=(1, 0, 0))
shell_o = mouth * RectangleRounded(8.94, 3.2, 1.3)
shell_i = mouth * RectangleRounded(8.34, 2.6, 1.0)
usb = extrude(shell_o, 7.3, dir=(1, 0, 0)) - extrude(shell_i, 6.0, dir=(1, 0, 0))
usb += Pos(3.4, 0, 1.6) * Box(5.3, 6.7, 0.7)
put(usb, -33.2, 0)
# crystal can, tactile switch, LED with a dome lens
xt = Box(5.0, 3.2, 1.0, align=BOT); xt = fillet(xt.edges().filter_by(Axis.Z), 0.5); xt = fillet(xt.faces().sort_by(Axis.Z)[-1].edges(), 0.15)
put(xt, -12, -5.5)
sw = Box(6, 6, 3.5, align=BOT) + Pos(0, 0, 3.5) * chamfer(Cylinder(1.75, 1.5, align=BOT).edges().sort_by(Axis.Z)[-1], 0.2)
put(sw, 21.5, 6)
led = Box(1.6, 0.8, 0.3, align=BOT) + (Pos(0, 0, 0.3) * Sphere(0.38) & Pos(0, 0, 0.3) * Box(1, 1, 1, align=BOT))
for i in range(3): put(led, 21.5, -10 + 1.8 * i)
solids.insert(0, board.solid())

for i, a in enumerate(solids):
    A = a.bounding_box()
    for b in solids[i + 1:]:
        B = b.bounding_box()
        if all(getattr(A.min, c) < getattr(B.max, c) - 1e-6 and getattr(B.min, c) < getattr(A.max, c) - 1e-6 for c in "XYZ"):
            v = a.intersect(b); v = sum(s.volume for s in v.solids()) if v else 0
            assert v < 1e-6, f"solids {i} and {b.bounding_box()} overlap by {v}"
finish(Compound(children=solids), "mcu_pcb_assembly", category="multiscale",
       notes=f"{len(solids)}-solid board: 35 um copper, 0.15 mm gull-wing leads at 0.5 mm pitch, 0.1 mm stand-off gaps and 0.3 mm vias across 64 mm")
