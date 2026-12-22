"""Makes the designs shown in the web viewer:   PYTHONPATH=python python examples/web_samples.py web/public/designs [names]"""
import math, sys
import numpy as np
from pathlib import Path
import fieldkit as fk

ROOT = Path(__file__).resolve().parents[1]; out = Path(sys.argv[1] if len(sys.argv) > 1 else "designs"); only = sys.argv[2:]; out.mkdir(parents=True, exist_ok=True); sys.path.insert(0, str(ROOT / "examples"))


SOLID, FOLLOWS, STRAIGHT, GREY, WARM, DARK = (.3, .35, .41), (.95, .45, .1), (.25, .55, .85), (.42, .50, .58), (.90, .40, .14), (.16, .24, .34)


def bracket():
    """An imported STEP part, hollowed, with a gyroid core that gets denser towards the mounting faces."""
    part = fk.step(ROOT / "examples/step/machined_bracket.step"); skin = fk.param("skin", 2., min=.8, max=5, unit="mm"); cell = fk.param("cell", 11., min=6, max=20, unit="mm"); wall = fk.param("wall", 1., min=.5, max=2.5, unit="mm")
    core = fk.gyroid(cell, fk.ramp(fk.z, 0, 25, wall * 2, wall)) & part; return (part.shell(skin).union(core, round=.6) & part).named("Lightweight bracket")   # the fillet would also bulge outwards where core and skin end at the same surface


def _foot():
    """A left foot from above, its inner side at +x: the block with its outline, the pressure in kPa, the height of the top of an insole, and the distance to the edge"""
    import build123d as bd
    import numpy as np
    x, y, z = fk.pos; outline = [(0, 1), (17, 6), (27, 20), (30.5, 42), (29, 70), (25.5, 100), (27, 128), (34, 156), (41, 183), (43, 208), (38.5, 232), (28, 247), (14, 253), (0, 249), (-15, 238), (-29, 219), (-39.5, 195), (-43.5, 168), (-42.5, 138), (-38, 104), (-34, 72), (-31.5, 42), (-27, 19), (-16, 5)]   # a left foot from above, its inner side at +x
    block = fk.cad(bd.Solid.extrude(bd.Face(bd.Wire([bd.Edge.make_spline([bd.Vector(*p) for p in outline], periodic=True)])), bd.Vector(0, 0, 40)), name="outline").move(0, 0, -10)
    # the mat: a sensor every 5 mm. Peaks of a standing foot: (x, y, width, length, kPa)
    peaks = [(0, 30, 15, 20, 210), (23, 184, 10, 13, 150), (7, 191, 9, 13, 190), (-9, 187, 9, 13, 165), (-25, 174, 10, 14, 115), (-28, 112, 9, 36, 55), (24, 229, 9, 11, 170), (5, 236, 7, 8, 70), (-9, 229, 7, 8, 55)]; g = np.stack(np.meshgrid(np.arange(-45, 46, 5.), np.arange(0, 256, 5.), [0.], indexing="ij"), -1).reshape(-1, 3); g = g[block(g) < 4]
    kPa = sum(p * np.exp(-((g[:, 0] - a) / w) ** 2 - ((g[:, 1] - b) / l) ** 2) for a, b, w, l, p in peaks) + 12; kPa *= np.random.default_rng(1).normal(1, .04, len(g)); pressure = fk.field_from_points(g, kPa, "average", near=6, smooth=5, name="pressure")
    edge = -block.field; top = 6 + 8 * fk.ramp(edge, 1, 15, 1, 0, smooth=True) * fk.ramp(y, 50, 95, 1, 0, smooth=True) + 10 * fk.exp(-((y - 98) / 34) ** 2) * fk.ramp(x, -8, 27, smooth=True)
    return block, pressure, top, edge


def insole():
    """An insole that gives way where the pressure of the foot peaks and stays firm in the arch. The pressure comes as readings at about 700 points, the way a pressure mat exports them, and sets the thickness of the gyroid walls. Orange is soft, grey is firm; the sliders are the walls in both. The readings here are made up to look like those of a standing foot: put in your own with fk.field_from_points("mat.csv", "kPa"). For flexible filament, with a thin cover on top. A demonstration, not a medical device."""
    block, pressure, top, edge = _foot(); z = fk.pos[2]; sole = block & fk.Body(z - top).normalized() & ~fk.plane("z", 0)   # a cup for the heel, a support for the arch
    firm, soft = fk.param("firm", 1.2, min=.8, max=2, unit="mm"), fk.param("soft", .5, min=.45, max=.8, unit="mm"); need = fk.ramp(pressure, 25, 150, smooth=True); rim = sole & fk.Body(edge - 1.2)
    return ((fk.gyroid(8, firm + (soft - firm) * need) & sole) | rim).connected(.4).color(fk.lift(GREY) + (fk.lift(WARM) - fk.lift(GREY)) * need).attribute("pressure", pressure).named("Insole sized by foot pressure")


def pads():
    """An insole of separate hexagonal pads on a thin skin with holes. Every pad sinks and tilts on its own, and pulls a little on its neighbours through the skin. Inside a pad stand six ribs, thinner where the foot presses hard (orange), thicker in the arch and at the edge (grey); the sliders are their thickness in both. The top follows the foot: a cup for the heel, a support for the arch. Prints flat on the plate in flexible filament; three small ledges of up to 1 mm are all that hangs over. The readings of the foot are made up. Calculated from its shape only: nobody has printed or worn it, and it is not a medical device."""
    block, pressure, top, edge = _foot(); x, y, z = fk.pos; A, gap, skin, lid = 9.5, .9, 1., 1.2; b = A * 3 ** .5   # width of a pad with its gap, the gap, the skin below and the lid on top
    one, two = (fk.round_(x / A) * A, fk.round_(y / b) * b), ((fk.floor(x / A) + .5) * A, (fk.floor(y / b) + .5) * b); near = (x - one[0]) ** 2 + (y - one[1]) ** 2 < (x - two[0]) ** 2 + (y - two[1]) ** 2; cx, cy = (fk.where(near, p, q) for p, q in zip(one, two)); u, v = x - cx, y - cy   # the middle of the nearest pad
    side = fk.maximum(abs(u), abs(u) * .5 + abs(v) * 3 ** .5 / 2) - A / 2; whole = fk.at(block.field, (cx, cy, 5.)) + A * .62; need = fk.ramp(fk.at(pressure, (cx, cy, 0.)), 25, 150, smooth=True)   # whole: below 0 where the pad fits into the outline
    firm, soft = fk.param("firm", 1.1, min=.8, max=1.6, unit="mm"), fk.param("soft", .6, min=.45, max=1., unit="mm"); rib = firm + (soft - firm) * need; roof = fk.Body(z - top).normalized().field
    webs = fk.minimum(abs(v), fk.minimum(abs(v * .5 + u * 3 ** .5 / 2), abs(v * .5 - u * 3 ** .5 / 2))) - rib / 2; hole = None
    for k in range(6): c, s = math.cos((k + .5) * math.pi / 3), math.sin((k + .5) * math.pi / 3); h = fk.sqrt((u - 2.5 * c) ** 2 + (v - 2.5 * s) ** 2) - .5; hole = h if hole is None else fk.minimum(hole, h)
    rooms = fk.maximum(fk.maximum(fk.maximum(side + gap / 2 + rib, -webs), fk.minimum(hole, roof + lid)), skin - z); pad = fk.maximum(fk.maximum(side + gap / 2, whole), fk.maximum(roof, (side + gap / 2 + roof + .9) * .7)); pad = fk.maximum(pad, -rooms)
    cell = lambda t: abs(t / 3.4 - fk.floor(t / 3.4) - .5) * 3.4 - 1.25; rim = fk.maximum(fk.maximum(fk.maximum(-edge, roof), -whole), -fk.maximum(fk.maximum(cell(x), cell(y)), fk.maximum(1.3 - edge, skin - z)))
    vents = fk.maximum(fk.maximum(abs(side) - .5, A * .525 - fk.sqrt(u * u + v * v)), whole); base = fk.maximum(fk.maximum(-edge, z - skin), -vents); lo, hi = block.extent(); lo[2], hi[2] = 0, 26
    return (fk.Body(fk.minimum(fk.minimum(pad, rim), base), lo.tolist(), hi.tolist()) & block & ~fk.plane("z", 0)).color(fk.lift(GREY) + (fk.lift(WARM) - fk.lift(GREY)) * fk.where(whole < 0, need, 0.)).attribute("pressure", pressure).named("Insole of hexagonal pads")


def shoe():
    """A shoe in one piece, all struts. A net of four-sided cells shrinks onto the outside of the shoe, so its rows run around heel and toes without meeting in a point, and the edge of the opening is smooth. The slider makes all struts thicker or thinner. The upper is a double net, the sole has up to three layers of cells that give way, with thinner struts under the heel and the ball of the foot. For elastic resin or powder: it does not print in filament. The foot is drawn with a few curves; put in a scan with fk.mesh("last.stl"). A study of the form: cushioning, wear and grip are not calculated, and nobody has printed or worn it. Adidas and others hold patents on lattice midsoles."""
    import shoe; return shoe.shoe()


def hand(parts=False):
    """A soft robotic hand whose density is set by zones, after Miske, Emery and Lipton, Viscous Thread Printing (RoboSoft 2025). One lattice of soft filament (TPU 85A): 20 % full in the joints (orange), 42 % in the bones, 50 % along the back, which keeps the fingers from twisting. A line through the front of each finger closes it. The slider is the pull on each line in N. fk.study computed how far every joint turns for small pulls; the picture carries that on in proportion, so strongly bent fingers are estimates. Print it open, lying on its back. Not printed yet."""
    import math
    import numpy as np
    x, y, z = fk.pos; cell, T, strip = 8., 18., 2.4; most = lambda *v: v[0] if len(v) == 1 else fk.maximum(v[0], most(*v[1:])); full = dict(joint=.2, back=.5, bone=.42); pull = fk.param("pull", 0, min=0, max=12, unit="N"); M = {k: fk.effective(fk.gyroid(cell, density=v), cell, "TPU 85A", n=16).material(k) for k, v in full.items()}
    back = fk.Body(T / 2 - strip - y); foam = lambda soft: fk.gyroid(cell, density=fk.zones([(soft, full["joint"]), (back, full["back"])], other=full["bone"])).color(fk.zones([(soft, WARM), (back, DARK)], other=GREY))
    # width, joints (height, half height at the front, depth of the crease), length, root, turn to the side
    F = dict(index=(18, [(8, 9, 8), (36, 8, 6.5), (58, 7, 4.5)], 77, (-30, 0, 88), -6), middle=(18.5, [(8, 9, 8), (40, 8, 6.5), (64, 7, 4.5)], 84, (-10, 0, 92), -1.5), ring=(18, [(8, 9, 8), (37, 8, 6.5), (59, 7, 4.5)], 78, (10, 0, 89), 3), little=(16, [(7, 8, 8), (29, 7, 6.5), (46, 6, 4.5)], 62, (28.5, 0, 81), 8), thumb=(20, [(10, 9, 7.5), (38, 8, 5.5)], 62, (-33, 0, 36), -48))
    def finger(w, joints, L):   # upright, with its front at -y
        W, t = w / 2 * (1 - .13 * z / L), T * (1 - .3 * z / L); q = abs(x) - W + 3.5, abs(y - (T - t + 3.5) / 2) - t / 2 + 1.75, z - L + 3.5; p = [fk.maximum(a, 0) for a in q]; b = fk.Body(fk.sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) + fk.minimum(most(*q), 0) - 3.5, (-w / 2 - 2, -T / 2 - 1, -14), (w / 2 + 2, T / 2 + 4, L)) & ~fk.plane("z", -14) & fk.plane("y", T / 2); soft = None
        for at, h, deep in joints: f = -T / 2 + T * .3 * at / L; b = b.subtract(fk.Body((abs(z - at) - .5) * .8 + (y - f - deep) * .6), round=.8); a = fk.Body(most((abs(z - at) - h + (y - f) * .22) * .97, y - T / 2 + strip)); soft = a if soft is None else soft | a
        return b, soft
    def straight(q, at, h, turn):   # where a point was before the joint bent, by `turn` along an arc of the length 2 h in the back
        y0, a = T / 2 - strip / 2, fk.maximum(turn, 1e-3); R = 2 * h / a; u, v = q.y - y0 + R, q.z - at + h; f = fk.atan2(v, u); f = fk.where(f < -math.pi / 2, f + 2 * math.pi, f); r = fk.sqrt(u * u + v * v); c, s = fk.cos(a), fk.sin(a); bent = (f > 0) & (f < a)
        g = fk.where(f < 0, q, fk.where(f < a, fk.vector(q.x, r - R + y0, at - h + f * R), fk.vector(q.x, u * c + v * s - R + y0, at + h + v * c - u * s))); on = turn > 1e-3; return fk.where(on, g, q), fk.where(on & bent, fk.clip(r / R, .3, 1), 1.)
    said, bodies, softs = {}, [], []; line = lambda *p: sum(fk.capsule(a, b, .9) for a, b in zip(p, p[1:]))
    for i, (name, (w, joints, L, at, side)) in enumerate(F.items()):
        b, soft = finger(w, joints, L); r = fk.study(b, [(soft, M["joint"]), (back, M["back"]), (b, M["bone"])]).fix("-z").load(fk.box(12, 8, 8).move(0, -T / 2 + T * .3 + 2, L), force=(0, 0, -1.)).solve(h=1.2, check=False)
        cuts = [-6., *[(a[0] + b[0]) / 2 for a, b in zip(joints, joints[1:])], L - 8]; u = np.asarray(r.at(np.array([(0, T / 2 - 1.2, c + e) for c in cuts for e in (-2, 2)], float))["displacement"])[:, 1]; turn = np.diff(-(u[1::2] - u[::2]) / 4); said[name] = np.degrees(turn).round(1).tolist()
        put = lambda b: b.rotate(side, "y").move(*at); a = math.radians(side); c, s = math.cos(a), math.sin(a); d = fk.pos - at; q, k = fk.vector(d.x * c - d.z * s, d.y, d.x * s + d.z * c), 1.
        for (h0, h, _), t in zip(joints, turn): q, m = straight(q, h0, h, pull * float(t)); k = k * m
        g = (foam(put(soft)) & put(b)) - put(fk.capsule((0, -T / 2 + 6.6, -14), (0, -T / 2 + T * .3 + 4, L + 2), .8))
        g = g.connected(.4); room = put(fk.box(w + 2, L + 24, L + 18).move(0, (T - L - 22) / 2, (L - 12) / 2))   # tells early that a finger is not here, which saves most of the work
        bodies.append(g.at(fk.vector(q.x * c + q.z * s, q.y, q.z * c - q.x * s) + at, scale=k) & room)
    # the palm: outline seen from the front, a ball of the thumb, and a soft fold that lets the thumb close over it
    palm = fk.polygon([(-23, -9), (23, -9), (28, 20), (32.5, 60), (33, 76), (20, 83), (10, 86.5), (-10, 89.5), (-24, 87), (-34, 84), (-35, 58), (-41, 47), (-36, 30), (-28, 14)]).extrude(T - 3.5).offset(3.5).rotate(90, "x").move(0, 1.75, 0).union(fk.ellipsoid(13, 7, 23).rotate(-24, "y").move(-20, -6, 30), smooth=8) & fk.plane("y", T / 2)
    fold = (fk.slab("x", -4.5, 4.5).rotate(-36, "y").move(-13, 0, 29) & fk.plane("y", T / 2 - strip)) & ~fk.plane("z", 2); wrist = palm & fk.plane("z", 1); lines = []
    for i, (name, (w, joints, L, at, side)) in enumerate(F.items()):
        a = math.radians(side); start = np.array(at) + [-14 * math.sin(a), -T / 2 + 6.6, -14 * math.cos(a)]; mid = start + [-16 * math.sin(a), 0, -16 * math.cos(a)]; end = np.array([(-7, -1, 5, 11, -14)[i], -1., 4.]); lines.append(line(start, mid, end, end - [0, 0, 20]))
    b = (foam(fold) & palm).connected(.4) | wrist.color(DARK)   # the palm comes first: near it, the viewer can skip the fingers
    for c in bodies: b = b | c
    bolts = sum(fk.cylinder(1.7, 60).rotate(90, "x").move(i, 0, -5.5) for i in (-19, 19)); b = (b & fk.box(260, 180, 420)) - sum(lines[1:], lines[0]) - bolts; return (b.named("Soft robotic hand"), said) if parts else b.named("Soft robotic hand")


def drone(h=2.2, volume=.335, angle=40, member=5, parts=False):
    """The frame of a quadcopter for 5 inch propellers, 220 mm from motor to motor, found by the solver. Given are the mounts for motors, electronics (M3, 30.5 mm) and a battery on top, the room that propellers and motors need, and five loads: full thrust of 15 N per motor, two motors alone in two ways, and a knock of 80 N against one motor from the front and from below. In flight nothing holds a frame, so the inertia of motors, battery and electronics balances every load. The third of the space that carries all this best is left, 97 g in solid nylon; the slider brings the rest back. Colour: the highest stress of the five loads, at most 11 MPa where the nylon is listed with 45, but less across the layers of a print. It prints lying flat, and only small overhangs of up to 2 mm remain. Vibration was not computed, and nobody has printed or flown it yet."""
    import math
    import numpy as np
    c, top = 110 / 2 ** .5, 30; tube = lambda r, lo, hi: fk.cylinder(r, hi - lo).move(0, 0, (lo + hi) / 2); four = lambda b, x=c, y=c: b.move(x, y, 0).mirror("x", both=True).mirror("y", both=True); beside = lambda t: (tube(40, -1, 60) - tube(16, -2, 61)) & ~fk.plane((1, 1, 0), t)   # around a motor mount, except towards the middle
    arms = fk.capsule((0, 0, 0), (c, c, 0), 21.4, 19.4).mirror("x", both=True).mirror("y", both=True); hull = arms.union(fk.cylinder(41.4, 80), smooth=24).intersect(fk.plane("z", top + .4), round=4); props = four(tube(66, 22, 60)); mounts, feet, pads = four(tube(16, 0, 5)), four(tube(5, 0, 5), 15.25, 15.25), four(tube(5, top - 4, top + .4), 26, 13); screw = tube(1.65, -1, 40); space = (hull & ~fk.plane("z", 0)).named("block")
    empty = [four(sum(screw.move(8 * math.cos(a), 8 * math.sin(a), 0) for a in np.arange(4) * math.pi / 2) | tube(3.5, -1, 40) | tube(16.5, 5, 60) | (tube(30, 5, 60) & ~fk.plane((1, 1, 0), -12)) | beside(-8)), props, four(screw, 15.25, 15.25), fk.box(40, 40, 60).move(0, 0, 35)]; gone = sum(empty[1:], empty[0])
    t = fk.topology(space, "Nylon PA12", keep=[mounts, feet, pads], avoid=empty)
    # In flight nothing holds the frame: the inertia of motors, battery and electronics balances every load. The spring only stands for the soft strap of the battery
    at = [(c, c, 5), (-c, c, 5), (-c, -c, 5), (c, -c, 5), (0, 0, top), (0, 0, 5)]; mass = np.array([38, 38, 38, 38, 220, 80]) / 1e3; J = np.array([np.c_[np.eye(3), np.cross(np.eye(3), p).T] for p in at])
    spots = [tube(11, 4.9, 5.1).move(x, y, 0) for x, y, _ in at[:4]] + [four(tube(5.1, top - .3, top + .5), 26, 13), four(tube(5.1, 4.9, 5.1), 15.25, 15.25)]; t.spring(spots[4], 200)
    def case(*pushes):
        F = np.zeros((6, 3)); F[:len(pushes)] = pushes; F -= mass[:, None] * (J @ np.linalg.solve(np.einsum("nia,n,nib", J, mass, J), np.einsum("nia,ni", J, F))); t.case()
        for s, f in zip(spots, F): t.load(s, force=tuple(f))
    up = lambda *f: [(0, 0, v) for v in f]; case(*up(15, 15, 15, 15)); [t.load(s, moment=(0, 0, m)) for s, m in zip(spots, (200, -200, 200, -200))]; case(*up(15, 0, 15, 0)); case(*up(15, 0, 0, 15)); case((-80, 0, 0)); case((0, 0, 80))
    r = t.solve(volume=volume, h=h, symmetry="xy", printed="+z", angle=angle, member=member); r.body = r.body.intersect((hull - props).offset(-.4), round=1.5) - four(beside(-11)); rs = r.check(h=1.5, check=False); print(r, *rs, sep="\n"); stress = rs[0].stress
    for q in rs[1:]: stress = fk.maximum(stress, q.stress)
    high = max(q.p99 for q in rs); block = space - gone; rest = block & fk.plane("x", -98 + 1.96 * fk.param("block", 0, min=0, max=100, unit="%")); b = (r.body | rest).color(fk.where(r.body.field < .05, fk.stress_colour(stress / high), GREY)).named("Quadcopter frame shaped by its loads"); return (b, t, r, rs) if parts else b


def bike():
    """The frame of a road bicycle, found by the solver from a solid block of 90 x 65 x 16 cm. Given were the mounts for fork, cranks, seat post and rear axle, the room that wheels, cranks, chain, legs and rider need, and four loads: a rider standing on one pedal with 1100 N, 1200 N on the saddle, 600 N from the front against the front wheel, and a sideways push at that wheel. The slider brings the block back. The members are hollow with walls from 1.3 mm; cut the frame open to see them. It weighs 2.1 kg in printed aluminium. Colour: the highest stress of the four loads, red at 100 MPa and more. In a few corners it reaches about 170 on the finest cells; the metal is listed with 230. Under all four loads it bends less than a frame of round tubes of nearly the same weight (2.0 kg, 58 mm down tube): by 17 % when a rider stands on the pedal, by 37 % when pushed sideways. Calculated only: no fatigue, no joints, no brake mounts or cable guides. Not built and not tested. Do not ride it. Wheels, fork, cranks, saddle and handlebars are only there to show how the frame is used; the button hides them."""
    return fk.load(ROOT / "examples/assets/bike.3mf").bodies[0]   # examples/bike.py made it; that takes a graphics card and some minutes


def saddle():
    """The padding of a bicycle saddle: one lattice of soft struts whose cells follow the curved top. The rows run from tail to nose, bend outwards around the opening and close up where the saddle gets narrow. Downwards the cells fill the space to the base, 19 mm at the back and 5 mm at the edge. Readings of a pressure mat at about 340 points set the thickness of the struts: thin where the sit bones press (orange), thick elsewhere (grey). The sliders are the radii of both. With 400 N on it, the padding sinks 2.8 mm under the sit bones and 0.6 mm at the front; with firm struts everywhere it would be 1.2 mm under the sit bones. The highest stress, 4.0 MPa, is as much as the material is listed with, so there is no reserve. The readings are made up, with peaks of about 60 kPa as others have measured; put in your own with fk.field_from_points("mat.csv", "kPa"). 62 g in TPU 85A, for powder or resin printers. Base and rails are only shown with it. Calculated for small movements; nobody has printed it or sat on it yet."""
    import saddle as s
    return s.padding()


def wing():
    """A piece of a model plane's wing, 150 mm long: a skin of a single line (0.45 mm), and under it a grid of triangular ribs (orange) that follows the profile around its nose. Blue: sleeves for a carbon tube as spar and for a thin rod against twisting. It prints standing on its root without supports, because the ribs climb inwards by as much as they stick out. Where a thumb presses with 10 N between the spars, this skin gives way a third as far as a plain one of the same weight, 56 g in PLA; against bending of the whole wing the ribs do not help. "open" shows the inside: set it to 0 before you print. Computed only: nobody has printed or flown it yet."""
    import math
    import numpy as np
    import build123d as bd
    from scipy.spatial import cKDTree
    x, y, z = fk.pos; root, tip, span, sweep = 180., 150., 150., 16.; chord = root + (tip - root) / span * z
    def outline(c, n=60, te=.9):   # NACA 2412, upper side towards -y, with a trailing edge of 0.9 mm: upper points, lower points
        s = (1 - np.cos(np.linspace(0, math.pi, n))) / 2; t = .6 * (.2969 * np.sqrt(s) - .126 * s - .3516 * s**2 + .2843 * s**3 - .1036 * s**4) + te / 2 / c * s; a = np.where(s < .4, .16, .36); m = .02 / a * (np.where(s < .4, 0, .2) + .8 * s - s * s); g = np.arctan(.04 / a * (.4 - s)); return [np.c_[s - e * t * np.sin(g), -m - e * t * np.cos(g)] for e in (1, -1)]
    def wire(q): c = root + (tip - root) * q / span; a, b = outline(c); e = bd.Edge.make_spline([bd.Vector(sweep * q / span + c * u, c * v, q) for u, v in np.r_[a[::-1], b[1:]]]); return bd.Wire([e, bd.Edge.make_line(e @ 1, e @ 0)])
    body = fk.cad(bd.Solid.loft([wire(-8), wire(span + 8)], ruled=True), tol=.02, name="wing"); deep = -body.field; cut = fk.slab("z", 0, span)
    # way: how far along the skin the nearest point lies, from 0 at the nose to 1 at the trailing edge, on both sides. A table for the profile of length 1 serves every section
    P = outline(165, 1500); w = [np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))] for q in P]; lo, hi = (-.02, -.11), (1.02, .07); g = np.stack(np.meshgrid(*[np.linspace(a, b, n) for a, b, n in zip(lo, hi, (417, 73))], indexing="ij"), -1); s = np.concatenate([v / v[-1] for v in w])[cKDTree(np.concatenate(P)).query(g)[1]]
    share = (x - sweep / span * z) / chord; way = fk.at(fk.field_from_grid(np.stack([s, s], 2), (*lo, -1), (*hi, 1)), fk.vector(share, y / chord, 0))
    skin = fk.param("skin", .45, min=.4, max=1.2, unit="mm"); cell = fk.param("cell", 20, min=12, max=40, unit="mm"); high = fk.param("ribs", 2.5, min=0, max=4, unit="mm"); wide = fk.param("width", .6, min=.4, max=1.2, unit="mm")
    # Triangles from three families of ribs, one of them along the span. Inwards they climb by as much as they stick out, so that each layer rests on the one below
    p = way * (185 / .866) / cell; q = (z - fk.maximum(deep, 0)) / cell; a = .866 / root * chord * cell; off = lambda t: abs(t - fk.round_(t)); lines = fk.minimum(off(p) * a, fk.minimum(off(q + p * .5), off(q - p * .5)) / fk.sqrt(1 / (cell * cell) + .25 / (a * a)))
    net = fk.Body(fk.maximum(lines - wide / 2, fk.maximum(deep - skin - high * fk.ramp(z, 0, span, 1.2, .8), -deep - .05)), *body.extent()); rim = fk.Body(deep + fk.minimum(z, span - z) - 3.)
    d = fk.param("tube", 8, min=5, max=10, unit="mm"); pipe = lambda r, at: fk.cylinder(r, 400).move(*at, 0); A, B = (54, -3), (122, -2.5); web = lambda at: fk.slab("x", at[0] - .45, at[0] + .45); spars = pipe(d / 2 + 1.05, A) | web(A) | pipe(3.05, B) | web(B)
    tall = (span - 12) / 100 * fk.param("open", 65, min=0, max=100, unit="%"); window = fk.Body(fk.maximum(fk.maximum((.1 - share) * root, (share - .8) * root), fk.maximum(span - 6 - tall - z + fk.maximum(deep - tall, 0), z - deep - span + 6))) & fk.Body(y + .02 * chord)
    b = ((((body.shell(skin) | net | rim) - window) | spars) & body & cut) - pipe(d / 2 + .15, A) - pipe(2.15, B)
    return b.color(fk.where(spars.field < .03, STRAIGHT, fk.where(net.field < .03, FOLLOWS, GREY))).named("Wing panel with a triangular grid under its skin")


def exchanger(parts=False):
    """Two fluids that never meet, on the two sides of one gyroid wall. Orange runs from end to end; blue enters at the top and leaves at the bottom, the other way. Where a port opens into the core, a plate closes the channels of the other fluid."""
    cell = fk.param("cell", 14., min=10, max=20, unit="mm"); wall = fk.param("wall", 1.2, min=.6, max=2, unit="mm"); port = fk.param("port", 6., min=3, max=7, unit="mm")
    case = fk.box(96, 44, 44, round=6); room = case.offset(-2.4); side = lambda d: fk.gyroid(cell, solid=d)   # one side of the gyroid, moved outwards by d
    ends = room & ~fk.slab("x", -37, 37); pockets = room & (fk.box(17, 60, 20).move(23, 0, 24) | fk.box(17, 60, 20).move(-23, 0, -24))   # where each fluid spreads over its channels
    pipe = lambda r, l: (fk.cylinder(r, l).rotate(90, "y").move(-50, 0, 0) | fk.cylinder(r, l).rotate(90, "y").move(50, 0, 0), fk.cylinder(r, l).move(23, 0, 24) | fk.cylinder(r, l).move(-23, 0, -24)); stub, bore = pipe(port + 2, 14), pipe(port, 16)
    hot = ends | (room & ~side(wall / 2) & ~pockets.offset(wall)) | bore[0]; cold = pockets | (room & side(-wall / 2) & ~ends.offset(wall)) | bore[1]; hull = case.union(stub[0] | stub[1], round=2)
    b = (hull - hot - cold).color(fk.where(fk.maximum(hull.field + 1, fk.minimum(hot.field, cold.field) - .12) > 0, GREY, fk.where(hot.field < cold.field, FOLLOWS, STRAIGHT))).named("Gyroid heat exchanger"); return (b, hot, cold) if parts else b


def mouse():
    """An imported STEP part whose top face is replaced by an open lattice, two layers deep. The rows follow the freeform face, and the outside of the struts is the original CAD surface."""
    part = fk.step(ROOT / "examples/step/ergonomic_mouse_body.step"); cells = fk.cells_on((part, 10), (6, 6, 3.5), layers=2); r = fk.param("strut", .7, min=.35, max=1.4, unit="mm")
    return ((part - cells.solid.offset(.05)).color(SOLID) | (fk.strut_lattice("cubic", cells.unclipped(), r) & part & cells.solid.offset(.3)).color(FOLLOWS)).named("Mouse with a contour lattice")


def bends():
    """An imported sheet-metal part, stiffened by a lattice that runs over both of its bends. One cell map covers five CAD faces, so the rows go on from face to face, line up with the borders and lead around the openings."""
    part = fk.step(ROOT / "examples/step/sheet_metal_bracket_bent.step"); cells = fk.cells_on((part, [47, 65, 64, 63, 62]), (6, 6, 2.4), side="out"); r = fk.param("strut", .6, min=.3, max=1.2, unit="mm"); return (part.color(SOLID) | (fk.strut_lattice("cubic", cells.unclipped(), r) & cells.solid.offset(.35)).color(FOLLOWS)).named("Bent bracket, one lattice over five faces")


def fibres():
    """Thin walls that run along free directions, after Tricard et al. 2020 (Freely orientable microstructures). They curve around a line in the top face: printed in rubber, the block is stiff along these arcs and soft across, so its top folds around a bar that presses on it. Towards the bottom the directions wander more and more, which makes it equally stiff in all directions."""
    x, y, z = fk.pos; N = 56; way = fk.vector(z - N / 2 - .01, 0., -x); b = fk.fibres(fk.box(N), way, 7, fk.param("wall", .8, min=.4, max=1.6, unit="mm"), spread=fk.ramp(z, -8, -26, 0, 1.4), seed=3).connected(.4); return b.color(fk.where(z < fk.ramp(fk.sqrt(x * x + (z - N / 2) ** 2), 0, 60, -30, -8), GREY, WARM)).named("Block with curved fibres")


def armadillo():
    """A stochastic lattice in a scan, as in github.com/zalo/StochasticLatticeGen: Voronoi cells around 500 random points on the surface, struts along their edges, and a net where their walls meet the surface (orange). Scan: Stanford 3D Scanning Repository."""
    scan = fk.mesh(ROOT / "examples/assets/armadillo.obj"); net = fk.voronoi(scan, 9.2, fk.param("radius", .55, min=.25, max=1.5, unit="mm"), seeds="surface", clip="conforming", relax=0, seed=7); return net.color(fk.where(scan.field > -1.6, (.95, .45, .1), (.42, .5, .58))).at((fk.pos[0], fk.pos[2], -fk.pos[1])).named("Armadillo as a stochastic lattice")


def trees():
    """A figure with organic tree supports, for printing in filament. Small pads hold everything that hangs over by more than 45 degrees; round branches run around the figure, merge in smooth forks and widen towards the plate, with a gap of 0.2 mm to the figure. Here they are hollow: the slider sets their wall, and Section shows it. This file is to look at: its triangles are coarser than the gap, so an STL of it would join figure and supports. For a print save them as two objects, as the guide shows, and switch the slicer's own supports off. A beta feature: checked layer by layer on the computer, not printed yet. Scan: Stanford 3D Scanning Repository."""
    scan = fk.mesh(ROOT / "examples/assets/armadillo.obj").rotate(90, "x").scale(2 / 3); lo, hi = scan.box(); figure = scan.move(-(lo[0] + hi[0]) / 2, -(lo[1] + hi[1]) / 2, -lo[2]) & ~fk.plane("z", 2.5); figure = figure.move(0, 0, -2.5)   # flat feet
    s = fk.supports(figure, wall=fk.param("wall", .8, min=.45, max=2, unit="mm")); b = (figure.color((.62, .70, .78)) | s.body.color(WARM)).named("Figure on organic tree supports"); b.trees = s; return b


def limb(rows):
    """A leg or an arm as a loft through ellipses (height, half width, half depth, shift). A scan would take its place: fk.mesh("scan.stl")."""
    import build123d as bd
    return bd.Solid.loft([bd.Wire([bd.Edge.make_ellipse(a, b, plane=bd.Plane((0, y, z)))]) for z, a, b, y in rows])


LEG = [(4, 20, 20, 0), (18, 33, 33, 0), (45, 42, 42.5, 0), (80, 47, 50, 2), (120, 51.5, 56, 5), (160, 54, 55, 5), (195, 55.5, 51, 2), (225, 56.5, 51, 0), (262, 57, 52, 0)]


def sole():
    """A sole of Voronoi struts, dense where the foot presses. Two anchor points, one under the heel and one under the ball, set the size of the cells and how far that reaches; in between the cells are twice as large. A net closes the surface and a stronger strut runs along the edges, so no strut ends free. The slider sets the thickness of the struts. For elastic resin or powder: it does not print in filament. The points are made up; nobody has printed or worn it."""
    import shoe as S
    r = fk.param("strut", .95, min=.6, max=1.4, unit="mm"); last = S.last(); room = (S.outside(last) - last.offset(.5)) & fk.plane("z", 5); cell = fk.anchors([(28, 0, -12, 8, 60), (190, -2, -10, 8.5, 75)], 17.)
    return (fk.voronoi(room, cell, r, clip="conforming", relax=1, inset=.95) | fk.edges(room, 1.3, inset=.95).offset(r - .95)).color((.25, .52, .85)).named("Sole with anchor points")


def fan():
    """A sole whose rows of struts are steered by points. One point under the heel and one under the ball make the rows fan out, with rings around them; the solver places the four corners in between that this needs, and the rows follow the edge. The net lies on the curved underside, its other surface is the foot, with up to three layers of cells between. The slider sets the thickness of the struts. For elastic resin or powder. Nobody has printed or worn it."""
    import shoe as S
    foot = S.last(); points = [(34, 2, -29, 1), (190, -2, -22, 1)]; net = fk.steer(S.outside(foot), points, where=fk.plane("z", 9)).net(7.5, stretch=2.); room = lambda p: np.asarray(foot(p), float); inner = lambda p, n: p - foot.normals(p) * room(p)[:, None]
    near = fk.minimum(*[fk.norm(fk.pos - fk.vector(*p[:3])) for p in points]); return net.lattice(inner, .9, layers=lambda p, n: np.clip(np.rint(room(p) / 9), 1, 3), rim=1.7).offset(fk.param("thicker", 0., min=-.2, max=.4, unit="mm")).color(fk.lift(WARM) + (fk.lift((.16, .50, .55)) - fk.lift(WARM)) * fk.ramp(near, 12, 48, smooth=True)).named("Sole steered by two points")


def socket():
    """A socket for a below-knee prosthesis that lets the skin breathe, with a soft lattice between skin and shell. The openings of the shell follow its surface, shrink towards the parts that carry load, and close there. The Voronoi cells of the lattice sit on the middle of the gap, so every strut stands upright on the skin, between a fine net against the skin (orange) and one on the shell. Use Section across X to look inside. A demonstration, not a medical device."""
    x, y, z = fk.pos; leg = fk.cad(limb(LEG), name="limb"); leg = leg.subtract(fk.ellipsoid(24, 9, 9).rotate(-12, "x").move(0, -56, 190), smooth=14).subtract(fk.ellipsoid(30, 8, 16).move(0, 58, 196), smooth=14); gap, wall = 7., 3.2
    rim = 203 + fk.clip((x / 50) ** 2, 0, 1.2) * 34 - fk.clip(y / 50, 0, 1) ** 2 * 20; top = lambda d: fk.Body(z - rim + d).normalized(); inner, outside = leg.offset(gap), leg.offset(gap + wall); foot = fk.cylinder(34, 18, round=2).move(0, 0, -6); shell = (outside.union(foot, smooth=16) - inner).intersect(top(0), round=1.5)
    room = fk.minimum(rim - z, z - 42); holes = fk.openings(outside, 15, 4 + fk.ramp(room, 10, 30, 12, 0), depth=10, least=4, within=fk.box(220, 220, 230).move(0, 0, 135)); bolts = sum(fk.cylinder(3.3, 60).move(18 * i, 18 * j, 0) for i in (-1, 1) for j in (-1, 1))
    lining = (inner.offset(.4) - leg) & top(5) & ~fk.plane("z", 3); r = fk.param("strut", .7, min=.4, max=1.3, unit="mm"); soft = fk.voronoi(lining, fk.ramp(z, 20, 200, 6.5, 8.5), r, clip="conforming", seeds=leg.offset(gap / 2), seed=1)
    return ((shell - holes - bolts).color(GREY) | (soft & lining.offset(.2) & inner.offset(.6)).color(fk.where(leg.field < 2.2, WARM, (.62, .70, .78)))).named("Prosthetic socket with a soft lining")


def cover():
    """A calf-shaped cover for the tube of a prosthesis. Its whole wall is a spherene-style surface with only smooth edges. The cells are packed evenly on the middle of the wall, a little wider than it is thick, so that every one of them opens to both sides. It snaps on through the slit at the back."""
    x, y, z = fk.pos; calf = fk.cad(limb([(-30, 31, 32, -2), (0, 31, 33, 0), (40, 33, 36, 2), (90, 40, 46, 8), (150, 50, 58, 14), (200, 54, 62, 14), (245, 53, 57, 8), (280, 51, 52, 2), (310, 50, 50, 0)]), name="calf"); wall = 8
    tall = fk.Body(fk.maximum(z - 268 - 14 * fk.clip(y / 60, -1, 1), -z)).normalized(); sleeve = fk.Body(abs(calf.field + wall / 2) - wall / 2, *calf.extent()).intersect(tall, round=1.5); rim = fk.param("rim", 6, min=4, max=20, unit="mm"); back = lambda w: fk.box(w, 60, 400).move(0, 70, 0); solid = sleeve & (~tall.offset(-rim) | back(12))
    s = fk.adaptive_surface(sleeve, fk.ramp(abs(z - 175), 20, 150, 15, 12), seed=2, seeds=calf.offset(-wall / 2)); net = fk.Body(s.wall(fk.param("wall", 1.4, min=1, max=3, unit="mm")).field, *sleeve.extent())
    return (net.union(solid, smooth=2).intersect(sleeve, round=1) - back(3)).connected(.8).color(GREY).named("Breathable prosthetic cover")


def damper():
    """Keeps vibration away from a small camera of about 60 to 150 g, for example on a drone. Two plates (PETG or PLA) sit on four soft balls (TPU 85A), each a round net around one thin, curved wall. Print the balls on their own and push them into the slots from the side. "wall" makes the balls stiffer, for a heavier camera; "apart" at 0 puts the mount together; "open" cuts one ball open. Holes: 30.5 mm apart for M3, 20 mm for M2, and one for a camera screw (1/4 inch). Calculated, not tested: a camera of 100 g bounces about 60 times a second, so vibration faster than about 100 per second arrives weaker, and the propellers of a 5 inch drone turn about 180 times a second in hover."""
    x, y, z = fk.pos; r, a = fk.norm(fk.pos * (1, 1, 0)), abs(z); R, H, P, D = 10., 17., 3., 19.; wall = fk.param("wall", .45, min=.45, max=1.2, unit="mm"); cut = fk.param("open", 0., min=0, max=10, unit="mm"); lift = fk.param("apart", 5., min=0, max=15, unit="mm")
    hull = fk.sphere(R) & fk.slab("z", -H / 2, H / 2); soft = hull & fk.slab("z", -H / 2 + 1, H / 2 - 1); s = fk.adaptive_surface(hull, 9.5, seed=7); core = s.wall(wall) & fk.sphere(R - .45); skin = (hull - fk.sphere(R - .9)) - fk.openings(fk.sphere(R), 8, 1.1, depth=1.6, seed=7)
    lip = lambda h: 3 + fk.maximum(1.4 - fk.minimum(h, P - h), 0)   # half width of the neck at height h in a plate: it narrows by 45 degrees from both sides, which holds the ball and prints without supports
    neck = fk.Body(fk.maximum(fk.maximum((r - lip(a - H / 2)) * .7071, a - H / 2 - P), H / 2 - 1.2 - a), (-6, -6, -H / 2 - P), (6, 6, H / 2 + P)); ends = ((neck & ~fk.slab("z", -H / 2, H / 2)) | (hull & fk.Body(H / 2 - 1.2 - a))).color(DARK); inside = (core.color(STRAIGHT) | skin.color(WARM)) & soft.offset(.1)
    u, v = fk.maximum(abs(x), abs(y)), fk.minimum(abs(x), abs(y)); slot = fk.Body((fk.sqrt(v * v + fk.minimum(u - D, 0) ** 2 + 1e-9) - lip(z) - .1 + .5 * fk.clip(1 - abs(u - D - 4.4) / 1.2, 0, 1)) * .7071)   # open to the outside, a little narrower at its mouth
    at = lambda q, n: sum(fk.cylinder(q, 20).move(i * n, j * n, 0) for i in (-1, 1) for j in (-1, 1)); plate = (fk.Body(fk.maximum(fk.maximum(r - 26, abs(z - P / 2) - P / 2), (r - 26 + abs(z - P / 2) - P / 2 + .6) * .7071), (-26, -26, 0), (26, 26, P)) - slot - at(1.7, 15.25) - at(1.2, 10) - fk.cylinder(3.3, 20)).color(DARK)
    balls = [(inside | ends).move(D, 0, 0).rotate(90 * i, "z") for i in range(3)]; front = ((inside - fk.Body(y + R - cut)) | ends).move(0, -D, 0)
    return (plate.move(0, 0, -H / 2 - P) | (sum(balls[1:], balls[0]) | front).move(0, 0, lift) | plate.move(0, 0, H / 2 + 2 * lift)).apart(6).named("Vibration mount on four balls")


def silencer(parts=False):
    """Takes the whistle out of a 40 mm fan (M3, holes 32 mm apart at both ends). The air goes straight through. Around the pipe lie 48 closed chambers with one hole each: like a bottle that you blow over, each answers to one tone and takes it out of the air. "tone" is that pitch: a fan with 7 blades at 13,000 turns per minute whistles at about 1,500 Hz. Every hole is computed from the volume behind it, and the four rows are tuned a little apart, so that small errors of the printer matter less. "open" removes the case, and 0 is the shape to print, standing up and without supports. Calculated with the usual formulas for such chambers, not measured: 10 to 20 dB less between 1,400 and 1,800 Hz, and little far from that."""
    import math
    import numpy as np, build123d as bd
    L, bore, tube, n, P, up = 60., 18.5, 19.7, 12, 9., 1.6; x, y, z = fk.pos; r = fk.norm(fk.pos * (1, 1, 0)); tone = fk.param("tone", 1500., min=1200, max=3000, unit="Hz"); half = fk.param("open", 0., min=0, max=180, unit="deg") * math.pi / 360
    def ring(h):   # a square with round corners at both ends for the fan, nearly a circle in the middle
        s = np.clip((min(h, L - h) - 2.5) / 11.5, 0, 1); s = .5 * s + .5 * s * s * (3 - 2 * s); more = 1.5 * math.sin(math.pi * h / L) ** 2; side, corner = 21.5 + 9 * s + more, 27.3 + 3.2 * s + more; k = 1 / (.5 - math.log2(max(corner / side, 1))); a = np.linspace(0, 2 * np.pi, 64, endpoint=False); q = side / (abs(np.cos(a)) ** k + abs(np.sin(a)) ** k) ** (1 / k)
        return bd.Wire([bd.Edge.make_spline([(float(u), float(v), float(h)) for u, v in zip(q * np.cos(a), q * np.sin(a))], periodic=True)])
    hull = fk.cad(bd.Solid.loft([ring(h) for h in np.linspace(0, L, 23)]), name="hull"); w = 2 * math.pi * tube / n; c = up * w / 4 + P / 2
    # pointed cells, whose sloping walls stand at 45 degrees where they meet the case; p, q: where a point is in its cell, measured on the pipe
    near = lambda v, e: fk.op("mod", v + e / 2, e) - e / 2; X, Z = fk.atan2(y, x) * tube, z - L / 2 - P / 2; cell = lambda p, q: fk.maximum(abs(p) - w / 2, (up * abs(p) + abs(q) - c) * .53)
    one, two = (near(X, w), near(Z, 2 * P)), (near(X - w / 2, w), near(Z - P, 2 * P)); first = cell(*one) < cell(*two); p, q = (fk.where(first, a, b) for a, b in zip(one, two)); row = (z - q - L / 2) / P; k = fk.minimum(r / tube, 1.3)
    case = fk.cylinder(tube, 200); room = (hull.offset(-1.2) & fk.Body(fk.where(abs(row) > 2, 5., cell(p, q) * k + .45))) - case
    V = fk.where(abs(row) < 1, 1101., 1012.); K = (2 * math.pi / 343e3 * tone * (1 + .06 * row)) ** 2 * V; d = (.85 * K + fk.sqrt(.7225 * K * K + math.pi * (tube - bore) * K)) * 2 / math.pi   # the hole of a resonator with the volume V: K = area / (wall + .85 d)
    holes = fk.Body(fk.where(abs(row) > 2, 5., fk.sqrt(p * p * k * k + q * q + 1e-9) - d / 2)) & fk.cylinder(tube + .3, 200); turn = fk.atan2(x + y, x - y); away = fk.Body(fk.maximum(.02 - half - turn, turn - half + .02) * r) & fk.slab("z", 7.5, L - 7.5) & ~hull.offset(-1.2)
    b = (hull - fk.cylinder(bore, 200) - holes - room - away - sum(fk.cylinder(1.35, 14).move(i, j, h) for i in (-16, 16) for j in (-16, 16) for h in (0, L))).color(fk.where(fk.maximum(fk.maximum(hull.field + 1.1, tube + .1 - r), abs(row) - 2) < 0, FOLLOWS, GREY)).named("Silencer for a 40 mm fan"); return (b, dict(room=room, holes=holes, d=d, row=row)) if parts else b


def foot():
    """A soft foot for a machine that prints without supports: every strut of the foam stands within 45 degrees of upright (grey) or lies level as a bridge of at most 5.5 mm (orange). A net of struts under the same rules closes the round side. The arrangement is one of 24, chosen because the check of layers passes too. Not printed yet: for bridges of TPU, sources give anything from 4 to 20 mm, so print a small piece first."""
    z = fk.pos.z; r = fk.norm(fk.pos * (1, 1, 0)); base = (fk.cylinder(25, 3).move(0, 0, 1.5)).color((.30, .36, .42)); lid = ((fk.Body(fk.maximum((r - 17 - (z - 28)) * .7071, fk.maximum(28 - z, z - 33)), (-22, -22, 28), (22, 22, 33)) | fk.cylinder(22, 2).move(0, 0, 34)) - fk.cylinder(4, 5).move(0, 0, 33)).color((.30, .36, .42)); core = fk.cylinder(22, 26).move(0, 0, 15.5)
    f = fk.foam(core, 5, .55, seed=17, skin="net", joins=base | lid, bridge=5.5); level = f.check.strut == 1; return ((f.struts.body(~level).color((.66, .72, .78)) | f.struts.body(level).color(WARM)) & core | base | lid).named("Machine foot, printed without supports")


def brace():
    """A forearm brace whose wall is a lattice between two CAD faces: rows and struts follow the arm. Solid rims, and a slit to put it on."""
    rows = [(0, 29, 21, 0), (25, 30, 22, 0), (70, 34, 28, 0), (120, 39, 34, 0), (160, 42, 37, 0)]; solid = lambda e: limb([(z, a + e, b + e, y) for z, a, b, y in rows]); arm, outer = solid(2), solid(7); wall = lambda q: max(q.faces(), key=lambda f: f.area); hull = fk.cad(outer - arm, name="brace")
    cells = fk.cells_between(wall(arm), wall(outer), 9, layers=1); r = fk.param("strut", 1., min=.6, max=1.8, unit="mm"); rims = hull & (fk.plane("z", 6) | ~fk.plane("z", 154)); back = lambda w: fk.box(w, 60, 400).move(0, 40, 0)
    return (((fk.strut_lattice("bcc", cells.unclipped(), r) & hull).union(rims | (hull & back(16)), smooth=1) & hull) - back(8)).color(fk.where(fk.cad(arm).field < 1.2, WARM, GREY)).named("Forearm brace with a contour lattice")


def _head():
    """The outline of an animal head that fits over a human one, its 8 mm wall, the openings, the hinge of the jaw and the slit around it"""
    import math
    x, y, z = fk.pos; o = fk.ellipsoid(108, 92, 112).move(-12, 0, 12).union(fk.ellipsoid(70, 88, 58).move(22, 0, -34), smooth=40).union(fk.ellipsoid(72, 46, 42).move(92, 0, -26), smooth=40).union(fk.ellipsoid(25, 35, 56).rotate(-20, "x").move(-10, 60, 126).mirror("y", both=True), smooth=24).redistance(1.5)
    skin = o.shell(8); holes = fk.plane("z", -80) | fk.ellipsoid(40, 17, 21).move(88, 40, 36).mirror("y", both=True); at = (16, 0, -42); hinge = fk.pivot(26, fk.param("leaf", 2.4, min=1.2, max=3, unit="mm"), 15, 6.5, 3, "y", at, turn=94, gaps=[(94, 0), (190, 25)]); sides = ~fk.slab("y", -45, 45)
    above = lambda a: (z - at[2]) * math.cos(math.radians(a)) - (x - at[0]) * math.sin(math.radians(a)); jaw = fk.Body(fk.maximum(above(-4), -above(-100))); return o, skin, holes, hinge, sides, jaw, hinge.gap   # the jaw reaches from 4 degrees below the horizontal to 10 behind the vertical, and may turn by 25 into the wedge behind it


def _shell():
    o, skin, holes, hinge, sides, jaw, slit = _head(); wheel = hinge.solid & sides; net = fk.ribs(o, 21, fk.param("web", 1.6, min=1, max=3, unit="mm"), 8, "in", seed=3, kind="triangles")
    r = ((((net | holes.offset(3) | slit.offset(3)) - wheel) | (hinge & sides)) & skin) - holes - slit; r = r.color(fk.where(wheel.field < 0, FOLLOWS, fk.where(jaw.field < 0, STRAIGHT, GREY)))
    return r, skin - holes - slit, hinge


def head():
    """A costume head that breathes: straight triangular tubes lead through the wall everywhere. The jaw hangs on two spoked hinges made of the same material: they turn easily, but hold the jaw against every other movement. It opens by 25 degrees until its back edge meets the head. The head is made in two prints; along the seam the wall is solid, with a tongue on one side, a groove on the other, and pockets for magnets. The sliders open the jaw and bring the prints together. Print it with the jaw at 0 and the two parts side by side. For flexible filament (TPU 95A)."""
    b, skin, hinge = _shell(); s = sorted(fk.split(b, fk.plane("x", -44), within=skin, clearance=.2, magnets=(5, 2), spacing=70), key=lambda q: q.measure(4)["centroid"][0]); return (hinge.turned(s[1], fk.param("jaw", 0, min=0, max=25, unit="deg")) | s[0].move(-fk.param("apart", 30, min=0, max=80, unit="mm"), 0, 0)).apart(2).named("Breathable head with a flexing jaw")


def knee(parts=False):
    """A knee sleeve for flexible filament. The front widens in both directions when it is pulled in one (auxetic), so it settles on the kneecap like a dome; spoked hinges at the sides turn with the knee, by 60 degrees before their halves meet at the back, and resist sideways bending."""
    import math
    x, y, z = fk.pos; leg = fk.cad(limb([(-140, 50, 50, 0), (-90, 56, 56, 0), (-45, 55, 55, 0), (0, 59, 58, 0), (45, 60, 60, 0), (90, 66, 66, 0), (140, 71, 71, 0)]), name="leg"); wall = 6.; skin = leg.offset(wall) - leg; around = fk.atan2(y, x) * 60.; front = fk.Body(abs(around) - 58.); tall = 48
    hinge = fk.pivot(23, fk.param("leaf", 2., min=1, max=3, unit="mm"), 14, 5.5, 3, "y", turn=90, gaps=[(90, 0), (240, 60)]); sides = ~fk.slab("y", -30, 30); wheel = hinge.solid & sides; middle = fk.slab("z", -tall, tall); strip = fk.slab("x", -30, 30) & sides; open_ = middle - (front | strip); slit = (hinge.gap & sides & middle) - front
    patch = fk.auxetic((15, 24), fk.param("fold", 1.2, min=.8, max=2.4, unit="mm"), space=lambda p: fk.vector(around, z, 0)) & front & middle; net = fk.ribs(leg.offset(wall), 20, 1.6, wall, "in", seed=2, kind="triangles") - (front & middle) - wheel
    edge = (open_.offset(3) | slit.offset(3)) - (front.offset(3) & middle) - wheel; bands = (~fk.slab("z", -134, 134) | (fk.slab("z", -tall - 3, tall + 3) - fk.slab("z", -tall + .5, tall - .5)) & front.offset(3)); body = (((patch | net | edge | bands) - wheel) | (hinge & sides)) & skin & fk.slab("z", -138, 138)
    b = (body - open_ - slit).color(fk.where(wheel.field < 0, FOLLOWS, fk.where((front & middle).field < 0, STRAIGHT, GREY))).named("Knee sleeve with an auxetic front"); return (b, hinge.disc & sides, front & middle) if parts else b   # what bends: the leaves and the front


def finger(parts=False):
    """One finger of an armoured glove, printed in one go: plates over the bones, spoked hinges at the sides of both joints, and auxetic patches over the knuckles, which unfold when the finger bends. Each joint bends by 58 degrees before the plates meet below it."""
    x, y, z = fk.pos; r = 10.5 - x * .025; tube = fk.sqrt(y * y + z * z); inner = fk.Body(fk.where(x < 88, tube - r, fk.sqrt((x - 88) ** 2 + tube * tube) - 8.3), (-1, -11, -11), (97, 11, 11)); wall = 2.6; skin = (inner.offset(wall) - inner) & ~fk.plane("x", 0); leaf = fk.param("leaf", .8, min=.5, max=1.4, unit="mm"); part = None
    plates = skin - fk.plane("z", -6.5); joints = [(38., 7.), (66., 6.6)]; body = plates; wheels, patches = [], []
    for at, R in joints:
        h = fk.pivot(R, leaf, 12, 1.9, 1.4, "y", (at, 0, .5), gaps=[(0, 0), (151, 58)], clear=.6); sides = ~fk.slab("y", -5, 5); q = abs(x - at); top = fk.Body(fk.maximum(q - 8.6, 6.5 - z)) - (h.solid & sides).offset(.6); low = h.gap & fk.plane("z", R + 2.2); wheel = h.solid & sides; zone = fk.Body(q - 8 - .01) & ~fk.plane("z", 5.4)
        patch = fk.auxetic((5.6, 8), fk.param("fold", .5, min=.4, max=1., unit="mm"), space=lambda p, a=at: fk.vector(fk.atan2(p.y, p.z) * 11., p.x - a, 0)) & top; body = (((body - zone - wheel) | (patch & skin & inner.offset(1.7)) | (h & sides & plates)) - low); wheels.append(wheel); patches.append(top)
    ridge = (inner.offset(wall + 1.4) & fk.slab("y", -1.6, 1.6) & ~fk.plane("z", 4)) - inner
    for at, _ in joints: ridge = ridge - fk.slab("x", at - 9.5, at + 9.5)
    body = body | (ridge & ~fk.plane("x", 2)); w, p = wheels[0] | wheels[1], patches[0] | patches[1]; b = body.color(fk.where(w.field < 0, FOLLOWS, fk.where(p.field < 0, STRAIGHT, GREY))).named("Finger of an armoured glove"); return (b, [(at, (fk.cylinder(R, 60).rotate(90, "x").move(at, 0, .5) & ~fk.slab("y", -5, 5)) | q) for (at, R), q in zip(joints, patches)]) if parts else b


PA, TPU = "Nylon PA12", "TPU 95A"; MESH = dict(insole=(.5, .08), pads=(.35, .05), shoe=(.6, .3), sole=(.5, .12), fan=(.6, .3), bike=(1., .15), saddle=(.3, .15), hand=(.4, .1), socket=(None, .08))   # mm: cells and accuracy of the mesh in the file, where the usual ones miss thin walls or need many triangles
SAMPLES = {insole: "TPU 85A", pads: "TPU 85A", shoe: "TPU 85A", sole: "TPU 85A", fan: "TPU 85A", socket: PA, cover: PA, brace: PA, knee: TPU, finger: TPU, hand: "TPU 85A", fibres: TPU, drone: PA, bike: "AlSi10Mg", saddle: "TPU 85A", wing: "PLA", bracket: "AlSi10Mg", bends: "AlSi10Mg", damper: "TPU 85A", silencer: "PLA", foot: TPU, exchanger: "AlSi10Mg", mouse: PA, trees: "PLA", armadillo: PA, head: TPU}   # and what they are made of, in the order of the menu
def around(name):
    """What is shown with a sample without being part of it"""
    if name == "bike": import bike_parts; return bike_parts.parts()
    if name == "saddle": import saddle; return saddle.base()
    return ()


if __name__ == "__main__":
    for f, material in SAMPLES.items():
        if only and f.__name__ not in only: continue
        b = f(); n = b.save(out / f"{f.__name__}.3mf", title=b.name, metadata={"Description": f.__doc__, "material": material}, fittings=around(f.__name__), **dict(zip(("h", "simplify"), MESH.get(f.__name__, ())))); print(f"{f.__name__:10} {n / 1e6:5.2f} MB  {b.mesh()}")
