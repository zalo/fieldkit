"""Makes the designs shown in the web viewer:   PYTHONPATH=python python examples/web_samples.py web/public/designs [names]"""
import sys
from pathlib import Path
import fieldkit as fk

ROOT = Path(__file__).resolve().parents[1]; out = Path(sys.argv[1] if len(sys.argv) > 1 else "designs"); only = sys.argv[2:]; out.mkdir(parents=True, exist_ok=True)


def bracket(fixed=False):
    """An imported STEP part, hollowed, with a gyroid core that gets denser towards the mounting faces."""
    part = fk.step(ROOT / "examples/step/machined_bracket.step"); number = (lambda n, v, **k: v) if fixed else fk.param; skin = number("skin", 2., min=.8, max=5, unit="mm"); cell = number("cell", 11., min=6, max=20, unit="mm"); wall = number("wall", 1., min=.5, max=2.5, unit="mm")
    core = fk.gyroid(cell, fk.ramp(fk.z, 0, 25, wall * 2, wall)) & part; return (part.shell(skin).union(core, round=.6) & part).named("Lightweight bracket")   # the fillet would also bulge outwards where core and skin end at the same surface


def loaded():
    """The lightweight bracket held at its two bolt holes, with 400 N of belt tension in the motor bore. Coloured by the stress that fk.study computed on the lattice itself; the slider enlarges the displacement."""
    b = bracket(fixed=True); part = fk.step(ROOT / "examples/step/machined_bracket.step"); r = fk.study(b, "AlSi10Mg").fix((part, [49, 54])).load((part, 20), force=(0, -283, 283), bearing=True).solve(); print(r)
    most = .1 * 92 / r.deflection; return r.deformed(fk.param("deform", round(most / 2, -1), min=0, max=round(most, -1), unit="x")).named("Bracket under load, coloured by stress")


def exchanger(parts=False):
    """Two fluids that never meet, on the two sides of one gyroid wall. Orange runs from end to end; blue enters at the top and leaves at the bottom, the other way. Where a port opens into the core, a plate closes the channels of the other fluid."""
    cell = fk.param("cell", 14., min=10, max=20, unit="mm"); wall = fk.param("wall", 1.2, min=.6, max=2, unit="mm"); port = fk.param("port", 6., min=3, max=7, unit="mm")
    case = fk.box(96, 44, 44, round=6); room = case.offset(-2.4); side = lambda d: fk.gyroid(cell, solid=d)   # one side of the gyroid, moved outwards by d
    ends = room & ~fk.slab("x", -37, 37); pockets = room & (fk.box(17, 60, 20).move(23, 0, 24) | fk.box(17, 60, 20).move(-23, 0, -24))   # where each fluid spreads over its channels
    pipe = lambda r, l: (fk.cylinder(r, l).rotate(90, "y").move(-50, 0, 0) | fk.cylinder(r, l).rotate(90, "y").move(50, 0, 0), fk.cylinder(r, l).move(23, 0, 24) | fk.cylinder(r, l).move(-23, 0, -24)); stub, bore = pipe(port + 2, 14), pipe(port, 16)
    hot = ends | (room & ~side(wall / 2) & ~pockets.offset(wall)) | bore[0]; cold = pockets | (room & side(-wall / 2) & ~ends.offset(wall)) | bore[1]; hull = case.union(stub[0] | stub[1], round=2)
    b = (hull - hot - cold).color(fk.where(fk.maximum(hull.field + 1, fk.minimum(hot.field, cold.field) - .12) > 0, GREY, fk.where(hot.field < cold.field, FOLLOWS, STRAIGHT))).named("Gyroid heat exchanger"); return (b, hot, cold) if parts else b


def pad():
    """A lattice whose struts follow a stiffness map, coloured by strut radius."""
    thin, thick = fk.param("thin", .45, min=.3, max=1, unit="mm"), fk.param("thick", 1.3, min=.6, max=2, unit="mm"); r = fk.norm(fk.pos[:2] - fk.lift((14., 0., 0.))[:2]); t = fk.ramp(r, 6, 38, 1, 0, smooth=True); radius = thin + (thick - thin) * t
    hull = fk.ellipsoid(45, 30, 40) & fk.plane("z", 9) & ~fk.plane("z", -9); return ((fk.strut_lattice("octet", 9, radius) & hull) | (hull & fk.plane("z", -7.5))).color(fk.colormap(t * .8 + .2)).attribute("stiffness", t).named("Graded cushion")


def foam():
    """Random open foam stored as a beam lattice, blended into a solid base."""
    r = fk.param("fillet", 1.5, min=.2, max=4, unit="mm"); ball = fk.sphere(24); return fk.voronoi(ball, 9, .8, seed=4).union(fk.cylinder(15, 5).move(0, 0, -23), round=r).named("Voronoi ball")


def duct():
    """A curved duct from build123d. The gyroid between its walls follows both CAD faces: the cells shrink where the duct narrows and stay square to the walls."""
    import build123d as bd
    rings = lambda r: [bd.Wire.make_circle(24 - r), bd.Wire([bd.Edge.make_ellipse(20 - r, 13 - r, plane=bd.Plane((10, 0, 34)))]), bd.Wire.make_circle(17 - r, bd.Plane((4, 0, 70)))]; wall = lambda s: max(s.faces(), key=lambda f: f.area)
    outer, inner = bd.Solid.loft(rings(0)), bd.Solid.loft(rings(7)); part = fk.cad(outer - inner, name="duct"); skin = fk.param("skin", .8, min=.4, max=2, unit="mm"); t = fk.param("wall", .7, min=.3, max=1.6, unit="mm")
    cells = fk.cells_between(wall(inner), wall(outer), 7, layers=1); return ((part.shell(skin) | fk.gyroid(cells.unclipped(), t)) & part).named("Conformal duct")


def plate():
    """A plate with a hole under tension. Its walls follow the von Mises stress given at 6,000 scattered points, as a simulation would export them; here the values come from Kirsch's exact solution."""
    import numpy as np
    r = np.random.default_rng(3); p = r.uniform((-50, -30, -6), (50, 30, 6), (9000, 3)); p = p[np.hypot(p[:, 0], p[:, 1]) > 9][:6000]; a, q = 9 / np.hypot(p[:, 0], p[:, 1]), np.arctan2(p[:, 1], p[:, 0]); c, s = np.cos(2 * q), np.sin(2 * q); S = 40.
    rr, tt, rt = S / 2 * (1 - a**2 + (1 - 4 * a**2 + 3 * a**4) * c), S / 2 * (1 + a**2 - (1 + 3 * a**4) * c), -S / 2 * (1 + 2 * a**2 - 3 * a**4) * s; stress = fk.field_from_points(p, np.sqrt(rr**2 - rr * tt + tt**2 + 3 * rt**2), name="von_mises")
    thin, thick = fk.param("thin", .5, min=.3, max=1, unit="mm"), fk.param("thick", 2.4, min=1, max=4, unit="mm"); hole = fk.cylinder(9, 40); hull = fk.box(100, 60, 12, round=2) - hole; core = fk.gyroid(9, fk.ramp(stress, 15, 90, thin, thick)) & hull
    return (core | (fk.cylinder(11.5, 12) & hull) | (hull - fk.box(94, 54, 40))).color(fk.colormap(fk.ramp(stress, 0, 110))).attribute("von_mises", stress).named("Plate sized by stress")


SOLID, FOLLOWS, STRAIGHT = (.3, .35, .41), (.95, .45, .1), (.25, .55, .85)


def contour():
    """The same cubic lattice on the same freeform CAD face, twice. Blue: an ordinary straight grid, cut off by the shape. Orange: cells made with cells_on, whose rows and layers follow the face."""
    import math
    import build123d as bd
    f = lambda x, y: 8 * math.sin(x / 70 * 2.1 * math.pi + .5) * math.cos(y / 50 * .8 * math.pi) + 3 * math.sin(y / 50 * math.pi); line = lambda n, w: [w * (i / (n - 1) - .5) for i in range(n)]
    top = bd.Face.make_surface_from_array_of_points([[bd.Vector(x, y, f(x, y)) for y in line(9, 50)] for x in line(13, 70)]); block = (bd.Part() + bd.Solid.extrude(top, bd.Vector(0, 0, -40))) & bd.Box(200, 200, 40).move(bd.Location((0, 0, 4)))
    part, face = fk.cad(block, name="block").color(SOLID), max((g for g in block.faces() if g.geom_type == bd.GeomType.BSPLINE), key=lambda g: g.area); r = fk.param("strut", .55, min=.3, max=1.2, unit="mm"); size = (7, 7, 5); cells = fk.cells_on(face, size, layers=2, side="out")
    follows = part | fk.strut_lattice("cubic", cells.unclipped(), r).color(FOLLOWS); straight = part | (fk.strut_lattice("cubic", size, r) & cells.solid).color(STRAIGHT); return (straight.move(-41, 0, 0) | follows.move(41, 0, 0)).connected(.4, keep=2).named("Straight grid (blue), following the face (orange)")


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


def ball():
    """A spherene-style minimal surface in a ball: cells of 6 mm at the outside, 15 mm in the middle. The surface divides the ball into two separate spaces, shown by the colours of its two sides."""
    r = fk.norm(fk.pos); hull = fk.sphere(30); s = fk.adaptive_surface(hull, fk.ramp(r, 8, 28, 15, 6), seed=1); t = fk.param("wall", .9, min=.5, max=2.5, unit="mm"); cut = fk.param("cut", 0., min=0, max=30, unit="mm")
    return (s.wall(t) - fk.box(80, 80, 80).move(40 + cut, -40 - cut, 40 + cut)).connected(.5).color(fk.where(s.distance < 0, (.95, .45, .1), (.25, .55, .85))).named("Spherene-style ball")


def arm():
    """A holder that carries 1,500 N at its eye. fk.study solved the solid shape, and its stress sets the cell size and the wall of the spherene-style filling. Coloured by that stress."""
    import build123d as bd
    side = bd.Polyline((0, -42), (0, 42), (30, 34), (112, 18), (112, -18), (30, -34), close=True); eye, axis = (100, 0, 0), lambda r, n: fk.cylinder(r, n).rotate(90, "x").move(100, 0, 0)
    hull = fk.cad(bd.Solid.extrude(bd.Face(bd.Wire(side.edges())), bd.Vector(0, 0, 36)), name="side").rotate(90, "x").move(0, 18, 0); hull = (hull.offset(-6).offset(6) | (hull & fk.plane("x", 7))).union(axis(19, 36), smooth=8); bolts = [fk.cylinder(4.3, 60).rotate(90, "y").move(0, 0, z) for z in (-31, 31)]
    sleeves = lambda r, x: sum(fk.cylinder(r, 60, round=1).rotate(90, "y").move(30 + x, 0, z) for z in (-31, 31))   # room for the bolt heads and a tool
    plate = fk.box(7, 36, 84, round=1).move(3.5, 0, 0); hole = axis(11, 60); solid = hull - hole - bolts[0] - bolts[1]; r = fk.study(solid, "AlSi10Mg").fix("-x").load(hole.offset(.3), force=(0, 0, -1500), bearing=True).solve(); high = r.p99; stress = r.stress; print(r)
    s = fk.adaptive_surface(hull, fk.ramp(stress, .1 * high, .7 * high, 15, 7), seed=3); t = fk.param("wall", 1.2, min=.8, max=3, unit="mm") * fk.ramp(stress, .2 * high, high, 1, 1.8); b = (s.wall(t).intersect(hull, round=.5).union(plate | axis(15, 40) | sleeves(9.6, 4), smooth=2) & hull) - hole - sum(bolts) - sleeves(8, 8)
    return b.connected(.6).color(fk.stress_colour(stress / high)).named("Spherene-style holder, cells sized by stress")


def optimised(h=2.4):
    """A bracket that the solver found by itself. Given are a block, four screws, an eye, and three loads: 3,000 N upwards, 2,000 N forwards, 800 N sideways. Of the block, the 12 % that carry them best are left. The search leaves out overhangs beyond about 45 degrees, which spares nearly all supports; small ones of up to 2 mm remain around the eye. Coloured by the highest stress of the three loads; the slider brings the block back."""
    import build123d as bd
    side = bd.Polyline((-66, 0), (66, 0), (66, 20), (54, 92), (6, 92), (-66, 22), close=True); space = fk.cad(bd.Solid.extrude(bd.Face(bd.Wire(side.edges())), bd.Vector(0, 0, 88)), name="block").rotate(90, "x").move(0, 44, 0)
    at = [(x, y) for x in (-52, 52) for y in (-32, 32)]; put = lambda r, lo, hi: sum(fk.cylinder(r, hi - lo).move(x, y, (lo + hi) / 2) for x, y in at); rod = lambda r, n: fk.cylinder(r, n).rotate(90, "x").move(28, 0, 76)
    screws, feet, room, eye, pin = put(3.3, -10, 90), put(8, 0, 7), put(8.5, 7, 100), rod(13, 36), rod(7, 100); gap = fk.box(200, 16, 44).move(28, 0, 80); empty = [screws, room, pin, gap, rod(16, 100) - rod(16, 36)]
    t = fk.topology(space, "AlSi10Mg", keep=[feet, eye - gap], avoid=empty).fix(put(3.4, 0, 7)); at_pin = eye & pin.offset(.3); t.load(at_pin, force=(0, 0, 3000)); t.case().load(at_pin, force=(2000, 0, 0)); t.case().load(at_pin, force=(0, 800, 0))
    r = t.solve(volume=.12, h=h, symmetry="y", printed="+z"); rs = r.check(); print(r, *rs, sep="\n"); stress = fk.maximum(fk.maximum(rs[0].stress, rs[1].stress), rs[2].stress); high = max(q.p99 for q in rs); block = space - sum(empty[1:], empty[0]); rest = block & fk.plane("x", -68 + 1.36 * fk.param("block", 0, min=0, max=100, unit="%"))
    return (r.body | rest).color(fk.where(r.body.field < .05, fk.stress_colour(stress / high), GREY)).named("Bracket shaped by its loads")


def armadillo():
    """A stochastic lattice in a scan, as in github.com/zalo/StochasticLatticeGen: Voronoi cells around 500 random points on the surface, struts along their edges, and a net where their walls meet the surface (orange). Scan: Stanford 3D Scanning Repository."""
    scan = fk.mesh(ROOT / "examples/assets/armadillo.obj"); net = fk.voronoi(scan, 9.2, fk.param("radius", .55, min=.25, max=1.5, unit="mm"), seeds="surface", clip="conforming", relax=0, seed=7); return net.color(fk.where(scan.field > -1.6, (.95, .45, .1), (.42, .5, .58))).at((fk.pos[0], fk.pos[2], -fk.pos[1])).named("Armadillo as a stochastic lattice")


GREY, WARM = (.42, .50, .58), (.90, .40, .14)


def limb(rows):
    """A leg or an arm as a loft through ellipses (height, half width, half depth, shift). A scan would take its place: fk.mesh("scan.stl")."""
    import build123d as bd
    return bd.Solid.loft([bd.Wire([bd.Edge.make_ellipse(a, b, plane=bd.Plane((0, y, z)))]) for z, a, b, y in rows])


LEG = [(4, 20, 20, 0), (18, 33, 33, 0), (45, 42, 42.5, 0), (80, 47, 50, 2), (120, 51.5, 56, 5), (160, 54, 55, 5), (195, 55.5, 51, 2), (225, 56.5, 51, 0), (262, 57, 52, 0)]


def socket(parts=False):
    """A socket for a below-knee prosthesis that lets the skin breathe. The openings follow the surface, shrink towards the parts that carry load (rim, tendon shelf, base) and close there. A demonstration, not a medical device."""
    x, y, z = fk.pos; leg = fk.cad(limb(LEG), name="limb"); leg = leg.subtract(fk.ellipsoid(24, 9, 9).rotate(-12, "x").move(0, -56, 190), smooth=14).subtract(fk.ellipsoid(30, 8, 16).move(0, 58, 196), smooth=14)
    rim = 203 + fk.clip((x / 50) ** 2, 0, 1.2) * 34 - fk.clip(y / 50, 0, 1) ** 2 * 20; outside = leg.offset(4.5); foot = fk.cylinder(31, 18, round=2).move(0, 0, -3); shell = (outside.union(foot, smooth=16) - leg).intersect(fk.Body(z - rim).normalized(), round=2)
    shelf = fk.ellipsoid(34, 20, 17).move(0, -58, 190); room = fk.minimum(fk.minimum(rim - z, z - 40), shelf.field); bar = fk.param("bars", 3.2, min=2, max=7, unit="mm") + fk.ramp(room, 12, 34, 12, 0); holes = fk.openings(outside, 13, bar, depth=9, least=3.5, within=fk.box(200, 200, 230).move(0, 0, 135))
    bolts = sum(fk.cylinder(3.3, 60).move(18 * i, 18 * j, 0) for i in (-1, 1) for j in (-1, 1)); b = (shell - holes - bolts - fk.cylinder(5, 80)).color(fk.where(leg.field < .6, WARM, GREY)).named("Breathable prosthetic socket"); return (b, leg, bolts) if parts else b


def cushion():
    """The same socket with a soft lattice between skin and shell. Its Voronoi cells sit on the middle of the gap, so every strut stands upright on the skin, between a fine net against the skin (orange) and one on the shell. Use Section across X to look inside. A demonstration, not a medical device."""
    x, y, z = fk.pos; leg = fk.cad(limb(LEG), name="limb"); leg = leg.subtract(fk.ellipsoid(24, 9, 9).rotate(-12, "x").move(0, -56, 190), smooth=14).subtract(fk.ellipsoid(30, 8, 16).move(0, 58, 196), smooth=14); gap, wall = 7., 3.2
    rim = 203 + fk.clip((x / 50) ** 2, 0, 1.2) * 34 - fk.clip(y / 50, 0, 1) ** 2 * 20; top = lambda d: fk.Body(z - rim + d).normalized(); inner, outside = leg.offset(gap), leg.offset(gap + wall); foot = fk.cylinder(34, 18, round=2).move(0, 0, -6); shell = (outside.union(foot, smooth=16) - inner).intersect(top(0), round=1.5)
    room = fk.minimum(rim - z, z - 42); holes = fk.openings(outside, 15, 4 + fk.ramp(room, 10, 30, 12, 0), depth=10, least=4, within=fk.box(220, 220, 230).move(0, 0, 135)); bolts = sum(fk.cylinder(3.3, 60).move(18 * i, 18 * j, 0) for i in (-1, 1) for j in (-1, 1))
    lining = (inner.offset(.4) - leg) & top(5) & ~fk.plane("z", 3); r = fk.param("strut", .7, min=.4, max=1.3, unit="mm"); soft = fk.voronoi(lining, fk.ramp(z, 20, 200, 6.5, 8.5), r, clip="conforming", seeds=leg.offset(gap / 2), seed=1)
    return ((shell - holes - bolts).color(GREY) | (soft & lining.offset(.2) & inner.offset(.6)).color(fk.where(leg.field < 2.2, WARM, (.62, .70, .78)))).named("Socket with a cushioning lattice")


def cover(columns=False):
    """A calf-shaped cover for the tube of a prosthesis. Its whole wall is a spherene-style surface with only smooth edges. The cells are packed evenly on the middle of the wall, a little wider than it is thick, so that every one of them opens to both sides. It snaps on through the slit at the back."""
    x, y, z = fk.pos; calf = fk.cad(limb([(-30, 31, 32, -2), (0, 31, 33, 0), (40, 33, 36, 2), (90, 40, 46, 8), (150, 50, 58, 14), (200, 54, 62, 14), (245, 53, 57, 8), (280, 51, 52, 2), (310, 50, 50, 0)]), name="calf"); wall = 8
    tall = fk.Body(fk.maximum(z - 268 - 14 * fk.clip(y / 60, -1, 1), -z)).normalized(); sleeve = fk.Body(abs(calf.field + wall / 2) - wall / 2, *calf.extent()).intersect(tall, round=1.5); rim = fk.param("rim", 6, min=4, max=20, unit="mm"); back = lambda w: fk.box(w, 60, 400).move(0, 70, 0); solid = sleeve & (~tall.offset(-rim) | back(12))
    if columns: cell = fk.ramp(abs(z - 175), 20, 150, 13, 8); return ((fk.voronoi(sleeve, cell, fk.param("strut", 1., min=.6, max=1.8, unit="mm"), clip="conforming", seeds=calf.offset(-wall / 2), seed=2).union(solid, smooth=1) & sleeve.offset(.1)) - back(3)).color(fk.where(calf.field < 1.3 - wall, WARM, GREY)).named("Prosthetic cover with upright struts")
    s = fk.adaptive_surface(sleeve, fk.ramp(abs(z - 175), 20, 150, 15, 12), seed=2, seeds=calf.offset(-wall / 2)); net = fk.Body(s.wall(fk.param("wall", 1.4, min=1, max=3, unit="mm")).field, *sleeve.extent())
    return (net.union(solid, smooth=2).intersect(sleeve, round=1) - back(3)).connected(.8).color(GREY).named("Breathable prosthetic cover")


def struts():
    """The same cover as a stochastic lattice: Voronoi cells on the middle of the wall give struts that stand upright between a net on the inside (orange) and one on the outside."""
    return cover(columns=True)


def foot():
    """A soft foot for a machine that prints without supports: every strut of the foam stands within 45 degrees of upright (grey) or lies level as a bridge of at most 5.5 mm (orange). The arrangement is the one of 16 that the check of layers passes too. Not printed yet: for bridges of TPU, sources give anything from 4 to 20 mm, so print a small piece first."""
    z = fk.pos.z; r = fk.norm(fk.pos * (1, 1, 0)); base = (fk.cylinder(25, 3).move(0, 0, 1.5)).color((.30, .36, .42)); lid = ((fk.Body(fk.maximum((r - 17 - (z - 28)) * .7071, fk.maximum(28 - z, z - 33)), (-22, -22, 28), (22, 22, 33)) | fk.cylinder(22, 2).move(0, 0, 34)) - fk.cylinder(4, 5).move(0, 0, 33)).color((.30, .36, .42)); core = fk.cylinder(22, 26).move(0, 0, 15.5)
    f = fk.foam(core, 5, .55, seed=13, ends="closed", joins=base | lid, bridge=5.5); level = f.check.strut == 1; return ((f.struts.body(~level).color((.66, .72, .78)) | f.struts.body(level).color(WARM)) & core | base | lid).named("Machine foot, printed without supports")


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


def _shell(open_=False):
    o, skin, holes, hinge, sides, jaw, slit = _head(); wheel = hinge.solid & sides; net = fk.ribs(o, 21, fk.param("web", 1.6, min=1, max=3, unit="mm"), 8, "in", seed=3, kind="triangles")
    r = ((((net | holes.offset(3) | slit.offset(3)) - wheel) | (hinge & sides)) & skin) - holes - slit; r = r.color(fk.where(wheel.field < 0, FOLLOWS, fk.where(jaw.field < 0, STRAIGHT, GREY)))
    return (hinge.turned(r, fk.param("jaw", 0, min=0, max=25, unit="deg")) if open_ else r), skin - holes - slit


def head():
    """A costume head that breathes: straight triangular tubes lead through the wall everywhere. The jaw hangs on two spoked hinges made of the same material: they turn easily, but hold the jaw against every other movement. It opens by 25 degrees until its back edge meets the head; the slider shows that, and 0 is the shape to print. For flexible filament (TPU 95A)."""
    return _shell(True)[0].named("Breathable head with a flexing jaw")


def split():
    """The same head in two prints, apart. Along the seam the wall is solid, with a tongue on one side and a groove on the other, and pockets for magnets."""
    b, skin = _shell(); return fk.split(b, fk.plane("x", -44), within=skin, clearance=.2, magnets=(5, 2), spacing=70).exploded(60).named("Head in two prints")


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


MADE = dict.fromkeys(("socket", "cushion", "cover", "struts", "brace", "armadillo", "ball", "mouse", "pad", "foam", "contour"), "Nylon PA12") | dict.fromkeys(("head", "split", "knee", "finger", "fibres", "foot"), "TPU 95A")
if __name__ == "__main__":
  for f in (optimised, contour, mouse, bends, fibres, knee, finger, socket, cushion, cover, struts, foot, brace, armadillo, ball, arm, loaded, bracket, exchanger, pad, foam, duct, plate, head, split):
    if only and f.__name__ not in only: continue
    b = f(); n = b.save(out / f"{f.__name__}.3mf", title=b.name, metadata={"Description": f.__doc__, "material": MADE.get(f.__name__, "AlSi10Mg")}); print(f"{f.__name__:10} {n / 1e6:5.2f} MB  {b.mesh()}")
