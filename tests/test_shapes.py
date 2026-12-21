"""Shapes against independent geometry: distances to densely sampled surfaces, closed-form volumes, and numpy evaluation of the same graph."""
import math
import numpy as np, pytest
import fieldkit as fk
from fieldkit import graph as G
from scipy.spatial import cKDTree

R = np.random.default_rng(0)
EXACT = {   # body, volume; None: not known in closed form
    "box": (lambda: fk.box(20, 10, 6), 1200), "round box": (lambda: fk.box(20, 10, 6, round=2), None), "sphere": (lambda: fk.sphere(7), 4 / 3 * math.pi * 343), "cylinder": (lambda: fk.cylinder(5, 12), math.pi * 300), "round cylinder": (lambda: fk.cylinder(5, 12, round=1.5), None),
    "cone": (lambda: fk.cone(6, 2, 10), math.pi * 10 / 3 * (36 + 12 + 4)), "sharp cone": (lambda: fk.cone(6, 0, 10), math.pi * 120), "capsule": (lambda: fk.capsule((-5, 0, 1), (4, 3, 2), 2), None), "torus": (lambda: fk.torus(8, 2), 2 * math.pi ** 2 * 8 * 4),
    "ngon": (lambda: fk.ngon(6, 5).extrude(4), 1.5 * math.sqrt(3) * 25 * 4), "concave polygon": (lambda: fk.polygon([(0, 0), (10, 0), (10, 3), (4, 3), (4, 9), (0, 9)]).extrude(5), (30 + 24) * 5), "polygon other way": (lambda: fk.polygon([(0, 0), (10, 0), (10, 3), (4, 3), (4, 9), (0, 9)][::-1]).extrude(5), 270), "rectangle": (lambda: fk.rectangle(8, 5, round=1).extrude(3), (40 - 4 + math.pi) * 3),
    "revolved": (lambda: fk.circle(2).revolve(8), 2 * math.pi ** 2 * 8 * 4), "extruded up": (lambda: fk.circle(3).extrude(7, center=False), math.pi * 63), "rotated": (lambda: fk.box(12, 8, 4).rotate(33, (1, 2, 3), about=(1, 0, 2)), 384), "moved": (lambda: fk.cylinder(3, 5).move(4, -2, 9), math.pi * 45), "mirrored": (lambda: fk.box(4, 5, 6).move(8, 0, 0).mirror("x", 1), 120), "both sides": (lambda: fk.box(4, 5, 6).move(8, 0, 0).mirror("x", 1, both=True), 240),
    "scaled": (lambda: fk.box(4, 5, 6).scale(1.5), 120 * 1.5 ** 3), "pattern": (lambda: fk.box(4, 5, 6).move(3, 0, 0).pattern(9, (6, 0, 0)), 9 * 120), "slanted pattern": (lambda: fk.sphere(2).pattern(7, (3, 4, 0)), 7 * 4 / 3 * math.pi * 8), "grid": (lambda: fk.sphere(2).move(0, 1, 0).pattern((6, 5, 2), (5, 5, 5)), 60 * 4 / 3 * math.pi * 8), "polar": (lambda: fk.box(3, 2, 4).move(9, 3, 0).polar(11), 11 * 24), "polar x": (lambda: fk.sphere(1.5).move(1, 6, 2).polar(7, "x"), 7 * 4 / 3 * math.pi * 1.5 ** 3), "few polar": (lambda: fk.box(3, 2, 4).move(9, 3, 0).polar(3), 72)}


@pytest.mark.parametrize("name", EXACT)
def test_exact_distance(name):
    make, vol = EXACT[name]; b = make(); m = b.mesh(.12); assert m.closed(); size = float((m.verts.max(0) - m.verts.min(0)).max())
    if vol: assert m.volume == pytest.approx(vol, rel=2e-3)
    f = m.verts[m.tris]; a = np.linalg.norm(np.cross(f[:, 1] - f[:, 0], f[:, 2] - f[:, 0]), axis=1); i = R.choice(len(a), 400000, p=a / a.sum()); u = R.dirichlet((1, 1, 1), len(i)); s = (f[i] * u[..., None]).sum(1)
    p = R.uniform(m.verts.min(0) - .3 * size, m.verts.max(0) + .3 * size, (20000, 3)); t = cKDTree(s).query(p, workers=-1)[0]; d = b(p); inside = "pattern" in name or name in ("grid", "polar", "polar x", "few polar", "both sides"); k = t > .6
    if inside: k &= d > 0
    assert np.abs(np.abs(d[k]) - t[k]).max() < .05 + .002 * size


@pytest.mark.parametrize("make", [lambda: fk.box(10, 8, 6).union(fk.sphere(4).move(5, 0, 3), round=1), lambda: fk.box(10).subtract(fk.cylinder(3, 20), chamfer=1), lambda: fk.box(10).intersect(fk.sphere(6), smooth=1), lambda: fk.box(30, 4, 4).twist(6), lambda: fk.box(30, 4, 4).bend(20), lambda: fk.ellipsoid(3, 5, 8), lambda: fk.strut_lattice("octet", 5, .5) & fk.box(12), lambda: fk.gyroid(6, .8) & fk.sphere(8),
                                  lambda: fk.tpms("split_p", (6, 8, 7), density=.3) & fk.box(12), lambda: fk.strut_lattice("diamond", 6, .6) & fk.box(12), lambda: fk.box(10).warp(fk.vector(fk.noise(5, 3), 0, 0), 2), lambda: fk.gyroid(5, .7, space=fk.cylindrical(12, 5)) & (fk.cylinder(12, 10) - fk.cylinder(6, 11)), lambda: fk.box(8).morph(fk.sphere(5), fk.ramp(fk.z, -4, 4)), lambda: (fk.gyroid(6, .8) & fk.sphere(8)).normalized()])
def test_native_equals_numpy_and_closed(make):
    b = make(); m = b.mesh(.25); assert m.closed(); lo, hi = b.box(); p = R.uniform(lo - 1, hi + 1, (30000, 3)); d, e = b(p), G.run(np, [b.field], {"pos": p})[0]; ok = np.isfinite(e); assert ok.mean() > .999 and np.abs(d[ok] - e[ok]).max() < 2e-3
    q = R.uniform(lo - 5, hi + 5, (200000, 3)); q = q[b(q) < 0]; assert ((q >= lo - 1e-4) & (q <= hi + 1e-4)).all()   # the box never cuts the body


def test_rounds_are_true_fillets():
    a, b = fk.box(20, 20, 4).move(0, 0, -2), fk.box(4, 20, 20).move(0, 0, 10); f = a.union(b, round=3); p = np.array([[2 + 3 - 3 * math.cos(t), 0, 3 - 3 * math.sin(t)] for t in np.linspace(.1, 1.47, 9)]); assert np.abs(f(p)).max() < 1e-4
    g = fk.box(20).intersect(fk.plane("x", 6), round=2); assert abs(g((6, 0, 0))) < 1e-5 and abs(g((4 + 2 * math.sqrt(.5), 0, 8 + 2 * math.sqrt(.5)))) < 1e-4


@pytest.mark.parametrize("kind", list(fk.TPMS))
def test_wall_thickness_and_density(kind):
    b = fk.tpms(kind, 10, .6) & fk.box(20); t = b.thickness(6000); assert .45 < t["median"] < .75, t
    v = (fk.tpms(kind, 10, density=.25) & fk.box(20)).mesh(.2).volume / 8000; assert v == pytest.approx(.25, abs=.02)


@pytest.mark.parametrize("kind", [*fk.FOLDED, "diamond"])
def test_struts_repeat_and_match_plain_segments(kind):
    from fieldkit.lattice import FOLDED, OPEN, _around
    from itertools import permutations, product
    b = fk.strut_lattice(kind, 8, .7); p = R.uniform(-9, 9, (4000, 3)); assert np.abs(b(p) - b(p + [8, -8, 16])).max() < 1e-4; c = fk.strut_lattice(kind, (8, 8, 8), .7); assert np.abs(b(p) - c(p)).max() < 1e-4   # folded and written-out forms agree
    if kind in FOLDED:
        S = [(np.array(a)[list(q)] * s, np.array(e)[list(q)] * s) for a, e in FOLDED[kind] for q in permutations(range(3)) for s in map(np.array, product((1, -1), repeat=3))]; u = p / 8 - np.round(p / 8); d = np.full(len(p), 9.)
        for a, e in S:
            for o in product((-1, 0, 1), repeat=3): v = u - a - o; w = e - a; t = np.clip(v @ w / (w @ w), 0, 1); d = np.minimum(d, np.linalg.norm(v - t[:, None] * w, axis=1))
        assert np.abs(b(p) - (d * 8 - .7)).max() < 1e-4


def test_grading_and_parameters():
    w = fk.param("wall", .8, min=.2, max=3); r = fk.param("r", 6.); b = fk.sphere(r).shell(w) | (fk.gyroid(4, fk.ramp(fk.z, -5, 5, .4, 1.4)) & fk.sphere(r)); v0 = b.mesh(.15).volume; c = b.set(wall=1.6, r=8); assert c.mesh(.15).volume > v0 * 1.8 and b.mesh(.15).volume == v0 and c.params["r"]["value"] == 8 and np.allclose(c.mesh(.15).verts.max(0), 8, atol=.05)
    with pytest.raises(KeyError): b.set(nope=1)


def test_measure():
    m = (fk.box(10, 20, 30).move(1, 2, 3)).measure(.5); assert m["volume"] == pytest.approx(6000, rel=1e-5) and m["area"] == pytest.approx(2200, rel=1e-4) and np.allclose(m["centroid"], (1, 2, 3), atol=1e-4) and np.allclose(np.diag(m["inertia"]), 6000 / 12 * np.array([400 + 900, 100 + 900, 100 + 400]), rtol=1e-4)
    assert fk.sphere(5).clearance(fk.sphere(3).move(10, 0, 0)) == pytest.approx(2, abs=.02) and fk.box(10).section("z", 1)["area"] == pytest.approx(100, rel=.01)
    assert fk.sphere(10).shell(1.2).thickness(4000)["median"] == pytest.approx(1.2, abs=.02)


def test_errors_are_clear():
    with pytest.raises(ValueError, match="no end"): fk.gyroid(5, 1).mesh()
    with pytest.raises(ValueError, match="empty"): (fk.sphere(1) & fk.sphere(1).move(9, 0, 0)).mesh()
    with pytest.raises(ValueError, match="one of"): fk.box(3).union(fk.box(2), round=1, smooth=1)


@pytest.mark.parametrize("h", [.1, .12, .25, 1.])
def test_edges_on_the_sampling_grid(h):   # the mesher simplifies the graph per block; gradients at its border must not see the difference
    b = fk.polygon([(0, 0), (10, 0), (10, 3), (4, 3), (4, 9), (0, 9)]).extrude(5) | fk.box(3).move(20, 0, 0); m = b.mesh(h); assert np.abs(b(m.verts)).max() < 1e-4 and m.volume == pytest.approx(297, rel=1e-4)


def test_thin_walls_of_a_large_part():
    """Half a millimetre in a part of 800 mm: the thickness is right, sharp edges do not count as walls, and the picture has no holes"""
    b = fk.box(800, 500, 300, round=20).shell(.5); t = b.thickness(4000); assert t["min"] == pytest.approx(.5, abs=.01) and t["median"] == pytest.approx(.5, abs=.01)
    wedge = fk.polygon([(0, 0), (40, 0), (0, 40)]).extrude(20); assert wedge.thickness(4000)["min"] > 15
    tube = fk.cylinder(20, 800).rotate(90, "y") - fk.cylinder(19.3, 900).rotate(90, "y"); dark = lambda **k: float((np.asarray(tube.preview(views=("front",), **k).convert("L")) < 225).mean()); assert dark() == pytest.approx(dark(h=.6), rel=.03)
