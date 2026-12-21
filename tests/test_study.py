"""Stress, heat and effective stiffness against closed-form solutions."""
import math
import numpy as np
import pytest
import fieldkit as fk

STEEL = fk.Material("steel", 210e3, .3, 7.85, 235, 50, 12e-6)
near = lambda a, b, t: abs(a - b) <= t * abs(b)


def test_beam():
    b = fk.box(100, 10, 8); r = fk.study(b, STEEL).fix("-x").load("+x", force=(0, 0, -100)).solve()
    assert near(r.deflection, 100 * 100 ** 3 / (3 * 210e3 * 10 * 8 ** 3 / 12) + 1.2 * 100 * 100 / (210e3 / 2.6 * 80), .01)
    q = r.at([(0, 0, 3.999), (0, 0, 0), (0, 0, -3.999)]); assert near(q["stress"][0, 0], 46.875, .01) and near(q["stress"][2, 0], -46.875, .01) and abs(q["stress"][1, 0]) < .1
    w = np.linspace(-4.99, 4.99, 101); assert near(r.at(np.c_[0 * w, w, 0 * w])["stress"][:, 4].mean(), -1.5 * 100 / 80, .01)   # shear at half height: 3/2 of the mean, averaged over the width
    assert np.allclose(r.reactions[0], (0, 0, 100), atol=.5) and near(r.mass, 100 * 80 * 7.85e-3, 1e-3) and near(r.safety, 235 / r.max_stress, 1e-6)
    assert near(r.energy, .5 * 100 * abs(r.at([(49.99, 0, 0)])["displacement"][0, 2]), .01) and r.error["deflection"] < .01


@pytest.mark.parametrize("h", [1.6, 1., .7])
def test_thin_rod_at_an_angle(h):
    """A rod 1.25 to 2.9 cells thick that does not follow the grid"""
    d, l = 2., 40.; b = fk.cylinder(d / 2, l).rotate(37, "y").rotate(20, "z"); t, p = math.radians(37), math.radians(20); a = np.array([math.sin(t) * math.cos(p), math.sin(t) * math.sin(p), math.cos(t)]); side = np.array([-math.sin(p), math.cos(p), 0])
    s = fk.study(b, STEEL).fix(lambda q: q @ a < -l / 2 + .02); s.load(lambda q: q @ a > l / 2 - .02, force=a * 1000); u = s.solve(h, check=False).at(a[None] * (l / 2 - .01))["displacement"][0] @ a; assert near(u, 1000 * l / (210e3 * math.pi), .012 if h < 1.5 else .03)
    s.loads.clear(); s.load(lambda q: q @ a > l / 2 - .02, force=side); r = s.solve(h, check=False); u = r.at(a[None] * (l / 2 - .01))["displacement"][0] @ side; assert near(u, l ** 3 / (3 * 210e3 * math.pi / 4), .025 if h < 1.5 else .06)


def test_ring_under_pressure():
    """Lame's thick cylinder in plane strain: highest stress sits on the curved surface"""
    a, b = 5., 10.; ring = fk.cylinder(b, 4) - fk.cylinder(a, 8); r = fk.study(ring, STEEL).fix("+z", "n").fix("-z", "n").fix(lambda p: (np.abs(p[:, 1]) < .5) & (np.abs(p[:, 0]) > 9.9), "y").fix(lambda p: (np.abs(p[:, 0]) < .5) & (p[:, 1] > 9.9), "x").load(fk.cylinder(5.2, 10), pressure=10).solve(.8, check=False)
    t = np.linspace(0, 2 * np.pi, 100); p = np.c_[5.001 * np.cos(t), 5.001 * np.sin(t), 0 * t]; q = r.at(p); e, h = np.c_[np.cos(t), np.sin(t), 0 * t], np.c_[-np.sin(t), np.cos(t), 0 * t]; S = q["stress"]; T = np.stack([S[:, [0, 5, 4]], S[:, [5, 1, 3]], S[:, [4, 3, 2]]], 1); hoop, radial = np.einsum("ni,nij,nj->n", h, T, h), np.einsum("ni,nij,nj->n", e, T, e)
    assert near(hoop.mean(), 10 * (b * b + a * a) / (b * b - a * a), .015) and near(radial.mean(), -10, .06) and np.abs(hoop - hoop.mean()).max() < .05 * hoop.mean()
    assert near(np.einsum("ij,ij->i", q["displacement"], e).mean(), 10 * 1.3 / 210e3 * a * a / (b * b - a * a) * (.4 * a + b * b / a), .01)


def test_moment_and_pressure_balance():
    b = fk.cylinder(6, 60); r = fk.study(b, STEEL).fix("-z").load("+z", moment=(0, 0, 5000)).solve(1.5, check=False); J = math.pi * 6 ** 4 / 2; tw = r.at([(5.9, 0, 0)]); assert near(tw["displacement"][0, 1], 5000 * 30 / (210e3 / 2.6 * J) * 5.9, .02) and near(tw["stress"][0, 3], 5000 * 5.9 / J, .02)
    r = fk.study(fk.sphere(10) & fk.slab("z", -5, 20), STEEL).fix("-z").load(lambda p: p[:, 2] > -4.99, pressure=2).solve(1., check=False); assert near(r.reactions[0][2], 2 * math.pi * 75, .01) and np.abs(r.reactions[0][:2]).max() < 1


def test_volume_loads():
    r = fk.study(fk.box(10, 10, 200), STEEL).fix("-z", "n").fix(lambda p: (p[:, 2] < -99.99) & (np.hypot(p[:, 0], p[:, 1]) < 3), "xy").gravity().solve(2.5, check=False, tol=1e-5); assert near(r.at([(0, 0, -80)])["stress"][0, 2], -7850e-9 * 9.81 * 180, .002)
    disc = fk.cylinder(100, 4) - fk.cylinder(20, 9); r = fk.study(disc, STEEL).fix(lambda p: (np.hypot(p[:, 0], p[:, 1]) > 99.9) & (np.abs(p[:, 2]) < .5), "z").fix(lambda p: (np.abs(p[:, 1]) < 2) & (p[:, 0] > 99), "y").fix(lambda p: (np.abs(p[:, 0]) < 2) & (p[:, 1] > 99), "x").spin(3000).solve(3., check=False)
    w = 3000 * 2 * math.pi / 60; exact = 7850 * w * w / 4 * (3.3 * .1 ** 2 + .7 * .02 ** 2) * 1e-6; assert near(r.at([(20.05, .0, 0)])["stress"][0, 1], exact, .03)


def test_heat_makes_stress():
    b = fk.box(40, 10, 10); free = fk.study(b, STEEL).fix("-x", "x").fix("-y", "y").fix("-z", "z").heat(100).solve(2., check=False); assert near(free.at([(19.99, 0, 0)])["displacement"][0, 0], 40 * 12e-4, .002) and free.max_stress < .5
    held = fk.study(b, STEEL).fix("-x", "x").fix("+x", "x").fix("-y", "y").fix("-z", "z").heat(100).solve(2., check=False); assert near(held.at([(0, 0, 0)])["stress"][0, 0], -210e3 * 12e-4, .002)
    t = fk.heat(b, STEEL).hold("-x", 20).load("+x", 10).solve(2.); assert near(t.at([(20, 0, 0)])[0], 20 + 10 * 40 / (.05 * 100), .001) and near(t.flows[0], 10, .001) and near(float(fk.body(t.temperature)(np.zeros((1, 3)))[0]), 60, .01)
    grad = fk.study(b, STEEL).fix("-x", "x").fix("-y", "y").fix("-z", "z").heat(t.temperature - 20).solve(2., check=False); assert near(grad.at([(19.99, 0, 0)])["displacement"][0, 0], 40 * 40 * 12e-6, .01)
    c = fk.heat(b, STEEL).cool("-x", 1000, 20).source(5).solve(2.); assert near(c.at([(-20, 0, 0)])[0], 20 + 5 / (1000e-6 * 100), .002) and near(c.at([(20, 0, 0)])[0], 20 + 5 / .1 + 5 * 40 / 2 / (.05 * 100), .002)


def test_imposed_displacement_and_springs():
    b = fk.box(50, 10, 10); r = fk.study(b, STEEL).fix("-x", "x").fix("-y", "y").fix("-z", "z").fix("+x", "x", move=(.05, 0, 0)).solve(2.5, check=False); assert near(r.at([(0, 0, 0)])["stress"][0, 0], 210, .001) and near(r.reactions[3][0], 21000, .001)
    r = fk.study(b, STEEL).spring("-x", 1000).load("+x", force=(100, 0, 0)).solve(2.5, check=False); assert near(r.at([(-25, 0, 0)])["displacement"][0, 0], .1, .002)


def test_two_materials_and_graded():
    hard, soft = STEEL.but(nu=0.), STEEL.but(E=70e3, nu=0.); b = fk.box(60, 10, 10); r = fk.study(b, [(fk.box(60, 30, 30).move(-30, 0, 0), hard), (b, soft)]).fix("-x", "x").fix("-y", "y").fix("-z", "z").load("+x", force=(1000, 0, 0)).solve(2.5, check=False); assert near(r.at([(29.99, 0, 0)])["displacement"][0, 0], 10 * 30 / 210e3 + 10 * 30 / 70e3, .015) and near(r.mass, 6000 * 7.85e-3, .001)
    r = fk.study(b, hard, scale=fk.where(fk.x < 0, 1, .5)).fix("-x", "x").fix("-y", "y").fix("-z", "z").load("+x", force=(1000, 0, 0)).solve(2.5, check=False); assert near(r.at([(29.99, 0, 0)])["displacement"][0, 0], 10 * 90 / 210e3, .015) and near(r.at([(20, 0, 0)])["stress"][0, 0], 10, .005)


def test_effective_stiffness():
    plates = fk.body(abs(fk.fract(fk.z / 4 + .5) - .5) * 4 - 1); e = fk.effective(plates, 4, STEEL, 16); assert near(e.fill, .5, 1e-6) and near(e.matrix[0, 0], .5 * 210e3 / .91, 1e-6) and e.matrix[2, 2] < 1 and e.soft
    e = fk.effective(fk.gyroid(8, .8), 8, STEEL); assert np.ptp(e.E) < 1e-3 * e.E[0] and near(e.fill, .305, .01) and .1 < e.E[0] / 210e3 < .13 and near(e.along((1, 1, 1)) / e.E[0], 1.12, .05)
    coarse = fk.effective(fk.gyroid(8, .8), 8, STEEL, 16); assert near(coarse.E[0], e.E[0], .01) and near(e.k, 50 * .2, .2)
    with pytest.raises(ValueError, match="does not repeat"): fk.effective(fk.gyroid(8, .8), 7)
    # a block of the lattice behaves like a block of the homogenised material
    solid = fk.study(fk.box(32, 32, 32), e.material()).fix("-z").load("+z", force=(0, 0, -1000)).solve(4., check=False); real = fk.study(fk.gyroid(8, .8) & fk.box(32, 32, 32), STEEL).fix("-z").load("+z", force=(0, 0, -1000)).solve(.5, check=False); assert near(solid.energy, real.energy, .15)


def test_results_drive_a_design(tmp_path):
    b = fk.box(60, 20, 10); s = fk.study(b, STEEL).fix("-x").load("+x", force=(0, 0, -200)); r = s.solve(check=False); wall = fk.ramp(r.stress, 5, 60, .6, 2.); part = b.shell(1.) | (fk.gyroid(8, wall) & b); part.save(tmp_path / "a.3mf"); assert fk.load(tmp_path / "a.3mf")[0].measure()["volume"] > 0
    q = np.array([(-25., 0, 4), (0, 0, 4), (20, 5, -4)]); assert np.allclose(fk.body(r.stress)(q), r.at(q)["von_mises"], rtol=.08); assert np.allclose([fk.body(c)(q) for c in r.displacement], r.at(q)["displacement"].T, atol=.02 * r.deflection)
    d = r.deformed(fk.param("deform", 0, min=0, max=200)); d.save(tmp_path / "d.3mf"); assert "deform" in fk.load(tmp_path / "d.3mf")[0].params
    r.preview(tmp_path / "p.png", views="iso", size=200); assert set(r.summary()) >= {"max_stress", "deflection", "safety", "notes"} and "MPa" in repr(r)


def test_cad_faces_loose_pieces_and_mistakes():
    bd = pytest.importorskip("build123d"); p = bd.Box(40, 20, 10) - bd.Cylinder(4, 20); f = p.faces().sort_by(bd.Axis.X); part = fk.cad(p); hole = [q for q in p.faces() if q.geom_type == bd.GeomType.CYLINDER]
    r = fk.study(part, STEEL).fix(f[0]).load(hole, force=(500, 0, 0), bearing=True).solve(check=False); n = [i for i in range(len(p.faces())) if fk.study(part)._pick(fk.study(part)._surface(2.), (part, i)).sum() and abs(fk.study(part)._surface(2.).p[fk.study(part)._pick(fk.study(part)._surface(2.), (part, i))][:, 0] + 20).max() < .01]; assert len(n) == 1 and np.allclose(r.reactions[0], (-500, 0, 0), atol=3)
    assert near(fk.study(part, STEEL).fix((part, n[0])).load(hole, force=(500, 0, 0), bearing=True).solve(r.h, check=False).deflection, r.deflection, .01)
    two = fk.box(20, 10, 10) | fk.sphere(3).move(20, 0, 0); r = fk.study(two, STEEL).fix("-x").load(lambda p: np.abs(p[:, 0] - 10) < .01, force=(100, 0, 0)).solve(1., check=False); assert r.info["loose"] == 1 and near(r.info["loose_volume"], 113.1, .02) and any("loose" in q for q in r.notes)
    b = fk.box(20, 10, 10)
    for make, text in ((lambda: fk.study(b).load("+x", force=(1, 0, 0)).solve(), "not held anywhere"), (lambda: fk.study(b).fix("-x", "x").load("+x", force=(1, 0, 0)).solve(), "not held completely"), (lambda: fk.study(b, "mithril"), "unknown material"), (lambda: fk.study(b).fix("-x").solve(), "no load"), (lambda: fk.study(b).fix("up"), "not a side"), (lambda: fk.study(b).fix("-x", "abc"), "axes"), (lambda: fk.study(b).fix("-x").load("+x"), "give one of"), (lambda: fk.study(b).fix("-x").load(fk.sphere(1), force=(1, 0, 0)).solve(), "cut away")):
        with pytest.raises(ValueError, match=text):
            q = make(); q.load("+x", force=(1, 0, 0)).solve()


def test_support_forces_balance_the_load():
    """Slender parts: a solution that is good in energy can still have support forces that are far off, so equilibrium is made exact"""
    b = fk.box(100, 5, 5); r = fk.study(b, "AlSi10Mg").fix("-x").load("+x", force=(3, 0, -200)).solve(1.25, check=False); assert np.allclose(r.reactions[0], (-3, 0, 200), atol=1e-3)
    s = fk.study(b, "AlSi10Mg").fix("-x").fix("+x").load(lambda p: (np.abs(p[:, 0] + 25) < 2) & (p[:, 2] > 2.49), force=(0, 0, -200)); r = s.solve(1.25, check=False)
    assert np.allclose(sum(r.reactions), (0, 0, 200), atol=1e-3) and near(r.reactions[0][2], 200 * 75 ** 2 * (3 * 25 + 75) / 100 ** 3, .01)   # clamped at both ends, load at a quarter
    with pytest.warns(UserWarning, match="stopped after"): s._prepare(1.25)[1].solve(0, 1e-9, 5)


def test_threads(tmp_path):
    """The threads of the solver must neither get stuck when there are more of them than processors, nor be more than the process may use"""
    import os, subprocess, sys
    run = lambda code, **e: subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=240, env=os.environ | e, check=True).stdout.split()
    code = "import fieldkit as fk\ns = fk.study(fk.box(30, 10, 10), 'PLA').fix('-x').load('+x', force=(0, 0, -10))\nprint(*[s.solve(h=1., check=False).deflection for _ in range(25)])"
    many = np.array(run(code, FIELDKIT_THREADS=str(3 * os.cpu_count())), float); one = np.array(run(code, FIELDKIT_THREADS="1"), float); assert np.allclose(many, one, rtol=1e-3)
    if hasattr(os, "sched_setaffinity"): e = {k: v for k, v in os.environ.items() if k != "FIELDKIT_THREADS"}; assert subprocess.run([sys.executable, "-c", "import os; os.sched_setaffinity(0, {min(os.sched_getaffinity(0))}); from fieldkit import native; print(native.L.fk_threads())"], capture_output=True, text=True, env=e, check=True).stdout.split() == ["1"]


def test_a_load_on_a_loose_piece_is_an_error():
    b = fk.box(10) | fk.box(10).move(30, 0, 0)
    with pytest.raises(ValueError, match="loose piece"): fk.study(b, "PLA", h=1).fix("-x").load("+x", force=(0, 0, -1)).solve(check=False)
    assert fk.study(b, "PLA", h=1).fix("-x").load("+z", force=(0, 0, -1)).solve(check=False).info["loose"] == 1   # half of it is still there
