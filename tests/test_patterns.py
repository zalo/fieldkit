"""Surfaces and patterns without a repeating cell: adaptive minimal surfaces, openings, ribs."""
import numpy as np
import pytest
import fieldkit as fk


def test_adaptive_surface():
    b = fk.box(36, 36, 36); s = fk.adaptive_surface(b, 9, seed=2); q = s.check()
    assert q["curvature"] < .65 and abs(q["even"] - .6) < .02   # a Schwarz P surface given by its usual formula has .47, balls have 2; a gyroid has .52 for `even`
    assert all(q[f"side {i}"][1] > .99 for i in (0, 1))   # two spaces, each in one piece
    m = s.wall(density=.3).measure(.4); assert abs(m["volume"] / 36 ** 3 - .3) < .015
    p = np.random.default_rng(0).uniform(-18, 18, (20000, 3)); a, c, w = s.side(0, .4)(p) < 0, s.side(1, .4)(p) < 0, s.wall(.8)(p) < 0; assert not (a & c).any() and (a | c | w).mean() > .999 and not (a & w).any()
    t = s.wall(.8).thickness(4000); assert .7 < t["median"] < .9
    assert np.array_equal(fk.adaptive_surface(b, 9, seed=2).cells[0], s.cells[0])   # repeatable


def test_adaptive_cells_follow_a_field():
    s = fk.adaptive_surface(fk.box(60, 24, 24), fk.ramp(fk.x, -30, 30, 5, 12)); p, d = s.cells; left, right = (np.abs(p[:, 0] - x) < 6 for x in (-22, 22)); assert left.sum() > 3 * right.sum() and (s.low, s.high) == pytest.approx((5, 12), abs=.1)
    w = s.wall(.6); m = w.mesh(.3).measure()["volume"]; assert (w & ~fk.plane("x", 0)).measure(.3)["volume"] < .4 * m
    with pytest.raises(ValueError): fk.adaptive_surface(fk.box(10, 10, 10), fk.x)
    with pytest.raises(ValueError, match="larger cells"): fk.adaptive_surface(fk.box(500, 500, 500), 1.)


def test_adaptive_in_a_thin_wall():
    """Bodies whose box is mostly empty, and not a cube"""
    b = fk.cylinder(30, 60) - fk.cylinder(25, 70); s = fk.adaptive_surface(b, 10); q = s.check(); assert q["curvature"] < .9; w = s.wall(1.2); v = w.mesh(.6).verts; assert b(v).max() < .3


def test_openings():
    b = fk.sphere(30); h = fk.openings(b, 10, 2, depth=6); w = b.shell(3) - h; n = len(h.centres); assert abs(n / (4 * np.pi * 900 / 86.6) - 1) < .15
    out = h.centres / np.linalg.norm(h.centres, axis=1)[:, None]; assert np.abs(np.linalg.norm(h.centres, axis=1) - 30).max() < .05 and (w(out * 28.5) > 1).all()   # each centre is open
    share = w.measure(.6)["volume"] / b.shell(3).measure(.6)["volume"]; assert .3 < share < .6
    f = fk.openings(b, 10, fk.ramp(fk.z, -20, 0, 14, 2), depth=6, least=2); low = out[out[:, 2] < -.75] * 28.5; assert ((b.shell(3) - f)(low) < 0).all()   # wide bars close the holes


def test_ribs_stand_on_one_side():
    b = fk.box(60, 60, 4, round=1); r = fk.ribs(b, 12, 1.5, 5, within="+z"); m = r.mesh(.4); assert m.verts[:, 2].min() > 1.7 and m.verts[:, 2].max() == pytest.approx(7, abs=.05) and np.abs(m.verts[:, :2]).max() < 30.05
    p = m.verts[(m.verts[:, 2] > 2.5) & (m.verts[:, 2] < 6.5)]; g = r.normals(p); assert np.percentile(np.abs(g[:, 2]), 95) < .05   # upright
    t = r.thickness(4000); assert 1.3 < t["median"] < 1.8


def test_connected():
    b = fk.box(20, 20, 20); loose = fk.sphere(2).move(14, 0, 0) | fk.sphere(1.5).move(0, 13, 3); c = ((b | loose) - fk.sphere(4)).connected(.5); assert c.dropped[0] == 2 and c.dropped[1] == pytest.approx(4 / 3 * np.pi * (8 + 3.375), rel=.1)
    p = np.random.default_rng(0).uniform(-16, 16, (20000, 3)); assert np.array_equal(c(p) < 0, (b - fk.sphere(4))(p) < 0) and b.connected(.5) is b   # the hollow stays


def test_study_of_a_coloured_body():
    """Colours are further outputs of the graph; they once made the solver write past the end of an array"""
    b = fk.box(40, 10, 10); f = lambda q: fk.study(q, "PLA").fix("-x").load("+x", force=(0, 0, -5)).solve(2, check=False).deflection; assert f(b) == f(b.color((.2, .4, .8))) == f(b.color(fk.where(fk.x < 0, (1., 0, 0), (0, 0, 1.))))


def test_triangle_ribs_close():
    """Ribs between neighbours: nothing ends free, so every pocket but the one outside is a triangle"""
    from scipy.ndimage import label
    b = fk.box(60, 60, 4, round=1); r = fk.ribs(b, 13, 1.5, 5, within="+z", kind="triangles"); g = np.linspace(-30, 30, 601); P = np.stack(np.meshgrid(g, g, [4.5], indexing="ij"), -1).reshape(-1, 3); n, k = label((r(P) < 0).reshape(601, 601)); assert k == 1
    holes, k = label(~(n > 0)); size = np.bincount(holes.ravel())[1:]; edge = np.unique(np.concatenate([holes[0], holes[-1], holes[:, 0], holes[:, -1]])); inner = [i for i in range(1, k + 1) if i not in edge and size[i - 1] > 50]; assert len(inner) > 20
    for i in inner:   # a triangle fills at most half of the smallest parallelogram around it; its area is that of the hull of its three farthest corners
        q = np.argwhere(holes == i).astype(float); a = q[((q - q.mean(0)) ** 2).sum(1).argmax()]; c = q[((q - a) ** 2).sum(1).argmax()]; e = c - a; d = q - a; w = np.abs(d[:, 0] * e[1] - d[:, 1] * e[0]); assert w.max() / 2 > .75 * len(q)   # about .8 with corners rounded by the ribs; a pocket with four sides gives half


def test_honeycomb():
    h = fk.honeycomb(10, 1.); p = np.random.default_rng(0).uniform(-30, 30, (200000, 3)); assert (h(p) < 0).mean() == pytest.approx(1 - .9 ** 2, abs=.004)
    assert h([(0, 0, 0), (5, 0, 3), (10, 0, 7), (5, 10 * 3 ** .5 / 2, 0)]) == pytest.approx([4.5, -.5, 4.5, 4.5], abs=1e-4)
    bd = pytest.importorskip("build123d")
    f = max(bd.Cylinder(17, 30).faces(), key=lambda f: f.area); m = fk.cells_on(f, (6, 6 * 3 ** .5, 3), layers=1, side="out"); b = fk.honeycomb(m, .8); t = b.thickness(4000); assert .7 < t["median"] < .9 and b.mesh(.4).closed()


def test_ribs_stay_whole_on_tight_curves():
    ear = fk.ellipsoid(25, 35, 56).redistance(1.5); r = fk.ribs(ear, 21, 1.6, 8, "in", seed=3, kind="triangles") & ear.shell(8); m = r.mesh(.5); assert m.pieces() == 1
    ball = fk.sphere(60); b = fk.ribs(ball, 21, 1.6, 6, "in", kind="triangles"); assert b.thickness()["median"] == pytest.approx(1.55, abs=.08)   # as thick as asked, a little less towards the middle


def test_print_mesh_shows_thin_walls(tmp_path):
    W = fk.box(150, 100, 60, round=20).shell(6); b = W & fk.ribs(fk.box(150, 100, 60, round=20), 16, .8, 6, "in", kind="triangles"); assert b.mesh().pieces() > 1
    m = b.print_mesh(); assert m.pieces() == 1 and m.closed(); b.save(tmp_path / "a.3mf"); d = fk.load(tmp_path / "a.3mf"); assert len(d.bodies) == 1
    two = fk.box(10) | fk.box(10).move(30, 0, 0); assert two.print_mesh().pieces() == 2 and two.print_mesh().h == fk.file._coarse(two, None)   # separate on purpose


def test_adaptive_surface_on_the_middle_of_a_wall():
    ball = fk.sphere(40); wall = ball.shell(8); s = fk.adaptive_surface(wall, 15, seeds=ball.offset(-4), seed=1); r = np.linalg.norm(s.cells[0], axis=1); assert np.allclose(r, 36, atol=.1); b = s.wall(1.4); assert b.print_mesh().pieces() == 1
    n = np.random.default_rng(0).normal(size=(20000, 3)); n /= np.linalg.norm(n, axis=1, keepdims=True); shut = np.any([b(n * q) < 0 for q in np.linspace(31.8, 40.2, 40)], axis=0); assert .25 < 1 - shut.mean() < .6   # cells open to both sides
    from scipy.spatial import cKDTree
    d = cKDTree(s.cells[0]).query(s.cells[0], 2)[0][:, 1]; assert d.min() > .6 * 15 and np.std(d) < .12 * d.mean()   # and are evenly spread


def test_openings_from_one_side():
    b = fk.box(60, 60, 20); v = 60 * 60 * 20; o = fk.openings(b, 12, 3, depth=8, within="+z"); c = b - o; gone = v - c.measure(.5)["volume"]; assert .35 * 60 * 60 * 8 < gone < .7 * 60 * 60 * 8
    g = np.random.default_rng(0).uniform((-30, -30, -10), (30, 30, 10), (20000, 3)); assert not (o(g[g[:, 2] < 1.9]) < 0).any() and (o(g[g[:, 2] > 2.1]) < 0).mean() > .3
    r = fk.ribs(b, 14, 1.5, 6, "in", within="+z").mesh(.5).verts; assert r[:, 2].min() == pytest.approx(4, abs=.25) and r[:, 2].max() < 10.1


def test_measure_sees_thin_walls():
    """Walls much thinner than the usual cells: the volume has to come out all the same, or a part weighs half of what it does"""
    b = fk.ribs(fk.sphere(60), 14, .4, 5, "in", kind="triangles"); fine = b.mesh(.2).volume; q = b.measure(); assert b.mesh().volume < .5 * fine and abs(q["volume"] - fine) < .02 * fine and q["error"]["volume"] < .1 * fine
    assert fk.box(10).measure()["h"] == fk.box(10).mesh().h   # nothing to refine


def test_zones_set_the_density():
    a, c = fk.box(20).move(-10, 0, 0), fk.box(20).move(10, 0, 0); f = fk.gyroid(5, density=fk.zones([(a, .2)], other=.5)) & fk.box(40, 20, 20)
    assert (f & a).mesh(.2).volume / 8000 == pytest.approx(.2, abs=.01) and (f & c).mesh(.2).volume / 8000 == pytest.approx(.5, abs=.01)
    p = np.array([(-15, 0, 0), (-1, 0, 0), (0, 0, 0), (1, 0, 0), (15, 0, 0)], "f4"); read = lambda v: fk.Body(fk.lift(v))(p)
    assert np.allclose(read(fk.zones([(a, 1.)], other=3., blend=4)), [1, 1.5, 2, 2.5, 3]) and np.allclose(read(fk.zones([(a, 1.), (fk.box(60), 2.)], other=3.))[[0, 4]], [1, 2])   # the first one decides


@pytest.mark.parametrize("kind", list(fk.TPMS))
def test_density_as_a_parameter(kind):
    live = fk.tpms(kind, 10, density=fk.param("d", .3, min=.1, max=.8)) & fk.box(20)
    for d in (.15, .3, .7): assert live.set(d=d).mesh(.2).volume / 8000 == pytest.approx(d, abs=.02)


def test_voronoi_around_own_points():
    p = np.random.default_rng(0).uniform(-14, 14, (60, 3)); b = fk.voronoi(fk.box(20), 7, .5, seeds=p, clip="conforming"); assert len(b.graph[1]) > 100 and np.allclose(b.seeds, p)


@pytest.mark.parametrize("kind, count", [("triangles", 30), ("cells", 20)])
def test_ribs_on_a_thin_plate(kind, count):
    """The nearest centres of a pattern can sit on the other side of a thin plate; the ribs must be whole all the same: every opening between them is closed"""
    from scipy.ndimage import label
    r = fk.ribs(fk.box(120, 80, 3), cell=20, width=1., height=2, kind=kind, seed=1); X, Y = np.meshgrid(np.arange(-55, 55, .25), np.arange(-35, 35, .25), indexing="ij"); a, n = label(r(np.stack([X, Y, 0 * X + 2.5], -1).reshape(-1, 3)).reshape(X.shape) > 0)
    c = np.sort(np.bincount(a.ravel())[1:])[::-1] / 16; assert n > count and c[0] < 900 and c[2] < 450, (n, c[:4])
