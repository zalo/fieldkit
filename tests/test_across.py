"""One cell map across several CAD faces."""
import numpy as np, pytest
import fieldkit as fk
bd = pytest.importorskip("build123d")
upright = lambda s: [f for f in s.faces() if abs(f.normal_at().Z) < .5]


def off(c, n=4000):
    """How far the coordinates in space are from those of the layout, in model units."""
    q = np.random.default_rng(0).uniform(0, 1, (n, 3)) * c.count; P = c.forward(q); k = c.solid(P) < -1e-3; q, P = q[k], P[k]; assert len(P) > n / 4; e = np.stack([fk.Body(v)(P) for v in c.uvw], -1) - q
    for i in range(3): e[:, i] -= np.round(e[:, i] / c.count[i]) * c.count[i] if c.closed[i] else 0
    return float(np.quantile(np.linalg.norm(e * c.mean, axis=1), .98))


@pytest.mark.parametrize("round_, side", [(0, "in"), (0, "out"), (8, "in")])
def test_ring_of_walls(round_, side):
    b = bd.Box(60, 40, 50); b = bd.fillet(b.edges().filter_by(bd.Axis.Z), round_) if round_ else b; c = fk.cells_on(upright(b), (8, 8, 5), 1, side=side); assert c.closed == (True, False, False) and c.count[1:] == (6, 1); assert off(c) < .12 and c.stretch < 1.12
    u = np.linspace(0, c.count[0], 400); at = lambda v, w: c.forward(np.c_[u, np.full(400, v), np.full(400, w)]); a, b_, d = at(0., 0.), at(6., 0.), at(3., 1.); assert np.ptp(a[:, 2]) < .02 and np.ptp(b_[:, 2]) < .02 and abs(a[0, 2] - b_[0, 2]) == pytest.approx(50, abs=.02), "whole cells between the borders"
    assert np.linalg.norm(a[0] - a[-1]) < 1e-6
    if not round_:
        k = c.forward(np.stack(np.meshgrid(np.arange(c.count[0]), [2.], [0.], indexing="ij"), -1).reshape(-1, 3)); corner = np.abs(np.abs(k[:, :2]) - (30, 20)).max(1) < .02; assert corner.sum() == 4, "the edges of the box lie between cells"
        s = 1 if side == "out" else -1; assert np.abs(np.maximum(np.abs(d[:, 0]) - 30, np.abs(d[:, 1]) - 20) - s * 5).max() < .02, "even depth, also at the edges"
    assert fk.gyroid(c, .8).thickness(3000)["median"] == pytest.approx(.8, abs=.03)


def test_two_halves_match_one_cylinder():
    half = lambda a: [f for f in bd.Solid.make_cylinder(20, 40, angle=180).rotate(bd.Axis.Z, a).faces() if f.geom_type == bd.GeomType.CYLINDER][0]; c = fk.cells_on([half(0), half(180)], 6, 1, depth=4); one = fk.cells_on(max(bd.Solid.make_cylinder(20, 40).faces(), key=lambda f: f.area), 6, 1, depth=4)
    assert c.count == one.count and c.closed == one.closed and off(c) < .1; r = np.hypot(*c.forward(np.random.default_rng(0).uniform(0, 1, (500, 3)) * (c.count[0], c.count[1], 0))[:, :2].T); assert np.abs(r - 20).max() < .03; s = fk.strut_lattice("cubic", c, .4); src = fk.sources(s)[0]; assert len({tuple(p) for p in np.round(src.nodes.astype(float), 3)}) == len(src.nodes)
    assert s.mesh(.25).volume == pytest.approx(fk.strut_lattice("cubic", one, .4).mesh(.25).volume, rel=.02)


def test_over_fillets_and_around_holes(tmp_path):
    b = bd.Box(80, 50, 30) - bd.Pos(10, 5, 0) * bd.Cylinder(9, 40); b = bd.fillet(b.edges().filter_by(bd.Axis.Y), 6); p = fk.cad(b, name="lid"); n = [i for i, f in enumerate(b.faces()) if abs(f.normal_at().Y) < .5 and f.normal_at().Z > -.5 and (f.geom_type == bd.GeomType.PLANE or f.center().Z > 8)]; c = fk.cells_on((p, n), (6, 6, 4)); assert c.closed == (False,) * 3 and c.stretch < 1.1 and off(c) < .1
    q = c.forward(np.random.default_rng(1).uniform(0, 1, (3000, 3)) * (*c.count[:2], 0)); q = q[c.solid(q) < .01]; assert np.abs(p(q)).max() < .02, "the first layer lies on the part"; y = np.unique(np.round(c.forward(np.array([[1., v, 0] for v in range(c.count[1] + 1)]))[:, 1], 2)); assert len(y) == c.count[1] + 1 and np.ptp(y) == pytest.approx(50, abs=.02)
    g = p & fk.gyroid(c, fk.param("wall", .8, min=.4, max=2)); g.save(tmp_path / "a.3mf"); b = fk.load(tmp_path / "a.3mf").bodies[0]; q = np.random.default_rng(3).uniform((-40, -25, -15), (40, 25, 15), (4000, 3)); assert np.abs(b(q) - g(q)).max() < 1e-6 and np.abs(b.set(wall=1.5)(q) - g.set(wall=1.5)(q)).max() < 1e-6


def test_direction():
    f = bd.Pos(0, 0, 0) * bd.Rectangle(60, 60); c = fk.cells_on(f.faces()[0], (6, 6, 3), along=(1, 1, 0), side="out"); p = c.forward(np.array([[c.count[0] / 2, 2., 0], [c.count[0] / 2, 5., 0]])); d = p[1] - p[0]; assert np.abs(d / np.linalg.norm(d)) == pytest.approx([.5 ** .5, .5 ** .5, 0], abs=.02) and np.linalg.norm(d) == pytest.approx(18, abs=.4)


def test_mistakes_are_explained():
    b = bd.Box(60, 40, 50); up = b.faces().sort_by(bd.Axis.Z)
    with pytest.raises(ValueError, match="without a flaw"): fk.cells_on([*upright(b), up[-1]], 8, along=(0, 0, 1))
    with pytest.raises(ValueError, match="without a flaw"): fk.cells_on(list(bd.Sphere(20).faces()), 8, 1, depth=3, along=(0, 0, 1))
    with pytest.raises(ValueError, match="touch each other"): fk.cells_on([up[0], up[-1]], 8)
    with pytest.raises(ValueError, match="overlap"): fk.cells_on(upright(b), 8, 3)
    with pytest.raises(ValueError, match="lie over each other|thread"): fk.cells_on(upright(b), 8, 1, depth=4, along=(1, 0, 0))
    with pytest.warns(UserWarning, match="do not roll out flat"): fk.cells_on([*upright(b), up[-1]], 8, 1, depth=4, along=(1, 0, 0))
    with pytest.raises(ValueError, match="count works"): fk.cells_on(upright(b), 8, count=(3, 4))
    with pytest.raises(ValueError, match="no faces"): fk.cells_on([], 8)
