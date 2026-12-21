"""Lattices that follow CAD faces, and fields from data."""
import numpy as np, pytest
import fieldkit as fk
bd = pytest.importorskip("build123d")


def faces():
    pts = [[bd.Vector(10 * i, 10 * j, 5 * np.sin(i * .9) * np.cos(j * .7)) for j in range(6)] for i in range(7)]; side = lambda s: max(s.faces(), key=lambda f: f.area)
    return {"plane": bd.Solid.make_box(20, 30, 5).rotate(bd.Axis.X, 30).faces()[3], "cylinder": side(bd.Solid.make_cylinder(20, 30)), "arc": bd.Solid.make_cylinder(20, 30, angle=130).rotate(bd.Axis.Y, 40).faces().filter_by(bd.GeomType.CYLINDER)[0], "cone": side(bd.Solid.make_cone(20, 10, 30)),
            "sphere": bd.Solid.make_sphere(20, angle1=-50, angle2=60, angle3=200).faces().filter_by(bd.GeomType.SPHERE)[0], "torus": bd.Solid.make_torus(20, 8).faces()[0], "wave": bd.Face.make_surface_from_array_of_points(pts), "loft": tube(0)}
def tube(r): return max(bd.Solid.loft([bd.Wire.make_circle(20 - r), bd.Wire([bd.Edge.make_ellipse(16 - r, 11 - r, plane=bd.Plane((3, 0, 25)))]), bd.Wire.make_circle(13 - r, bd.Plane((0, 6, 50)))]).faces(), key=lambda f: f.area)
FACES = faces()


def errors(c, n=4000):
    """How far the coordinates are off, in model units, and the relative error of the cell sizes."""
    q = np.random.default_rng(0).uniform(0, 1, (n, 3)) * c.count; P = c.forward(q); k = c.solid(P) < -1e-3; q, P = q[k], P[k]; assert len(P) > n / 4; val = lambda v: fk.Body(v)(P) if isinstance(v, fk.Value) else np.full(len(P), float(v)); e = np.stack([val(v) for v in c.uvw], -1) - q
    for i in range(3): e[:, i] -= np.round(e[:, i] / c.count[i]) * c.count[i] if c.closed[i] else 0
    L = np.stack([val(v) for v in c.size], -1); J = np.stack([(c.forward(q + np.eye(3)[i] * 1e-3) - c.forward(q - np.eye(3)[i] * 1e-3)) / 2e-3 for i in range(3)], -1); return np.quantile(np.abs(e * L).max(1), .99), np.quantile(np.abs(L * np.linalg.norm(np.linalg.inv(J), axis=2) - 1), .98)


@pytest.mark.parametrize("name", FACES)
@pytest.mark.parametrize("side", ["in", "out"])
def test_cells_on(name, side):
    c = fk.cells_on(FACES[name], 5, 2, depth=5, side=side); e, s = errors(c); simple = name not in ("wave", "loft"); assert e < (1e-4 if simple else .06) and s < (1e-5 if simple else .03), (e, s)
    assert c.closed[0] == (name in ("cylinder", "cone", "torus", "loft")) and c.closed[1] == (name == "torus"); t = fk.gyroid(c, .5).thickness(4000)["median"]; assert t == pytest.approx(.5, abs=.03)
    p = c.forward(np.array([[.5, .5, 0.], [.5, .5, 2.]])); assert np.linalg.norm(p[1] - p[0]) == pytest.approx(5, rel=1e-6); assert fk.Body(c.depth)(p) == pytest.approx([0, 5], abs=.06)


def test_struts_lie_on_the_surface():
    c = fk.cells_on(FACES["cylinder"], 5, 1, side="out"); s = fk.strut_lattice("cubic", c, .4); src = fk.sources(s)[0]; r = np.hypot(*src.nodes[:, :2].T); on = np.minimum(np.abs(r - 20), np.abs(r - 25)); assert (on < 1e-4).sum() >= 2 * c.count[0] * (c.count[1] + 1)
    nodes = {tuple(p) for p in np.round(src.nodes.astype(float), 3)}; assert len(nodes) == len(src.nodes), "the seam has double nodes"; assert abs(s.mesh(.25).volume) > 0
    w = fk.param("r", .4, min=.2, max=1); d = fk.strut_lattice("cubic", c, w); p = np.random.default_rng(1).uniform(-26, 26, (4000, 3)); a, b = s(p), d(p); near = np.abs(a) < 2; assert np.abs(a - b)[near].max() < 1e-4 and np.all(d.set(r=.6)(p)[near] <= b[near] + 1e-6)
    for kind in [*fk.FOLDED, "diamond"]: assert fk.strut_lattice(kind, c, .3).mesh(.3).volume > 0


def test_uniform_cells_match_plain_lattices():
    top = bd.Solid.make_box(20, 20, 10).faces().sort_by(bd.Axis.Z)[-1]; c = fk.cells_on(top, 5, 2, side="in"); p = np.random.default_rng(2).uniform((1, 1, 1), (19, 19, 9), (3000, 3)); f = fk.strut_lattice("bcc", c, .5)(p); g = fk.strut_lattice("bcc", 5, .5)(p); assert np.abs(f - g).max() < 2e-3 and np.abs(fk.Body(c.slope(fk.vector(3., 4., 0.)))(p) - 1).max() < 1e-6


def test_cells_between():
    c = fk.cells_between(tube(6), tube(0), 5, layers=1); assert c.closed == (True, False, False); e, s = errors(c); assert e < .1 and s < .05, (e, s); assert fk.gyroid(c, .5).thickness(4000)["median"] == pytest.approx(.5, abs=.03)
    a, b = bd.Face.make_rect(30, 20), bd.Face.make_rect(20, 30, bd.Plane((0, 0, 12), x_dir=(0, -1, 0), z_dir=(0, 0, -1))); c = fk.cells_between(a, b, 5); P = c.forward(np.array([[0., 0, 0], [0, 0, c.count[2]]])); assert np.linalg.norm(P[1] - P[0]) == pytest.approx(12, abs=1e-6), "opposite corners must match"
    with pytest.raises(ValueError, match="closed"): fk.cells_between(a, tube(0), 5)


def test_numbered_faces_and_messages(tmp_path):
    p = fk.cad(bd.Solid.make_cylinder(12, 20), name="can"); i = next(i for i in range(3) if fk.cells_on((p, i), 4).closed[0]); wall = fk.param("wall", .6, min=.3, max=1.5); body = p.shell(1) | (fk.gyroid(fk.cells_on((p, i), 4, 2), wall) & p); f = tmp_path / "a.3mf"; body.save(f); b = fk.load(f).bodies[0]
    q = np.random.default_rng(3).uniform(-13, 13, (5000, 3)); assert np.abs(b(q) - body(q)).max() < 1e-6 and np.abs(b.set(wall=1.2)(q) - body.set(wall=1.2)(q)).max() < 1e-6
    with pytest.raises(ValueError, match="faces 0 to 2"): fk.cells_on((p, 7), 4)
    with pytest.raises(ValueError, match="overlap beyond"): fk.cells_on((p, i), 4, 5)
    with pytest.raises(ValueError, match="no CAD faces"): fk.cells_on((fk.box(5), 0), 4)
    with pytest.raises(TypeError, match="build123d face"): fk.cells_on("top", 4)
    with pytest.raises(ValueError, match="cell map"): fk.gyroid(fk.cells_on((p, i), 4), 1, space=lambda p: p)


def test_sampled_map_survives_the_file(tmp_path):
    g = fk.gyroid(fk.cells_on(FACES["wave"], 6, 1, side="out"), fk.param("t", .8, min=.4, max=2)); f = tmp_path / "w.3mf"; g.save(f); b = fk.load(f).bodies[0]; p = np.random.default_rng(4).uniform((0, 0, -6), (60, 50, 12), (5000, 3)); assert np.abs(b(p) - g(p)).max() < 1e-6
    import lib3mf
    m = lib3mf.get_wrapper().CreateModel(); r = m.QueryReader("3mf"); r.SetStrictModeActive(False); r.ReadFromFile(str(f)); assert m.GetMeshObjects().MoveNext()


# --- data
def cloud(n=4000): return np.random.default_rng(1).uniform(-20, 20, (n, 3))
def plane(p): return 3 + .1 * p[..., 0] - .05 * p[..., 1] + .02 * p[..., 2]
def wave(p): return np.sin(p[..., 0] / 6) * np.cos(p[..., 1] / 8) * 50 + 100


def test_points_scalar_and_vector():
    p, q = cloud(), np.random.default_rng(2).uniform(-18, 18, (3000, 3)); assert np.abs(fk.Body(fk.field_from_points(p, plane(p)))(q) - plane(q)).max() < 2e-3
    for method, tol in (("linear", 1.5), ("average", 3.), ("nearest", 4.5)): assert np.median(np.abs(fk.Body(fk.field_from_points(p, wave(p), method))(q) - wave(q))) < tol / 2
    v = fk.field_from_points(p, np.c_[plane(p), wave(p), p[:, 2]]); assert v.type == "vector" and np.abs(fk.Body(v.z)(q) - q[:, 2]).max() < .01
    r = fk.Body(fk.field_from_points(p, plane(p) + np.random.default_rng(5).normal(0, .3, len(p)), smooth=8, near=60))(q) - plane(q); assert np.std(r) < .12


def test_points_odd_input(tmp_path):
    flat = np.c_[cloud(500)[:, :2], np.full(500, 3.)]; f = fk.Body(fk.field_from_points(flat, flat[:, 0])); assert f((5., 2., 3.)) == pytest.approx(5, abs=.1) and f((5., 2., 40.)) == pytest.approx(5, abs=.1)
    assert fk.Body(fk.field_from_points([(0, 0, 0)], [7.]))((3, 3, 3)) == pytest.approx(7); assert fk.Body(fk.field_from_points(cloud(50), np.full(50, 2.)))((3, 3, 3)) == pytest.approx(2)
    twin = np.repeat(cloud(100), 3, 0); assert np.isfinite(fk.Body(fk.field_from_points(twin, twin[:, 0]))(cloud(50))).all(); bad = cloud(200); val = bad[:, 0].copy(); val[:20] = np.nan; assert np.isfinite(fk.Body(fk.field_from_points(bad, val))(cloud(50))).all()
    c = tmp_path / "s.csv"; p = cloud(800); c.write_text("X (mm),Y (mm),Z (mm),von Mises (MPa),T\n" + "\n".join(",".join(f"{x:.6g}" for x in (*r, wave(r), r[0])) for r in p)); assert fk.Body(fk.field_from_points(c, "von Mises (MPa)"))((0., 0, 0)) == pytest.approx(100, abs=6)
    with pytest.raises(ValueError, match="no column 'x'"): fk.field_from_points(c, "x")
    with pytest.raises(ValueError, match="800 points but 3"): fk.field_from_points(p, [1, 2, 3])
    with pytest.raises(ValueError, match="method"): fk.field_from_points(p, p[:, 0], "cubic")


def test_grid_and_use(tmp_path):
    g = np.stack(np.meshgrid(*[np.linspace(-20, 20, 21)] * 3, indexing="ij"), -1); f = fk.field_from_grid(plane(g), (-20,) * 3, (20,) * 3); q = cloud(2000); assert np.abs(fk.Body(f)(q) - plane(q)).max() < 1e-4 and fk.Body(f)((99, 0, 0)) == pytest.approx(plane(np.array([20., 0, 0])), abs=1e-4)
    part = fk.gyroid(8, fk.ramp(f, 1, 5, .4, 2.)) & fk.box(36); thin, thick = (part & fk.box(10).move(x, 0, 0) for x in (-12, 12)); assert thin.mesh(.2).volume < .7 * thick.mesh(.2).volume
    part.save(tmp_path / "g.3mf"); b = fk.load(tmp_path / "g.3mf").bodies[0]; assert np.abs(b(q) - part(q)).max() < 1e-6; t = part.torch(); import torch
    assert np.abs(t(torch.tensor(q[:200])).detach().numpy() - part(q[:200])).max() < 1e-3


@pytest.mark.parametrize("turned", [False, True])
def test_cells_between_reach_a_face_that_bulges(turned):
    """The triangles of a cylinder run from end to end. Cells to a face that bulges in the middle must still reach it, whichever face comes first"""
    circle = lambda r, z: bd.Wire.make_circle(r, bd.Plane((0, 0, z))); side = lambda s: max(s.faces(), key=lambda f: f.area); f = [side(bd.Solid.make_cylinder(19.4, 50)), side(bd.Solid.loft([circle(22, 0), circle(31, 25), circle(22, 50)]))]
    c = fk.cells_between(*f[::-1] if turned else f, 5, layers=2); r = np.linspace(19.5, 30.9, 7); w = fk.Body(c.w, (-40, -40, 0), (40, 40, 50))(np.stack([r, 0 * r, 0 * r + 25], 1)); want = (r - 19.4) / 11.6 * 2
    assert np.abs(w - (2 - want if turned else want)).max() < .03 and c.solid.extent()[1][0] == pytest.approx(31, abs=.1)
