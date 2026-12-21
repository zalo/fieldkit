"""The 26 lattices of make_lattice in their four modes: complements, sizes, fill, repetition, separate spaces, files and cell maps."""
import numpy as np, pytest
import fieldkit as fk
from fieldkit.suite import MODES
KINDS = list(fk.LATTICES); P = np.random.default_rng(0).uniform(-20, 20, (20000, 3)); BEAMS = [k for k in KINDS if fk.LATTICES[k].family == "beam"]
SPACES = dict(hexagonal_honeycomb=3, triangular_honeycomb=5, square_reinforced_honeycomb=5, bcc_foam=13, cubic_double=3)   # of twin, in one period: what is left of the walls or struts, and one for each tube, chamber or the open space; all others 2


def full(b, period): r = np.random.default_rng(1); return float((b(r.uniform(0, 1, (200000, 3)) * period) < 0).mean())


def spaces(b, period, n=100):
    """Separate volumes in one period, whose opposite sides are joined"""
    from scipy.ndimage import label
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    N = [max(8, round(n * p / max(period))) for p in period]; g = np.stack(np.meshgrid(*[(np.arange(m) + .5) / m * p + .013 for m, p in zip(N, period)], indexing="ij"), -1); l, k = label(b(g) < 0)
    e = np.concatenate([np.stack([np.take(l, 0, a).ravel(), np.take(l, -1, a).ravel()]) for a in range(3)], 1); e = e[:, (e > 0).all(0)] - 1; return connected_components(coo_matrix((np.ones(e.shape[1]), e), (k, k)), directed=False)[0]


@pytest.mark.parametrize("kind", KINDS)
def test_modes(kind):
    """Inverse and twin are complements, the lattice repeats, a wall takes what lies near the surface, and solids of the usual sizes hang together"""
    i = fk.LATTICES[kind]; period = np.array(i.period) * 8; B = {m: fk.make_lattice(kind, 8, mode=m) for m in MODES}; V = {m: b(P) for m, b in B.items()}
    assert np.array_equal(V["solid"], -V["inverse"]) and np.array_equal(V["thin"], -V["twin"]) and full(B["solid"], period) + full(B["inverse"], period) == pytest.approx(1, abs=1e-4)
    for e in np.eye(3): assert np.abs(B["solid"](P + e * period) - V["solid"]).max() < 1e-4
    w = (.8 if i.size is None else 8 * i.size) * (1 if i.size is None else i.wall / i.size); w = 8 * i.wall if i.size is None else w; assert np.allclose(V["thin"], np.abs(V["solid"]) - w / 2, atol=1e-4)
    assert spaces(B["solid"], period) == (2 if kind == "cubic_double" else 1) and spaces(B["twin"], period) == SPACES.get(kind, 2)


@pytest.mark.parametrize("kind", KINDS)
def test_sizes_are_millimetres(kind):
    """Straight through the middle of struts and walls, and the wall of hollow ones; Neovius is up to 8 % too thick at this size"""
    i = fk.LATTICES[kind]; near = lambda b, t, tol=.03: b.thickness(4000, h=.15)["median"] == pytest.approx(t, rel=tol); box = fk.box(13.1, 13.1, 6)
    if i.size is None: assert near(fk.make_lattice(kind, 10, .7, "thin") & box, .7, .08 if kind == "neovius" else .03)
    elif kind == "cubic_sphere": b = fk.make_lattice(kind, 10, 11); assert b([[5, 5, 5], [10.5, 5, 5], [8, 8, 8]]) == pytest.approx([-5.5, -1, 27 ** .5 - 5.5], abs=1e-5)
    else: assert near(fk.make_lattice(kind, 10, .9) & box, .9) and near(fk.make_lattice(kind, 10, 1.5, "thin", wall=.4) & box, .4)


@pytest.mark.parametrize("kind", KINDS)
def test_density(kind):
    period = np.array(fk.LATTICES[kind].period) * 9
    for m, d in zip(MODES, (.3, .7, .15, .8)): assert full(fk.make_lattice(kind, 9, mode=m, density=d), period) == pytest.approx(d, abs=.012), m


@pytest.mark.parametrize("kind", KINDS)
def test_mesh_and_file(kind, tmp_path):
    """Closed meshes, and the file gives the same field back, with its parameters"""
    i = fk.LATTICES[kind]; m = "thin" if i.size is None else "solid"; t = fk.param("t", 1.2, min=.5, max=2); b = fk.make_lattice(kind, 10, t, m) & fk.box(21, 21, 11); assert all((fk.make_lattice(kind, 10, mode=q) & fk.box(21, 21, 11)).mesh(.29).closed for q in MODES)
    f = tmp_path / "a.3mf"; b.save(f, h=.5); c = fk.load(f).bodies[0]; p = P * .6; assert np.abs(c(p) - b(p)).max() < 1e-6 and np.abs(c.set(t=.8)(p) - (fk.make_lattice(kind, 10, .8, m) & fk.box(21, 21, 11))(p)).max() < 1e-4


@pytest.mark.parametrize("kind", KINDS)
def test_cells_may_vary(kind):
    """Parameters and stretched cells, fields, and lattices around an axis"""
    m = "thin" if fk.LATTICES[kind].size is None else "solid"; c = fk.param("cell", 8., min=5, max=12); assert np.abs(fk.make_lattice(kind, c, 1., m).set(cell=10)(P) - fk.make_lattice(kind, 10, 1., m)(P)).max() < 1e-4
    for b in (fk.make_lattice(kind, fk.ramp(fk.x, -20, 20, 7, 10), fk.ramp(fk.z, -20, 20, .8, 1.6), m), fk.make_lattice(kind, 8, 1., m, space=fk.cylindrical(24, 8))): assert np.isfinite(b(P)).all()
    if kind != "cubic_sphere": assert (fk.make_lattice(kind, (8, 10, 12), 1., m) & fk.box(20)).thickness(3000, h=.2)["median"] == pytest.approx(1, rel=.12 if kind == "neovius" else .04)


@pytest.mark.parametrize("kind", KINDS)
def test_cell_maps(kind):
    """On a cylinder, inside the space of the cells: complements, nothing outside, a closed mesh, and the wall as asked for"""
    bd = pytest.importorskip("build123d"); face = max(bd.Solid.make_cylinder(20, 21).faces(), key=lambda f: f.area); c = fk.cells_on(face, 7, 1, side="in"); i = fk.LATTICES[kind]; m = "thin" if i.size is None else "solid"; s = 8. if kind == "cubic_sphere" else .8
    a, b = fk.make_lattice(kind, c, s, m), fk.make_lattice(kind, c, s, MODES[MODES.index(m) + 1]); p = P * 1.05 + (0, 0, 10); q = c.solid(p); inside = q < -1e-4; assert ((a(p) < 0) != (b(p) < 0))[inside].all() and (a(p)[~inside] > -1e-3).all() and (b(p)[~inside] > -1e-3).all()
    assert a.mesh(.4).closed and .02 < (a(p) < 0)[inside].mean() < .98
    if i.family != "sphere": assert (fk.make_lattice(kind, c, s, m) & fk.cylinder(19.4, 20).move(0, 0, 10.5) - fk.cylinder(14, 30).move(0, 0, 10)).thickness(4000, h=.2)["median"] == pytest.approx(.8, rel=.16 if kind == "neovius" else .06)


def test_noise_closes_around_a_ring():
    bd = pytest.importorskip("build123d"); face = max(bd.Solid.make_cylinder(20, 21).faces(), key=lambda f: f.area); c = fk.cells_on(face, 7.4, 1, side="in"); assert c.closed[0] and c.count[0] % 6; b = fk.make_lattice("spinoidal", c)
    t = np.radians(face_seam(c)); p = lambda e: np.stack([17 * np.cos(t + e), 17 * np.sin(t + e), np.linspace(1, 20, 60)], -1); assert np.abs(b(p(1e-4)) - b(p(-1e-4))).max() < .02
    assert np.abs(fk.make_lattice("spinoidal", 8, seed=1)(P) - fk.make_lattice("spinoidal", 8)(P)).max() > 1


def face_seam(c): q = c.forward(np.array([[0., .5, .5]]))[0]; return np.full(60, np.degrees(np.arctan2(q[1], q[0])))


def test_known_shapes():
    """The same networks under other names, and one that gets wider when it is pulled"""
    f = lambda *a, **k: fk.make_lattice(*a, **k)(P); assert np.array_equal(f("kelvin", 8, 1), f("truncated_octahedral", 8, 1)) and np.array_equal(f("gyroid", 8, 1, "thin"), fk.gyroid(8, 1)(P)) and np.array_equal(f("octet", 8, 1), fk.strut_lattice("octet", 8, .5)(P)) and np.allclose(f("hexagonal_honeycomb", 8, 1), fk.honeycomb(8, 1)(P), atol=1e-5)
    assert np.allclose(f("isotruss", 8, 1), np.minimum(f("bcc", 8, 1), f("cubic_double", 8, 1)), atol=1e-5); r = fk.effective(fk.make_lattice("reentrant", 10, 1.2), 10, "TPU 95A", n=16); C = r.compliance; assert -C[0, 2] / C[2, 2] < -.2
    assert all(len(fk.struts(fk.make_lattice(k, 10, 1) & fk.box(20)).pairs) >= 12 for k in BEAMS)


def test_names_and_messages():
    assert len(KINDS) == 26 and np.array_equal(fk.make_lattice("Kelvin Cell Beam", 9)(P), fk.make_lattice("kelvin", 9)(P)); import fieldkit.lattice as L; assert L.tpms is fk.tpms
    for k in ("Gyroid TPMS", "Truncated Octahedral Beam", "Spinoidal Noise", "Split P TPMS", "BCC Foam", "Cubic Double Beam", "Square Reinforced Honeycomb"): fk.make_lattice(k)
    for a, k, text in ((("cube",), {}, "choose from"), (("gyroid", 8, 1), {}, "no size"), (("bcc", 8, 1, "hollow"), {}, "mode is"), (("bcc", 8, 1, "thin"), dict(wall=1), "completely"), (("bcc", 8, 1), dict(wall=.2), "thin and twin"), (("bcc", 8, 1), dict(density=.2), "one of"), (("bcc",), dict(density=1.2), "fraction"), (("bcc", 8, 1, "thin"), dict(density=.6), "cannot reach"), (("gyroid", 8, 1, "thin"), dict(wall=.2), "same")):
        with pytest.raises(ValueError, match=text): fk.make_lattice(*a, **k)
    d = fk.ramp(fk.z, -20, 20, .2, .5); assert np.allclose(fk.make_lattice("gyroid", 8, mode="thin", density=d)(P), fk.gyroid(8, density=d)(P), atol=1e-5) and np.array_equal(fk.make_lattice("gyroid", 8, mode="twin", density=1 - d)(P) < 0, fk.gyroid(8, density=d)(P) > 0)
