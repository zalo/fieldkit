"""Shapes and lattices found by the solver: what they promise has to hold when the finished part is computed on its own."""
import numpy as np
import pytest
import fieldkit as fk
from fieldkit.optimize import _Printable

near = lambda a, b, t: abs(a - b) <= t * abs(b)


def pieces(m):
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    t = m.tris.astype(int); k = connected_components(coo_matrix((np.ones(len(t)), (t[:, 0], t[:, 1])), (len(m.verts),) * 2) + coo_matrix((np.ones(len(t)), (t[:, 1], t[:, 2])), (len(m.verts),) * 2), directed=False)[1]; return len(np.unique(k[t[:, 0]]))


def test_cantilever():
    space = fk.box(80, 24, 40); t = fk.topology(space, "AlSi10Mg").fix("-x").load(lambda p: (p[:, 0] > 39.9) & (np.abs(p[:, 2]) < 4), force=(0, 0, -200))
    r = t.solve(.3, h=2, symmetry="y"); m = r.body.measure(1.); assert near(m["volume"], .3 * 80 * 24 * 40, .04) and pieces(r.body.mesh(1.)) == 1
    q = r.check(); solid = fk.study(space, "AlSi10Mg").fix("-x").load(lambda p: (p[:, 0] > 39.9) & (np.abs(p[:, 2]) < 4), force=(0, 0, -200)).solve(2, check=False)
    bar = fk.study(fk.box(80, 24 * .3, 40), "AlSi10Mg").fix("-x").load(lambda p: (p[:, 0] > 39.9) & (np.abs(p[:, 2]) < 4), force=(0, 0, -200)).solve(1.8, check=False)
    assert solid.energy < q.energy < bar.energy   # 30 % of the material in the right place beats an even web of the same weight
    v = r.body.mesh(1.).verts; d = r.body(v * (1, -1, 1)); assert np.abs(d).max() < .8   # symmetric


def test_keep_and_avoid():
    space = fk.box(60, 20, 30); keep, hole = fk.cylinder(6, 20).rotate(90, "x").move(20, 0, 0), fk.sphere(6).move(-5, 0, 0)
    r = fk.topology(space, "AlSi10Mg", keep=[keep], avoid=[hole]).fix("-x").load(fk.cylinder(6, 30).rotate(90, "x").move(20, 0, 0) & fk.plane("y", -9.9), force=(0, 0, -100)).solve(.35, h=2)
    p = np.random.default_rng(0).uniform(-1, 1, (4000, 3)) * (30, 10, 15); d = r.body(p); assert (d[(keep(p) < -.8) & (space(p) < -.8)] < 0).all() and (d[hole(p) < -.8] > 0).all()


def test_printable_derivative():
    """The filter that removes overhangs, against finite differences"""
    n = (7, 6, 5); f = lambda a: a.reshape(-1)
    class Cells:
        i = tuple(x.ravel() for x in np.indices(n)); inside = np.ones(n, bool)
        def dense(s, v): a = np.zeros(n, v.dtype); a[s.i] = v; return a
    r = np.random.default_rng(1); x, w = r.uniform(.05, .95, 210), r.normal(size=210); p = _Printable(Cells(), "+z", np.zeros(210)); g0 = p.forward(x) @ w; g = p.back(w)
    for i in range(0, 210, 23): e = np.zeros(210); e[i] = 1e-5; assert abs((p.forward(x + e) @ w - p.forward(x - e) @ w) / 2e-5 - g[i]) < 1e-3 * np.abs(g).max()
    x = np.zeros(210); x[Cells().dense(np.arange(210))[3, 3, 2:]] = 1; assert p.forward(x).max() < .06   # a cell with nothing below it vanishes


def _leaning(m, lean, floor):
    """Area that leans out from upright by more than `lean` degrees, above the plate"""
    f = m.verts[m.tris].astype(float); n = np.cross(f[:, 1] - f[:, 0], f[:, 2] - f[:, 0]); a = np.linalg.norm(n, axis=1) / 2; k = a > 1e-9; return float(a[k][(-n[k, 2] / (2 * a[k]) > np.sin(np.radians(lean))) & (f[k, :, 2].mean(1) > floor + .5)].sum())


def test_printed_without_supports():
    """The load hangs in the air at half the height: something has to grow below it, and nothing leans out by more than the angle"""
    def run(**o): r = fk.topology(fk.box(80, 20, 40), "AlSi10Mg").fix("-x").load(lambda p: (p[:, 0] > 39.9) & (np.abs(p[:, 2]) < 4), force=(0, 0, -200)).solve(.3, h=2.5, **o); return r, _leaning(r.body.mesh(.8), 50, -20)
    (a, free), (b, usual), (c, steep) = run(), run(printed="+z"), run(printed="+z", angle=35)
    assert usual < .2 * free and steep < .08 * free and steep < usual
    assert b.history[-1] < 1.2 * a.history[-1] and max(q / p for p, q in zip(b.history[-7:], b.history[-6:])) < 1.05   # hardly softer, and it settles
    with pytest.raises(ValueError, match="angle"): run(printed="+z", angle=80)


def test_graded_lattice():
    space = fk.box(90, 16, 24); up = lambda s: s.fix("-x").load("+x", force=(0, 0, -300))
    g = up(fk.grade(space, lambda t: fk.gyroid(8, t), 8, (.7, 3.2), "AlSi10Mg")); r = g.solve(volume=.35); v = 90 * 16 * 24; assert near(r.body.measure(.5)["volume"], .35 * v, .03) and r.gain > .1
    q = r.check(); even = up(fk.study(fk.gyroid(8, .35 * 8 / 3.09) & space, "AlSi10Mg")).solve(.8, check=False); assert near((fk.gyroid(8, .35 * 8 / 3.09) & space).measure(.5)["volume"], .35 * v, .03) and q.energy < .95 * even.energy


@pytest.mark.parametrize("what", ["gravity", "spin", "heat"])
def test_refuses_loads_that_depend_on_the_shape(what):
    t = fk.topology(fk.box(40, 10, 10)).fix("-x").load("+x", force=(0, 0, -1)); {"gravity": lambda: t.gravity(), "spin": lambda: t.spin(100), "heat": lambda: t.heat(50)}[what]()
    with pytest.raises(ValueError): t.solve(.3)


def test_amount_out_of_reach_in_one_step():
    """When no step can reach the wanted amount, the next one must start afresh: a multiplier kept from far out let the amount run away (bicycle frame, 2026-12-20)"""
    from fieldkit.optimize import _update
    r = np.random.default_rng(1); x = np.full(1000, .3); dJ, dV, fixed = -r.uniform(.1, 1, 1000), np.ones(1000), np.zeros(1000, bool); share = lambda z: float(z.mean()); guess = None; amounts = []
    for _ in range(12): x, guess = _update(x, dJ, dV, share, .8, fixed, .1, guess); amounts.append(share(x)); assert guess is None or abs(guess) <= 200
    assert abs(amounts[-1] - .8) < .01
    for _ in range(12): x, guess = _update(x, dJ, dV, share, .2, fixed, .1, guess)
    assert abs(share(x) - .2) < .01
    x, _ = _update(x, dJ, np.zeros(1000), share, .2, fixed, .1, None); assert np.isfinite(x).all()


def _arm(): L = lambda p: (p[:, 0] > 79.9) & (np.abs(p[:, 2]) < 6); t = fk.topology(fk.box(160, 40, 60), "AlSi10Mg").fix("-x").load(L, force=(0, 0, -500)); t.case().load(L, force=(0, 120, 0)); return t


@pytest.fixture(scope="module")
def thin(): return _arm().solve(mass=75, h=(4, 3), member=8, symmetry="y")


def test_a_few_percent_from_coarse_to_fine(thin):
    r = thin; V = 160 * 40 * 60; assert near(r.body.mesh(1.).measure()["volume"] * 2.67e-3, 75, .01) and near(r.volume, 75 / 2.67e-3 / V, .01) and r.body.connections().whole and np.allclose(r.cell, 3, rtol=.05)
    q = np.random.default_rng(0).uniform(-1, 1, (4000, 3)) * (80, 20, 30); assert ((r.body(q) < 0) == (r.body(q * (1, -1, 1)) < 0)).mean() > .995
    even = _arm().solve(mass=75, h=4, gradual=False, symmetry="y")   # the quick way loses a bar on the way here
    try: b = sum(c.energy for c in even.check(h=1.6, check=False))
    except ValueError: b = np.inf
    assert sum(c.energy for c in r.check(h=1.6, check=False)) < .8 * b


def test_goes_on_from_a_file(thin, tmp_path):
    thin.shape.save(tmp_path / "a.3mf"); b = fk.load(tmp_path / "a.3mf").bodies[0]; t = _arm(); r = t.solve(mass=70, h=3, member=8, symmetry="y", start=b, grow=8, steps=12); assert len(r.history) <= 14 and near(r.body.mesh(1.).measure()["volume"] * 2.67e-3, 70, .01)
    v = r.body.mesh(1.).verts; assert b(v).max() < 9.5   # nothing far from where it began
    with pytest.raises(ValueError, match="not symmetric"): t.solve(mass=70, h=3, symmetry="y", start=fk.box(160, 10, 20).move(0, 12, 0))
    with pytest.raises(ValueError, match="larger grow"): t.solve(mass=900, h=3, start=fk.box(160, 4, 4), grow=2)
    with pytest.raises(ValueError, match="either"): t.solve(.1, mass=50)
    with pytest.raises(ValueError, match="of the space"): t.solve(mass=5000)


def test_hollow(thin):
    r = thin; q = r.hollow(1.2, holes=0); solid = r.body.mesh(.8).measure()["volume"]; assert not q.holes and q.stress is None and len(q.spaces) and near(q.body.mesh(.6).measure()["volume"], solid - q.spaces.sum(), .02)
    p = np.random.default_rng(1).uniform(-1, 1, (60000, 3)) * (80, 20, 30); d = r.body(p); c = q.core(p) < 0; assert c.any() and d[c].max() < -1.2 + .3 and (q.body(p[c]) > -.05).all()   # walls as thick as asked for, within a fraction of a sample
    k = r.design._surface(r.h); load = k.p[(k.p[:, 0] > 79.9) & (np.abs(k.p[:, 2]) < 6)]; assert (q.body(load - (1.8, 0, 0)) < .1).mean() > .95   # solid behind the load
    with pytest.raises(ValueError, match="thick enough"): r.hollow(12)
    with pytest.raises(ValueError, match="at least as much"): r.hollow(2, stress=50, most=1)


def test_hollow_by_stress_and_drained(thin):
    from scipy.ndimage import label
    r = thin; plain = r.hollow(1.2, stress=1e6, rounds=1, h=2); q = r.hollow(1.2, stress=.5 * plain.peak, rounds=2, h=2); assert q.mass > plain.mass and len(q.history) == 4 and q.history[2][1] < .99 * q.history[0][1]; assert float(fk.body(q.stress)(np.random.default_rng(2).uniform(-1, 1, (90000, 3)) * (80, 20, 30)).max()) > .8 * q.peak
    pairs = {tuple(np.round(p * (1, -1, 1)).tolist()) for p, _ in q.holes}; assert len(q.holes) >= 2 and pairs == {tuple(np.round(p).tolist()) for p, _ in q.holes}
    x = np.stack(np.meshgrid(*[np.arange(-a, a, .7) for a in (83, 23, 33)], indexing="ij"), -1); air = q.body(x) > 0; n = label(air)[1]; l = label(air)[0]; assert (np.bincount(l.ravel())[1:] > 40).sum() == 1   # every hollow space opens to the outside
    assert q.check(h=2, check=False)[0].mass == pytest.approx(q.mass, rel=.03)
