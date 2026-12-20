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
