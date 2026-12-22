"""Samples of the web viewer that promise something a picture cannot prove"""
import importlib.util, sys
from pathlib import Path
import numpy as np, pytest
import fieldkit as fk

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def samples(tmp_path_factory):
    old = sys.argv; sys.argv = ["web_samples.py", str(tmp_path_factory.mktemp("designs"))]
    try: s = importlib.util.spec_from_file_location("web_samples_checked", ROOT / "examples/web_samples.py"); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
    finally: sys.argv = old


@pytest.mark.parametrize("values", [{}, dict(cell=10, wall=.6, port=3), dict(cell=10, wall=2, port=7), dict(cell=20, wall=.6, port=7), dict(cell=20, wall=2, port=3)])
def test_exchanger_keeps_its_fluids_apart(samples, values):
    """Fill the empty space from each port: both ports of a fluid are linked, and nothing leads to the other fluid"""
    from scipy.ndimage import label
    parts = [b.set(**{k: v for k, v in values.items() if k in b.params}) for b in samples.exchanger(parts=True)]; h = .4   # less than the thinnest wall, so that no step can cross it
    ax = [np.arange(-e, e, h) for e in (58, 23, 34)]; G = np.meshgrid(*ax, indexing="ij"); P = np.stack(G, -1).reshape(-1, 3).astype("f4"); solid, hot, cold = (b.tape()(P)[:, 0].reshape(G[0].shape) for b in parts)
    space, _ = label((solid > 0) & ((hot < 0) | (cold < 0))); at = lambda *p: space[tuple(int(np.argmin(abs(a - c))) for a, c in zip(ax, p))]; a, b, c, d = at(-50, 0, 0), at(50, 0, 0), at(23, 0, 26), at(-23, 0, -26)
    assert min(a, b, c, d) > 0 and a == b and c == d and a != c
    assert (space == a)[abs(G[0]) < 15].mean() > .05 and (space == c)[abs(G[0]) < 15].mean() > .05   # both reach the core


@pytest.mark.parametrize("tone", [1200, 1500, 3000])
def test_silencer_has_closed_chambers(samples, tone):
    """48 chambers, each with a way to the pipe and to nothing else, as large as the formula for their holes assumes"""
    from scipy.ndimage import label
    b = samples.silencer().set(tone=tone); h = .3; ax = [np.arange(-33, 33, h), np.arange(-33, 33, h), np.arange(3, 57, h)]; G = np.stack(np.meshgrid(*ax, indexing="ij"), -1); air = np.concatenate([b(p) for p in np.array_split(G.reshape(-1, 3).astype("f4"), 24)]).reshape(G.shape[:3]) > 0; r = np.hypot(G[..., 0], G[..., 1])
    a, _ = label(air & (r > 19.7)); n = np.bincount(a.ravel()) * h ** 3; n[0] = 0; n[a[0, 0, 0]] = 0; v = np.sort(n[n > 200]); assert len(v) == 48 and np.abs(v[:24] / 1012 - 1).max() < .04 and np.abs(v[24:] / 1101 - 1).max() < .04   # without the holes themselves
    a, _ = label(air); inside = a[len(ax[0]) // 2, len(ax[1]) // 2, 90]; rooms = np.isin(label(air & (r > 19.7))[0], np.flatnonzero(n > 200)); assert (a[rooms] == inside).all() and a[0, 0, 0] != inside


def test_damper_and_wing_hang_together(samples):
    d = samples.damper(); assert all(d.set(**k).print_mesh().pieces() == 6 for k in ({}, dict(wall=1.2, apart=3.5, open=10)))
    w = samples.wing()
    for k in ({}, dict(open=0), dict(open=0, ribs=4), dict(open=0, cell=40, skin=.4)): c = w.set(**k).connections(); assert len(c.pieces) - len(c.scraps) == 1 and sum(p["volume"] for p in c.scraps) < .5, (k, c)   # a mesh of walls this thin can lose the tip of a rib as a crumb


def test_hand_has_zones(samples):
    """Joints take a fifth of the space, bones and back about twice as much, and everything is one piece"""
    b = samples.hand(); assert b.mesh(.4).pieces() == 1; r = np.random.default_rng(0); full = lambda c, e: float((b(r.uniform(np.array(c) - e, np.array(c) + e, (60000, 3)).astype("f4")) < 0).mean())
    joint, bone = full((-10 - .026 * 9, 1.5, 100), (4, 3, 2.6)), full((-10 - .026 * 26, 1.5, 117), (4, 3, 4)); assert .12 < joint < .28 and .34 < bone < .5 and bone > 1.6 * joint, (joint, bone)


def test_saddle(samples):
    """One piece, whose net lies on the top; soft struts are thinner under the sit bones; nothing in the opening; and the base touches it from below without running into it"""
    import saddle as S
    b, p = S.padding(True); c = b.set(soft=1., firm=1.); assert b.connections(h=.3).whole
    q = S.surface(np.random.default_rng(0).uniform(.02, .98, 20000), np.random.default_rng(1).uniform(-.97, .97, 20000)); on = b((q - [0, 0, .15]).astype("f4")) < 0; assert .3 < on.mean() < .7 and (b((q + [0, 0, .3]).astype("f4")) > 0).all()   # the net follows the top, and nothing sticks out
    inside = S.surface(np.linspace(6, 16, 40) / S.ROWS, np.full(40, .05)) - [0, 0, 5]; assert (b(inside.astype("f4")) > 1).all()
    sit = (np.abs(q[:, 0] + 4) < 12) & (np.abs(np.abs(q[:, 1]) - 50) < 8); back = (np.abs(q[:, 0] + 45) < 12) & (np.abs(q[:, 1]) < 25); low = (q - [0, 0, .15]).astype("f4"); thin = lambda w: (b(low[w]) < 0).mean() / (c(low[w]) < 0).mean(); assert thin(sit) < .8 < .9 < thin(back)
    v = S.base().mesh(1.).verts; assert S.outline()(v).min() > -.12


def test_bicycle_parts_fit_the_frame(samples):
    """Wheels, fork, cranks, chain and saddle meet the frame at its mounts and run through it nowhere"""
    import bike_parts as P
    f = samples.bike(); b = P.parts(); v = b.mesh(3.).verts; d = f(v); assert d.min() > -1. and (d < .3).sum() > 50; lo, hi = b.box(); assert abs(lo[2] - P.B.GROUND) < 1 and 1600 < hi[0] - lo[0] < 1750


def test_pads(samples):
    """One piece of whole pads; ribs are thinner where the foot presses; and next to nothing hangs over"""
    b = samples.pads(); r = fk.printable(b, how="layers"); assert b.connections(h=.35).whole and not r.counts["island"] and max((f[4] for f in r.faults), default=0) < 1.2
    fill = lambda x, y: (b(np.random.default_rng(0).uniform((x - 10, y - 10, 2), (x + 10, y + 10, 4), (60000, 3)).astype("f4")) < 0).mean(); assert fill(0, 30) < .85 * fill(0, 110)


def test_shoe(samples):
    """One piece around the foot, which has its room, on a smooth edge"""
    import shoe as S
    b = samples.shoe(); foot = S.last(); m = b.mesh(.6); d = foot(m.verts); assert d.min() > -2.5 and m.pieces() == 1 and 180 < m.volume / 1000 < 330; assert (b.set(thicker=.3).mesh(.8).volume > 1.2 * b.mesh(.8).volume)


def test_fan(samples):
    """In one piece at both ends of the slider"""
    b = samples.fan(); assert all(b.set(thicker=t).connections(h=.5).whole for t in (-.2, .4))


def test_trees(samples):
    """The figure would not print alone; with its supports nothing is left"""
    s = samples.trees().trees; bad = lambda r: sum(f[5] for f in r.faults); assert bad(fk.printable(s.part, how="layers", angle=50)) > 200 and bad(s.check()) < 3 and s.feet < 40


def test_sole(samples):
    """One piece at both ends of the slider; more struts to the volume under heel and ball than under the arch"""
    b = samples.sole(); assert all(b.set(strut=s).connections(h=.35).whole for s in (.6, 1.4)); fill = lambda x: (b(np.random.default_rng(0).uniform((x - 14, -14, -14), (x + 14, 14, -4), (60000, 3)).astype("f4")) < 0).mean(); assert min(fill(28), fill(190)) > 1.4 * fill(100)
