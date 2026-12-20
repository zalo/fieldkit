import math
import numpy as np, pytest
import fieldkit as fk


def grad(b, p, e=1e-2): return np.stack([b(p + o) - b(p - o) for o in np.eye(3) * e], 1) / (2 * e)


def test_straight_fibres_have_the_right_size():
    m = fk.oriented_cells(fk.box(40), (1, 0, 0), 5.); p = np.random.default_rng(0).uniform(-17, 17, (3000, 3)); s = fk.Body(m.size.x)(p); assert np.median(s) == pytest.approx(5, rel=.03) and m.forks == 0
    b = fk.fibres(fk.box(40), (1, 0, 0), 5., .6); g = grad(b, p); assert np.abs(g[:, 0]).max() < .05   # nothing changes along the fibres
    assert (b(p) < 0).mean() == pytest.approx(2.8 * .6 / 5, rel=.12)
    n = grad(b, p[np.abs(b(p)) < .15]); n = n / np.linalg.norm(n, axis=1)[:, None]; assert np.median(np.abs(n[:, 2])) == pytest.approx(math.sqrt(.5), abs=.06)   # walls at 45 degrees


def test_directions_and_forks():
    x, y, z = fk.pos; box = fk.box(36, 36, 12); ring = fk.oriented_cells(box, fk.vector(-y, x, 0.), 5.); star = fk.oriented_cells(box, fk.vector(x, y, .001), 5.); assert star.forks > 4 * max(ring.forks, 5.)
    p = np.random.default_rng(0).uniform((-16, -16, -5), (16, 16, 5), (3000, 3)); p = p[np.hypot(p[:, 0], p[:, 1]) > 8]; t = np.c_[-p[:, 1], p[:, 0], 0 * p[:, 0]]; t /= np.linalg.norm(t, axis=1)[:, None]
    b = fk.fibres(box, fk.vector(-y, x, 0.), 5., .6); g = grad(b, p); assert np.median(np.abs((g * t).sum(1))) < .12 * np.median(np.linalg.norm(g, axis=1))


def test_gyroid_on_directions_and_file(tmp_path):
    b = fk.box(30); m = fk.oriented_cells(b, (1, 1, 0), 8., waves=3); g = (fk.gyroid(m, .8) & b).named("turned"); v = g.measure(.3)["volume"] / 27000; assert v == pytest.approx(3.09 * .8 / 8, rel=.12)
    g.save(tmp_path / "g.3mf", h=.5); q = fk.load(tmp_path / "g.3mf")[0]; p = np.random.default_rng(0).uniform(-14, 14, (2000, 3)); assert np.allclose(q(p), g(p), atol=2e-3)


def test_along_stress():
    """In a bar under tension the fibres follow the pull"""
    b = fk.box(40, 10, 10); r = fk.study(b, "PLA").fix("-x").load("+x", force=(100, 0, 0)).solve(h=2, check=False); d = r.principal([(0, 0, 0), (5, 2, 1)]); assert np.allclose(np.abs(d[:, 0]), 1, atol=.02)
    f = fk.fibres(b, r.principal, 4., .5); p = np.random.default_rng(0).uniform((-12, -4, -4), (12, 4, 4), (1500, 3)); g = grad(f, p); assert np.median(np.abs(g[:, 0])) < .1


def test_messages():
    with pytest.raises(ValueError, match="profile"): fk.fibres(fk.box(20), (1, 0, 0), profile="round")
    with pytest.raises(ValueError, match="waves"): fk.oriented_cells(fk.box(20), (1, 0, 0), waves=4)


def test_side_of_a_lattice_carries_the_load():
    """Sides are found where the area is, even when a single vertex overshoots"""
    from fieldkit.study import Skin
    b = fk.box(30) & fk.fibres(fk.box(30), (1, 0, 0), 5.3, .5); k = Skin(b, .6)
    for w in ("+z", "-x", "+x"): m = k.pick(w); assert k.a[m].sum() > 40
