"""Tree supports (beta): they hold what hangs over, keep clear of the part, and can be hollow"""
import numpy as np
import pytest
import fieldkit as fk

area = lambda r: sum(f[5] for f in r.faults)
def arch(): return fk.box(60, 24, 8).move(0, 0, 46) | fk.box(10, 24, 50).move(-25, 0, 25) | fk.sphere(12).move(22, 0, 30)
def cloud(b, n=300000): lo, hi = b.extent(); return np.random.default_rng(0).uniform(lo, hi, (n, 3))


@pytest.fixture(scope="module")
def solid(): return fk.supports(arch())
@pytest.fixture(scope="module")
def hollow(): return fk.supports(arch(), wall=.45)


@pytest.mark.parametrize("kind", ["solid", "hollow"])
def test_part_prints_with_them(kind, request):
    s = request.getfixturevalue(kind); before = fk.printable(arch(), how="layers", angle=50); after = s.check(); assert area(before) > 1000 and area(after) < .005 * area(before) and not after.counts["island"], after
    assert s.feet and "beta" in repr(s) and s.feet + s.stands < len(s.tips) / 4   # branches have merged


@pytest.mark.parametrize("kind", ["solid", "hollow"])
def test_gap_and_plate(kind, request):
    s = request.getfixturevalue(kind); p = cloud(s.body); inside = s.body(p) < 0; assert inside.sum() > 1000 and arch()(p[inside]).min() > .2 - 1e-4 and s.body.box()[0][2] > -.01


def test_wall(solid, hollow):
    """What is hollow is a subset, its outside is the same, and its walls have the thickness asked for"""
    p = cloud(solid.body); a, b = solid.body(p), hollow.body(p); assert not ((b < 0) & (a > 1e-4)).any() and not ((a > -.44) & (a < -1e-4) & (b > 1e-4) & (p[:, 2] > .5)).any()   # above the open end, a layer of .45 below the surface is never missing
    assert hollow.body.mesh(.2).volume < .85 * solid.body.mesh(.2).volume
    c = fk.box(400, 400, .4).move(0, 0, .2); m = (solid.body & c).mesh(.1).volume, (hollow.body & c).mesh(.1).volume; assert m[1] < .7 * m[0]   # open at the plate


def test_wall_is_a_parameter(tmp_path):
    b = fk.supports(arch(), wall=fk.param("skin", .5, min=.3, max=2)).body; f = tmp_path / "s.3mf"; fk.save(f, arch(), b); r = fk.load(f).bodies; assert len(r) == 2 and "skin" in r[1].params
    p = cloud(b, 50000); assert np.abs(r[1](p) - b(p)).max() < 1e-3 and (r[1].set(skin=1.)(p) < 0).sum() > (r[1](p) < 0).sum()


def test_plate_only_and_within():
    table = fk.box(40, 40, 4).move(0, 0, 2) | fk.box(6, 40, 30).move(-17, 0, 15) | fk.box(40, 40, 4).move(0, 0, 30); s = fk.supports(table, spacing=5); t = fk.supports(table, spacing=5, plate=True); assert s.stands and not t.stands and t.feet and len(t.tips) < len(s.tips)
    w = fk.supports(table, spacing=5, within=fk.box(100, 20, 100).move(0, 10, 0)); assert (w.tips[:, 1] >= 0).all() and len(w.tips) < len(s.tips)


def test_lattice_and_mesh():
    """Any body will do"""
    g = fk.gyroid(12, 1.2) & fk.sphere(20); s = fk.supports(g, plate=True); assert not s.stands and area(s.check()) < area(fk.printable(g, how="layers", angle=50)); m = fk.sphere(15).mesh(1.); assert fk.supports(fk.mesh(m.verts, m.tris)).feet


def test_mistakes():
    with pytest.raises(ValueError, match="no supports"): fk.supports(fk.box(10))
    with pytest.raises(ValueError, match="angle"): fk.supports(arch(), angle=95)
    with pytest.raises(ValueError, match="wall"): fk.supports(arch(), wall=-1)
