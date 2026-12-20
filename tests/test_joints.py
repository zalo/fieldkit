import math
import numpy as np, pytest
import fieldkit as fk


def test_split_solid():
    b = fk.box(60, 40, 12); s = fk.split(b, fk.plane("x", 0)); c = s.check(h=.4); assert len(s) == 2 and c["seams"][0]["gap"] == 0 and c["seams"][0]["opens"]
    v = [p["volume"] for p in c["pieces"]]; whole = 60 * 40 * 12; assert whole * .985 < sum(v) < whole and s[0].mesh(.4).verts[:, 0].max() > 3   # the tongue
    assert float(s[0]([(1., 0, 0)])[0]) < 0 < float(s[1]([(1., 0, 0)])[0])


def test_split_lattice_gets_solid_edges(tmp_path):
    W = fk.box(80, 50, 40, round=15).shell(8); L = fk.gyroid(9, .8) & W; s = fk.split(L, [fk.plane("x", 0), fk.plane("z", 0)], within=W, pins=(3, 5), spacing=30); assert len(s) == 4 and s.pins and all(q.filled < .4 for q in s.seams)
    c = s.check(h=.6); assert all(q["opens"] and q["gap"] == 0 and q["pins"] >= 2 for q in c["seams"])
    m = s.whole; g = np.random.default_rng(0).uniform((-40, -25, -1.8), (40, 25, 1.8), (20000, 3)); g = g[W(g) < -.1]; assert (m(g) < 0).all()   # no foam at the seam
    far = np.random.default_rng(1).uniform((-40, -25, 12), (-10, 25, 20), (5000, 3)); assert np.allclose(m(far) < 0, L(far) < 0)   # and the cells elsewhere are the same
    n = s.save(tmp_path / "s.3mf", h=1.); assert n > 1000 and len(fk.load(tmp_path / "s.3mf").bodies) == 4 + len(s.pins)


def test_split_to_fit():
    b = fk.box(300, 100, 20); s = fk.split(b, bed=(120, 120, 120)); assert len(s) == 3 and all(p["size"][0] <= 120 for p in s.check(h=1.5)["pieces"])
    with pytest.raises(ValueError, match="fits"): fk.split(b, bed=(400, 400, 400))
    with pytest.raises(ValueError, match="too thin"): fk.split(fk.box(40, 40, .8), fk.plane("x", 0))
    with pytest.raises(ValueError, match="too thin for magnets"): fk.split(fk.box(40, 40, 6), fk.plane("x", 0), magnets=(8, 2))


def test_puzzle_locks():
    s = fk.split(fk.box(100, 60, 5), fk.plane("x", 0), key="puzzle", spacing=20); c = s.check(h=.4)["seams"][0]; assert c["gap"] == 0 and c["opens"]   # goes together across the sheet
    q = s.seams[0]; a = s[0].mesh(.4).verts; assert len(q.knobs) >= 2 and float(s[1](a - [2., 0, 0]).min()) < -.3   # but does not come apart along it


def test_auxetic():
    r = fk.auxetic_ratio(); e = fk.effective(fk.auxetic(10, .8), (10, 10 * r, 10), "TPU 95A", n=32); S = np.linalg.inv(e.matrix); assert r == pytest.approx(3 ** .5) and -1.05 < -S[0, 1] / S[0, 0] < -.75 and -1.05 < -S[0, 1] / S[1, 1] < -.65
    e = fk.effective(fk.auxetic(10, .8, angle=-30), (10, 10 * fk.auxetic_ratio(-30), 10), "TPU 95A", n=32); assert e.matrix[0, 1] > 0   # ordinary hexagons
    b = fk.auxetic(10, .8); p = np.random.default_rng(0).uniform(-20, 20, (4000, 3)); g = (b(p + [1e-2, 0, 0]) - b(p - [1e-2, 0, 0])) / 2e-2; assert np.abs(g).max() < 1.02 and np.allclose(b(p), b(p + [10, 10 * r, 0]), atol=1e-4)
    with pytest.raises(ValueError, match="angle"): fk.auxetic(10, 1, angle=80)


def test_auxetic_on_a_face():
    import build123d as bd
    part = fk.cad(bd.Cylinder(20, 40), name="tube"); m = fk.cells_on(max(part.cad.faces() if hasattr(part, "cad") else bd.Cylinder(20, 40).faces(), key=lambda f: f.area), (8, 8 * 3 ** .5, 3)); b = fk.auxetic(m, .8); v = b.measure(.25); assert .12 < v["volume"] / (math.pi * (400 - 289) * 40) < .35


def test_pivot():
    h = fk.pivot(20, 1., 6, axis="z", height=10); lo, hi = h.extent(); assert np.allclose(hi, [22.5, 22.5, 5], atol=.05) and float(h([(0, 0, 0)])[0]) < 0
    a = np.radians(30); on = np.c_[12 * np.cos(a), 12 * np.sin(a), 0]; assert float(h(on)[0]) == pytest.approx(-.5, abs=.01) and float(h([(12, 0, 0)])[0]) > 1
    part = h - (fk.slab("y", -1, 1) - h.disc); E = 26. / (1 - .45 ** 2); up, down = fk.box(60, 40, 20).move(0, 32, 0), fk.box(60, 40, 20).move(0, -32, 0)
    r = fk.study(part, "TPU 95A").fix(up).load(down, moment=(0, 0, 10.)).solve(h=.4, check=False); u = r.at([(0, -21.2, 0)])["displacement"][0]; k = 10 / (abs(u[0]) / 21.2); L = 20 - h.hub; q = 4 * E * 10 / 12 / L * (1 + 3 * h.hub / L + 3 * (h.hub / L) ** 2) * 3 / 2
    assert k == pytest.approx(q, rel=.05)   # wide leaves clamped at both ends, two sets in a row


def _pierced():
    W = fk.box(80, 50, 40, round=15).shell(8); hole = fk.cylinder(12, 60); return (fk.gyroid(9, .8) & W) - hole, W, hole


def test_seam_leaves_openings_open():
    L, W, hole = _pierced(); s = fk.split(L, fk.plane("x", 0), within=W - hole, magnets=(3, 1.5), spacing=25); g = np.random.default_rng(0).uniform((-6, -25, -20), (6, 25, 20), (60000, 3)); g = g[(W(g) < 0) & (hole(g) < -.05)]
    assert len(g) > 500 and not (s.whole(g) < 0).any() and (hole(s.seams[0].spots_) > 0).all() and s.seams[0].open == 0
    c = s.check(h=.5); assert c["seams"][0]["opens"] and c["seams"][0]["gap"] == 0 and [p["separate"] for p in c["pieces"]] == [1, 1]


def test_seam_across_an_opening_is_reported(recwarn):
    L, W, hole = _pierced(); fk.split(L, fk.plane("x", 0), within=W - hole); fk.split(fk.gyroid(9, .8) & W, fk.plane("x", 0), within=W); assert not recwarn.list
    with pytest.warns(UserWarning, match="crosses an opening"): fk.split(L, fk.plane("x", 0), within=W)


def test_tongue_comes_out_of_a_leaning_wall():
    W = fk.cone(40, 14, 40).shell(6) & fk.slab("z", -18, 18); s = fk.split(W, fk.plane("z", 0), within=W); q = s.seams[0]; assert q.flat and np.allclose(np.abs(q.normal), [0, 0, 1], atol=1e-3)
    c = s.check(h=.4)["seams"][0]; assert c["opens"] and c["gap"] == 0
    p = s[0].mesh(.4).verts; assert q.cut(p).max() > .8 * q.reach   # and it is still there
