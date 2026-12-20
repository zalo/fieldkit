"""Does a part hang together? Loose pieces, and what would come off without thin material."""
import json, subprocess, sys, warnings
import numpy as np
import pytest
import fieldkit as fk


def balls(rod): return fk.sphere(6).move(-9) | fk.sphere(6).move(9) | fk.cylinder(rod / 2, 14).rotate(90, "y")


def said(f):
    with warnings.catch_warnings(record=True) as w: warnings.simplefilter("always"); r = f()
    return r, [str(q.message) for q in w]


def test_pieces():
    b = fk.box(10) | fk.box(10).move(30) | fk.box(1).move(0, 20); c = b.connections(); assert not c.whole and len(c.pieces) == 3 and [p["scrap"] for p in c.pieces] == [False, False, True] and len(c.scraps) == 1 and c.settled
    assert c.pieces[2]["volume"] == pytest.approx(1, .02) and np.allclose(c.pieces[2]["centre"], (0, 20, 0), atol=.02) and np.allclose(c.pieces[2]["size"], 1, atol=.02) and sum(p["share"] for p in c.pieces) == pytest.approx(1)
    assert "3 separate pieces" in str(c) and "scrap  1 mm3 at (0.0, 20.0, 0.0)" in str(c); assert json.loads(json.dumps(c.as_dict()))["count"] == 3; assert b.apart(3).connections().whole and not b.apart(2).connections().whole
    assert (fk.sphere(10) - fk.sphere(5)).connections().whole   # a hollow is not a piece


@pytest.mark.parametrize("make, width", [(balls, .6), (lambda w: fk.sphere(5).move(-np.sqrt(25 - w * w / 4)) | fk.sphere(5).move(np.sqrt(25 - w * w / 4)), .5), (lambda w: fk.box(10).move(-8) | fk.box(10).move(8) | fk.box(8, 8, w), .5)], ids=["rod", "balls", "web"])
def test_necks(make, width):
    c = make(width).connections(least=.8); assert len(c.pieces) == 1 and c.settled and not c.whole and len(c.parts) == 2 and len(c.necks) == 1, str(c)
    n = c.necks[0]; assert n["width"] == pytest.approx(width, abs=.04) and np.abs(n["at"]).max() < 4.5 and n["between"] == [0, 1]; assert c.split and "falls into 2 parts" in str(c) and "between part 1 and part 2" in str(c)
    d = make(.84).connections(least=.8); assert d.whole and len(d.parts) == 1 and not d.necks, str(d)


def test_walls():
    s = fk.sphere(20).shell(3).connections(least=.8); assert s.whole and s.thin < .01, str(s)
    g = lambda w: (fk.gyroid(8, w) & fk.sphere(12)).connected(.3); a, b = g(1.).connections(least=.8), g(.5).connections(least=.8); assert a.whole and a.thin < .02, str(a); assert not b.whole and b.thin > .9, str(b)
    f = (fk.box(20) | fk.sphere(1).move(11.2)).connections(least=.8), (fk.box(20) | fk.sphere(1).move(10.98)).connections(least=.8); assert not f[0].split and len(f[0].scraps) == 1 and not f[1].whole and not f[1].split and "1 small bit comes off" in str(f[1]), str(f[1])


def test_torn_walls_are_not_called_whole():
    """Cells too large for a wall leave thousands of crumbs, while the rest may still be one piece."""
    b = fk.gyroid(12, .5) & fk.box(60); m = b.mesh(.6); assert m.pieces() == 1 and m.crumbs() > 1000; p, w = said(lambda: b.print_mesh(.6)); assert p.h < .6 and p.pieces() == 1 and not p.crumbs() and not w
    _, w = said(lambda: b._file_mesh(.6)); assert len(w) == 1 and "thinner than the cells" in w[0] and "smaller h" in w[0]


def test_warnings_when_saving(tmp_path):
    b = (fk.box(10) | fk.box(10).move(30)).named("Pair"); p = tmp_path / "a.3mf"
    for f in ("a.3mf", "a.stl", "a.step"):
        _, w = said(lambda: b.save(tmp_path / f)); assert len(w) == 1 and w[0].startswith("Pair is not in one piece: 2 separate pieces") and "pieces=2" in w[0], w
        assert not said(lambda: b.save(tmp_path / f, pieces=2))[1] and not said(lambda: b.apart(2).save(tmp_path / f))[1]
    _, w = said(lambda: b.save(p, pieces=3)); assert "3 were announced" in w[0]; assert not said(lambda: fk.box(10).save(p))[1]
    with warnings.catch_warnings(record=True) as w: warnings.simplefilter("always"); b.save(p)
    assert w[0].filename == __file__   # it points at the line that saves


def test_announced_pieces(tmp_path):
    b = (fk.box(10) | fk.box(10).move(30)).apart(2); p = tmp_path / "a.3mf"; b.save(p); q = fk.load(p).bodies[0]; assert q.connections().whole and q.connections().meant == 2
    assert (q | fk.box(5)).connections().meant == 1 and q.move(5).connections().meant == 2; assert not said(lambda: q.save(p))[1]
    with pytest.raises(ValueError): b.apart(0)


def test_connected():
    b = fk.box(10) | fk.box(8).move(30) | fk.box(1).move(0, 20); assert b.connected(.3).measure(.2)["volume"] == pytest.approx(1000, .01); k = b.connected(.3, keep=2); assert k.connections().whole and k.measure(.2)["volume"] == pytest.approx(1512, .01)
    assert (fk.box(10) | fk.box(8).move(30)).connected(.3, keep=2).connections().whole   # nothing to drop, but announced


def test_the_stored_mesh_is_used_again(tmp_path):
    w = fk.param("wall", 1., min=.5, max=2); b = fk.gyroid(12, w) & fk.box(40); p = tmp_path / "a.3mf"; b.save(p, h=.31); q = fk.load(p).bodies[0]; assert q._stored.h == q._cell == pytest.approx(.31)
    q.save(tmp_path / "b.3mf"); r = fk.load(tmp_path / "b.3mf").bodies[0]; assert np.array_equal(r._stored.verts, q._stored.verts) and np.array_equal(r._stored.tris, q._stored.tris)
    c = q.set(wall=1.2); assert c._stored is None and c.print_mesh().h == pytest.approx(.31); assert q.offset(.1)._cell is None; assert c.mesh(.31).volume > 1.1 * q._stored.volume
    q.save(tmp_path / "a.stl"); f = np.fromfile(tmp_path / "a.stl", np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]), offset=84); assert np.array_equal(f["v"], q._stored.verts[q._stored.tris]); n = np.cross(f["v"][:, 1] - f["v"][:, 0], f["v"][:, 2] - f["v"][:, 0]); assert np.einsum("ij,ij->i", n, f["n"]) == pytest.approx(np.linalg.norm(n, axis=1), abs=1e-5)


def test_meshes_that_do_not_fit_are_refused():
    with pytest.raises(ValueError, match=r"mesh with cells of 0.03 mm .* million triangles .* larger cells|free now"): (fk.gyroid(2, .3) & fk.box(200, 200, 200)).mesh(.03)


def test_command(tmp_path):
    p = tmp_path / "a.3mf"; balls(.6).named("Dumbbell").save(p); r = json.loads(subprocess.run([sys.executable, "-m", "fieldkit", "measure", str(p), "--least", ".8"], check=True, capture_output=True, text=True).stdout)["Dumbbell"]["connections"]; assert not r["whole"] and r["count"] == 1 and len(r["parts"]) == 2 and r["necks"][0]["width"] == pytest.approx(.6, abs=.04)
