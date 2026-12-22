"""From a person to a part: anchor points, changes of shape, bodies from points, repaired meshes, feet of known size"""
import sys
from pathlib import Path
import numpy as np, pytest
import fieldkit as fk
from fieldkit import foot as F
from fieldkit.photos import _similar, clean

ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "examples"))


def cloud(part, n=20000, noise=.05, h=.7, seed=0):
    m = part.mesh(h); v = m.verts[m.tris]; w = np.linalg.norm(np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0]), axis=1); r = np.random.default_rng(seed); i = r.choice(len(w), n, p=w / w.sum()); u = np.sort(r.random((n, 2)), 1); return v[i, 0] * u[:, :1] + v[i, 1] * (u[:, 1:] - u[:, :1]) + v[i, 2] * (1 - u[:, 1:]) + r.normal(0, noise, (n, 3))


def test_anchors():
    """The value at each point, also where their ranges overlap; the other value far away; parameters"""
    a = fk.param("a", 4., min=1, max=9); f = fk.anchors([(0, 0, 0, 2, 20), (12, 0, 0, a, 20)], 9.); b = fk.body(f, (-99,) * 3, (99,) * 3); p = np.array([(0, 0, 0), (12, 0, 0), (60, 0, 0), (6, 0, 0)], "f4")
    assert np.allclose(b(p)[:3], (2, 4, 9), atol=1e-3) and 2 < b(p)[3] < 4.5 and abs(b.set(a=7)(p)[1] - 7) < 1e-2
    with pytest.raises(ValueError, match="value, range"): fk.anchors([(0, 0, 0, 1)], 2.)


def test_anchor_points_make_voronoi_cells_smaller():
    b = fk.box(80, 30, 14); v = fk.voronoi(b, fk.anchors([(-30, 0, 0, 5, 40)], 11.), .5, clip="conforming", relax=1); x = v.seeds[(np.abs(v.seeds) < (40, 15, 7)).all(1), 0]; assert (x < -20).sum() > 3 * (x > 20).sum() and v.connections(h=.25).whole


def test_edges_run_along_a_box():
    r = fk.edges(fk.box(40, 20, 10), .8); P, E = r.graph; assert np.linalg.norm(P[E[:, 0]] - P[E[:, 1]], axis=1).sum() == pytest.approx(4 * (40 + 20 + 10 - 6 * .8), rel=.05) and r.mesh(.3).pieces() == 1
    with pytest.raises(ValueError, match="no edge"): fk.edges(fk.sphere(10))


A = np.array([(0, 0, 0), (40, 0, 0), (0, 20, 0), (0, 0, 10), (40, 20, 10), (20, 10, 5.)])


@pytest.mark.parametrize("many", [False, True])
def test_morph(many):
    """Marks land on marks, points and bodies agree, distances are never too large"""
    a = np.r_[A, np.random.default_rng(5).uniform((0, 0, 0), (40, 20, 10), (60, 3))] if many else A; b = a + np.stack([.05 * a[:, 1], 1.5 * np.sin(a[:, 0] / 15), .1 * a[:, 0]], 1); m = fk.morph(a, b); part = fk.box(40, 20, 10).move(20, 10, 5)
    assert np.abs(m.points(a) - b).max() < 1e-6; q = m(part); v = part.mesh(1.).verts; assert np.abs(q(m.points(v).astype("f4"))).max() < (.06 if many else 2e-3); p = np.random.default_rng(1).uniform(q.lo, q.hi, (4000, 3)); s = q.mesh(.5).verts
    from scipy.spatial import cKDTree
    assert (np.abs(q(p.astype("f4"))) <= cKDTree(s).query(p)[0] + .1).all()


def test_morph_keeps_struts_and_says_no_to_folds():
    b = fk.beams(A, [(0, 1), (0, 2), (4, 5)], 1.2); m = fk.morph(A, A * (1.5, 1, 1)); s = fk.sources(m.struts(b))[0]; assert np.allclose(s.radii, 1.2) and np.allclose(s.nodes[1], (60, 0, 0), atol=1e-4)
    with pytest.raises(ValueError, match="no struts"): m.struts(fk.box(5))
    with pytest.raises(ValueError, match="one plane"): fk.morph(A[[0, 1, 2, 4]] * (1, 1, 0), A[[0, 1, 2, 4]])
    c = A.copy(); c[5] = (90, 10, 5)
    with pytest.raises(ValueError, match="folds"): fk.morph(A, c)(fk.box(40, 20, 10).move(20, 10, 5))


@pytest.mark.parametrize("given", [True, False])
def test_from_points(given, tmp_path):
    """A box with a dome from noisy points with strays; a file gives the same"""
    s = fk.box(30, 20, 12, round=3) | fk.sphere(9).move(8, 0, 8); p = cloud(s); n = s.normals(p) if given else None; p, n = np.r_[p, np.random.default_rng(1).uniform(-30, 30, (60, 3))], None if n is None else np.r_[n, np.tile([0, 0, 1.], (60, 1))]
    b = fk.from_points(p, n); m = b.mesh(.5); e = np.abs(s(m.verts)); assert m.closed() and m.pieces() == 1 and e.mean() < .04 and e.max() < .5 and m.volume == pytest.approx(s.mesh(.5).volume, rel=.01)
    if given: np.savetxt(tmp_path / "p.csv", np.c_[p, n], delimiter=",", header="x,y,z,nx,ny,nz"); assert fk.from_points(tmp_path / "p.csv").mesh(.5).volume == pytest.approx(m.volume, rel=1e-3)


def test_repair():
    """A soup of triangles with a hole, some turned round, some double: closed, and the volume is right; a hollow stays hollow"""
    m = fk.box(20, 14, 8, round=2).mesh(.6); r = np.random.default_rng(0); t = m.tris[m.verts[m.tris].mean(1)[:, 0] < 9.5]; w = r.random(len(t)) < .3; t[w] = t[w][:, ::-1]; t = np.r_[t, t[:50]]; q = fk.Mesh(m.verts[t].reshape(-1, 3), np.arange(3 * len(t)).reshape(-1, 3)).repair()
    assert q.closed() and q.repaired["holes"] == 1 and q.repaired["dropped"] == 50 and .93 * m.volume < q.volume < m.volume
    h = fk.sphere(10).shell(2).mesh(.6); assert fk.Mesh(h.verts, h.tris[:, ::-1]).repair().volume == pytest.approx(h.volume, rel=1e-5)


def test_files_and_counts(tmp_path):
    m = fk.box(20, 14, 8).subtract(fk.cylinder(3, 20)).mesh(.4); s = m.simplify(count=600); assert len(s.tris) <= 600 and s.closed() and s.volume == pytest.approx(m.volume, rel=.01) and s.tolerance < .2
    for e in ("ply", "obj", "stl"): s.save(tmp_path / f"a.{e}"); q = fk.Mesh.read(tmp_path / f"a.{e}"); assert len(q.tris) == len(s.tris) and len(q.verts) == len(s.verts) and q.volume == pytest.approx(s.volume, rel=1e-5) and q.closed()
    (tmp_path / "t.ply").write_text("ply\nformat ascii 1.0\nelement vertex 4\nproperty float x\nproperty float y\nproperty float z\nproperty uchar red\nelement face 2\nproperty list uchar int vertex_indices\nend_header\n0 0 0 9\n1 0 0 9\n1 1 0 9\n0 1 0 9\n4 0 1 2 3\n3 0 1 2\n"); q = fk.Mesh.read(tmp_path / "t.ply"); assert q.tris.tolist() == [[0, 1, 2], [0, 2, 3], [0, 1, 2]]
    with pytest.raises(ValueError, match="too few"): fk.sphere(10).mesh(1.).simplify(count=2)


@pytest.fixture(scope="module")
def person():
    import custom_shoe as C
    p, n, true = C.made_up(2); return C, p, n, F.stand(true)


def test_foot_sizes(person):
    """From a noisy, turned scan that stops above the ankle: every size within 1 mm of the true one"""
    C, p, n, true = person; a, b = F.measure(true), F.measure(F.stand(fk.from_points(p, n))); assert set(a) == set(F.SIZES) and all(abs(a[k] - b[k]) < 1 for k in a), (a, b)
    c = F.measure(F.stand(fk.from_points(p * (1, -1, 1), n * (1, -1, 1)), "right")); assert all(abs(c[k] - b[k]) < .5 for k in b)


def test_shoe_for_one_person(person):
    """The last fits the scan, and the struts of the shoe lie no deeper in this foot than those of the standard shoe in its own"""
    C, p, n, true = person; last = C.S.last(); f = F.stand(fk.from_points(p, n)); v = last.mesh(4.).verts; e = np.abs(f(F.fit(last, f).points(v[v[:, 2] < 70]).astype("f4"))); assert e.mean() < .2 and np.quantile(e, .99) < .7
    b, sizes, good, _ = C.make((p, n), "left"); assert good["deepest_in_foot"] <= good["deepest_in_last"] + .2 and b.connections(h=.5).whole
    wide = F.fit(last, f, width=5).points(v) - F.fit(last, f).points(v); assert wide[:, 1].max() > 3 and wide[:, 1].min() < -3


def test_photos_without_cameras():
    """What can be checked without photos: scale and floor from marks, and what stands on the sheet"""
    r = np.random.default_rng(0); a = r.normal(size=(30, 3)); q = np.linalg.qr(r.normal(size=(3, 3)))[0]; q *= np.linalg.det(q); k, R, s = _similar(a, 3.5 * a @ q.T + (1, 2, 3)); assert abs(k - 3.5) < 1e-9 and np.allclose(R, q) and np.allclose(s, (1, 2, 3))
    b = fk.box(60, 40, 50, round=6).move(0, 0, 25); p = cloud(b, 60000, .1); n = b.normals(p); up = p[:, 2] > 3; far = r.uniform((120, 80, 5), (130, 90, 15), (300, 3)); P, N = clean(np.r_[p[up], far], np.r_[n[up], np.tile([0, 0, 1.], (300, 1))]); assert P[:, 0].max() < 40 and P[:, 2].min() == 0; m = (fk.from_points(P, N, detail=1.6) - fk.plane("z", 0)).mesh(1.); assert m.volume == pytest.approx(b.mesh(1.).volume, rel=.03)
