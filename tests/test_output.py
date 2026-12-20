"""What leaves for a machine: layers and lighter meshes."""
import zipfile
import numpy as np
import pytest
import fieldkit as fk


def test_layers():
    b = fk.box(30, 20, 10) - fk.cylinder(5, 20); s = b.slices(.1); assert len(s) == 100 and all(len(s.loops(k)) == 2 for k in range(100))
    a, c = sorted(s.loops(50), key=len); assert len(a) == 4 and np.allclose(sorted(map(tuple, np.abs(a))), [(15, 10)] * 4, atol=1e-4) and np.abs(np.hypot(*c.T) - 5).max() < .006   # corners stay corners
    area = lambda l: float((l[:, 0] * np.roll(l[:, 1], -1) - np.roll(l[:, 0], -1) * l[:, 1]).sum() / 2); assert area(a) == pytest.approx(600, 1e-4) and area(c) == pytest.approx(-25 * np.pi, 2e-3)
    assert np.allclose(s.areas, 600 - 25 * np.pi, rtol=1e-3) and s.volume == pytest.approx(b.measure(.1)["volume"], 1e-3)


def test_layers_of_a_lattice():
    b = (fk.gyroid(7, 1.) & fk.sphere(12)).rotate(20, "x"); s = b.slices(.05, h=.15); assert s.volume == pytest.approx(b.measure(.15)["volume"], .004)
    for k in range(0, len(s), 40):   # every point lies on the surface, in the middle of its layer
        p = np.concatenate(s.loops(k)) if s.loops(k) else np.zeros((0, 2)); assert np.abs(b(np.c_[p, np.full(len(p), s.z[k] - .025)])).max(initial=0) < .075
    m = s.mask(100, .05); assert m.sum() / 255 * .0025 == pytest.approx(s.areas[100], 1e-4)


def test_layer_files(tmp_path):
    import lib3mf
    b = fk.sphere(8).shell(2).named("ball"); s = b.slices(.5, h=.2); f = tmp_path / "a.3mf"; s.save(f); m = lib3mf.get_wrapper().CreateModel(); r = m.QueryReader("3mf"); r.SetStrictModeActive(True); r.ReadFromFile(str(f)); assert r.GetWarningCount() == 0
    q = m.GetSliceStacks(); assert q.MoveNext(); k = q.GetCurrentSliceStack(); assert k.GetSliceCount() == 32 and k.GetSlice(16).GetPolygonCount() == 2 and k.GetSlice(31).GetZTop() == pytest.approx(16)
    s.save(tmp_path / "a.cli"); d = (tmp_path / "a.cli").read_bytes(); i = d.index(b"$$HEADEREND") + 11; head = d[:i].decode(); assert "$$BINARY" in head and "$$LAYERS/000032" in head; u = float(head.split("$$UNITS/")[1].split("\n")[0]); layers = loops = 0; area = 0.
    while i < len(d):
        c = int.from_bytes(d[i:i + 2], "little"); i += 2
        if c == 127: layers += 1; i += 4
        else: assert c == 130; _, way, n = np.frombuffer(d, "<i4", 3, i); p = np.frombuffer(d, "<f4", 2 * n, i + 12).reshape(-1, 2).astype(float) * u; i += 12 + 8 * n; assert (p[0] == p[-1]).all(); a = (p[:-1, 0] * p[1:, 1] - p[1:, 0] * p[:-1, 1]).sum() / 2; assert (a > 0) == way; area += a; loops += 1
    assert layers == 32 and loops == s.first[-1] and area * .5 == pytest.approx(s.volume, 1e-3)
    s.save(tmp_path / "a.zip", pixel=.1, size=(200, 180)); z = zipfile.ZipFile(tmp_path / "a.zip"); assert len(z.namelist()) == 32
    from PIL import Image
    assert Image.open(z.open("0016.png")).size == (200, 180); s.save(tmp_path / "a.svg"); assert (tmp_path / "a.svg").read_text().count("<g ") == 32


def test_simplify(tmp_path):
    b = (fk.box(30, 20, 10) - fk.cylinder(5, 20)) | fk.sphere(5).move(15, 0, 5); m = b.mesh(.2); q = m.simplify(.01); assert q.closed() and len(q.tris) < len(m.tris) / 40; f = q.verts[q.tris]; r = np.random.default_rng(0); p = (f[r.integers(0, len(f), 50000)] * r.dirichlet((1, 1, 1), 50000)[..., None]).sum(1)
    assert np.abs(b(p)).max() < .02 and q.volume == pytest.approx(m.volume, 1e-3)
    l = (fk.gyroid(8, 1) & fk.box(30, 30, 30)); a, c = l.mesh(.25), l.mesh(.25).simplify(.02); assert c.closed() and len(c.tris) < .45 * len(a.tris) and c.volume == pytest.approx(a.volume, 1e-3)
    n = b.save(tmp_path / "a.3mf", h=.2); k = b.save(tmp_path / "b.3mf", h=.2, simplify=.01); assert k < n / 5


def test_crumbs_do_not_fill_space():
    """A mesh with a crumb that has no thickness: rounding decides whether it counts as solid or hollow, and it once turned everything outside into solid"""
    m = fk.box(20, 20, 20).mesh(1.); c = np.array([[5, 5, 5], [6, 5, 5], [5, 6, 5], [5.4, 5.4, 5 - 1e-7]], "f4"); t = np.array([[0, 1, 2], [0, 3, 1], [1, 3, 2], [2, 3, 0]]); ask = np.array([[30, 0, 0], [0, 0, 0], [5.3, 5.3, 5.]])
    for w in (t, t[:, ::-1]): d = fk.native.Source.mesh(np.concatenate([m.verts, c]), np.concatenate([m.tris, (w + len(m.verts)).astype("u4")]))(ask); assert np.allclose(d, [20, -10, -4.7], atol=1e-4) or np.allclose(d[:2], [20, -10], atol=1e-4)


def test_step(tmp_path):
    """A STEP file is one valid solid with single flat faces"""
    import build123d as bd
    part = fk.box(30, 20, 10) - fk.box(6, 6, 20); part.save(tmp_path / "a.step", simplify=.01); s = bd.import_step(tmp_path / "a.step"); assert len(s.solids()) == 1 and s.is_valid and len(s.faces()) == 10 and s.volume == pytest.approx(6000 - 360, rel=1e-4)
    hollow = fk.box(20) - fk.box(10); hollow.save(tmp_path / "b.step", simplify=.01); s = bd.import_step(tmp_path / "b.step"); assert len(s.faces()) == 12 and s.volume == pytest.approx(7000, rel=1e-4)
    g = (fk.gyroid(10, 1.2) & fk.box(18)).connected(.3); g.save(tmp_path / "c.step", simplify=.05); s = bd.import_step(tmp_path / "c.step"); assert s.is_valid and s.volume == pytest.approx(g.measure()["volume"], rel=.02)
