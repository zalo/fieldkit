"""Imported CAD: the three engines agree, the cache works, build123d objects go straight in."""
import time
from pathlib import Path
import numpy as np, pytest
import fieldkit as fk

ROOT = Path(__file__).resolve().parents[1]; R = np.random.default_rng(3)


@pytest.fixture(autouse=True, scope="module")
def cache(tmp_path_factory):
    import os
    old = os.environ.get("FIELDKIT_CACHE"); os.environ["FIELDKIT_CACHE"] = str(tmp_path_factory.mktemp("cache")); yield
    os.environ.pop("FIELDKIT_CACHE") if old is None else os.environ.update(FIELDKIT_CACHE=old)


@pytest.mark.parametrize("name", ["machined_bracket", "sheet_metal_bracket_bent", "weld_neck_flange"])
def test_engines_agree(name):
    b = fk.step(ROOT / f"examples/step/{name}.step"); lo, hi = b.box(); D = np.linalg.norm(hi - lo); v = b.mesh().verts; p = np.concatenate([v[R.integers(0, len(v), 20000)] + R.normal(0, .01 * D, (20000, 3)), R.uniform(lo - .5 * D, hi + .5 * D, (20000, 3))]); e = b(p, "exact")
    m, q = b(p, "mesh"), b(p, "bricks"); assert np.abs(m - e).max() < 1.2e-3 * D; near = np.abs(e) < .003 * D; assert np.quantile(np.abs(q - e)[near], .98) < 1.5e-4 * D and np.quantile(np.abs(q - e)[near], .999) < 5e-4 * D and (np.abs(q - e) - .03 * np.abs(e)).max() < 2e-3 * D   # near the surface, and elsewhere (2 % of the distance; the mesh outside the bricks)
    k = np.abs(e) > 2e-3 * D; assert ((m < 0) == (e < 0))[k].all() and ((q < 0) == (e < 0))[k].all()
    from build123d import import_step
    vol = import_step(ROOT / f"examples/step/{name}.step").volume; assert b.mesh(engine="exact").volume == pytest.approx(vol, rel=2e-3) and b.mesh(engine="bricks").volume == pytest.approx(vol, rel=2e-3)


def test_cache_makes_the_second_import_fast():
    from fieldkit import source
    f = ROOT / "examples/step/involute_spur_gear.step"; t = time.perf_counter(); a = source.from_step(f); a.bricks(); t1 = time.perf_counter() - t; t = time.perf_counter(); b = source.from_step(f); b.bricks(); b.leaf(engine="bricks"); t2 = time.perf_counter() - t; assert (a.verts == b.verts).all() and t2 < t1 / 5
    for p in source.cache_dir().glob("*.npz"): p.write_bytes(p.read_bytes()[:1000])   # damaged entries are rebuilt
    assert (source.from_step(f).verts == a.verts).all()


def test_build123d_objects_and_faces():
    import build123d as bd
    with bd.BuildPart() as part:
        bd.Box(30, 20, 10); bd.Cylinder(4, 20, mode=bd.Mode.SUBTRACT)
        bd.fillet(part.edges().filter_by(bd.Axis.Z)[:1], 2)
    b = fk.cad(part.part); assert b.mesh(.2).volume == pytest.approx(part.part.volume, rel=1e-3); top = part.faces().sort_by(bd.Axis.Z)[-1]; d = fk.faces(b, top); p = np.array([[10, 5, 9.], [-12, 0, 5], [0, 0, 5]]); assert np.allclose(fk.body(d)(p), [4, 0, 4], atol=5e-2)
    mixed = (b.shell(1.2) | (fk.strut_lattice("octet", 5, .5) & b)) - fk.cad(bd.Pos(0, 0, 5) * bd.Box(4, 40, 4)); m = mixed.mesh(.2); assert m.closed() and 0 < m.volume < part.part.volume; r = fk.load(fk.save(None, mixed)); assert len(r.step) == 2 and np.abs(r[0](p) - mixed(p)).max() < 1e-4
    assert (fk.box(5) | part.part).mesh().volume > 5000


def test_meshes_and_beams(tmp_path):
    b = fk.torus(10, 3); b.save(tmp_path / "t.stl", h=.3); m = fk.mesh(tmp_path / "t.stl"); assert m.mesh(.3).volume == pytest.approx(b.mesh(.3).volume, rel=.01); two = fk.mesh(tmp_path / "t.stl") | fk.box(4); assert two.mesh(.3).closed()
    n = np.array([(0, 0, 0), (10, 0, 0), (0, 10, 0), (0, 0, 10)]); g = fk.beams(n, [(0, 1), (0, 2), (0, 3), (1, 2)], np.array([1, .5, .8, 1.2])); r = fk.load(fk.save(None, g)); p = R.uniform(-3, 12, (5000, 3)); assert np.abs(r[0](p) - g(p)).max() < 1e-4; f = fk.voronoi(fk.box(20), 5, .5, seed=1); assert f.mesh(.25).closed() and .05 < f.mesh(.25).volume / 8000 < .4
