"""The JavaScript library and the Python package read each other's files and agree on every value."""
import json, shutil, subprocess
from pathlib import Path
import numpy as np, pytest
import fieldkit as fk

ROOT = Path(__file__).resolve().parents[1]; R = np.random.default_rng(2)
pytestmark = pytest.mark.skipif(not shutil.which("node") or not (ROOT / "js/fieldkit.wasm").exists(), reason="needs node and js/fieldkit.wasm")


def through_js(tmp, data, p, **values):
    (tmp / "a.3mf").write_bytes(data); np.asarray(p, "f4").tofile(tmp / "p.f32"); r = subprocess.run(["node", ROOT / "js/test/roundtrip.mjs", *(tmp / n for n in ("a.3mf", "p.f32", "b.3mf", "v.f32")), *([json.dumps(values)] if values else [])], capture_output=True, text=True); assert r.returncode == 0, r.stderr
    return json.loads(r.stdout), np.fromfile(tmp / "v.f32", "f4").reshape(-1, len(p)), (tmp / "b.3mf").read_bytes()


def test_designs_survive_a_trip_through_javascript(tmp_path):
    b = fk.step(ROOT / "examples/step/machined_bracket.step"); wall = fk.param("wall", 2, min=1, max=5, unit="mm"); part = (b.shell(wall) | (fk.strut_lattice("octet", 9, .7) & b)).color(fk.colormap(fk.ramp(fk.x, -40, 40))).attribute("density", fk.y).named("bracket"); s = fk.sources(b)[0]
    n = np.array([(0, 0, 0), (10, 0, 0), (0, 10, 0), (0, 0, 10)]); g = fk.beams(n, [(0, 1), (0, 2), (0, 3), (1, 2)], np.array([1, .5, .8, 1.2])).move(90, 0, 0).named("frame"); lo, hi = b.box(); p = R.uniform(lo - 5, hi + 5, (20000, 3)).astype("f4")
    info, v, back = through_js(tmp_path, fk.save(None, part, g, title="t"), p, wall=3.5); assert info["notes"] == [] and info["names"] == ["bracket", "frame"] and info["params"]["wall"] == {"value": 3.5, "min": 1, "max": 5, "unit": "mm", "default": 2}
    q = part.set(wall=3.5); assert np.abs(v[0] - q(p)).max() < 2e-3 and np.abs(v[1] - g(p)).max() < 1e-3; assert info["volume"][0] == pytest.approx(q.measure().get("volume"), rel=.02)
    d = fk.load(back); assert [x.name for x in d] == ["bracket", "frame"] and d.params["wall"]["value"] == 3.5 and np.abs(d[0](p) - q(p)).max() < 2e-3 and np.abs(d[1](p) - g(p)).max() < 1e-3; assert set(d[0].props) == {"density"} and d[0].color_ is not None
    t = fk.sources(d[0])[0]; assert t.step == s.step and [f[0] for f in t.faces] == [f[0] for f in s.faces]; assert np.abs(d[0](p[:500], "exact") - q(p[:500], "exact")).max() < 2e-3
    import lib3mf; w = lib3mf.get_wrapper() if hasattr(lib3mf, "get_wrapper") else lib3mf.Wrapper(); m = w.CreateModel(); r = m.QueryReader("3mf"); r.SetStrictModeActive(False); r.ReadFromBuffer(back); assert [r.GetWarning(i) for i in range(r.GetWarningCount())] == []


def test_functions_built_in_javascript_are_the_same(tmp_path):
    code = """import * as fk from '%s'; import fs from 'node:fs'; await fk.init(); const w = fk.param('w', 1.5), b = fk.box(20, 14, 10, { round: 2 });
    fs.writeFileSync('%s', fk.save([b.shell(w).union(fk.tpms('diamond', 6, .7).intersect(b)).subtract(fk.cylinder(3, 20), { round: 1 }), fk.torus(8, 2).rotate(35, 'x').move(1, 2, 3).union(fk.sphere(4), { smooth: 2 }), fk.cone(5, 1, 9).twist(10).scale(1.5), fk.box(6, 2, 2).move(4).mirror('x').offset(fk.ramp(fk.pos.z, 0, 1, 0, .5)).bounded([-20,-20,-20],[20,20,20])]))""" % ((ROOT / "js/index.js").as_uri(), tmp_path / "j.3mf")
    r = subprocess.run(["node", "--input-type=module", "-e", code], capture_output=True, text=True); assert r.returncode == 0, r.stderr; d = fk.load(tmp_path / "j.3mf"); p = R.uniform(-14, 14, (20000, 3)); b = fk.box(20, 14, 10, round=2)
    want = [(b.shell(1.5) | (fk.diamond(6, .7) & b)).subtract(fk.cylinder(3, 20), round=1), fk.torus(8, 2).rotate(35, "x").move(1, 2, 3).union(fk.sphere(4), smooth=2), fk.cone(5, 1, 9).twist(10).scale(1.5), fk.box(6, 2, 2).move(4).mirror("x").offset(fk.ramp(fk.z, 0, 1, 0, .5))]
    for x, y in zip(d, want, strict=True): assert np.abs(x(p) - y(p)).max() < 1e-4


def test_the_function_library_is_up_to_date():
    from fieldkit.library import records
    assert json.loads((ROOT / "js/library.js").read_text().split("export default ")[1]) == json.loads(json.dumps(records())), "run: PYTHONPATH=python python -m fieldkit.library js/library.js"
