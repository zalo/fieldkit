"""The core for Python and the core for the browser give the same numbers, for designs that need no CAD."""
import json, shutil, subprocess
from pathlib import Path
import numpy as np, pytest
import fieldkit as fk

ROOT = Path(__file__).resolve().parents[1]; pytestmark = pytest.mark.skipif(not shutil.which("node") or not (ROOT / "js/fieldkit.wasm").exists(), reason="needs node and js/fieldkit.wasm"); hull = fk.box(30, 24, 16, round=3); wall = fk.param("wall", 1.1, min=.5, max=3, unit="mm")
DESIGNS = {
    "solids": lambda: hull.subtract(fk.cylinder(4, 30), round=1.5).union(fk.torus(9, 2).move(0, 0, 8), smooth=2), "gyroid": lambda: hull.shell(wall) | (fk.gyroid(7, .8) & hull), "struts": lambda: fk.strut_lattice("octet", 9, .7) & hull, "voronoi": lambda: fk.voronoi(hull, 8, .7, seed=2),
    "ribs": lambda: hull.shell(3) & fk.ribs(hull, 9, 1.2, 3, "in", kind="triangles"), "warped": lambda: fk.honeycomb(6, .6).twist(4) & fk.cylinder(12, 16), "auxetic": lambda: fk.auxetic(8, .8) & hull, "sampled": lambda: hull - fk.body(fk.field_from_points(np.random.default_rng(0).uniform(-15, 15, (400, 3)), np.random.default_rng(1).normal(0, 2, 400))),
}


@pytest.mark.parametrize("name", DESIGNS)
def test_same_distances_and_meshes(name, tmp_path):
    b = DESIGNS[name](); p = np.random.default_rng(3).uniform(-20, 20, (20000, 3)).astype("f4"); p.tofile(tmp_path / "p.f32"); b.save(tmp_path / "a.3mf", h=.6)
    (tmp_path / "t.mjs").write_text(f"""import * as fk from {json.dumps((ROOT / 'js/index.js').as_uri())}; import fs from 'node:fs'; await fk.init(); const b = fk.load(fs.readFileSync('a.3mf')).bodies[0], q = fs.readFileSync('p.f32'), p = new Float32Array(q.buffer, q.byteOffset, q.length / 4), m = b.mesh({{ h: .6 }})
fs.writeFileSync('v.f32', new Uint8Array(b.distance(p).buffer)); console.log(JSON.stringify({{ volume: fk.mass(m).volume, tris: m.tris.length / 3 }}))""", encoding="utf-8")
    r = subprocess.run(["node", "t.mjs"], cwd=tmp_path, capture_output=True, text=True); assert r.returncode == 0, r.stderr; js = json.loads(r.stdout); v = np.fromfile(tmp_path / "v.f32", "f4"); m = b.mesh(.6)
    assert np.abs(v - b(p)).max() < 2e-3 and js["volume"] == pytest.approx(m.volume, rel=1e-3) and js["tris"] == pytest.approx(len(m.tris), rel=.01)
