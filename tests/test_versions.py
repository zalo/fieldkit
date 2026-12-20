"""Everything that states a version states the same one, and parts that do not fit together say so."""
import json, os, re, shutil, subprocess, sys
from pathlib import Path
import numpy as np, pytest
import fieldkit as fk
from fieldkit import _version, native

ROOT = Path(__file__).resolve().parents[1]
node = pytest.mark.skipif(not shutil.which("node") or not (ROOT / "js/fieldkit.wasm").exists(), reason="needs node and js/fieldkit.wasm")


def test_one_version():
    v = _version.version; assert fk.__version__ == v and json.loads((ROOT / "js/package.json").read_text())["version"] == v and re.search(rf"^## {re.escape(v)}\b", (ROOT / "CHANGELOG.md").read_text(encoding="utf-8"), re.M)
    native.L.fk_version.restype = native.C.c_char_p; assert native.L.fk_version().decode() == v and native.L.fk_core() == _version.core
    assert f"const CORE = {_version.core} " in (ROOT / "js/core.js").read_text(encoding="utf-8") and f"const FORMAT = {_version.format}\n" in (ROOT / "js/design.js").read_text(encoding="utf-8")


def test_a_core_that_does_not_fit_is_named():
    code = "import sys, types; m = types.ModuleType('fieldkit._version'); m.version, m.core, m.format = '9.0', 99, 1; sys.modules['fieldkit._version'] = m; import fieldkit"
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=os.environ | {"PYTHONPATH": str(Path(fk.__file__).parents[1])}); assert r.returncode and "come from different versions" in r.stderr and "needs 99" in r.stderr
    r = subprocess.run([sys.executable, "-c", "import fieldkit"], capture_output=True, text=True, env=os.environ | {"PYTHONPATH": str(Path(fk.__file__).parents[1]), "FIELDKIT_LIB": __file__}); assert r.returncode and "does not load on this system" in r.stderr


@node
def test_a_wasm_core_that_does_not_fit_is_named(tmp_path):
    for f in ("core.js", "fieldkit.wasm"): shutil.copy(ROOT / "js" / f, tmp_path)
    s = (tmp_path / "core.js").read_text(encoding="utf-8"); (tmp_path / "core.js").write_text(re.sub(r"const CORE = \d+", "const CORE = 99", s), encoding="utf-8"); (tmp_path / "package.json").write_text('{"type": "module"}')
    (tmp_path / "t.js").write_text("import { init } from './core.js'\nawait init()"); r = subprocess.run(["node", tmp_path / "t.js"], capture_output=True, text=True); assert r.returncode and "needs 99" in r.stderr


def _newer(tmp_path, unknown):
    """A file as a later version could write it"""
    b = fk.box(20, 12, 8).shell(fk.param("wall", 1.)).named("case"); d = fk.native.read(fk.save(None, b)); doc, bufs = d; m = next(m for m in doc["models"][0]["metadata"] if m["name"] == "fk:format"); assert m["value"] == str(_version.format); m["value"] = "99"
    if unknown:
        for r in doc["models"][1]["resources"]:
            for n in r.get("nodes", []): n["op" if "op" in n else "kind"] = "warpdrive"; break
    f = tmp_path / "newer.3mf"; f.write_bytes(fk.native.write(doc, bufs)); return f


def test_files_of_a_newer_version(tmp_path):
    with pytest.warns(UserWarning, match="newer fieldkit"): d = fk.load(_newer(tmp_path, False))
    assert "wall" in d.params and len(d.bodies) == 1


def test_files_without_a_version_are_the_first(tmp_path, recwarn):
    doc, bufs = fk.native.read(fk.save(None, fk.sphere(5))); doc["models"][0]["metadata"] = [m for m in doc["models"][0]["metadata"] if m["name"] != "fk:format"]; f = tmp_path / "old.3mf"; f.write_bytes(fk.native.write(doc, bufs)); d = fk.load(f)
    assert len(d.bodies) == 1 and not recwarn.list and abs(float(d[0]([(0, 0, 0)])[0]) + 5) < 1e-4
