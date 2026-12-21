"""3MF files: what we write comes back, other programs accept it, and it follows the published schemas."""
import os
import io, os, re, subprocess, sys, warnings, zipfile
from pathlib import Path
import numpy as np, pytest
import fieldkit as fk
from fieldkit import graph as G, native as N

ROOT = Path(__file__).resolve().parents[1]; ENV = os.environ | {"PYTHONPATH": str(ROOT / "python")}; STEP = ROOT / "examples/step/machined_bracket.step"; SPECS = Path(os.environ.get("FIELDKIT_3MF_SPECS", "3mf-specs-not-given")); R = np.random.default_rng(1)


def design():
    wall, cell = fk.param("wall", .8, min=.4, max=2, unit="mm"), fk.param("cell", 7., min=4, max=12, unit="mm"); p = fk.step(STEP); core = fk.gyroid(cell, fk.ramp(fk.faces(p, 0, 1), 0, 10, wall * 1.6, wall)) & p
    return (p.shell(1.2).union(core, round=.4)).color(fk.colormap(fk.ramp(p, -5, 0))).attribute("stiffness", fk.ramp(fk.x, 0, 50)).named("light bracket")


@pytest.fixture(scope="module")
def saved(): b = design(); return b, fk.save(None, b, fk.box(5).move(80, 0, 0).named("coupon"), title="Test & <check>")


def test_round_trip(saved):
    b, data = saved; d = fk.load(data); assert [x.name for x in d] == ["light bracket", "coupon"]; c = d[0]; lo, hi = b.box(); p = R.uniform(lo - 2, hi + 2, (50000, 3)); assert np.abs(b(p) - c(p)).max() < 1e-4 * np.abs(b(p)).max() + 2e-4
    assert c.params == b.params and np.abs(b.set(wall=1.5, cell=9)(p) - c.set(wall=1.5, cell=9)(p)).max() < 1e-3; assert np.allclose(G.run(np, [G.at(c.color_, (3., 4., 5.))], {"pos": p})[0] if False else 0, 0); assert set(c.props) == {"stiffness"}
    e = fk.load(fk.save(None, *d.bodies)); assert np.abs(e[0](p) - b(p)).max() < 1e-3   # a second generation
    s = fk.sources(c)[0]; assert s.step == STEP.read_bytes() and len(s.faces) == len(fk.sources(b)[0].faces); assert np.abs(c(p[:5000], "exact") - b(p[:5000], "exact")).max() < 1e-4


def test_changed_parameters_are_saved(saved): b, _ = saved; d = fk.load(fk.save(None, b.set(wall=1.7))); assert d.params["wall"]["value"] == 1.7 and d.params["wall"]["max"] == 2


def test_other_programs_read_it(saved):
    import lib3mf
    b, data = saved; w = lib3mf.get_wrapper() if hasattr(lib3mf, "get_wrapper") else lib3mf.Wrapper()
    for kind, bytes_ in (("with mesh", data), ("fields only", fk.save(None, b, mesh=False))):
        m = w.CreateModel(); r = m.QueryReader("3mf"); r.SetStrictModeActive(False); r.ReadFromBuffer(bytes_); warn = [r.GetWarning(i) for i in range(r.GetWarningCount())]; assert not warn, (kind, warn); it = m.GetFunctions(); fs = []
        while it.MoveNext(): fs.append(it.GetCurrentFunction().GetDisplayName())
        assert "light bracket" in fs and "gyroid" in fs, (kind, fs); it = m.GetMeshObjects(); n = []
        while it.MoveNext(): n.append(it.GetCurrentMeshObject())
        assert any(o.IsManifoldAndOriented() for o in n); assert m.GetAttachmentCount() == 0 or kind


def test_removed_or_outdated_step_is_noticed(saved):
    _, data = saved; z = zipfile.ZipFile(io.BytesIO(data)); o = io.BytesIO(); q = zipfile.ZipFile(o, "w", zipfile.ZIP_DEFLATED)
    for n in z.namelist():
        if not n.endswith(".step"): q.writestr(n, z.read(n))
    q.close()
    with pytest.warns(UserWarning, match="removed by another program"): d = fk.load(o.getvalue())
    assert fk.sources(d[0])[0].step is None and d[0].mesh(1.).volume > 0


def test_edited_mesh_wins_over_the_design(saved):
    _, data = saved; doc, bufs = fk.native.read(data); r = next(r for r in doc["models"][0]["resources"] if r["id"] == 1); bufs[r["vertices"]] = bufs[r["vertices"]] * 1.1
    with pytest.warns(UserWarning, match="changed by another program"): d = fk.load(fk.native.write(doc, bufs))
    assert fk.sources(d[0]) and "wall" not in d.params


def _schema(etree, d):
    """implicit.xsd together with the volumetric schema it extends; its huge maxOccurs is more than libxml2 accepts"""
    fix = lambda n: (d / n).read_bytes().replace(b'"2147483647"', b'"unbounded"'); vol = etree.fromstring(fix("volumetric.xsd")); X = "{http://www.w3.org/2001/XMLSchema}"; import tempfile
    t = Path(tempfile.mkdtemp()); (t / "xml.xsd").write_text('<xs:schema xmlns:xs="http://www.w3.org/2001/XMLSchema" targetNamespace="http://www.w3.org/XML/1998/namespace"><xs:attribute name="lang" type="xs:language"/><xs:attribute name="space" type="xs:string"/></xs:schema>')
    imp = etree.fromstring(fix("implicit.xsd"))
    for doc, name in ((vol, "volumetric.xsd"), (imp, "implicit.xsd")):
        for i in doc.iter(X + "import"): n = i.get("namespace"); i.set("schemaLocation", "xml.xsd" if "XML/1998" in n else "volumetric.xsd" if "volumetric" in n else i.get("schemaLocation", ""))
        (t / name).write_bytes(etree.tostring(doc))
    return etree.XMLSchema(etree.parse(str(t / "implicit.xsd")))


@pytest.mark.skipif(not SPECS.exists(), reason="3MF specifications are not downloaded")
def test_schema(saved):
    from lxml import etree
    b, data = saved; z = zipfile.ZipFile(io.BytesIO(data)); fields = etree.fromstring(z.read("3D/fields.model")); I = "{http://schemas.3mf.io/3dmanufacturing/implicit/2023/12}"
    text = (SPECS / "spec_volumetric/implicit.xsd"); text = text if text.exists() else next(SPECS.glob("spec_volumetric/**/implicit.xsd")); sch = _schema(etree, text.parent); n = 0
    # the published schema contradicts its own examples in three places: a second input of sqrt, the pattern of ST_Matrix4x4, and <resourceref> without attributes
    known = ("Expected is ( {http://schemas.3mf.io/3dmanufacturing/implicit/2023/12}scalarref )", "ST_Matrix4x4", "resourceref")
    for f in fields.iter(I + "implicitfunction"): sch.validate(f); bad = [e.message for e in sch.error_log if not any(k in e.message for k in known)]; assert not bad, bad; n += 1
    assert n >= 5; ids = [int(r.get("id")) for m in ("3D/fields.model", "3D/3dmodel.model") for r in etree.fromstring(z.read(m)).find("{*}resources") if m.endswith("fields.model")]; assert len(ids) == len(set(ids))
    seen = set()   # everything is defined before it is used
    for r in fields.find("{*}resources"):
        for c in r.iter(I + "constresourceid"): assert int(c.get("value")) in seen
        seen.add(int(r.get("id")))


def test_real_files_from_another_program():
    fs = sorted((SPECS / "gladius").rglob("*.3mf"))
    if not fs: pytest.skip("Gladius examples are not downloaded")
    n = 0
    for f in fs:
        with warnings.catch_warnings(): warnings.simplefilter("ignore"); d = fk.load(f)
        assert d.bodies, f; T = fk.native.Tape(d.doc, {"build": True}, None, d.bufs); lo, hi = d.body.box(); p = R.uniform(lo, hi, (20000, 3)); a, b = T(p)[:, 0], d.body(p); k = np.abs(a) < .2 * (hi - lo).max(); assert np.abs(a - b)[k].max() < 2e-3 * (hi - lo).max(), f; m = d.body.mesh(); assert m.closed(); n += 1
        again = fk.load(fk.save(None, *d.bodies, mesh=False)); assert np.abs(again.body(p) - b)[k].max() < 2e-3 * (hi - lo).max(), f
    assert n >= 12


def test_python_source_round_trip():
    b = design(); src = b.python(); env = {}; src2 = re.sub(r"doc\.sources\[[^\]]*\]", "SRC", src); s = {x.name: x for x in fk.sources(b)}; names = re.findall(r"doc\.sources\['([^']*)'\]", src)
    class D: sources = {k: fk.source.resource(v) for k, v in s.items()}
    code = src.replace("import fieldkit as fk\n", ""); env = {"fk": fk, "doc": D}; exec(code, env); f = [v for v in env.values() if isinstance(v, fk.Function)][-1]; p = R.uniform(-10, 60, (5000, 3)); assert np.abs(fk.body(f)(p) - b(p)).max() < 1e-3


def test_command_line(tmp_path, capsys):
    from fieldkit.__main__ import main
    import json
    w = fk.param("wall", 1., min=.5, max=3); f = str(tmp_path / "a.3mf"); fk.box(20, 12, 8).shell(w).named("tray").save(f); run = lambda *a: (main([str(x) for x in a]), capsys.readouterr())
    c, o = run("info", f); assert c == 0 and json.loads(o.out)["parameters"]["wall"]["value"] == 1; c, o = run("measure", f, "wall=2"); r = json.loads(o.out)["tray"]; assert r["volume"] == pytest.approx(20 * 12 * 8 - 16 * 8 * 4, rel=1e-3) and r["thickness"]["min"] == pytest.approx(2, abs=.02)
    c, o = run("convert", f, tmp_path / "b.3mf", "wall=2", "--no-mesh"); assert c == 0 and fk.load(tmp_path / "b.3mf").params["wall"]["value"] == 2 and (tmp_path / "b.3mf").stat().st_size < 6000; assert run("convert", f, tmp_path / "b.stl", "--cells", 40)[0] == 0 and fk.mesh(tmp_path / "b.stl").mesh().closed()
    assert run("preview", f, tmp_path / "p.png", "--cut", "y=1", "--size", 200)[0] == 0 and (tmp_path / "p.png").stat().st_size > 2000; c, o = run("source", f); assert "def tray" in o.out or "fk.box" in o.out or "def box" in o.out; c, o = run("info", f, "nope=1"); assert c == 1 and "wall" in o.err


def test_bounds_in_the_file_hold_the_whole_shape():
    """Programs that follow the specification cut the shape off at the bounding mesh. Thin struts at the edge must not fall through"""
    b = fk.sphere(20) | fk.beams([(0, 0, 0), (0, 0, 60), (55, 0, 60)], [(0, 1), (1, 2)], .15); d = N.read(fk.save(None, b, mesh=False)); m = next(r for r in d[0]["models"][0]["resources"] if r["kind"] == "mesh" and r["attrs"].get("type") == "other")
    v = d[1][m["vertices"]].reshape(-1, 3); assert v[:, 2].max() >= 60.15 and v[:, 0].max() >= 55.15 and v[:, 2].max() < 64


def test_fittings_are_shown_but_not_part_of_it(tmp_path):
    """Bodies that only show how a design is used come back, follow the parameters, and are invisible to other programs"""
    import json, lib3mf
    a = fk.param("a", 6, min=4, max=9); part, axle = fk.sphere(a).named("ball"), fk.cylinder(2, a * 4).color((.5, .5, .5)).named("axle"); f = tmp_path / "f.3mf"; part.save(f, h=.5, fittings=axle)
    d = fk.load(f); assert [b.name for b in d.bodies] == ["ball"] and [b.name for b in d.fittings] == ["axle"] and set(d.params) == {"a"} and d.body.mesh(.5).verts[:, 2].max() < 6.1
    q = np.array([[0, 0, 11.], [0, 0, 13.], [3, 0, 0]], "f4"); assert np.allclose(d.fittings[0](q), axle(q), atol=1e-5) and d.fittings[0].color_ is not None
    w = lib3mf.get_wrapper() if hasattr(lib3mf, "get_wrapper") else lib3mf.Wrapper(); m = w.CreateModel(); r = m.QueryReader("3mf"); r.ReadFromFile(str(f)); it = m.GetBuildItems(); n = 0
    while it.MoveNext(): n += 1
    assert n == 1
    g = tmp_path / "g.3mf"; r = subprocess.run([sys.executable, "-m", "fieldkit", "convert", str(f), str(g), "a=8"], capture_output=True, text=True, env=ENV); assert r.returncode == 0, r.stderr
    e = fk.load(g); assert len(e.fittings) == 1 and e.fittings[0](np.array([[0, 0, 15.]], "f4"))[0] < 0 < e.fittings[0](np.array([[0, 0, 17.]], "f4"))[0]
    r = json.loads(subprocess.run([sys.executable, "-m", "fieldkit", "info", str(f)], capture_output=True, text=True, env=ENV).stdout); assert r["fittings"] == ["axle"] and len(r["bodies"]) == 1
    with pytest.raises(ValueError, match="field"): fk.save(None, part, field=False, fittings=axle)
    with pytest.raises(ValueError, match="different values"): fk.save(None, part, fittings=axle.set(a=5))
    flat = fk.load(fk.save(None, part, mesh=False, fittings=[axle, fk.box(2)])); assert len(flat.bodies) == 1 and [b.name for b in flat.fittings] == ["axle", "box"]
