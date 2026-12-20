"""3MF as the carrier: mesh + one triangle set per BRep face + the STEP file as a must-preserve part. Sizes, and what a read/write cycle through lib3mf keeps."""
import sys, json, hashlib, zipfile, zlib, subprocess, numpy as np, lib3mf, ctypes
from pathlib import Path
from cadsdf.flatten import flatten; from cadsdf_codec import ROOT
MP = "http://schemas.openxmlformats.org/package/2006/relationships/mustpreserve"; OUT = Path(sys.argv[1]); W = lib3mf.get_wrapper() if hasattr(lib3mf, "get_wrapper") else lib3mf.Wrapper()
def make(F, step, sets, path):
    m = W.CreateModel(); m.SetUnit(lib3mf.ModelUnit.MilliMeter); o = m.AddMeshObject(); V, T = np.asarray(F["verts"]), np.asarray(F["tris"]); pos = [lib3mf.Position((ctypes.c_float * 3)(*map(float, v))) for v in V]; tri = [lib3mf.Triangle((ctypes.c_uint32 * 3)(*map(int, t))) for t in T]
    o.SetGeometry(pos, tri)
    if sets:
        tf = np.asarray(F["tri_face"]); h = hashlib.sha256(step or b"").hexdigest()[:12]
        for f in np.unique(tf): o.AddTriangleSet(f"b:s{h}.f{f}", f"face {f}").SetTriangleList(np.where(tf == f)[0].tolist())
    m.AddBuildItem(o, W.GetIdentityTransform())
    if step is not None: a = m.AddAttachment("/Metadata/source.step", MP); a.ReadFromBuffer(step)
    m.QueryWriter("3mf").WriteToFile(str(path)); return path.stat().st_size
g = lambda x: float(np.exp(np.mean(np.log(x)))); rows = []
for p in json.loads((ROOT / "bench/manifest.json").read_text()):
    n = p["name"]; step = (ROOT / f"bench/step/{n}.step").read_bytes(); r = dict(part=n, step_deflate=len(zlib.compress(step, 9)))
    for tag, lin, ang in (("5e-4", 5e-4, .25), ("1e-4", 1e-4, .12)):
        F = flatten(ROOT / f"bench/step/{n}.step", lin, ang); r["mesh " + tag] = make(F, None, False, OUT / "a.3mf"); r["mesh+sets " + tag] = make(F, None, True, OUT / "b.3mf"); r["mesh+sets+step " + tag] = make(F, step, True, OUT / f"{n}.3mf")
        if tag == "5e-4":
            q = OUT / "rt.3mf"; res = {}
            for ask in (False, True):
                m = W.CreateModel(); rd = m.QueryReader("3mf"); 
                if ask: rd.AddRelationToRead(MP)
                rd.ReadFromFile(str(OUT / f"{n}.3mf")); it = m.GetMeshObjects(); it.MoveNext(); o = it.GetCurrentMeshObject(); m.QueryWriter("3mf").WriteToFile(str(q)); z = zipfile.ZipFile(q); s = [x for x in z.namelist() if x.endswith(".step")]
                res[ask] = dict(sets=o.GetTriangleSetCount(), step_same=bool(s) and z.read(s[0]) == step)
            r["roundtrip default"], r["roundtrip asked"] = res[False], res[True]; r["faces"] = len(F["surf_type"])
    rows.append(r); print(n, {k: v for k, v in r.items() if k != "part"}, flush=True)
print({k: round(g([r[k] for r in rows]) / 1024) for k in rows[0] if k.startswith(("mesh", "step"))}); print("STEP kept by default:", sum(r["roundtrip default"]["step_same"] for r in rows), "when asked:", sum(r["roundtrip asked"]["step_same"] for r in rows), "face sets kept:", sum(r["roundtrip default"]["sets"] == r["faces"] for r in rows), "of", len(rows))
(ROOT / "results/threemf_study.json").write_text(json.dumps(rows, indent=1))
