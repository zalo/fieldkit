"""Triangle meshes against the exact BRep: tessellation tolerance x encoding. Rows go to results/mesh_study.jsonl.
The mesh is scored on the same exact surface / band / volume samples as every SDF encoding. Draco error is scored on the vertices it really stores."""
import sys, json, subprocess, time, numpy as np, DracoPy
from cadsdf.flatten import flatten; from cadsdf.engine import Brep; from cadsdf_codec import ROOT; from cadsdf.brickmap import Scorer
LEV = [(2e-3, .5), (5e-4, .25), (1e-4, .12), (2.5e-5, .06)]; OUT = ROOT / "results/mesh_study.jsonl"
br = lambda b: len(subprocess.run(["brotli", "-q", "11", "--lgwin=24", "-c"], input=b, stdout=subprocess.PIPE, check=True).stdout)
names = sys.argv[1:] or [m["name"] for m in json.loads((ROOT / "bench/manifest.json").read_text())]
if not sys.argv[1:]: OUT.write_text("")
for n in names:
    st = ROOT / f"bench/step/{n}.step"; ref = Brep(flatten(st)); s = Scorer(ref); D = ref.diag
    for lin, ang in LEV:
        t = time.time(); F = flatten(st, lin, ang); ts = time.time() - t; V, T = np.asarray(F["verts"], "f8"), np.asarray(F["tris"])
        def score(W): G = dict(F); G["verts"] = W; b = Brep(G); return s(lambda P, g=False: b.query(P, exact=False, grad=True)[:2] if g else b.query(P, exact=False))
        raw = V.astype("<f4").tobytes() + T.astype("<u4").tobytes(); rows = [("f32 + brotli", br(raw), score(V.astype("f4").astype("f8")))]
        bits = int(np.clip(np.ceil(np.log2(1 / lin)) + 2, 11, 18)); lo = V.min(0); R = (V.max(0) - lo).max(); q = R / (2 ** bits - 1); Q = lo + np.floor((V - lo) / q + .5) * q
        d = DracoPy.encode(V.astype("f4"), T.astype("u4"), quantization_bits=bits, compression_level=10); dec = np.asarray(DracoPy.decode(d).points, "f8"); from scipy.spatial import cKDTree; e1, e2 = cKDTree(Q).query(dec)[0].max() / q, cKDTree(dec).query(Q[np.unique(T)])[0].max() / q; assert max(e1, e2) < 1.8 and np.median(cKDTree(Q).query(dec)[0]) < .2 * q, (e1, e2)
        rows.append((f"draco {bits}b", len(d), score(Q)))
        for e, by, z in rows:
            with OUT.open("a") as f: f.write(json.dumps(dict(part=n, lin=lin, ang=ang, enc=e, bits=bits, tris=len(T), raw=len(raw), bytes=by, mesh_s=ts, **z)) + "\n")
    print(n, flush=True)
print("DONE")
