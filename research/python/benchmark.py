"""Full benchmark over the 30 STEP parts. Every method is scored on the same exact reference points.
Writes results/benchmark.jsonl (one row per part x method) and web/public/assets/*."""
import sys, os, json, time, subprocess, gzip, struct
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from cadsdf.flatten import flatten; from cadsdf.engine import Brep; from cadsdf_codec import ROOT; from cadsdf.brickmap import build_features, Scorer; from cadsdf_codec import fcodec as fc, container
A = ROOT / "web/public/assets"; TMP = ROOT / "results/tmp"; OUT = ROOT / "results/benchmark.jsonl"
OURS = [(128, 4e-4), (256, 2e-4), (256, 1e-4), (512, 5e-5)]; PLAIN = [(256, 1e-4), (512, 5e-5)]; NVDB = [128, 256, 512]
ext = lambda cmd, b: len(subprocess.run(cmd, input=b, stdout=subprocess.PIPE, check=True).stdout)
names = sys.argv[1:] or [m["name"] for m in json.loads((ROOT / "bench/manifest.json").read_text())]
if not sys.argv[1:]: OUT.write_text("")
pool = ThreadPoolExecutor(10)
def row(**k):
    with OUT.open("a") as f: f.write(json.dumps(k) + "\n")
def finish(name, method, m, q, s, D, meta, save=None):
    t = time.time(); by, dec, sz = container.write(m, q, name, extra=dict(diag=D)); enc = time.time() - t; z = s(dec.sample)
    if save: (A / save).write_bytes(by)
    row(part=name, method=method, bytes=len(by), nodes=len(m.nodes), vox=len(m.vox), enc_s=enc, sections=sz, **meta, **z); return f"{method}: {len(by) / 1024:.0f}KB rms {z['surf_rms']:.1e}"
for name in names:
    st = ROOT / f"bench/step/{name}.step"; t0 = time.time(); flat = flatten(st); t1 = time.time(); b = Brep(flat); t2 = time.time(); D = b.diag; s = Scorer(b); raw = st.read_bytes()
    t = time.time(); b.query(s.V); qv = len(s.V) / (time.time() - t); t = time.time(); b.query(s.B); qb = len(s.B) / (time.time() - t)
    row(part=name, method="step", bytes=len(raw), bytes_br=ext(["brotli", "-q", "11", "--lgwin=24", "-c"], raw), flatten_s=t1 - t0, bvh_s=t2 - t1, exact_mqs_vol=qv / 1e6, exact_mqs_band=qb / 1e6, tris=len(flat["tris"]), faces=len(flat["surf_type"]), diag=D)
    V, T = flat["verts"], flat["tris"]; (A / f"{name}.mesh").write_bytes(struct.pack("<II", len(V), len(T)) + V.astype("<f4").tobytes() + T.astype("<u4").tobytes())
    fut = []
    for N, tol in OURS:
        m0 = m = build_features(b, N, tol, .02)
        fut.append(pool.submit(finish, name, f"ours N{N} tol{tol:g}", m, tol * D, s, D, dict(N=N, tol=tol, build_s=m0.secs, evals=m0.evals), f"{name}.{N}.bsdf" if (N, tol) != (256, 2e-4) else None))
    for N, tol in PLAIN:
        m0 = build_features(b, N, tol, .02, features=False); fut.append(pool.submit(finish, name, f"plain octree N{N} tol{tol:g}", m0, tol * D, s, D, dict(N=N, tol=tol, build_s=m0.secs, evals=m0.evals)))
    # mesh itself (what three-mesh-bvh starts from): error of the exact distance to the mesh
    f = lambda P, g=False: b.query(P, exact=False, grad=True)[: 2] if g else b.query(P, exact=False)
    row(part=name, method="mesh (distance to triangles)", bytes=(A / f"{name}.mesh").stat().st_size, bytes_br=ext(["brotli", "-q", "11", "--lgwin=24", "-c"], (A / f"{name}.mesh").read_bytes()), tris=len(T), **s(f))
    # NanoVDB
    mb, pb = TMP / f"{name}.mesh.bin", TMP / f"{name}.pts.bin"; mb.write_bytes(struct.pack("<qq", len(V), len(T)) + V.astype("<f8").tobytes() + T.astype("<i4").tobytes()); P = np.r_[s.P, s.V, s.B]; pb.write_bytes(struct.pack("<q", len(P)) + P.astype("<f8").tobytes())
    longest = float((b.bbox[3:] - b.bbox[:3]).max() * 1.12)
    def nv(N):
        h = longest / N; r = []; pre = TMP / f"{name}.{N}"
        for ln in subprocess.run([str(ROOT / "native/nvdb_baseline"), str(mb), str(pb), str(pre), repr(h), "3", repr(h * .03)], capture_output=True, text=True, check=True).stdout.splitlines():
            j = json.loads(ln); val = np.fromfile(f"{pre}.{j['enc']}.val", "<f4").reshape(-1, 4); a, c = len(s.P), len(s.V); d = val[:, 0].astype("f8"); parts = {id(s.P): (d[:a], val[:a, 1:].astype("f8")), id(s.V): (d[a:a + c], None), id(s.B): (d[a + c:], None)}
            z = s(lambda P, g=False: parts[id(P)] if g else parts[id(P)][0]); data = open(j["file"], "rb").read(); zs = ext(["zstd", "-19", "-c", "-q"], data); os.remove(f"{pre}.{j['enc']}.val")
            if j["enc"] == "fp8" and N == 256: (A / f"{name}.nvdb").write_bytes(data)
            os.remove(j["file"]); row(part=name, method=f"nanovdb {j['enc']} N{N}", N=N, bytes=j["bytes"], bytes_zstd=zs, build_s=(j["mesh_to_vdb_ms"] + j["to_nano_ms"]) / 1e3, leaves=j["leaves"], query_mqs=j["query_mps"], **z); r.append(f"{j['enc']}@{N} {zs / 1024:.0f}KB")
        return " ".join(r)
    fut += [pool.submit(nv, N) for N in NVDB]; msg = [x.result() for x in fut]; mb.unlink(); pb.unlink(); print(f"{name} {time.time() - t0:.0f}s | " + " | ".join(msg), flush=True)
print("DONE")
