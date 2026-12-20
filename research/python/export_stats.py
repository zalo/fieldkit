"""Size/accuracy table for the viewer (web/public/assets/stats.json) from results/*.jsonl; run after benchmark.py and mesh_study.py."""
import json; from cadsdf_codec import ROOT
A = ROOT / "web/public/assets"; B, M = {}, {}
for r in map(json.loads, (ROOT / "results/benchmark.jsonl").open()): B.setdefault(r["part"], {})[r["method"]] = r
for r in map(json.loads, (ROOT / "results/mesh_study.jsonl").open()):
    if "draco" in r["enc"]: M.setdefault(r["part"], {})[r["lin"]] = r
out = {}
for p, b in B.items():
    out[p] = [dict(name="STEP, brotli", bytes=b["step"]["bytes_br"], src="")] + [dict(name=f"Mesh {t}, Draco", bytes=M[p][l]["bytes"], src=s, rms=M[p][l]["surf_rms"]) for t, l, s in (("5e-4", 5e-4, "mesh"), ("1e-4", 1e-4, "built"))]
    out[p] += [dict(name=f"Bricks N={n}", bytes=b[m]["bytes"], src=str(n), rms=b[m]["surf_rms"]) for n, m in ((128, "ours N128 tol0.0004"), (256, "ours N256 tol0.0001"), (512, "ours N512 tol5e-05"))]
    v = b["nanovdb fp8 N256"]; out[p].append(dict(name="NanoVDB Fp8, zstd", bytes=v["bytes_zstd"], src="nvdb", rms=v["surf_rms"]))
(A / "stats.json").write_text(json.dumps(out)); (A / "parts.json").write_text(json.dumps([dict(name=p["name"], category=p["category"]) for p in json.loads((ROOT / "bench/manifest.json").read_text())])); print(len(out), "parts")
