"""Averages of results/benchmark.jsonl and results/mesh_study.jsonl over the parts that have every method. Geometric means for sizes and distances."""
import json, sys, numpy as np
from pathlib import Path
R = Path(__file__).resolve().parents[1] / "results"; rd = lambda f: [json.loads(l) for l in (R / f).open()]
g = lambda x: float(np.exp(np.mean(np.log(np.maximum(np.asarray(x, float), 1e-9)))))
B, M = {}, {}
for r in rd("benchmark.jsonl"): B.setdefault(r["part"], {})[r["method"]] = r
for r in rd("mesh_study.jsonl"): M.setdefault(r["part"], {})[f"mesh {r['lin']:g} " + ("draco" if "draco" in r["enc"] else "f32 brotli")] = r
full = [p for p in B if len(B[p]) == max(len(v) for v in B.values()) and p in M]; print(len(full), "parts")
print(f"{'':30}{'KB':>7}{'rms':>9}{'p99':>9}{'max':>9}{'nmed':>6}{'np95':>6}{'band':>9}{'vol':>9}{'sign%':>7}")
def line(n, X):
    b = g([x.get("bytes_zstd", x["bytes"]) for x in X]) / 1024; q = lambda k: [x[k] for x in X]
    print(f"{n:30}{b:7.0f}{g(q('surf_rms')):9.1e}{g(q('surf_p99')):9.1e}{g(q('surf_max')):9.1e}{np.median(q('nrm_med')):6.2f}{np.median(q('nrm_p95')):6.1f}{g(q('band_mean')):9.1e}{g(q('vol_mean')):9.1e}{100 * np.mean(q('sign_err')):7.2f}")
print(f"{'STEP + brotli (exact)':30}{g([B[p]['step']['bytes_br'] for p in full]) / 1024:7.0f}")
for k in M[full[0]]: line(k, [M[p][k] for p in full])
for k in B[full[0]]:
    if k != "step" and "mesh" not in k: line(k, [B[p][k] for p in full])
