"""Payload study on feature-aware bricks: JXL (lossless / lossy) vs brotli / zstd on identical integers."""
import sys, subprocess, json
import numpy as np
from concurrent.futures import ThreadPoolExecutor
from cadsdf.flatten import flatten; from cadsdf.engine import Brep; from cadsdf_codec import ROOT; from cadsdf.brickmap import *; from cadsdf_codec import codec, jxl, fcodec as fc
def ext(cmd, b): return len(subprocess.run(cmd, input=b, stdout=subprocess.PIPE, check=True).stdout)
zst = lambda b: ext(["zstd", "-19", "-c", "-q"], b); br = lambda b: ext(["brotli", "-q", "11", "--lgwin=24", "-c"], b)
def small(a): a = np.asarray(a); return a.astype("i1") if a.size == 0 or (a.min() >= -128 and a.max() < 128) else a.astype("<i2")
def img(a): lo = a.min() if a.size else 0; hi = a.max() if a.size else 0; return (a + 128).astype("u1") if lo >= -128 and hi < 128 else (a + 32768).astype("<u2")
def dedupe(a): u, i = np.unique(a.reshape(len(a), -1), axis=0, return_index=True); return a[np.sort(i)]
if __name__ != "__main__": sys.argv = [""]
names = sys.argv[1:] or ["machined_bracket", "turbine_blade_twisted", "involute_spur_gear", "weld_neck_flange", "finned_heat_sink"]; out = {}
for name in (names if __name__ == "__main__" else []):
    b = Brep(flatten(ROOT / f"bench/step/{name}.step")); s = Scorer(b, 100000); D = b.diag; m = build_features(b, 512, 5e-5, .02); a0 = s(m.sample); jobs = {}
    e, dec = fc.encode(m, 5e-5 * D); a1 = s(dec.sample); n = m.nodes; o = np.lexsort((codec.morton(n["ijk"][e["plain"]]), e["level"])); R, Q = e["R"][o], e["Q"]; ex = e["exp"][o]; k = R.shape[0]
    print(f"{name}: nodes {len(n)} plain {len(R)} psi {len(Q)} planes {len(m.planes)} | R nonzero {(R != 0).mean():.3f} Q nonzero {(Q != 0).mean():.3f} max {np.abs(Q).max()} | uniq R {len(dedupe(R))} Q {len(dedupe(Q))}")
    for lab, z in (("float", a0), ("coded", a1)): print(f"   {lab}: surf rms {z['surf_rms']:.2e} p99 {z['surf_p99']:.2e} nrm med {z['nrm_med']:.2f} p95 {z['nrm_p95']:.2f} vol {z['vol_mean']:.2e}")
    act = np.abs(R).sum((1, 2, 3)); lv = e["level"][o]; key = np.lexsort((np.arange(k), act > 0, ex, lv)); dR, dQ = dedupe(R), dedupe(Q)
    J = lambda im, **kw: (lambda: len(jxl.encode(im, **kw))); hi = lv <= 2; Rl, Rh = R[~hi], R[hi]
    jobs["R zstd19"] = lambda: zst(small(R).tobytes()); jobs["R brotli11"] = lambda: br(small(R).tobytes()); jobs["R brotli11 dedup"] = lambda: br(small(dR).tobytes())
    for lab, X in (("", R), (" dedup", dR), (" sorted", R[key])):
        jobs[f"R jxl e7{lab}"] = J(img(codec.pack(X, "tile"))); jobs[f"R jxl e9 g3{lab}"] = J(img(codec.pack(X, "tile")), effort=9, group_size=3)
    jobs["R jxl e9 g3 strip dedup"] = J(img(codec.pack(dR, "strip")), effort=9, group_size=3); jobs["R jxl e9 g3 lvl-split dedup"] = lambda: len(jxl.encode(img(codec.pack(dedupe(Rl), "tile")), effort=9, group_size=3)) + len(jxl.encode(img(codec.pack(dedupe(Rh), "tile")), effort=9, group_size=3))
    jobs["Q zstd19"] = lambda: zst(small(Q).tobytes()); jobs["Q brotli11"] = lambda: br(small(Q).tobytes()); jobs["Q brotli11 dedup"] = lambda: br(small(dQ).tobytes())
    for lab, X in (("", Q), (" dedup", dQ)): jobs[f"Q jxl e7{lab}"] = J(img(fc.tile9(X))); jobs[f"Q jxl e9 g3{lab}"] = J(img(fc.tile9(X)), effort=9, group_size=3)
    with ThreadPoolExecutor(12) as p: out[name] = dict(zip(jobs, p.map(lambda f: f(), jobs.values())))
if __name__ == "__main__": print(f"{'bytes':30s}" + "".join(f"{x[:15]:>17s}" for x in names))
for k in (out[names[0]] if out else []): print(f"{k:30s}" + "".join(f"{out[x][k]:17d}" for x in names))
if out: (ROOT / "results/payload_study.json").write_text(json.dumps(out, indent=1))
