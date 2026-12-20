import sys, subprocess, json, numpy as np
from concurrent.futures import ThreadPoolExecutor
from cadsdf.flatten import flatten; from cadsdf.engine import Brep; from cadsdf_codec import ROOT; from cadsdf.brickmap import *; from cadsdf_codec import codec, jxl, fcodec as fc
from payload_study import br, zst, small, img, dedupe
names = sys.argv[1:] or ["machined_bracket", "turbine_blade_twisted", "involute_spur_gear", "weld_neck_flange", "finned_heat_sink", "contoured_bottle_shelled"]; out = {}
for name in names:
    b = Brep(flatten(ROOT / f"bench/step/{name}.step")); s = Scorer(b, 100000); D = b.diag; m0 = build_features(b, 512, 5e-5, .02); m = fc.compact(m0); q = 5e-5 * D; z0 = s(m0.sample); z1 = s(m.sample); r, pq, e, dec = fc.encode_v1(m, q); z2 = s(dec.sample)
    e0, d0 = fc.encode(m0, q); z3 = s(d0.sample)
    print(f"{name}: vox {len(m0.vox)} -> compact {len(m.vox)} uniq {len(dedupe(r))} | rms float {z0['surf_rms']:.2e} compact {z1['surf_rms']:.2e} v1 {z2['surf_rms']:.2e} parent {z3['surf_rms']:.2e} | nrm p95 {z0['nrm_p95']:.2f} {z2['nrm_p95']:.2f} | vol {z0['vol_mean']:.2e} {z2['vol_mean']:.2e} {z3['vol_mean']:.2e} | max|r| {np.abs(r).max()} >127: {(np.abs(r).max((1,2,3))>127).sum()} bricks")
    n = m.nodes; own = np.zeros(len(m.vox), int)
    for a in range(3): u = n["ref"][:, a] >= 0; own[n["ref"][u, a]] = np.flatnonzero(u)
    lv = n["level"][own]; o = np.lexsort((codec.morton(n["ijk"][own]), lv)); act = np.abs(r).max((1, 2, 3)); o2 = np.lexsort((codec.morton(n["ijk"][own]), np.ceil(np.log2(act + 1)))); dr = dedupe(r[o]); J = lambda im, **k: (lambda: len(jxl.encode(im, **k)))
    R, Q = e0["R"], e0["Q"]; jobs = {"parent scheme: best JXL": lambda: len(jxl.encode(img(codec.pack(dedupe(R), "tile")), effort=9, group_size=3)) + len(jxl.encode(img(fc.tile9(dedupe(Q))), effort=9, group_size=3)), "parent scheme: brotli": lambda: br(small(dedupe(R)).tobytes()) + br(small(dedupe(Q)).tobytes()),
        "v1 brotli11": lambda: br(small(r[o]).tobytes()), "v1 brotli11 dedup": lambda: br(small(dr).tobytes()), "v1 zstd19 dedup": lambda: zst(small(dr).tobytes()), "v1 jxl e7 g3": J(img(fc.tile9(r[o])), group_size=3), "v1 jxl e7 g3 dedup": J(img(fc.tile9(dr)), group_size=3), "v1 jxl e9 g3 dedup": J(img(fc.tile9(dr)), effort=9, group_size=3), "v1 jxl e9 g3 dedup act-sorted": J(img(fc.tile9(dedupe(r[o2]))), effort=9, group_size=3),
        "v1 jxl e10 g3 dedup": J(img(fc.tile9(dr)), effort=10, group_size=3), "v1 jxl e4 dedup": J(img(fc.tile9(dr)), effort=4), "v1 jxl e3 dedup": J(img(fc.tile9(dr)), effort=3), "planes brotli": lambda: br(small(pq).T.tobytes())}
    with ThreadPoolExecutor(12) as p: out[name] = dict(zip(jobs, p.map(lambda f: f(), jobs.values())))
print(f"{'bytes':32s}" + "".join(f"{x[:15]:>17s}" for x in names))
for k in out[names[0]]: print(f"{k:32s}" + "".join(f"{out[x][k]:17d}" for x in names))
(ROOT / "results/v1_study.json").write_text(json.dumps(out, indent=1))
