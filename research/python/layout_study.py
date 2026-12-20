"""Which image layout / predictor / split suits octree residuals? Compared against zstd-19 and brotli-11 on the same integers."""
import sys, time, subprocess, json, itertools
import numpy as np
from cadsdf.flatten import flatten; from cadsdf.engine import Brep; from cadsdf_codec import ROOT; from cadsdf.brickmap import build, Scorer; from cadsdf_codec import codec, jxl
def ext(cmd, b): return len(subprocess.run(cmd, input=b, stdout=subprocess.PIPE, check=True).stdout)
zst = lambda b: ext(["zstd", "-19", "--ultra", "-22", "-c", "-q"], b); br = lambda b: ext(["brotli", "-q", "11", "--lgwin=24", "-c"], b)
names = sys.argv[1:] or ["machined_bracket", "turbine_blade_twisted", "involute_spur_gear", "weld_neck_flange"]; out = {}
for name in names:
    b = Brep(flatten(ROOT / f"bench/step/{name}.step")); tol = 5e-5; bm = build(b, 256, tol, .02); q = tol * b.diag; R = {}; n = len(bm.nodes)
    # direct values, quantised at the same step (what a plain brick atlas would store)
    v = bm.val[:, :8, :8, :8]; dv = np.rint(v / q).astype("i4"); o = codec.order(bm.nodes); dv = dv[o]; u = lambda x: (x + 32768).astype(np.uint16)
    R["raw f32 (8^3)"] = v.nbytes; R["values16 zstd"] = zst(dv.astype("<i2").tobytes()); R["values16 jxl tile"] = len(jxl.encode(codec.pack(u(dv), "tile")))
    R["values16 jxl tilefold"] = len(jxl.encode(codec.pack(u(dv), "tilefold")))
    r, dec = codec.encode_residuals(bm, q); r8 = r[:, :8, :8, :8]; amp = np.abs(r8[bm.nodes[:, 0] > 0]); print(name, "nodes", n, "nonzero", f"{(r8 != 0).mean():.3f}", ">127:", int((amp > 127).sum()), "max", amp.max())
    rm = r8[o]; R["resid16 zstd"] = zst(rm.astype("<i2").tobytes()); R["resid16 brotli"] = br(rm.astype("<i2").tobytes())
    for how in ("morton", "raster", "build"): R[f"resid16 jxl tile {how}"] = len(jxl.encode(codec.pack(u(r8[codec.order(bm.nodes, how)]), "tile")))
    for lay in ("strip", "row", "tilefold", "planes"): R[f"resid16 jxl {lay} morton"] = len(jxl.encode(codec.pack(u(rm), lay)))
    for p in (0, 1, 2, 5, 6, 14, 15): R[f"resid16 jxl tile pred{p}"] = len(jxl.encode(codec.pack(u(rm), "tile"), predictor=p))
    z = codec.zigzag(rm); lo, hi = (z & 255).astype("u1"), (z >> 8).astype("u1"); R["zigzag lo8+hi8 jxl"] = len(jxl.encode(codec.pack(lo, "tile"))) + len(jxl.encode(codec.pack(hi, "tile")))
    c = np.clip(rm + 128, 0, 255).astype("u1"); e = ((rm + 128) >> 8) + 128; R["biased lo8+hi8 jxl"] = len(jxl.encode(codec.pack(((rm + 128) & 255).astype("u1"), "tile"))) + len(jxl.encode(codec.pack(e.astype("u1"), "tile")))
    R["resid16 jxl tile e9"] = len(jxl.encode(codec.pack(u(rm), "tile"), effort=9)); R["resid16 jxl tile e9 g3"] = len(jxl.encode(codec.pack(u(rm), "tile"), effort=9, group_size=3)); R["resid16 jxl tile e4"] = len(jxl.encode(codec.pack(u(rm), "tile"), effort=4))
    s = Scorer(b, 100000); a, c2 = s(bm.sample), s(bm.with_values(dec).sample); print(f"   surf rms float {a['surf_rms']:.2e} -> coded {c2['surf_rms']:.2e}; nrm p50 {a['nrm_med']:.2f}->{c2['nrm_med']:.2f}  STEP {(ROOT / f'bench/step/{name}.step').stat().st_size}")
    out[name] = R
print(f"{'bytes':28s}" + "".join(f"{n[:16]:>18s}" for n in names))
for k in out[names[0]]: print(f"{k:28s}" + "".join(f"{out[n][k]:18d}" for n in names))
(ROOT / "results/layout_study.json").write_text(json.dumps(out, indent=1))
