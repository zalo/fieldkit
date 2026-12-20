"""Lossy JXL (VarDCT and modular) vs uniform quantisation + lossless JXL, at equal RMS error, on the same smooth brick data."""
import sys, json, numpy as np
from concurrent.futures import ThreadPoolExecutor
from cadsdf.flatten import flatten; from cadsdf.engine import Brep; from cadsdf_codec import ROOT; from cadsdf.brickmap import *; from cadsdf_codec import codec, jxl, fcodec as fc
res = {}
for name in sys.argv[1:] or ["turbine_blade_twisted", "machined_bracket", "contoured_bottle_shelled"]:
    b = Brep(flatten(ROOT / f"bench/step/{name}.step")); m = fc.compact(build_features(b, 256, 5e-5, .02)); q = 5e-5 * b.diag; v = m.vox; base = fc.plane_values(fc.fit_planes(v)); n = m.nodes; own = np.zeros(len(v), int)
    for a in range(3): u = n["ref"][:, a] >= 0; own[n["ref"][u, a]] = np.flatnonzero(u)
    o = np.lexsort((codec.morton(n["ijk"][own]), n["level"][own])); R = ((v - base) / q)[o]; keep = np.abs(R).max((1, 2, 3)) < 120; R = R[keep]      # moderate-amplitude bricks: 16-bit headroom for all modes
    def layouts(R): 
        t8 = np.pad(R, ((0, 0), (0, 0), (0, 7), (0, 7)), mode="edge")                                       # 9x9 slices padded to 16x16, DCT aligned
        k = len(t8); t = t8.reshape(k, 3, 3, 16, 16).transpose(0, 1, 3, 2, 4).reshape(k, 48, 48); c = 20; r = -(-k // c); g = np.zeros((r * c, 48, 48), "f4"); g[:k] = t; return dict(tile9=fc.tile9(R.astype("f4")), pad16=g.reshape(r, c, 48, 48).transpose(0, 2, 1, 3).reshape(r * 48, c * 48))
    im = layouts(R); mask = layouts(np.ones_like(R)); mask["pad16"] = layouts(np.ones_like(R))["pad16"]; rows = []; ref = im["tile9"]; N = R.size
    for s in (0.5, 1, 2, 4, 8):                                                                                 # lossless reference curve
        z = np.rint(ref / s); rows.append(("quant+lossless e9", s, len(jxl.encode((z + 32768).astype("u2"), effort=9, group_size=3)), float(np.sqrt((((z * s) - ref) ** 2).mean()))))
    G = 200.0; jobs = []
    for lay in ("tile9", "pad16"):
        x = np.clip(im[lay] * G + 32768, 0, 65535).astype("u2")
        for mode, kw in (("modular", dict(modular=1)), ("vardct", dict(modular=0, no_perceptual=1, epf=0, gaborish=0)), ("vardct+xyb-off", dict(modular=0, no_perceptual=1, epf=0, gaborish=0, color_transform=1))):
            for d in (0.01, 0.03, 0.1, 0.3, 1.0, 3.0): jobs.append((lay, mode, d, x, kw))
    def run(j):
        lay, mode, d, x, kw = j
        try: by = jxl.encode(x, distance=d, effort=7, **kw); y = jxl.decode(by, x.shape, "u2")
        except AssertionError: return None
        e = (y.astype("f4") - x.astype("f4")) / G; M = np.ones_like(e, bool)
        if lay == "pad16": yy, xx = np.indices(e.shape); M = (yy % 16 < 9) & (xx % 16 < 9)
        return (f"lossy {mode} {lay}", d, len(by), float(np.sqrt((e[M] ** 2).mean())))
    with ThreadPoolExecutor(12) as p: rows += [r for r in p.map(run, jobs) if r]
    print(name, "bricks", len(R)); lo = np.array([(r[3], r[2]) for r in rows if r[0].startswith("quant")]); lo = lo[np.argsort(lo[:, 0])]
    for r in rows:
        eq = np.exp(np.interp(np.log(max(r[3], 1e-9)), np.log(lo[:, 0]), np.log(lo[:, 1]))) if lo[0, 0] <= r[3] <= lo[-1, 0] else np.nan
        print(f"  {r[0]:32s} d/s={r[1]:<5g} {r[2]:9d} B  {8 * r[2] / N:5.2f} bit/sample  rms {r[3]:7.3f} q   size vs lossless@same rms: {r[2] / eq:5.2f}x")
    res[name] = rows
(ROOT / "results/lossy_study.json").write_text(json.dumps(res, indent=1))
