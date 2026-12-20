"""docs/tradeoff.png: file size against surface error, and GPU query rate against near-surface error (geometric means over the 30 parts)."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from cadsdf_codec import ROOT
R = ROOT / "results"; g = lambda x: float(np.exp(np.mean(np.log(np.maximum(np.asarray(x, float), 1e-12)))))
B, M = {}, {}
for r in map(json.loads, open(R / "benchmark.jsonl")): B.setdefault(r["part"], {})[r["method"]] = r
for r in map(json.loads, open(R / "mesh_study.jsonl")): M.setdefault(r["part"], {})[r["lin"], "draco" in r["enc"]] = r
G = json.load(open(R / "gpu_queries.json")); P = list(B)
ink, dim, grid, C = "#191919", "#666666", "#e6e6e6", dict(bricks="#257de0", nvdb="#f47230", mesh="#00b894")
plt.rcParams.update({"font.family": "sans-serif", "font.size": 10.5, "text.color": ink, "axes.labelcolor": dim, "xtick.color": dim, "ytick.color": dim})
fig, (a, b) = plt.subplots(1, 2, figsize=(12.4, 5), dpi=160); fig.patch.set_facecolor("white")
def ax(x, t, xl, yl):
    x.set_xscale("log"); x.set_yscale("log"); x.grid(True, which="major", color=grid, lw=.8); x.set_axisbelow(True); x.minorticks_off(); [x.spines[s].set_visible(False) for s in ("top", "right", "left", "bottom")]; x.tick_params(length=0); x.set_title(t, loc="left", fontsize=12, fontweight="bold", color=ink, pad=12); x.set_xlabel(xl); x.set_ylabel(yl)
def ser(x, X, Y, c, name): x.plot(X, Y, color=c, lw=2, marker="o", ms=8, mec="white", mew=2, label=name, zorder=3)
kb = lambda rows, k="bytes": g([r[k] for r in rows]) / 1024; e = lambda rows, k="surf_rms": g([r[k] for r in rows])
lin = [2e-3, 5e-4, 1e-4, 2.5e-5]; m = [[M[p][l, True] for p in P] for l in lin]; o = [[B[p][k] for p in P] for k in ("ours N128 tol0.0004", "ours N256 tol0.0001", "ours N512 tol5e-05")]; n = [[B[p][f"nanovdb fp8 N{k}"] for p in P] for k in (128, 256, 512)]
ax(a, "A Draco mesh is the smallest file at every error tested", "File size, KB (log)", "RMS surface error / part diagonal (log)")
ser(a, [kb(r) for r in m], [e(r) for r in m], C["mesh"], "Triangle mesh, Draco"); ser(a, [kb(r) for r in o], [e(r) for r in o], C["bricks"], "Feature bricks, JPEG XL"); ser(a, [kb(r, "bytes_zstd") for r in n], [e(r) for r in n], C["nvdb"], "NanoVDB Fp8, zstd")
s = g([B[p]["step"]["bytes_br"] for p in P]) / 1024; a.axvline(s, color=dim, lw=1.2, ls=(0, (4, 3))); a.set_xlim(5, 1500); a.set_ylim(2.5e-6, 1.6e-3); a.text(s * 1.07, 1.15e-3, f"STEP, {s:.0f} KB (exact)", ha="left", color=dim, fontsize=9.5)
for r, t in zip(m, lin): a.annotate(f"{t:.1e}".replace("e-0", "e-").replace(".0e", "e"), (kb(r), e(r)), *(((9, 5), "data", "offset points") if t < 5e-5 else ((-9, -11), "data", "offset points")), ha="left" if t < 5e-5 else "right", fontsize=9, color=dim)
for r, t in zip(o, (128, 256, 512)): a.annotate(f"N={t}", (kb(r), e(r)), (-10, -12), textcoords="offset points", ha="right", fontsize=9, color=dim)
for r, t in zip(n, (128, 256, 512)): a.annotate(f"N={t}", (kb(r, "bytes_zstd"), e(r)), (-38, 6) if t == 128 else (6, 9), textcoords="offset points", fontsize=9, color=dim)
a.legend(frameon=False, loc="lower left", fontsize=9.5)
ax(b, "Bricks answer GPU queries fastest", "Queries per second, random order (log)", "Mean near-surface error / part diagonal (log)"); q = lambda k: g([x[k]["randomMqps"] * 1e6 for x in G]); z = lambda k: g([x[k]["band"]["mean"] for x in G]); K = ("ours128", "ours256", "ours512")
ser(b, [q("bvhRay")], [z("bvhRay")], C["mesh"], ""); ser(b, [q(k) for k in K], [z(k) for k in K], C["bricks"], ""); ser(b, [q("nvdb")], [z("nvdb")], C["nvdb"], "")
for k, t, d, ha in (("bvhRay", "three-mesh-bvh, 5e-4 mesh", (0, 11), "center"), ("nvdb", "NanoVDB N=256", (-10, -3), "right"), ("ours128", "Bricks N=128", (0, 11), "center"), ("ours256", "N=256", (-10, -3), "right"), ("ours512", "N=512", (-10, -3), "right")): b.annotate(t, (q(k), z(k)), d, textcoords="offset points", ha=ha, fontsize=9.5, color=dim)
b.set_xlim(8e7, 6e10); b.set_ylim(5e-6, 6e-4); fig.tight_layout(w_pad=3); (ROOT / "docs").mkdir(exist_ok=True); fig.savefig(ROOT / "docs/tradeoff.png", facecolor="white"); print("ok")
