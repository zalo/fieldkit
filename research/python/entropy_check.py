"""Is JPEG XL the right entropy coder? Recodes the image payload of the shipped .bsdf files with brotli-11 and zstd-19 (same residuals, brick by brick)."""
import json, struct, subprocess, sys, numpy as np
from cadsdf_codec import ROOT; from cadsdf_codec import jxl
ext = lambda c, b: len(subprocess.run(c, input=b, stdout=subprocess.PIPE, check=True).stdout); out = {}
for m in json.loads((ROOT / "bench/manifest.json").read_text()):
    d = (ROOT / f"web/public/assets/{m['name']}.512.bsdf").read_bytes(); n = struct.unpack("<I", d[8:12])[0]; H = json.loads(d[12:12 + n]); r = dict(file=len(d), jxl=0, brotli=0, zstd=0)
    for k, tw, th in (("R", 32, 16), ("Q", 27, 27)):
        if not H[k]: continue
        im = [jxl.decode(d[12 + n + H["sections"][k + x][0]:][:H["sections"][k + x][1]], tuple(H["img"][k]), "u1") for x in ("lo", "hi")]; r["jxl"] += H["sections"][k + "lo"][1] + H["sections"][k + "hi"][1]
        h, w = im[0].shape; h -= h % th; w -= w % tw; b = b"".join(i[:h, :w].reshape(h // th, th, w // tw, tw).swapaxes(1, 2).tobytes() for i in im); r["brotli"] += ext(["brotli", "-q", "11", "--lgwin=24", "-c"], b); r["zstd"] += ext(["zstd", "-19", "-c", "-q"], b)
    out[m["name"]] = r; print(m["name"], r, flush=True)
g = lambda k: float(np.exp(np.mean([np.log(r[k] / r["jxl"]) for r in out.values()]))); print("brotli/jxl %.3f zstd/jxl %.3f, brotli smaller on %d of %d, tables share %.3f" % (g("brotli"), g("zstd"), sum(r["brotli"] < r["jxl"] for r in out.values()), len(out), np.mean([1 - r["jxl"] / r["file"] for r in out.values()])))
(ROOT / "results/entropy_check.json").write_text(json.dumps(out, indent=1))
