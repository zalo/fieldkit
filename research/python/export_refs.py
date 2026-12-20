"""Exact reference points for the browser: f32 x,y,z,d. First half uniform in the bounding box, second half within 1% of the surface."""
import sys, json, numpy as np
from cadsdf.flatten import flatten; from cadsdf.engine import Brep; from cadsdf_codec import ROOT
for m in json.loads((ROOT / "bench/manifest.json").read_text()):
    n = m["name"]; b = Brep(flatten(ROOT / f"bench/step/{n}.step")); r = np.random.default_rng(5); k = 1 << 15; P, N, _ = b.sample(k, 11); X = np.r_[r.uniform(b.bbox[:3], b.bbox[3:], (k, 3)), P + N * r.uniform(-.01, .01, (k, 1)) * b.diag].astype("<f4")
    np.c_[X, b.query(X)].astype("<f4").tofile(ROOT / f"web/public/assets/{n}.ref"); print(n, flush=True)
