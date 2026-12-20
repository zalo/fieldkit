"""Exact engine vs OpenCascade BRepExtrema (distance) and BRepClass3d (sign)."""
import sys, time, json
from pathlib import Path
import numpy as np
from build123d import import_step
from nanocct.BRepExtrema import BRepExtrema_DistShapeShape
from nanocct.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from nanocct.BRepClass3d import BRepClass3d_SolidClassifier
from nanocct.gp import gp_Pnt
from nanocct.TopAbs import TopAbs_State as S
from nanocct.TopoDS import TopoDS_Builder, TopoDS_Compound
from cadsdf.flatten import flatten
from cadsdf.engine import Brep; from cadsdf_codec import ROOT

n = int(sys.argv[1]) if len(sys.argv) > 1 else 120
names = sys.argv[2:] or sorted(p.stem for p in (ROOT / "bench/step").glob("*.step")); rows = []
for name in names:
    sh = import_step(str(ROOT / f"bench/step/{name}.step")); b = Brep(flatten(sh)); rng = np.random.default_rng(1)
    lo, hi = b.bbox[:3], b.bbox[3:]; m = 0.1 * b.diag
    k = n // 3; P0, N0, _ = b.sample(2 * k, 3); off = np.r_[rng.normal(0, 0.01 * b.diag, k), rng.choice([-1, 1], k) * 10 ** rng.uniform(-5.5, -3, k) * b.diag]
    P = np.r_[rng.uniform(lo - m, hi + m, (n - 2 * k, 3)), P0 + N0 * off[:, None]]
    t = time.time(); d = b.query(P, threads=1); tq = (time.time() - t) / n; dm = b.query(P, exact=False)
    bld = TopoDS_Builder(); comp = TopoDS_Compound(); bld.MakeCompound(comp)
    for f in sh.faces(): bld.Add(comp, f.wrapped)
    t = time.time(); ref = []
    for p in P:
        q = gp_Pnt(*p); e = BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(q).Vertex(), comp); ref.append(e.Value())
    to = (time.time() - t) / n; ref = np.array(ref); inside = np.zeros(n, bool)
    for s in sh.solids():
        for i, p in enumerate(P):
            if not inside[i]: inside[i] = BRepClass3d_SolidClassifier(s.wrapped, gp_Pnt(*p), 1e-7).State() == S.TopAbs_IN
    err = np.abs(np.abs(d) - ref) / b.diag; bad = (np.sign(d) < 0) != inside; bad &= ref > 1e-6 * b.diag
    r = dict(name=name, delta=b.delta / b.diag, uvcheck=b.check() / b.diag, max_err=err.max(), p95=float(np.quantile(err, .95)), over=float(((np.abs(d) - ref) / b.diag).max()), under=float(((np.abs(d) - ref) / b.diag).min()), mesh_max_err=float((np.abs(np.abs(dm) - ref) / b.diag).max()), sign_bad=int(bad.sum()), us_engine=tq * 1e6, us_occ=to * 1e6)
    rows.append(r); print(f"{name:28s} delta {r['delta']:.1e} uv {r['uvcheck']:.1e} | err max {r['max_err']:.1e} (+{r['over']:.1e}/{r['under']:.1e}) p95 {r['p95']:.1e} | mesh max {r['mesh_max_err']:.1e} | sign bad {r['sign_bad']} | {r['us_engine']:.1f}us vs OCC {r['us_occ']:.0f}us", flush=True)
if len(sys.argv) <= 2: (ROOT / "results/engine_validation.json").write_text(json.dumps(rows, indent=1))
