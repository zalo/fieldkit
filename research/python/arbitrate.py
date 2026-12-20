import sys, numpy as np
from build123d import import_step
from nanocct.BRepExtrema import BRepExtrema_DistShapeShape
from nanocct.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from nanocct.gp import gp_Pnt
from nanocct.TopoDS import TopoDS_Builder, TopoDS_Compound
from cadsdf.flatten import flatten
from cadsdf.engine import Brep; from cadsdf_codec import ROOT
def occ(p,s): return BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Vertex(), s).Value()
T="PLANE CYL CONE SPHERE TORUS NURBS EXTR REVOL".split()
n=int(sys.argv[1])
for name in sys.argv[2:]:
    sh=import_step(str(ROOT/f"bench/step/{name}.step")); fl=flatten(sh); b=Brep(fl); rng=np.random.default_rng(1); lo,hi=b.bbox[:3],b.bbox[3:]; m=.1*b.diag
    P0,N0,_=b.sample(n//2,3); P=np.r_[rng.uniform(lo-m,hi+m,(n-n//2,3)),P0+N0*rng.normal(0,.01*b.diag,(n//2,1))]
    d,f,q=b.query(P,face=True,closest=True); faces=[f_ for s in sh.solids() for f_ in s.faces()]
    bld=TopoDS_Builder(); comp=TopoDS_Compound(); bld.MakeCompound(comp); [bld.Add(comp,f_.wrapped) for f_ in sh.faces()]; ref=np.array([occ(p,comp) for p in P]); e=(np.abs(d)-ref)/b.diag
    for i in np.argsort(-np.abs(e))[:4]:
        if abs(e[i])<1e-8: continue
        near=occ(q[i],comp)/b.diag; own=occ(q[i],faces[f[i]].wrapped)/b.diag; dface=occ(P[i],faces[f[i]].wrapped)/b.diag
        print(f"{name:26s} e={e[i]:+.1e} d={d[i]/b.diag:+.4f} face {f[i]} {T[fl['surf_type'][f[i]]]:6s} |q-shape|={near:.1e} |q-face|={own:.1e} occ(p,face)-|d|={dface-abs(d[i])/b.diag:+.1e}",flush=True)
