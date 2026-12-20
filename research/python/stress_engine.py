"""2M random points per part; the 60 where exact and mesh distance differ most (where a bug would show) plus 60 random ones are checked against OpenCascade. usage: stress_engine.py seed part..."""
import numpy as np, sys, time
from build123d import import_step
from nanocct.BRepExtrema import BRepExtrema_DistShapeShape
from nanocct.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from nanocct.BRepClass3d import BRepClass3d_SolidClassifier
from nanocct.gp import gp_Pnt
from nanocct.TopAbs import TopAbs_State as S
from nanocct.TopoDS import TopoDS_Builder, TopoDS_Compound
from cadsdf.flatten import flatten; from cadsdf.engine import Brep; from cadsdf_codec import ROOT
# points where exact and mesh distance disagree most are where a bug would show; ask OCC about those
SEED=int(sys.argv[1])
for n in sys.argv[2:]:
    sh=import_step(str(ROOT/f'bench/step/{n}.step')); b=Brep(flatten(sh)); D=b.diag; r=np.random.default_rng(SEED); k=1_000_000; P,N,_=b.sample(k,SEED); X=np.r_[r.uniform(b.bbox[:3],b.bbox[3:],(k,3)),P+N*r.uniform(-.02,.02,(k,1))*D]
    t=time.time(); e=b.query(X); t=time.time()-t; m=b.query(X,exact=False); q=np.abs(e-m)/D; top=np.r_[np.argsort(-q)[:60],r.integers(0,len(X),60)]; B=TopoDS_Builder(); C=TopoDS_Compound(); B.MakeCompound(C); [B.Add(C,f.wrapped) for f in sh.faces()]
    dm=0; sb=0; mb=0; w=None
    for i in top:
        p=gp_Pnt(*X[i]); o=BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(p).Vertex(),C).Value(); ins=any(BRepClass3d_SolidClassifier(s.wrapped,p,1e-7).State()==S.TopAbs_IN for s in sh.solids()); x=abs(abs(e[i])-o)/D
        if x>dm: dm=x; w=(X[i],e[i],m[i],o,ins)
        if o>1e-6*D: sb+=(e[i]<0)!=ins; mb+=(m[i]<0)!=ins
    print(f'{n:30} {2*k/t/1e6:5.1f}Mq/s  exact-mesh>3delta: {(q>3*b.delta/D).sum():5}  120 pts vs OCC: dist err {dm:.1e}  sign wrong exact {sb} mesh {mb}', w if dm>1e-6 else '',flush=True)
