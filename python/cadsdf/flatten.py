"""STEP -> flat BRep: exact surfaces + exact edge curves + a seed mesh, as plain numpy arrays (no OCC needed afterwards)."""
import math
import numpy as np
from build123d import import_step
from nanocct.BRep import BRep_Tool
from nanocct.BRepAdaptor import BRepAdaptor_Surface, BRepAdaptor_Curve
from nanocct.BRepMesh import BRepMesh_IncrementalMesh
from nanocct.BRepTools import BRepTools
from nanocct.GeomAbs import GeomAbs_SurfaceType as ST, GeomAbs_CurveType as CT
from nanocct.GeomConvert import GeomConvert
from nanocct.Geom import Geom_TrimmedCurve, Geom_RectangularTrimmedSurface
from nanocct.TopAbs import TopAbs_Orientation
from nanocct.TopLoc import TopLoc_Location
from nanocct import TopoDS

LINE, CIRCLE, ELLIPSE, BSPLINE = 0, 1, 2, 3
PLANE, CYL, CONE, SPHERE, TORUS, NURBS, EXTRUSION, REVOLUTION = range(8)


def _p(v): return [v.X(), v.Y(), v.Z()]


def _ax(a): return _p(a.Location()) + _p(a.XDirection()) + _p(a.YDirection())


def _knots(knots, mults): return np.repeat(np.array(knots, float), np.array(mults, int)).tolist()


def _bspline_curve(c):
    if c.IsPeriodic(): c.SetNotPeriodic()
    n, d = c.NbPoles(), c.Degree()
    out = [d, n, float(c.IsRational())]
    out += _knots([c.Knot(i + 1) for i in range(c.NbKnots())], [c.Multiplicity(i + 1) for i in range(c.NbKnots())])
    for i in range(n):
        w = c.Weight(i + 1); p = c.Pole(i + 1); out += [p.X() * w, p.Y() * w, p.Z() * w, w]
    return BSPLINE, out


def _bspline_surface(s):
    if s.IsUPeriodic(): s.SetUNotPeriodic()
    if s.IsVPeriodic(): s.SetVNotPeriodic()
    nu, nv = s.NbUPoles(), s.NbVPoles()
    out = [s.UDegree(), s.VDegree(), nu, nv, float(s.IsURational() or s.IsVRational())]
    out += _knots([s.UKnot(i + 1) for i in range(s.NbUKnots())], [s.UMultiplicity(i + 1) for i in range(s.NbUKnots())])
    out += _knots([s.VKnot(i + 1) for i in range(s.NbVKnots())], [s.VMultiplicity(i + 1) for i in range(s.NbVKnots())])
    for i in range(nu):
        for j in range(nv):
            w = s.Weight(i + 1, j + 1); p = s.Pole(i + 1, j + 1); out += [p.X() * w, p.Y() * w, p.Z() * w, w]
    return NURBS, out


def _adaptor_curve(a, geom=None, t0=None, t1=None):
    """Works for BRepAdaptor_Curve and for the basis curve of swept surfaces."""
    t = a.GetType()
    if t == CT.GeomAbs_Line:
        l = a.Line(); return LINE, _p(l.Location()) + _p(l.Direction())
    if t == CT.GeomAbs_Circle:
        c = a.Circle(); return CIRCLE, _ax(c.Position()) + [c.Radius()]
    if t == CT.GeomAbs_Ellipse:
        c = a.Ellipse(); return ELLIPSE, _ax(c.Position()) + [c.MajorRadius(), c.MinorRadius()]
    if t == CT.GeomAbs_BSplineCurve:
        return _bspline_curve(a.BSpline().Copy())
    t0 = a.FirstParameter() if t0 is None else t0; t1 = a.LastParameter() if t1 is None else t1
    if geom is None: raise NotImplementedError(f"curve {t}")
    return _bspline_curve(GeomConvert.CurveToBSplineCurve_s(Geom_TrimmedCurve(geom, t0, t1)))


def _edge_curve(e):
    loc = TopLoc_Location(); r = BRep_Tool.Curve_s(e, loc); g = r[0] if isinstance(r, tuple) else r
    return g if loc.IsIdentity() else g.Transformed(loc.Transformation())


def _surface(face):
    a = BRepAdaptor_Surface(face, True); t = a.GetType()
    if t == ST.GeomAbs_Plane: return PLANE, _ax(a.Plane().Position())
    if t == ST.GeomAbs_Cylinder:
        c = a.Cylinder(); return CYL, _ax(c.Position()) + _p(c.Position().Direction()) + [c.Radius()]
    if t == ST.GeomAbs_Cone:
        c = a.Cone(); return CONE, _ax(c.Position()) + _p(c.Position().Direction()) + [c.RefRadius(), c.SemiAngle()]
    if t == ST.GeomAbs_Sphere:
        c = a.Sphere(); return SPHERE, _ax(c.Position()) + _p(c.Position().Direction()) + [c.Radius()]
    if t == ST.GeomAbs_Torus:
        c = a.Torus(); return TORUS, _ax(c.Position()) + _p(c.Position().Direction()) + [c.MajorRadius(), c.MinorRadius()]
    if t == ST.GeomAbs_BSplineSurface: return _bspline_surface(a.BSpline().Copy())
    if t == ST.GeomAbs_SurfaceOfExtrusion:
        try:
            ct, c = _adaptor_curve(a.BasisCurve()); return EXTRUSION, _p(a.Direction()) + [ct] + c
        except NotImplementedError: pass
    if t == ST.GeomAbs_SurfaceOfRevolution:
        try:
            ax = a.AxeOfRevolution(); ct, c = _adaptor_curve(a.BasisCurve())
            return REVOLUTION, _p(ax.Location()) + _p(ax.Direction()) + [ct] + c
        except NotImplementedError: pass
    g = BRep_Tool.Surface_s(face); u0, u1, v0, v1 = BRepTools.UVBounds_s(face)
    return _bspline_surface(GeomConvert.SurfaceToBSplineSurface_s(Geom_RectangularTrimmedSurface(g, u0, u1, v0, v1)))


def flatten(step, lin_rel=5e-4, ang=0.25):
    shape = import_step(str(step)) if not hasattr(step, "wrapped") else step
    bb = shape.bounding_box(); diag = bb.diagonal
    BRepMesh_IncrementalMesh(shape.wrapped, diag * lin_rel, False, ang, True)
    fs = dict(type=[], off=[0], orient=[], uv=[], solid=[]); fd = []
    cs = dict(type=[], off=[0], rng=[]); cd = []
    P, UV, T, TF = [], [], [], []           # per-face nodes (unwelded), triangles
    E = []                                  # (node a, node b, curve, ta, tb)
    n0 = 0
    for si, solid in enumerate(shape.solids()):
        curves = {}                         # edge -> curve id, per solid
        for face in solid.faces():
            f = face.wrapped; fi = len(fs["type"])
            loc = TopLoc_Location(); tri = BRep_Tool.Triangulation_s(f, loc)
            if tri is None: raise RuntimeError(f"no triangulation on {face.geom_type} face")
            t, d = _surface(f); rev = f.Orientation() == TopAbs_Orientation.TopAbs_REVERSED
            fs["type"].append(t); fd += d; fs["off"].append(len(fd)); fs["orient"].append(-1 if rev else 1)
            fs["uv"].append(list(BRepTools.UVBounds_s(f))); fs["solid"].append(si)
            tr = loc.Transformation(); n = tri.NbNodes()
            P.append(np.array([_p(tri.Node(i + 1).Transformed(tr)) for i in range(n)]))
            UV.append(np.array([[tri.UVNode(i + 1).X(), tri.UVNode(i + 1).Y()] for i in range(n)]) if tri.HasUVNodes() else np.zeros((n, 2)))
            idx = np.array(tri.InternalTriangles()).reshape(-1, 3) - 1
            if rev: idx = idx[:, ::-1]
            T.append(idx + n0); TF.append(np.full(len(idx), fi))
            for edge in face.edges():
                e = edge.wrapped
                if BRep_Tool.Degenerated_s(e): continue
                key = next((k for k in curves.get(hash(edge), []) if k[0].IsSame(e)), None)
                if key is None:
                    a = BRepAdaptor_Curve(e)
                    try: ct, c = _adaptor_curve(a)
                    except NotImplementedError:
                        ct, c = _adaptor_curve(a, _edge_curve(e))
                    key = (e, len(cs["type"])); curves.setdefault(hash(edge), []).append(key)
                    cs["type"].append(ct); cd += c; cs["off"].append(len(cd)); cs["rng"].append([a.FirstParameter(), a.LastParameter()])
                for ee in (e, TopoDS.Edge(e.Reversed())):          # a seam has one polygon per orientation
                    poly = BRep_Tool.PolygonOnTriangulation_s(ee, tri, loc)
                    if poly is None: continue
                    nd = [poly.Node(i + 1) - 1 + n0 for i in range(poly.NbNodes())]
                    par = [poly.Parameter(i + 1) for i in range(poly.NbNodes())] if poly.HasParameters() else np.linspace(*cs["rng"][key[1]], len(nd))
                    E += [(nd[i], nd[i + 1], key[1], par[i], par[i + 1]) for i in range(len(nd) - 1)]
            n0 += n
    P, UV, T, TF = map(np.concatenate, (P, UV, T, TF)); fsol = np.array(fs["solid"]); nsol = np.zeros(len(P), int); nsol[T.ravel()] = np.repeat(fsol[TF], 3)
    # weld per solid by position
    from scipy.spatial import cKDTree
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    Q = np.c_[P, nsol * diag * 10.0]
    pr = cKDTree(Q).query_pairs(diag * 1e-7, output_type="ndarray")
    _, W = connected_components(coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(len(P),) * 2), directed=False)
    nw = W.max() + 1; WP = np.zeros((nw, 3)); WP[W] = P
    TW = W[T]; keep = (TW[:, 0] != TW[:, 1]) & (TW[:, 1] != TW[:, 2]) & (TW[:, 0] != TW[:, 2])
    T, TW, TF = T[keep], TW[keep], TF[keep]
    he = np.concatenate([TW[:, [0, 1]], TW[:, [1, 2]], TW[:, [2, 0]]]); k = he[:, 0] * nw + he[:, 1]; kr = he[:, 1] * nw + he[:, 0]
    open_edges = int((~np.isin(k, kr)).sum() + (len(k) - len(np.unique(k))))
    # boundary map: welded mesh edge -> curve
    ed = {}
    for a, b, c, ta, tb in E:
        a, b = W[a], W[b]
        if a == b: continue
        ed[(min(a, b), max(a, b))] = (c, ta, tb) if a < b else (c, tb, ta)
    tc = np.full((len(T), 3), -1, np.int32); tt = np.zeros((len(T), 3, 2))
    lo, hi = np.minimum(TW, np.roll(TW, -1, 1)), np.maximum(TW, np.roll(TW, -1, 1))
    for i in range(len(T)):
        for j in range(3):
            r = ed.get((lo[i, j], hi[i, j]))
            if r: tc[i, j] = r[0]; tt[i, j] = (r[1], r[2]) if TW[i, j] == lo[i, j] else (r[2], r[1])
    vc = sorted({(v, c, t) for (a, b), (c, ta, tb) in ed.items() for v, t in ((a, ta), (b, tb))})
    voff = np.zeros(nw + 1, np.int32); np.add.at(voff, np.array([v for v, _, _ in vc], int) + 1, 1); voff = np.cumsum(voff).astype(np.int32)
    return dict(
        bbox=np.array([*bb.min, *bb.max]), diag=np.array(diag), volume=np.array(shape.volume), open_edges=np.array(open_edges),
        surf_type=np.array(fs["type"], np.int32), surf_off=np.array(fs["off"], np.int64), surf_data=np.array(fd), surf_orient=np.array(fs["orient"], np.int32),
        surf_uv=np.array(fs["uv"]), surf_solid=fsol.astype(np.int32),
        curve_type=np.array(cs["type"], np.int32), curve_off=np.array(cs["off"], np.int64), curve_data=np.array(cd), curve_rng=np.array(cs["rng"]).reshape(-1, 2),
        verts=WP, tris=TW.astype(np.int32), tri_face=TF.astype(np.int32), tri_uv=UV[T].astype(float), tri_curve=tc, tri_curve_t=tt,
        vert_curve_off=voff, vert_curve=np.array([c for _, c, _ in vc], np.int32), vert_curve_t=np.array([t for _, _, t in vc], float))
