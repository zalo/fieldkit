"""Shared contract for benchmark parts: validate, export STEP, round-trip check, stats, preview.

Usage at the bottom of every bench/parts/<name>.py:
    from common import finish
    finish(part, "<name>", category="prismatic", notes="what this stresses for an SDF codec")
"""
import json, math, sys, time
from pathlib import Path
from collections import Counter
import numpy as np
from build123d import Shape, Compound, Solid, export_step, import_step
from nanocct.BRepCheck import BRepCheck_Analyzer
from nanocct.BRep import BRep_Tool
from nanocct.BRepMesh import BRepMesh_IncrementalMesh
from nanocct.TopAbs import TopAbs_Orientation
from nanocct.TopLoc import TopLoc_Location

ROOT = Path(__file__).resolve().parent
CATEGORIES = ("prismatic", "turned", "freeform", "thinwall", "periodic", "multiscale")


def tessellate(shape, lin=None, ang=0.2):
    lin = lin or shape.bounding_box().diagonal * 5e-4
    BRepMesh_IncrementalMesh(shape.wrapped, lin, False, ang, True)
    V, T, n = [], [], 0
    for face in shape.faces():
        loc = TopLoc_Location()
        tri = BRep_Tool.Triangulation_s(face.wrapped, loc)
        if tri is None:
            raise RuntimeError(f"face failed to tessellate: {face.geom_type}")
        tr = loc.Transformation()
        pts = np.array([[p.X(), p.Y(), p.Z()] for p in (tri.Node(i + 1).Transformed(tr) for i in range(tri.NbNodes()))])
        idx = np.array(tri.InternalTriangles()) - 1
        if face.wrapped.Orientation() == TopAbs_Orientation.TopAbs_REVERSED:
            idx = idx[:, ::-1]
        V.append(pts); T.append(idx + n); n += len(pts)
    return np.concatenate(V), np.concatenate(T)


def preview(V, T, path):
    """Two offscreen views (iso front-top, iso back-bottom) side by side."""
    import vtk
    from vtk.util import numpy_support as ns
    pd = vtk.vtkPolyData(); pts = vtk.vtkPoints(); pts.SetData(ns.numpy_to_vtk(V, deep=1)); pd.SetPoints(pts)
    cells = vtk.vtkCellArray(); c = np.c_[np.full(len(T), 3), T].astype(np.int64).ravel()
    cells.SetCells(len(T), ns.numpy_to_vtkIdTypeArray(c, deep=1)); pd.SetPolys(cells)
    m = vtk.vtkPolyDataMapper(); m.SetInputData(pd)
    win = vtk.vtkRenderWindow(); win.SetOffScreenRendering(1); win.SetSize(1400, 700); win.SetMultiSamples(4)
    for k, d in enumerate([(1, -1.3, 0.9), (-1, 1.3, -0.9)]):
        a = vtk.vtkActor(); a.SetMapper(m); a.GetProperty().SetColor(.72, .76, .82); a.GetProperty().SetInterpolationToFlat()
        r = vtk.vtkRenderer(); r.SetViewport(k / 2, 0, (k + 1) / 2, 1); r.SetBackground(.12, .13, .16); r.AddActor(a); win.AddRenderer(r)
        cam = r.GetActiveCamera(); cam.SetPosition(*d); cam.SetFocalPoint(0, 0, 0); cam.SetViewUp(0, 0, 1); r.ResetCamera(); cam.Zoom(1.0)
    win.Render(); w2i = vtk.vtkWindowToImageFilter(); w2i.SetInput(win); w2i.Update()
    w = vtk.vtkPNGWriter(); w.SetFileName(str(path)); w.SetInputConnection(w2i.GetOutputPort()); w.Write()


def finish(part, name, category, notes=""):
    assert category in CATEGORIES, category
    t0 = time.time()
    solids = part.solids()
    assert solids, "no solids"
    assert not (len(part.faces()) - sum(len(s.faces()) for s in solids)), "loose faces outside solids"
    shape = solids[0] if len(solids) == 1 else Compound(children=list(solids))
    assert BRepCheck_Analyzer(shape.wrapped).IsValid(), "BRepCheck invalid"
    for s in solids:
        assert s.volume > 0, "non-positive volume (inside-out solid)"
        for sh in s.shells():
            assert BRep_Tool.IsClosed_s(sh.wrapped), "open shell"
    step = ROOT / "step" / f"{name}.step"
    export_step(shape, str(step))
    back = import_step(str(step))
    dv = abs(back.volume - shape.volume) / shape.volume
    assert dv < 1e-5, f"STEP round trip changed volume by {dv:.2e}"
    assert BRepCheck_Analyzer(back.wrapped).IsValid(), "round-tripped STEP invalid"
    V, T = tessellate(back)
    p = V[T]; mv = float(np.einsum("ij,ij->i", p[:, 0], np.cross(p[:, 1], p[:, 2])).sum() / 6)
    assert abs(mv - shape.volume) / shape.volume < 0.03, f"mesh volume {mv:.4g} vs BRep {shape.volume:.4g}: bad orientation/tessellation"
    bb = shape.bounding_box()
    meta = dict(name=name, category=category, notes=notes, solids=len(solids), faces=len(back.faces()), edges=len(back.edges()),
                surface_types=dict(Counter(str(f.geom_type).split(".")[-1] for f in back.faces())),
                bbox=[round(v, 5) for v in (*bb.min, *bb.max)], diagonal=bb.diagonal,
                volume=shape.volume, area=shape.area, step_bytes=step.stat().st_size, tris=len(T))
    preview(V, T, ROOT / "preview" / f"{name}.png")
    (ROOT / "meta" / f"{name}.json").write_text(json.dumps(meta, indent=1))
    print(json.dumps(meta)); print(f"OK {name} in {time.time() - t0:.1f}s")
