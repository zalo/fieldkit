"""Triangle meshes made from fields."""
import warnings
from pathlib import Path
import numpy as np
from . import native as N

N.L.fk_step.restype = N.P


class Mesh:
    def __init__(s, verts, tris, h=None): s.verts, s.tris, s.h = verts, tris, h
    def measure(s): v, a, c, i, b = N.mass(s.verts, s.tris); return {"volume": v, "area": a, "centroid": c, "inertia": i, "box": b, "size": b[1] - b[0], "triangles": len(s.tris), "h": s.h}
    @property
    def volume(s): return s.measure()["volume"]
    @property
    def area(s): return s.measure()["area"]
    def closed(s):
        """True when every edge is shared by exactly two triangles in opposite directions."""
        t = s.tris.astype(np.int64); e = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]); n = len(s.verts); a, b = np.sort(e[:, 0] * n + e[:, 1]), np.sort(e[:, 1] * n + e[:, 0]); return bool((a == b).all() and (np.diff(a) > 0).all())
    def pieces(s):
        """How many separate solids there are, without specks smaller than one cell. More than expected means loose scraps, or walls thinner than the cells of the mesh."""
        return N.pieces(s.verts, s.tris, (s.h or 0) ** 3)
    def crumbs(s):
        """How many specks smaller than one cell there are. More than a few mean that some walls are thinner than the cells, so that the mesh is torn."""
        return N.counts(s.verts, s.tris, (s.h or 0) ** 3)[1]
    def _volume(s): f = s.verts[s.tris].astype(float) - s.verts[:1]; return float(np.einsum("ij,ij->", f[:, 0], np.cross(f[:, 1], f[:, 2])) / 6) or 1e-30
    def _state(s): return N.counts(s.verts, s.tris, (s.h or 0) ** 3)
    def shells(s):
        """The separate solids, largest first: rows of volume, centre, low and high corner; and the number of the solid of each vertex, -1 for the walls of hollows"""
        return N.shells(s.verts, s.tris, (s.h or 0) ** 3)
    def report(s):
        """What the mesh is worth for other programs: closed and manifold, pinched points, triangles that cross each other (with places), triangles without area, needles, separate pieces"""
        from .tets import surface_report; return surface_report(s)
    def simplify(s, tolerance):
        """The same surface with far fewer triangles where it is flat. tolerance: how far it may move, in mm. A closed mesh stays closed, and sharp edges stay sharp."""
        return Mesh(*N.simplify(s.verts, s.tris, tolerance), s.h)
    def step(s, name="part", flat=2e-3):
        """The mesh as the text of a STEP file: a true solid with flat faces. Triangles that lie in one plane to within `flat` mm become one face with straight edges; curved surfaces stay facets. Simplify the mesh first."""
        import time
        n = N.U64(); v, t = np.ascontiguousarray(s.verts, "f4"), np.ascontiguousarray(s.tris, "u4"); r = N.take(N.check(N.L.fk_step(N.ptr(v), N.U64(len(v)), N.ptr(t), N.U64(len(t)), N.D(flat), name.encode(), time.strftime("%Y-%m-%dT%H:%M:%S").encode(), N.C.byref(n)))); s.faces = n.value; return r
    def save(s, path, name=None):
        """Binary STL, or STEP when the name ends with .step or .stp"""
        if str(path).lower().endswith((".step", ".stp")):
            with open(path, "wb") as o: o.write(s.step(name or Path(path).stem))
            if s.faces > 50000: warnings.warn(f"the STEP file has {s.faces:,} faces, which many CAD programs cannot handle; use a larger tolerance (simplify=), or export the lattice as 3MF", stacklevel=3)
            return path
        r = np.zeros(1 << 16, np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]))
        with open(path, "wb") as o:   # in parts: the file is several times as large as the mesh
            o.write(b"fieldkit".ljust(80) + np.uint32(len(s.tris)).tobytes())
            for i in range(0, len(s.tris), len(r)): f = s.verts[s.tris[i:i + len(r)]]; n = np.cross(f[:, 1] - f[:, 0], f[:, 2] - f[:, 0]); q = r[:len(f)]; q["n"], q["v"] = n / np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-30), f; o.write(q.tobytes())
        return path
    def __repr__(s): return f"<Mesh {len(s.tris):,} triangles, h={s.h:g}>"
