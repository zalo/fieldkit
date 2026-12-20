"""Volume meshes for other finite element programs, straight from the field of a body.

    m = fk.fea_mesh(part, h=1.5)              # tetrahedra; quadratic=True for ten nodes each
    print(m)                                  # size, angles, thin walls: what the mesh is worth
    m.name("bolts", (part, [3, 4]))           # a named piece of the surface; CAD faces and sides have names already
    m.save("part.inp")                        # also .msh .vol .bdf .vtu, and .stl .3mf for the surface alone
    fk.study(part).fix(...).load(...).export("case.inp")      # with supports, loads and material

No meshing program is involved. Units: mm, N, MPa, t (so density is in t/mm3)."""
import ctypes as C, math, os, re, warnings, weakref
from pathlib import Path
import numpy as np
from . import native as N
from .body import Body, body
from .mesh import Mesh
from .graph import lift as _lift
from .study import Skin, material as _material

L, P, U64, D = N.L, N.P, N.U64, N.D
def _core(name):
    f = getattr(L, name, None)
    if f is None: raise ImportError("libfieldkit.so is older than fieldkit/tets.py; run python native/make.py")
    f.restype = P; return f


SIDES = {"-x": "X_MIN", "+x": "X_MAX", "-y": "Y_MIN", "+y": "Y_MAX", "-z": "Z_MIN", "+z": "Z_MAX"}
EDGES = np.array([[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]])                  # where the midside nodes 5 to 10 lie
OPPOSITE = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])                   # corners of the face across from each corner, seen from outside against the clock
_MID = np.array([[1, 5, 4], [3, 5, 2], [0, 4, 3], [2, 1, 0]])                       # midside nodes of these faces: between first and second, second and third, third and first
_ABAQUS = np.array([3, 4, 2, 1])                                                    # face numbers S1 to S4 of the same faces in CalculiX and Abaqus: 123, 142, 243, 341 -> across from corner 4, 3, 1, 2
# six points of a triangle that integrate polynomials up to the fourth degree exactly (Dunavant 1985)
_a, _b = .445948490915965, .091576213509771; _W = np.repeat([.223381589678011, .109951743655322], 3); _Q = np.array([[_a, _a, 1 - 2 * _a], [_a, 1 - 2 * _a, _a], [1 - 2 * _a, _a, _a], [_b, _b, 1 - 2 * _b], [_b, 1 - 2 * _b, _b], [1 - 2 * _b, _b, _b]])


def free_memory():
    """Bytes that are free for new data, also under the limit of a container or systemd scope; None where the system does not tell"""
    try: free = next(int(l.split()[1]) * 1024 for l in open("/proc/meminfo") if l.startswith("MemAvailable"))
    except (OSError, StopIteration): return None
    try:
        g = Path("/sys/fs/cgroup") / next(l for l in open("/proc/self/cgroup") if l.startswith("0::"))[3:].strip().lstrip("/")
        while g != g.parent and (g / "memory.max").exists():
            top = (g / "memory.max").read_text().strip()
            if top != "max": cache = next(int(l.split()[1]) for l in open(g / "memory.stat") if l.startswith("inactive_file ")); free = min(free, max(int(top) - int((g / "memory.current").read_text()) + cache, 0))
            g = g.parent
    except (OSError, StopIteration, ValueError): pass
    return free


def crossings(verts, tris):
    """Pairs of triangles that touch or cross each other although they are not neighbours there, and the number of triangles without area. The test is exact."""
    v, t = np.ascontiguousarray(verts, float), np.ascontiguousarray(tris, "u4"); n, f = U64(), U64(); h = P(_core("fk_cross_new")(N.ptr(v), N.ptr(t), U64(len(t)), C.byref(n), C.byref(f)))
    r = np.frombuffer(C.string_at(_core("fk_cross_pairs")(h), 8 * n.value), "u4").reshape(-1, 2) if n.value else np.zeros((0, 2), "u4"); L.fk_cross_free(h); return r, f.value


def surface_report(m):
    """What a triangle mesh is worth for other programs: see Mesh.report"""
    v, t = np.asarray(m.verts, float), np.asarray(m.tris).astype("i8"); n = len(v); e = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]); k, r = e[:, 0] * n + e[:, 1], e[:, 1] * n + e[:, 0]; s = np.sort(k); twice = int((np.diff(s) == 0).sum()); open_ = int((~np.isin(k, r)).sum())
    # triangles around a point have to form one ring: corners that share an edge at the point belong together
    pinched = 0
    if not twice and not open_:
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        c = 3 * len(t); o = np.argsort(k); at = o[np.searchsorted(k[o], r)]; f, i = at % len(t), at // len(t); q, lab = connected_components(coo_matrix((np.ones(c, "u1"), (np.arange(c), f + len(t) * ((i + 1) % 3))), (c, c)), directed=False); pinched = int(q - len(np.unique(t)))
    p = v[t]; l = np.linalg.norm(p - np.roll(p, 1, 1), axis=2); a = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1) / 2; quality = 4 * math.sqrt(3) * a / np.maximum((l * l).sum(1), 1e-300); x, flat = crossings(v, t)
    return {"triangles": len(t), "points": len(np.unique(t)), "closed": not twice and not open_, "manifold": not twice and not open_ and not pinched, "open_edges": open_, "edges_used_twice": twice, "pinched_points": pinched, "crossings": len(x), "crossings_at": np.unique(p[x[:, 0]].mean(1).round(3), axis=0)[:20].tolist() if len(x) else [], "without_area": flat, "needles": float((quality < .1).mean()), "quality": float(np.median(quality)), "pieces": m.pieces()}


class Rows:
    """Appends tables of numbers to a text file in blocks: columns of (text before, array or first number, what to add, width, kind)"""
    def __init__(s, path): s.path = Path(path); s.path.write_bytes(b"")
    def text(s, t):
        with open(s.path, "ab") as o: o.write(t.encode())
        return s
    def table(s, n, columns, after="\n"):
        b, k, d, st, ad, w, keep = [], [], [], [], [], [], []
        for before, a, *more in columns:
            add, width, nas = (list(more) + [0, 0, False][len(more):]); b.append(before.encode()); w.append(width)
            if isinstance(a, (int, np.integer)): k.append(1); d.append(None); st.append(0); ad.append(int(a)); continue
            f = a.dtype == np.float64; k.append((3 if nas else 2) if f else 0); keep.append(a); d.append(a.ctypes.data); st.append(a.strides[0] // a.itemsize); ad.append(int(add))
            if not f and a.dtype != np.uint32: raise TypeError("columns are uint32 or float64")
        m = len(b); N.check(L.fk_rows(os.fsencode(s.path), U64(n), m, (C.c_char_p * m)(*b), (C.c_int * m)(*k), (P * m)(*d), (C.c_int * m)(*st), (U64 * m)(*ad), (C.c_int * m)(*w), after.encode())); return s
    def ids(s, a, before="", after=",\n", width=0): return s.table(len(a), [(before, np.ascontiguousarray(a, "u4"), 1, width)], after) if len(a) else s


def _label(n):
    """A name that CalculiX, Abaqus and Nastran comments accept"""
    n = SIDES.get(n, n); r = re.sub(r"\W+", "_", str(n)).strip("_").upper()[:60]; return r if r[:1].isalpha() else "S_" + r


class _Facets(Skin):
    """The triangles of the volume mesh as pieces of surface to choose from; six points on each where loads are summed"""
    def __init__(s, m, engine=None):
        p = m.points[m.tris]; n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]); s.a = np.linalg.norm(n, axis=1) / 2; s.n = n / np.maximum(2 * s.a, 1e-300)[:, None]; s.h = m.h; v = m.points[np.unique(m.tris)]; s.lo, s.hi = v.min(0), v.max(0); s.p = p.mean(1); T = m.body.tape(engine); e = max(1e-2 * m.h, 2e-6 * float(np.abs(v).max()))
        for c in range(0, len(s.p), 1 << 17):   # onto the surface, where curved faces bulge out from the triangle
            w = s.p[c:c + (1 << 17)]
            for _ in range(2): q = np.concatenate([w] + [w + o * e for o in np.eye(3)] + [w - o * e for o in np.eye(3)]); d = T(q)[:, 0].astype(float).reshape(7, -1); g = ((d[1:4] - d[4:7]) / (2 * e)).T; l = np.linalg.norm(g, axis=1); ok = (l > .2) & (np.abs(d[0]) < .3 * m.h * l); w[ok] -= (g * (d[0] / np.maximum(l * l, 1e-9))[:, None])[ok]


class SolidMesh:
    """Tetrahedra that fill a body. points (n, 3), tets (n, 4) and tris (n, 3), the surface seen from outside; mids and edges with quadratic=True: more points, and six per element.
    The arrays belong to the C++ core and are not copied."""
    def __init__(s, b, h, handle, quadratic, engine=None):
        s.body, s.h, s.quadratic, s._engine, s._h = b, h, quadratic, engine, P(handle); s._end = weakref.finalize(s, L.fk_tets_free, P(handle)); s.points, s.tets, s.tris, s.behind, s.kind = s._view(0, "f8", 3), s._view(1, "u4", 4), s._view(2, "u4", 3), s._view(3, "u4", 0), s._view(4, "u1", 0); s.mids, s.edges = (s._view(5, "f8", 3), s._view(6, "u4", 6)) if quadratic else (np.zeros((0, 3)), None); o = np.zeros(22); L.fk_tets_info(s._h, N.ptr(o)); s._o = o; s._names, s._k = {}, None
    def _view(s, what, t, w):
        n = U64(); p = _core("fk_tets_view")(s._h, what, C.byref(n)); a = np.dtype(t); k = n.value * max(w, 1)
        if not k: return np.zeros((0, w) if w else 0, t)
        c = (C.c_char * (k * a.itemsize)).from_address(p); c._owner = s; r = np.frombuffer(c, a); r.flags.writeable = False; return r.reshape(-1, w) if w else r
    # --- what it is worth
    @property
    def volume(s): return float(s._o[4])
    @property
    def nodes(s): return len(s.points) + len(s.mids)
    def report(s):
        """Plain numbers. valid: all elements have positive volume and the surface is closed, without pinched points and without triangles that cross. angles: between the faces of the elements, in degrees."""
        o = s._o.tolist(); thin = o[6] / o[5] if o[5] else 0.; r = {"elements": len(s.tets), "nodes": s.nodes, "triangles": len(s.tris), "h": s.h, "volume": o[4], "valid": not o[12] and not o[13] and not o[14], "inverted": int(o[12]), "pinched_points": int(o[13]), "crossings": int(o[14]), "angles": {"smallest": o[0], "largest": o[1], "smallest_in_99.9%": round(o[3], 1), "smallest_in_99%": round(o[2], 1)}, "points_off_surface": int(o[15]), "edges_cut_off": int(o[16]), "simplified_steps": int(o[20]), "one_element_thick": float(thin)}
        if thin: r.update(thinnest=float(o[7]), thinnest_at=[round(float(v), 4) for v in o[9:12]], h_for_two=float(np.floor(o[8] / 1.52 * 1000) / 1000))
        if s.quadratic: r["edges_kept_straighter"] = float(o[18] / max(o[17], 1))
        return r
    def notes(s):
        r, n = s.report(), []
        if not r["valid"]: n.append(f"not valid: {r['inverted']} elements inside out, {r['pinched_points']} pinched points, {r['crossings']} crossings")
        if r["one_element_thick"] > .02: n.append(f"{r['one_element_thick']:.0%} of the surface has only one element behind it, the thinnest wall is {r['thinnest']:.3g} mm at ({', '.join(f'{v:.4g}' for v in r['thinnest_at'])}). Bending is then too stiff: use h = {r['h_for_two']:.3g}" + ("" if s.quadratic else ", or quadratic=True"))
        if r["points_off_surface"] > .01 * (s.kind > 0).sum(): n.append(f"{r['points_off_surface']:,} points could not be moved onto the surface, because the shape is finer than the elements there; use a smaller h")
        return n
    def __repr__(s): r = s.report(); a = r["angles"]; return f"<{len(s.tets):,} tetrahedra with {10 if s.quadratic else 4} nodes, {s.nodes:,} nodes, h = {s.h:.3g} mm; angles {a['smallest']:.0f} to {a['largest']:.0f} degrees, 99 % above {a['smallest_in_99%']:.0f}; volume {s.volume:.5g} mm3" + ("; valid, closed, no crossings" if r["valid"] else "") + ">" + "".join(f"\n  note: {n}" for n in s.notes())
    def surface(s):
        """The boundary of the elements as a triangle mesh for STL or 3MF: closed, manifold and without crossings"""
        u, t = np.unique(s.tris, return_inverse=True); return Mesh(s.points[u].astype("f4"), t.reshape(-1, 3).astype("u4"), s.h)
    # --- named pieces of the surface
    @property
    def _skin(s):
        if s._k is None: s._k = _Facets(s, s._engine)
        return s._k
    def pick(s, where):
        """Numbers of the surface triangles in a place: a CAD face, (part, face number), a side such as "-z", a body around them, or a function of points (see Study.fix)"""
        r = np.where(s._skin.pick(where))[0].astype("u4")
        if not len(r): raise ValueError("no surface of the mesh lies there")
        return r
    def name(s, name, where):
        """Gives a piece of the surface a name for the exported file"""
        s._names[_label(name)] = s.pick(where); return s
    @property
    def sets(s):
        """{name: numbers of triangles}: your own names, FACE_0, FACE_1 ... for the faces of the CAD part, X_MIN ... Z_MAX for the sides"""
        if not hasattr(s, "_auto"):
            from .cad import sources
            s._auto = {}; k = s._skin; src = next((q for q in sources(s.body) if getattr(q, "faces", None)), None)
            if src is not None:
                tol = k._tol(src); best, face = np.full(len(k.p), tol), np.full(len(k.p), -1, "i4"); v = np.asarray(src.verts, float)
                for i, (_, b, e) in enumerate(src.faces):
                    t = src.tris[b:e]; q = v[t].reshape(-1, 3); near = np.where(((k.p > q.min(0) - tol) & (k.p < q.max(0) + tol)).all(1))[0]
                    if len(near): d = np.abs(N.Source.mesh(src.verts, t, signed=False)(k.p[near])); w = d < best[near]; best[near[w]] = d[w]; face[near[w]] = i
                s._auto = {f"FACE_{i}": np.where(face == i)[0].astype("u4") for i in range(len(src.faces)) if (face == i).any()}
            for q, n in SIDES.items():
                m = np.where(k.pick(q))[0].astype("u4")
                if len(m): s._auto[n] = m
        return {**s._names, **{k: v for k, v in s._auto.items() if k not in s._names}}
    def parts(s):
        """Every triangle in exactly one set, for formats that need it: your names come first, then CAD faces, then sides, the rest is REST. Returns the names and a number for each triangle."""
        names, of = [], np.full(len(s.tris), 0xffffffff, "u4")
        for n, t in s.sets.items():
            t = t[of[t] == 0xffffffff]
            if len(t): of[t] = len(names); names.append(n)
        if (of == 0xffffffff).any(): of[of == 0xffffffff] = len(names); names.append("REST")
        return names, of
    def sheet(s, tris=None):
        """Nodes of surface triangles: (n, 3), or (n, 6) with midside nodes between corners 1-2, 2-3 and 3-1"""
        i = slice(None) if tris is None else tris; t = s.tris[i]
        if not s.quadratic: return t
        w = s.behind[i]; e, c = w >> 2, w & 3; q = s.tets[e[:, None], OPPOSITE[c]]; m = s.edges[e[:, None], _MID[c]] + np.uint32(len(s.points)); k = (q == t[:, :1]).argmax(1)[:, None]; return np.c_[t, np.take_along_axis(m, (k + np.arange(3)) % 3, 1)].astype("u4")
    def on(s, tris): """Numbers of the nodes of some surface triangles"""; return np.unique(s.sheet(tris)).astype("u4")
    # --- files
    def save(s, path, material=None, name=None):
        """Writes the mesh; the ending of the name decides:
        .inp  CalculiX and Abaqus: element set SOLID, node sets and surfaces with the names of `sets`, material
        .msh  Gmsh 2.2; .vol  Netgen and NGSolve; .vtu  ParaView; .bdf .nas .dat  Nastran: supports SPC1 and unit pressures PLOAD4 for every set
        .stl .3mf  the surface alone
        material: a name or fk.Material for .inp and .bdf"""
        e = Path(path).suffix.lower(); m = None if material is None else _material(material); f = {".inp": s._inp, ".msh": s._msh, ".vol": s._vol, ".vtu": s._vtu, ".bdf": s._bdf, ".nas": s._bdf, ".dat": s._bdf}.get(e)
        if f: f(path, m); return path
        if e == ".stl": return s.surface().save(path, name)
        if e == ".3mf": return _threemf(s.surface(), path, name or s.body.name or "part")
        raise ValueError(f"{e or path!r} is not a known kind of file; use .inp .msh .vol .bdf .vtu, or .stl and .3mf for the surface")
    def _nodes(s, o, columns, first=True):
        """One row per node: its number (unless first is False) and x, y, z with the text before each"""
        for a, n in ((s.points, 1), (s.mids, 1 + len(s.points))):
            if len(a): o.table(len(a), ([("", n)] if first else []) + [(c, a[:, i]) for i, c in enumerate(columns)])
    def _columns(s, order=range(10), pick=slice(None)):
        """The nodes of the elements as columns in the order of another program (0 to 3 corners, 4 to 9 midside nodes)"""
        return [(s.tets[pick, i], 1) if i < 4 else (s.edges[pick, i - 4], 1 + len(s.points)) for i in order if i < 4 or s.quadratic]
    def _mesh_inp(s, o, m, groups=None):
        o.text(f"** made by fieldkit; units mm, N, MPa, t; {len(s.tets)} elements, h = {s.h:g} mm\n*NODE, NSET=NALL\n"); s._nodes(o, (", ", ", ", ", ")); kind = "C3D10" if s.quadratic else "C3D4"
        if groups is None: o.text(f"*ELEMENT, TYPE={kind}, ELSET=SOLID\n").table(len(s.tets), [("", 1)] + [(", ", a, d) for a, d in s._columns()])
        else:
            for n, g in groups:
                o.text(f"*ELEMENT, TYPE={kind}, ELSET={n}\n")
                for c in range(0, len(g), 1 << 20): q = g[c:c + (1 << 20)].astype("u4"); o.table(len(q), [("", q, 1)] + [(", ", np.ascontiguousarray(a), d) for a, d in s._columns(pick=q)])
            o.text("*ELSET, ELSET=SOLID\n" + "".join(f"{n},\n" for n, _ in groups))
        for n, t in s.sets.items():
            o.text(f"*NSET, NSET={n}\n").ids(s.on(t)); w = s.behind[t]; f = _ABAQUS[w & 3]; used = []
            for k in range(1, 5):
                if (f == k).any(): o.text(f"*ELSET, ELSET={n}_S{k}\n").ids(w[f == k] >> 2); used.append(k)
            o.text(f"*SURFACE, NAME={n}_F, TYPE=ELEMENT\n" + "".join(f"{n}_S{k}, S{k}\n" for k in used))
    def _inp(s, path, m): o = Rows(path); s._mesh_inp(o, m); m and o.text(_inp_material(m, "MATERIAL_1") + "*SOLID SECTION, ELSET=SOLID, MATERIAL=MATERIAL_1\n")
    def _msh(s, path, m):
        names, of = s.parts(); o = Rows(path).text("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n" + f"{len(names) + 1}\n" + "".join(f'2 {i + 1} "{n}"\n' for i, n in enumerate(names)) + f'3 {len(names) + 1} "SOLID"\n$EndPhysicalNames\n$Nodes\n{s.nodes}\n'); s._nodes(o, (" ", " ", " ")); o.text(f"$EndNodes\n$Elements\n{len(s.tris) + len(s.tets)}\n"); q = np.ascontiguousarray(s.sheet()); k = q.shape[1]
        o.table(len(q), [("", 1), (f" {9 if k == 6 else 2} 2 ", of, 1), (" ", of, 1)] + [(" ", q[:, i], 1) for i in range(k)]); v = len(names) + 1; o.table(len(s.tets), [("", len(q) + 1)] + [((f" {11 if s.quadratic else 4} 2 {v} {v} " if i == 0 else " "), a, d) for i, (a, d) in enumerate(s._columns([0, 1, 2, 3, 4, 5, 6, 7, 9, 8]))]); o.text("$EndElements\n")
    def _vol(s, path, m):   # Netgen counts the corners the other way round and orders midside nodes 12 13 14 23 24 34; for triangles the node across from each corner
        names, of = s.parts(); q = np.ascontiguousarray(s.sheet()); k = q.shape[1]; o = Rows(path).text(f"mesh3d\ndimension\n3\ngeomtype\n0\n\n# surfnr    bcnr   domin  domout      np      p1      p2      p3\nsurfaceelements\n{len(q)}\n"); o.table(len(q), [("", of, 1), (" ", of, 1), (f" 1 0 {k} ", q[:, 0], 1)] + [(" ", q[:, i], 1) for i in ((1, 2, 4, 5, 3) if k == 6 else (1, 2))])
        o.text(f"\n#  matnr      np      p1      p2      p3      p4\nvolumeelements\n{len(s.tets)}\n"); o.table(len(s.tets), [((f"1 {10 if s.quadratic else 4} " if i == 0 else " "), a, d) for i, (a, d) in enumerate(s._columns([1, 0, 2, 3, 4, 5, 8, 6, 7, 9]))]); o.text(f"\n# surfid  0   p1   p2   trignum1    trignum2   domin/surfnr1    domout/surfnr2   ednr1   dist1   ednr2   dist2\nedgesegmentsgi2\n0\n\n#          X             Y             Z\npoints\n{s.nodes}\n")
        s._nodes(o, ("", " ", " "), False)
        o.text("\nmaterials\n1\n1 solid\n\nbcnames\n" + f"{len(names)}\n" + "".join(f"{i + 1}\t{n}\n" for i, n in enumerate(names)) + "\nendmesh\n")
    def _bdf(s, path, m):
        o = Rows(path).text(f"$ made by fieldkit; units mm, N, MPa, t\n$ nodes of a set: SPC1 with its number; unit pressure (1 MPa) on a set: PLOAD4 with 1000 + its number\nCEND\nBEGIN BULK\n")
        for a, first in ((s.points, 1), (s.mids, 1 + len(s.points))):
            if len(a): o.table(len(a), [("GRID*   ", first, 0, 16), (" " * 16, a[:, 0], 0, 16, True), ("", a[:, 1], 0, 16, True), ("*\n*       ", a[:, 2], 0, 16, True)])
        c = s._columns(); o.table(len(s.tets), [("CTETRA  ", 1, 0, 8), ("       1", c[0][0], 1, 8)] + [("+\n+       " if i == 6 else "", a, d, 8) for i, (a, d) in enumerate(c) if i])
        for i, (n, t) in enumerate(s.sets.items(), 1):
            o.text(f"$ {i} = {n}\n").ids(s.on(t), f"SPC1    {i:8d}     123", "\n", 8); w = s.behind[t]; corner = s.tets[w >> 2, w & 3]; first = s.tris[t][:, 0]; o.table(len(t), [(f"PLOAD4  {1000 + i:8d}", np.ascontiguousarray(w >> 2), 1, 8), ("      1." + " " * 24, np.ascontiguousarray(first), 1, 8), ("", np.ascontiguousarray(corner), 1, 8)])
        if m: m.matrix is None or warnings.warn("the .bdf file holds the average stiffness E of this material, not its directions"); o.text(f"$ {m.name}\nMAT1*   {1:16d}{_n16(m.E)}{'':16}{_n16(m.nu)}*\n*       {_n16(m.density * 1e-9)}{_n16(m.expansion)}\n")
        o.text(f"PSOLID  {1:8d}{1:8d}\nENDDATA\n")
    def _vtu(s, path, m):
        n, t, k = s.nodes, len(s.tets), len(s.tris); w, q = (10, 6) if s.quadratic else (4, 3); names, of = s.parts(); size = [24 * n, 4 * (w * t + q * k), 8 * (t + k), t + k, 4 * (t + k)]; at = np.cumsum([0] + [z + 8 for z in size]); a = lambda kind, name, i, more="": f'<DataArray type="{kind}" Name="{name}"{more} format="appended" offset="{at[i]}"/>'; xyz = ' NumberOfComponents="3"'
        head = f'<?xml version="1.0"?>\n<!-- set: ' + ", ".join(f"{i} {x}" for i, x in enumerate(names)) + f', -1 inside -->\n<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" header_type="UInt64">\n<UnstructuredGrid><Piece NumberOfPoints="{n}" NumberOfCells="{t + k}">\n<Points>{a("Float64", "Points", 0, xyz)}</Points>\n<Cells>{a("Int32", "connectivity", 1)}{a("Int64", "offsets", 2)}{a("UInt8", "types", 3)}</Cells>\n<CellData>{a("Int32", "set", 4)}</CellData>\n</Piece></UnstructuredGrid>\n<AppendedData encoding="raw">\n_'
        with open(path, "wb") as o:
            o.write(head.encode()); put = lambda i: o.write(np.uint64(size[i]).tobytes()); C1 = 1 << 20
            put(0); [o.write(v[i:i + C1].data) for v in (s.points, s.mids) for i in range(0, len(v), C1)]; put(1)
            if s.quadratic: [o.write(np.c_[s.tets[i:i + C1], s.edges[i:i + C1] + np.uint32(len(s.points))].astype("u4").data) for i in range(0, t, C1)]
            else: [o.write(s.tets[i:i + C1].data) for i in range(0, t, C1)]
            [o.write(np.ascontiguousarray(s.sheet(slice(i, i + C1))).astype("u4").data) for i in range(0, k, C1)]; put(2); [o.write((np.arange(i, min(i + C1, t), dtype="i8") * w + w).data) for i in range(0, t, C1)]; o.write((w * t + q * np.arange(1, k + 1, dtype="i8")).data)
            put(3); o.write(bytes([24 if s.quadratic else 10]) * t + bytes([22 if s.quadratic else 5]) * k); put(4); [o.write(np.full(min(C1, t - i), -1, "i4").data) for i in range(0, t, C1)]; o.write(of.astype("i4").data); o.write(b"\n</AppendedData>\n</VTKFile>\n")


def _n16(v): t = f"{v:.9G}"; t = t if "." in t else t.replace("E", ".E") if "E" in t else t + "."; return f"{t:>16}"


def _inp_material(m, name, times=1.):
    """Elastic constants, density in t/mm3 and expansion"""
    r = f"** {m.name}\n*MATERIAL, NAME={name}\n"
    if m.matrix is None: r += f"*ELASTIC\n{m.E * times:.9g}, {m.nu:.9g}\n"
    else:
        A = m.stiffness[np.ix_([0, 1, 2, 5, 4, 3], [0, 1, 2, 5, 4, 3])] * times; v = [A[i, j] for j in range(6) for i in range(j + 1)]; r += "*ELASTIC, TYPE=ANISO\n" + "".join(", ".join(f"{x:.9g}" for x in v[i:i + 8]) + "\n" for i in range(0, 21, 8))
    return r + f"*DENSITY\n{m.density * 1e-9:.9g}\n" + (f"*EXPANSION, ZERO=0.\n{m.expansion:.9g}\n" if m.expansion else "")


def _threemf(m, path, name):
    """A plain 3MF file with one triangle mesh"""
    import tempfile, zipfile
    from xml.sax.saxutils import quoteattr
    with tempfile.TemporaryDirectory() as d:
        v = m.verts.astype("f8"); o = Rows(Path(d) / "m").text(f'<?xml version="1.0" encoding="UTF-8"?>\n<model unit="millimeter" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02"><resources><object id="1" type="model" name={quoteattr(name)}><mesh><vertices>\n').table(len(v), [('<vertex x="', v[:, 0]), ('" y="', v[:, 1]), ('" z="', v[:, 2])], '"/>\n').text("</vertices><triangles>\n").table(len(m.tris), [('<triangle v1="', m.tris[:, 0]), ('" v2="', m.tris[:, 1]), ('" v3="', m.tris[:, 2])], '"/>\n').text('</triangles></mesh></object></resources><build><item objectid="1"/></build></model>\n')
        with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED, compresslevel=3) as z:
            z.writestr("[Content_Types].xml", '<?xml version="1.0" encoding="UTF-8"?>\n<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/></Types>')
            z.writestr("_rels/.rels", '<?xml version="1.0" encoding="UTF-8"?>\n<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Target="/3D/3dmodel.model" Id="rel0" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/></Relationships>'); z.write(o.path, "3D/3dmodel.model")
    return path


def _size(b, engine):
    """Element size: about two through a typical wall, at most some two million elements"""
    m = b.mesh(engine=engine).measure(); v = max(m["volume"], 1e-12); return float(np.clip(2 * v / m["area"] / 1.6, (v * 6e-6) ** (1 / 3), (v / 1500) ** (1 / 3)))


def fea_mesh(part, h=None, quadratic=False, sharp=True, coarse=True, engine=None, memory=None):
    """Fills a body with tetrahedra for a finite element program.

    h          edge length in mm at the surface (default: about two elements through a typical wall)
    quadratic  ten nodes per element, with curved sides on curved surfaces. Far more accurate in bending: use it unless the program cannot
    sharp      move points onto sharp edges and corners
    coarse     larger elements deep inside
    memory     bytes that may be used (default: 80 % of what is free). A mesh that would need more is refused with the size that would fit"""
    b = body(part); h = float(h or _size(b, engine)); f = free_memory(); most = float(memory or (.8 * f if f else 0)); box = np.asarray(b.box(engine, h), "f4").ravel()
    if not h > 0 or not math.isfinite(h): raise ValueError("h has to be a positive length")
    r = SolidMesh(b, h, N.check(_core("fk_tets_new")(b.tape(engine).h, N.ptr(box), D(h), int(sharp), int(coarse), int(quadratic), U64(0), D(most))), quadratic, engine)
    for n in r.notes(): warnings.warn(n, stacklevel=2)
    return r


def _shape(q, k):
    """Weights of the nodes of a triangle at barycentric points q, and their derivatives along the first two coordinates"""
    a, b, c = q.T; o, z = np.ones(len(q)), np.zeros(len(q))
    if k == 3: return np.c_[a, b, c], np.c_[o, z, -o], np.c_[z, o, -o]
    return np.c_[a * (2 * a - 1), b * (2 * b - 1), c * (2 * c - 1), 4 * a * b, 4 * b * c, 4 * c * a], np.c_[4 * a - 1, z, 1 - 4 * c, 4 * b, -4 * b, 4 * (c - a)], np.c_[z, 4 * b - 1, 1 - 4 * c, 4 * a, 4 * (c - b), -4 * a]


class _Patch:
    """Surface triangles with six points on each. Forces at these points go to the nodes by the weights of the element, so that both their sum and their moment stay exactly the same."""
    def __init__(s, m, tris):
        s.tris, s.t = tris, m.sheet(tris).astype("i8"); x = np.where((s.t < len(m.points))[..., None], m.points[np.minimum(s.t, len(m.points) - 1)], m.mids[np.maximum(s.t - len(m.points), 0)] if m.quadratic else 0); s.N, a, b = _shape(_Q, s.t.shape[1]); s.p = np.einsum("qk,tkd->tqd", s.N, x).reshape(-1, 3); n = np.cross(np.einsum("qk,tkd->tqd", a, x), np.einsum("qk,tkd->tqd", b, x)); l = np.linalg.norm(n, axis=2); s.n = (n / l[..., None]).reshape(-1, 3); s.a = (l * _W / 2).ravel()
    def nodes(s, f):
        """(numbers, values) of the nodes for values f (points, c) at the points"""
        v = np.einsum("tqc,qk->tkc", f.reshape(len(s.t), 6, -1), s.N).reshape(-1, f.shape[-1]); u, i = np.unique(s.t, return_inverse=True); o = np.stack([np.bincount(i.ravel(), v[:, c], len(u)) for c in range(v.shape[1])], 1); return u, o


def _held(m, q, where):
    """Which nodes of the mesh to hold: those of the patch that lie on the region themselves. At an edge that the mesh cuts off, a triangle can have its third corner on the next face."""
    c, i = np.unique(q.t[:, :3], return_inverse=True); f = m._skin; k = object.__new__(_Facets); w = q.a.reshape(len(q.t), 6).sum(1); n = np.repeat(q.n.reshape(len(q.t), 6, 3).mean(1) * w[:, None], 3, 0); k.p, k.h, k.lo, k.hi = m.points[c], f.h, f.lo, f.hi; k.a = np.bincount(i.ravel(), np.repeat(w, 3), len(c)) / 3; k.n = np.stack([np.bincount(i.ravel(), n[:, d], len(c)) for d in range(3)], 1); k.n /= np.maximum(np.linalg.norm(k.n, axis=1, keepdims=True), 1e-300)
    on = np.zeros(m.nodes, bool); ok = k.pick(where); on[c[ok] if ok.any() else c] = True
    if q.t.shape[1] == 6: t = q.t; on[t[:, 3:]] = on[t[:, :3]] & on[t[:, [1, 2, 0]]]
    return on


def _sliding(patch, u, on):
    """Directions in which each node of a region cannot move when it may only slide: one on smooth ground, two at an edge, three at a corner. Rows of (index into u, direction)"""
    k = patch.t.shape[1]; whole = on[patch.t[:, :3]].all(1); whole |= not whole.any(); t = patch.t[whole]; i = np.searchsorted(u, t.ravel()); n = np.repeat(patch.n.reshape(-1, 6, 3)[whole].mean(1), k, 0); w = np.repeat(patch.a.reshape(-1, 6)[whole].sum(1), k); n /= np.linalg.norm(n, axis=1, keepdims=True); r = []
    for _ in range(3):
        if not len(i): break
        o = np.lexsort((w, i)); last = np.r_[i[o][1:] != i[o][:-1], True]; lead = np.zeros((len(u), 3)); lead[i[o][last]] = n[o][last]; same = (n * lead[i]).sum(1) > .9; m = np.stack([np.bincount(i[same], (n[same] * w[same, None])[:, c], len(u)) for c in range(3)], 1); j = np.where(np.linalg.norm(m, axis=1) > 0)[0]; r.append((j, m[j] / np.linalg.norm(m[j], axis=1, keepdims=True))); i, n, w = i[~same], n[~same], w[~same]
    return np.concatenate([q[0] for q in r]), np.concatenate([q[1] for q in r])


def export(st, path, h=None, quadratic=True, mesh=None):
    """See Study.export"""
    if Path(path).suffix.lower() != ".inp": raise ValueError("a load case can be written as .inp for CalculiX and Abaqus; for other programs use fk.fea_mesh(part).save(...) and define the loads there")
    if not st.supports: raise ValueError("the part is not held anywhere; call fix() first")
    if not st.loads and all(q[2] is None for q in st.supports): raise ValueError("there is no load; call load(), gravity(), spin() or heat()")
    from .study import _name
    m = mesh or fea_mesh(st.body, h, quadratic, engine=st.engine); n = m.nodes; X = np.concatenate([m.points, m.mids]); one = len(st.parts) == 1 and st.scale is None; note, tail = [], []
    # material: one set of elements for each, and with a varying stiffness 24 steps of it
    c = None if one else np.concatenate([m.points[m.tets[i:i + (1 << 20)]].mean(1) for i in range(0, len(m.tets), 1 << 20)]); groups, mats = [], []
    if not one:
        z = np.zeros(len(c), int); f = None
        if st.scale is not None: f = np.log(np.maximum(Body(_lift(st.scale), values=st.body.values)(c), 1e-6)); lo, d = f.min(), max(float(np.ptp(f)), 1e-9); z = np.minimum((f - lo) / d * 24, 23).astype(int)
        for i, (_, q) in enumerate(st.parts):
            w = st._which(c, i)
            for k in np.unique(z[w]): g = np.where(w & (z == k))[0]; name = f"MATERIAL_{len(groups) + 1}"; groups.append((f"SOLID_{len(groups) + 1}", g)); mats.append(_inp_material(q, name, 1. if f is None else float(np.exp(f[g]).mean())) + f"*SOLID SECTION, ELSET={groups[-1][0]}, MATERIAL={name}\n")
    else: mats.append(_inp_material(st.material, "MATERIAL_1") + "*SOLID SECTION, ELSET=SOLID, MATERIAL=MATERIAL_1\n")
    # supports: directions that are held at each node
    fixed, value, slides, springs, held = np.zeros((n, 3), bool), np.zeros((n, 3)), {}, [], []; mid = (X.min(0) + X.max(0)) / 2; R = float(np.ptp(X, 0).max()) / 2; J = np.zeros((6, 6)); grow = lambda x, r: np.c_[r, np.cross((x - mid) / R, r)]
    for i, (w, axes, mv, k) in enumerate(st.supports, 1):
        t = m.pick(w); q = _Patch(m, t); on = _held(m, q, w); u = np.unique(q.t); u = u if k is not None else u[on[u]]; held.append(u); mv = np.zeros(3) if mv is None else mv; note.append(f"SUPPORT_{i}: {_name(w)}, " + (f"springs of {k:g} N/mm in all" if k is not None else "sliding along the surface" if axes == "n" else f"held in {', '.join(axes)}") + (f", moved by {tuple(map(float, mv))} mm" if mv.any() else ""))
        if k is not None: u, a = q.nodes(q.a[:, None]); a = a[:, 0] * k / q.a.sum(); g = np.abs(a) > 1e-9 * k; springs.append((u[g], a[g])); rows = [(u, np.tile(e, (len(u), 1))) for e in np.eye(3)]
        elif axes == "n":
            j, d = _sliding(q, u, on); rows = [(u[j], d)]
            for a, r in zip(u[j].tolist(), d): slides.setdefault(a, []).append((r, float(r @ mv)))
        else:
            rows = [(u, np.tile(np.eye(3)["xyz".index(a)], (len(u), 1))) for a in axes]
            for a in ("xyz".index(a) for a in axes): fixed[u, a] = True; value[u, a] = mv[a]
        for a, r in rows: g = grow(X[a], r); J += g.T @ g / len(a)
    w, v = np.linalg.eigh(J)
    if w[0] < 1e-7: raise ValueError("the part is not held completely: it can still move or turn. Add a support or hold more axes")
    equations, extra = [], []   # sliding across the axes: one direction depends on the others
    for a, rows in slides.items():
        r = np.array([[*q, x] for q, x in rows]); f = fixed[a]; r[:, 3] -= r[:, :3][:, f] @ value[a][f]; r[:, :3][:, f] = 0; used = []
        for _ in range(3):
            k = np.unravel_index(np.abs(r[:, :3]).argmax(), (len(r), 3))
            if abs(r[k]) < .05: break
            r[k[0]] /= r[k]; g = np.arange(len(r)) != k[0]; r[g] -= r[g][:, k[1]:k[1] + 1] * r[k[0]]; new = r[k[0]].copy(); used = [(d, q - q[k[1]] * new) for d, q in used] + [(k[1], new)]; r[k[0]] = 0   # no direction depends on one that another equation removes
        for d, q in used:
            q[:3][np.abs(q[:3]) < 1e-6] = 0; o = [e for e in range(3) if e != d and q[e]]
            if not o: fixed[a, d] = True; value[a, d] = q[3]; continue
            terms = [(a + 1, d + 1, 1.)] + [(a + 1, e + 1, q[e]) for e in o]
            if q[3]: extra.append(q[3]); terms.append((n + len(extra), 1, -1.))
            equations.append(f"{len(terms)}\n" + ", ".join(f"{x}, {y}, {c:.12g}" for x, y, c in terms) + "\n")
    # loads
    F, total, rise = np.zeros((n, 3)), np.zeros(6), None; body_ = []
    for l in st.loads:
        if l[0] == "surface":
            q = _Patch(m, m.pick(l[1])); f = st._spread(l, q.p, q.a, q.n); u, v = q.nodes(f); F[u] += v; T = np.r_[f.sum(0), np.cross(q.p, f).sum(0)]; total += T; note.append(f"load on {_name(l[1])}: {'force' if l[2] is not None else 'pressure' if l[3] is not None else 'moment'}, in all {T[0]:.6g}, {T[1]:.6g}, {T[2]:.6g} N")
        elif l[0] == "gravity": g = float(np.linalg.norm(l[1])); body_.append(f"SOLID, GRAV, {g * 1e3:.10g}, " + ", ".join(f"{v / max(g, 1e-300):.10g}" for v in l[1])); note.append(f"weight with {g:g} m/s2")
        elif l[0] == "spin": a = {"x": (1, 0, 0), "y": (0, 1, 0), "z": (0, 0, 1)}.get(l[2], l[2]) if isinstance(l[2], str) else l[2]; a = np.asarray(a, float) / np.linalg.norm(a); body_.append(f"SOLID, CENTRIF, {(l[1] * 2 * math.pi / 60) ** 2:.10g}, " + ", ".join(f"{v:.10g}" for v in (*l[3], *a))); note.append(f"rotation with {l[1]:g} rpm")
        else: v = np.full(n, float(l[1])) if isinstance(l[1], (int, float)) else Body(_lift(l[1]), values=st.body.values)(X).astype(float); rise = v if rise is None else rise + v; note.append("temperature rise")
    o = Rows(path).text("** Load case from fieldkit: small deflections, elastic. Units mm, N, MPa, t, s\n" + "".join(f"** {q}\n" for q in note)); m._mesh_inp(o, None, None if one else groups)
    for i, u in enumerate(held, 1): o.text(f"*NSET, NSET=SUPPORT_{i}\n").ids(u)
    if extra: o.text("*NODE, NSET=NEXTRA\n" + "".join(f"{n + i}, 0., 0., 0.\n" for i in range(1, len(extra) + 1)))
    e = len(m.tets)
    for u, a in springs:
        for d in range(3): o.text("".join(f"*ELEMENT, TYPE=SPRING1, ELSET=K{e + j}\n{e + j}, {p + 1}\n*SPRING, ELSET=K{e + j}\n{d + 1}\n{k:.10g}\n" for j, (p, k) in enumerate(zip(u.tolist(), a), 1))); e += len(u)
    o.text("".join(mats))
    if equations: o.text("*EQUATION\n" + "".join(equations))
    if rise is not None: o.text("*INITIAL CONDITIONS, TYPE=TEMPERATURE\nNALL, 0.\n")
    o.text("*BOUNDARY\n")
    for d in range(3): u = np.where(fixed[:, d] & (value[:, d] == 0))[0]; o.ids(u, after=f", {d + 1}, {d + 1}\n")
    o.text("*STEP\n*STATIC\n"); u, d = np.where(fixed & (value != 0))
    if len(u) or extra: o.text("*BOUNDARY\n" + "".join(f"{a + 1}, {b + 1}, {b + 1}, {value[a, b]:.10g}\n" for a, b in zip(u, d)) + "".join(f"{n + i}, 1, 1, {q:.10g}\n" for i, q in enumerate(extra, 1)))
    for d in range(3):
        u = np.where(F[:, d] != 0)[0]
        if len(u): o.text("*CLOAD\n").table(len(u), [("", u.astype("u4"), 1), (f", {d + 1}, ", np.ascontiguousarray(F[u, d]))])
    if body_: o.text("*DLOAD\n" + "\n".join(body_) + "\n")
    if rise is not None: o.text("*TEMPERATURE\n").table(n, [("", 1), (", ", rise)])
    o.text("*NODE FILE\nU, RF\n*EL FILE\nS\n" + "".join(f"*NODE PRINT, NSET=SUPPORT_{i}, TOTALS=YES\nRF\n" for i in range(1, len(held) + 1)) + "*END STEP\n"); m.applied = total; return m
