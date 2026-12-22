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
    @staticmethod
    def read(path):
        """The triangles of an STL, OBJ or PLY file as they are"""
        from .source import read_mesh
        return Mesh(*read_mesh(path))
    def repair(s, weld=None):
        """A copy that is worth more to other programs: points closer than `weld` (default: a millionth of the size) become one, double and empty triangles go, all triangles face the same way and outwards, and holes are closed with flat fans. What was done is in `.repaired`.
        Walls that cross stay as they are; body.mesh(h) of the result makes a clean new surface of those, too."""
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import breadth_first_order, connected_components
        from scipy.spatial import cKDTree
        v = np.asarray(s.verts, float); t = np.asarray(s.tris).astype(np.int64); w = float(weld or 1e-6 * np.ptp(v, axis=0).max()); n0, m0 = len(v), len(t); pairs = cKDTree(v).query_pairs(w, output_type="ndarray"); k, l = connected_components(coo_matrix((np.ones(len(pairs)), pairs.T), (n0, n0)), directed=False); first = np.unique(l, return_index=True)[1]; v = v[first]; t = l[t].astype(np.int64)
        t = t[(t[:, 0] != t[:, 1]) & (t[:, 1] != t[:, 2]) & (t[:, 2] != t[:, 0])]; t = t[np.sort(np.unique(np.sort(t, 1), axis=0, return_index=True)[1])]; m = len(t)
        def edges(t): e = t[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2); a, b = e.min(1), e.max(1); return e, a * len(v) + b, e[:, 0] < e[:, 1]
        e, key, up = edges(t); o = np.argsort(key, kind="stable"); u, at, c = np.unique(key[o], return_index=True, return_counts=True); two = at[c == 2]; i, j = o[two], o[two + 1]; f, g = i // 3, j // 3; same = up[i] == up[j]   # neighbours across an edge run along it in opposite directions
        G_ = coo_matrix((np.where(same, 2., 1.), (f, g)), (m, m)).tocsr(); G_ = G_ + G_.T; k, lab = connected_components(G_, directed=False); turn = np.zeros(m, bool); seen = np.zeros(k, bool)
        for q in np.unique(lab, return_index=True)[1].tolist():
            order, pre = breadth_first_order(G_, q, directed=False)
            if len(order) > 1:
                w_ = np.asarray(G_[order[1:], pre[order[1:]]]).ravel() > 1.5
                for a, b, x in zip(order[1:].tolist(), pre[order[1:]].tolist(), w_.tolist()): turn[a] = turn[b] ^ x
        t[turn] = t[turn][:, ::-1]; holes = 0; mid = v.mean(0)
        e, key, up = edges(t); u, inv, c = np.unique(key, return_inverse=True, return_counts=True); rim = e[c[inv] == 1]; after = {}
        for a, b in rim.tolist(): after.setdefault(b, []).append(a)   # the lid runs the other way
        new, V = [], v.tolist()
        while after:
            a = next(iter(after)); loop = [a]
            while after.get(loop[-1]):
                q = loop[-1]; x = after[q].pop()
                if not after[q]: del after[q]
                if x == loop[0]: break
                if x in loop: loop = loop[:loop.index(x) + 1]; continue
                loop.append(x)
            else:
                after.pop(loop[-1], None); continue
            holes += 1
            if len(loop) == 3: new.append(loop)
            elif len(loop) > 3: V.append(np.mean([V[q] for q in loop], 0).tolist()); new += [(x, y, len(V) - 1) for x, y in zip(loop, loop[1:] + loop[:1])]
        v = np.array(V); t = np.r_[t, np.array(new, np.int64).reshape(-1, 3)] if new else t; k, lab = connected_components(coo_matrix((np.ones(3 * len(t)), (t.ravel(), np.roll(t, 1, 1).ravel())), (len(v),) * 2), directed=False); lab = lab[t[:, 0]]; x = v[t] - mid; vol = np.bincount(lab, np.einsum("ij,ij->i", x[:, 0], np.cross(x[:, 1], x[:, 2])), k)
        out = np.zeros(k, bool); far = np.unique(lab); out[far] = vol[far] < 0
        if len(far) > 1:   # hollows face the other way: count the shells around each one
            from .cad import mesh as solid
            big = [q for q in far[np.argsort(-np.abs(vol[far]))][:40] if (lab == q).sum() > 3]; S = {q: solid(v.astype("f4"), np.where(out[q], t[lab == q].T[::-1], t[lab == q].T).T.astype("u4")) for q in big}
            for q in far: p = v[t[lab == q][0, 0]][None]; depth = sum(float(S[z](p)[0]) < 0 for z in big if z != q and abs(vol[z]) > abs(vol[q])); out[q] ^= bool(depth % 2)
        flip = out[lab]; t[flip] = t[flip][:, ::-1]; u, i = np.unique(t, return_inverse=True); r = Mesh(v[u].astype("f4"), i.reshape(-1, 3).astype("u4"), s.h); r.repaired = dict(welded=n0 - len(first), dropped=m0 - m, turned=int(turn.sum() if not flip.all() else m - turn.sum()), holes=holes, closed=r.closed()); return r
    def simplify(s, tolerance=None, count=None):
        """The same surface with far fewer triangles where it is flat. tolerance: how far it may move, in mm. A closed mesh stays closed, and sharp edges stay sharp.
        count: at most this many triangles instead, with the smallest tolerance that gets there; it is left in `.tolerance`"""
        if (tolerance is None) == (count is None): raise ValueError("give either a tolerance or a count")
        if count is not None:
            if count >= len(s.tris): r = Mesh(s.verts, s.tris, s.h); r.tolerance = 0.; return r
            size = float(np.ptp(s.verts, axis=0).max()); lo, hi, best = 1e-6 * size, 2e-4 * size, None
            while True:
                r = s.simplify(hi)
                if len(r.tris) <= count: best = r, hi; break
                lo, hi = hi, hi * 3
                if hi > .2 * size: raise ValueError(f"{count:,} triangles are too few for this shape; it stops at about {len(r.tris):,}")
            for _ in range(7):
                m = (lo * hi) ** .5; r = s.simplify(m)
                if len(r.tris) <= count: best, hi = (r, m), m
                else: lo = m
            best[0].tolerance = best[1]; return best[0]
        return Mesh(*N.simplify(s.verts, s.tris, tolerance), s.h)
    def step(s, name="part", flat=2e-3):
        """The mesh as the text of a STEP file: a true solid with flat faces. Triangles that lie in one plane to within `flat` mm become one face with straight edges; curved surfaces stay facets. Simplify the mesh first."""
        import time
        n = N.U64(); v, t = np.ascontiguousarray(s.verts, "f4"), np.ascontiguousarray(s.tris, "u4"); r = N.take(N.check(N.L.fk_step(N.ptr(v), N.U64(len(v)), N.ptr(t), N.U64(len(t)), N.D(flat), name.encode(), time.strftime("%Y-%m-%dT%H:%M:%S").encode(), N.C.byref(n)))); s.faces = n.value; return r
    def save(s, path, name=None):
        """Binary STL, or by the end of the name: .step or .stp, .obj, .ply. OBJ and PLY keep which triangles share a point; STL does not."""
        if str(path).lower().endswith((".step", ".stp")):
            with open(path, "wb") as o: o.write(s.step(name or Path(path).stem))
            if s.faces > 50000: warnings.warn(f"the STEP file has {s.faces:,} faces, which many CAD programs cannot handle; use a larger tolerance (simplify=), or export the lattice as 3MF", stacklevel=3)
            return path
        if str(path).lower().endswith(".ply"):
            f = np.zeros(len(s.tris), np.dtype([("n", "u1"), ("v", "<u4", 3)])); f["n"], f["v"] = 3, s.tris
            with open(path, "wb") as o: o.write(f"ply\nformat binary_little_endian 1.0\ncomment fieldkit, mm\nelement vertex {len(s.verts)}\nproperty float x\nproperty float y\nproperty float z\nelement face {len(f)}\nproperty list uchar uint vertex_indices\nend_header\n".encode() + np.asarray(s.verts, "<f4").tobytes() + f.tobytes())
            return path
        if str(path).lower().endswith(".obj"):
            with open(path, "w") as o: o.write("# fieldkit, mm\n"); np.savetxt(o, s.verts, "v %.7g %.7g %.7g"); np.savetxt(o, np.asarray(s.tris).astype(np.int64) + 1, "f %d %d %d")
            return path
        r = np.zeros(1 << 16, np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]))
        with open(path, "wb") as o:   # in parts: the file is several times as large as the mesh
            o.write(b"fieldkit".ljust(80) + np.uint32(len(s.tris)).tobytes())
            for i in range(0, len(s.tris), len(r)): f = s.verts[s.tris[i:i + len(r)]]; n = np.cross(f[:, 1] - f[:, 0], f[:, 2] - f[:, 0]); q = r[:len(f)]; q["n"], q["v"] = n / np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-30), f; o.write(q.tobytes())
        return path
    def __repr__(s): return f"<Mesh {len(s.tris):,} triangles" + (f", h={s.h:g}" if s.h else "") + ">"
