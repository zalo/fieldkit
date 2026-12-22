"""Imported geometry as bodies: STEP files, build123d objects, triangle meshes and beam lattices."""
import numpy as np
from .body import Body
from . import source as Q


def _body(s): return Body(s.field(), *s.box, name=s.name)


def step(path, tol=None, name=None):
    """A STEP file as a body. It is meshed to `tol` (largest distance from the true surface, default 1/2000 of the size) and that mesh is what the 3MF stores;
    the STEP file travels with it. The exact BRep or fast bricks are used with engine="exact" or engine="bricks"."""
    return _body(Q.from_step(path, tol, name))


def cad(shape, tol=None, name=None):
    """A build123d part, sketch-free solid or compound as a body (see step)."""
    return _body(Q.from_shape(shape, tol, name=name))


def mesh(verts, tris=None, name=None):
    """A closed triangle mesh as a body: mesh("part.stl"), mesh("scan.obj"), mesh("scan.ply") or mesh(vertices, triangles).
    Small holes do no harm. When triangles face different ways, or the inside is out: mesh(Mesh.read("part.stl").repair())."""
    if tris is None:
        if hasattr(verts, "verts"): verts, tris = verts.verts, verts.tris
        elif hasattr(verts, "vertices"): verts, tris = verts.vertices, verts.faces
        else: name = name or str(verts).rsplit("/", 1)[-1].rsplit(".", 1)[0]; verts, tris = Q.read_mesh(verts)
    return _body(Q.Source(verts, tris, name=name or "mesh"))


def beams(nodes, pairs, radius, caps=None, name=None):
    """A lattice of round struts between points. radius: one number, one per node, one per beam, or (beams, 2) for tapered struts."""
    return _body(Q.Beams(nodes, pairs, radius, caps, name or "beams"))


def sources(body):
    """Imported geometry a body depends on."""
    from . import graph as G
    r, seen = [], set()
    def go(vs):
        for n in G.order(vs):
            if n.op == "constresourceid" and n.attrs["value"] not in r: r.append(n.attrs["value"])
            f = n.attrs.get("fn")
            if f is not None and id(f) not in seen: seen.add(id(f)); go(f.outputs.values())
    go(body._outs()); return r


def faces(body, *ids):
    """Unsigned distance to some faces of an imported part, for example to thicken a shell near its mounting faces.
    ids are indexes into sources(body)[0].faces, or build123d faces of the same part."""
    from . import graph as G
    s = body.field.node.args[1].node.attrs["value"] if body.field.node.op == "mesh" else sources(body)[0]
    if any(hasattr(i, "wrapped") for i in ids): ids = [_match(s, i) if hasattr(i, "wrapped") else i for i in ids]
    p = s.part(list(ids)); at = body.field.node.args[0] if body.field.node.op == "mesh" else G.pos; return G.Value(G.Node("unsignedmesh", (at, Q.resource(p)), None, (("distance", G.S),), p.name), "distance", G.S)


def _match(s, face):
    c = np.array(tuple(face.center())); a = face.area; best = None
    for i, (_, b, e) in enumerate(s.faces): f = s.verts[s.tris[b:e]].astype(float); n = np.cross(f[:, 1] - f[:, 0], f[:, 2] - f[:, 0]); w = np.linalg.norm(n, axis=1) / 2; m = (f.mean(1) * w[:, None]).sum(0) / w.sum(); q = np.linalg.norm(m - c) + abs(w.sum() - a) / max(a, 1e-9); best = min(best or (q, i), (q, i))
    return best[1]
