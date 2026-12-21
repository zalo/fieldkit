"""Designs in 3MF files. What is stored:

    /3D/3dmodel.model   an ordinary mesh of every body, so that any slicer or viewer opens the file
    /3D/fields.model    the design itself: functions, imported meshes with one triangle set per CAD face, and a level set per body
    /3D/step/*.step     the STEP files of imported parts, marked "must preserve"

The mesh objects name the level sets as their full-resolution alternative (3MF production extension). fieldkit reads the design from
fields.model; programs that only know level sets in the root model can be served with save(..., mesh=False)."""
import hashlib, uuid, warnings
from pathlib import Path
import numpy as np
from . import graph as G, native as N
from .graph import Function, Value, V, S, pos
from .source import Source, Beams, Image
from ._version import format as FORMAT
from .mesh import Mesh

FK = "urn:fieldkit:2026"
XMLNS = {"p": "http://schemas.microsoft.com/3dmanufacturing/production/2015/06", "pa": "http://schemas.microsoft.com/3dmanufacturing/production/alternatives/2021/04", "t": "http://schemas.microsoft.com/3dmanufacturing/trianglesets/2021/07", "b": "http://schemas.microsoft.com/3dmanufacturing/beamlattice/2017/02",
         "v": "http://schemas.3mf.io/3dmanufacturing/volumetric/2022/01", "i": "http://schemas.3mf.io/3dmanufacturing/implicit/2023/12", "fk": FK}
MODEL, PRESERVE = "http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel", "http://schemas.openxmlformats.org/package/2006/relationships/mustpreserve"
TYPES = {"rels": "application/vnd.openxmlformats-package.relationships+xml", "model": "application/vnd.ms-package.3dmanufacturing-3dmodel+xml", "step": "model/step", "png": "image/png"}
ROOT, FIELDS = "/3D/3dmodel.model", "/3D/fields.model"


class Builder:
    """Collects functions and geometry as resources of one model part. values: parameter values that replace the ones in the graph."""
    def __init__(s, values): s.values, s.res, s.bufs, s.parts, s.ids, s.keep, s.n, s.sources = values, [], [], [], {}, [], 0, {}
    def new(s): s.n += 1; return s.n
    def buf(s, a): s.bufs.append(a); return len(s.bufs) - 1
    def fid(s, f):
        if id(f) in s.ids: return s.ids[id(f)]
        s.keep.append(f)
        if isinstance(f, Image):
            m = {}
            for r in f.records: m[str(r["id"])] = str(s.new())
            for r in f.records: a = {k: m.get(v, v) if k in ("id", "image3did") else v for k, v in r["attrs"].items()}; s.res.append(r | {"id": int(m[str(r["id"])]), "attrs": a})
            for p, d in f.parts.items():
                if all(q["path"] != p for q in s.parts): s.parts.append({"path": p, "data": s.buf(d)})
            s.ids[id(f)] = s.n; return s.n
        for g in {id(n.attrs["fn"]): n.attrs["fn"] for n in G.order(f.outputs.values()) if "fn" in n.attrs}.values(): s.fid(g)
        for n in G.order(f.outputs.values()):
            if n.op == "constresourceid": s.rid(n.attrs["value"])
        i = s.ids[id(f)] = s.new(); r = G.to_record(f, s.rid, s.fid)
        for n in r["nodes"]:
            if n.get("tag", "").startswith("param") and n.get("name", n["id"]) in s.values: n["attrs"] = {"value": float(s.values[n.get("name", n["id"])])}
        s.res.append(r); return i
    def rid(s, src):
        if id(src) in s.ids: return s.ids[id(src)]
        s.keep.append(src); i = s.ids[id(src)] = s.new(); s.sources[i] = src; o = {"id": i, "attrs": {"type": "model", "name": src.name}, "kind": "mesh"}
        if isinstance(src, Beams):
            r = float(src.radii.max()); o |= {"vertices": s.buf(src.nodes), "triangles": s.buf(np.zeros((0, 3), "u4")), "beamlattice": {"attrs": {"minlength": 1e-4, "radius": r, "cap": "sphere"}, "beams": s.buf(src.beams), "radii": s.buf(src.radii)} | ({"caps": s.buf(src.caps)} if src.caps is not None else {})}
        else: o |= {"vertices": s.buf(src.verts), "triangles": s.buf(src.tris)}
        if getattr(src, "faces", None): o["sets"] = [{"name": n, "identifier": f"face{k}", "ranges": [a, b - 1]} for k, (n, a, b) in enumerate(src.faces)]
        s.res.append(o); return i
    def leaves(s, engine):
        L = N.Leaves()
        for i, src in s.sources.items():
            kinds = {n.op for f in s.keep if isinstance(f, Function) and not isinstance(f, Image) for n in G.order(f.outputs.values()) if n.op in ("mesh", "unsignedmesh", "beamlattice") and n.args[1].node.attrs["value"] is src}
            for k in kinds: L.put(FIELDS, i, ("mesh", "unsignedmesh", "beamlattice").index(k), src.leaf(k, engine))
        return L
    def model(s): return {"path": FIELDS, "resources": s.res, "build": []}
    def tape(s, outs, engine="mesh"):
        """Compile named values that depend on pos."""
        f = s.fid(Function("main", [("pos", V, None)], {k: G.lift(v) for k, v in outs.items()})); L = s.leaves(engine)
        light = [r if r["kind"] != "mesh" else {k: r[k] for k in ("id", "kind")} for r in s.res]; return N.Tape({"models": [{"path": FIELDS, "resources": light, "build": []}], "parts": s.parts}, {"function": f, "outputs": list(outs)}, L, s.bufs if s.parts else ())


def _box(lo, hi): v = np.array([[x, y, z] for z in (lo[2], hi[2]) for y in (lo[1], hi[1]) for x in (lo[0], hi[0])], "f4"); return v, np.array([[0, 2, 1], [1, 2, 3], [4, 5, 6], [5, 7, 6], [0, 1, 4], [1, 5, 4], [2, 6, 3], [3, 6, 7], [0, 4, 2], [2, 4, 6], [1, 3, 5], [3, 7, 5]], "u4")
def _meta(d): return [{"name": k, "value": str(v), "preserve": "1"} for k, v in d.items() if v is not None]


def save(path, *bodies, h=None, mesh=True, field=True, step=True, title=None, metadata=None, engine=None, level=6, simplify=None, pieces=None, fittings=()):
    """Write bodies to a 3MF file.

    h      cell size of the stored mesh (default: 1/200 of the longest side, or coarser to stay near 400,000 triangles; finer where thin walls would fall apart, see Body.print_mesh)
    mesh   include an ordinary mesh for programs without volumetric support. With mesh=False the level sets go into the root model.
    field  include the design (functions, parameters, imported geometry)
    step   include the STEP files of imported parts
    simplify   tolerance in mm for the stored mesh: far fewer triangles where the part is flat. The design itself is not affected.
    pieces     how many separate pieces each body is meant to have (default: 1, or what Body.apart says). A warning tells about others: loose scraps, or parts that nothing holds
    fittings   bodies that show how the design is used, such as the wheels around a frame. They are drawn by fieldkit's viewer, but are not part of the design: slicers do not see
               them, and they do not count in its size, weight and pieces. They come back as Document.fittings
    Returns the number of bytes; path=None returns the bytes."""
    from .body import body
    flat = lambda bs: [body(b) for q in bs for b in (q if isinstance(q, (list, tuple)) else [q])]; bodies, fittings = flat(bodies), flat([fittings])
    if fittings and not field: raise ValueError("fittings are stored as fields; leave field=True")
    if not bodies: raise ValueError("nothing to save")
    if not (mesh or field): raise ValueError("choose mesh, field or both")
    doc = {"models": [], "parts": [], "rels": [{"source": "/", "id": "rel0", "type": MODEL, "target": ROOT}], "types": {"defaults": dict(TYPES), "overrides": {}}}; bufs = []; own = []; B = None
    if field:
        vals = {}
        for b in bodies + fittings:
            for k, p in b.params.items():
                if vals.setdefault(k, p["value"]) != p["value"]: raise ValueError(f"two bodies use different values for the parameter {k!r}; save them to separate files or give the parameters different names")
        B = Builder(vals); steps = {}
        for k, b in enumerate(bodies + fittings):   # box() and not extent(): thin struts fall through its coarse mesh, and other programs cut the shape off at this box
            lo, hi = b.box(engine); pad = .02 * float((hi - lo).max()); free = bool(b.params); fit = k >= len(bodies); name = b.name or (f"fitting {k + 1 - len(bodies)}" if fit else f"body {k + 1}")
            out = {"distance": b.field} | ({"color": b.color_} if b.color_ is not None else {}) | {f"property_{i}": v for i, v in enumerate(b.props.values())}; f = B.fid(Function(name, [("pos", V, None)], out)); ls = {"functionid": f, "channel": "distance", "minfeaturesize": 0, "meshbboxonly": True}
            if b.color_ is not None or b.props:
                q = B.new(); B.res.append({"kind": "xml", "id": q, "tag": "v:volumedata", "attrs": {"id": str(q)}, "children": ([{"tag": "v:color", "attrs": {"functionid": str(f), "channel": "color"}}] if b.color_ is not None else []) + [{"tag": "v:property", "attrs": {"name": f"fk:{_name(n)}", "functionid": str(f), "channel": f"property_{i}"}} for i, n in enumerate(b.props)]}); ls["volumeid"] = q
            v, t = _box(lo - pad, hi + pad); m = B.new(); B.res.append({"id": m, "kind": "mesh", "attrs": {"type": "other", "name": f"{name} bounds"}, "vertices": B.buf(v), "triangles": B.buf(t)}); ls["meshid"] = m
            i = B.new(); own += [] if fit else [i]; B.res.append({"id": i, "kind": "levelset", "attrs": {"type": "other" if fit else "model", "name": name}, "levelset": ls, "metadata": _meta({"fk:bounds": "loose" if free else "tight", "fk:fitting": 1 if fit else None, "fk:pieces": q if (q := int(pieces or b._apart)) != 1 else None})})
        for i, src in B.sources.items():
            if isinstance(src, Source) and src.step is not None and step:
                r = next(r for r in B.res if r["id"] == i); h1 = hashlib.sha256(src.step).hexdigest(); p = steps.get(h1)
                if p is None: p = steps[h1] = f"/3D/step/{_name(src.name)}{'_' + str(len(steps) + 1) if any(_name(src.name) in q for q in steps.values()) else ''}.step"; doc["parts"].append({"path": p, "data": B.buf(src.step)}); doc["rels"].append({"source": ROOT if not mesh else FIELDS, "id": f"step{len(steps)}", "type": PRESERVE, "target": p})
                r["metadata"] = _meta({"fk:step": p, "fk:step-sha256": h1, "fk:mesh-sha256": src.sha(), "fk:tolerance": src.tol})
        bufs = B.bufs; doc["parts"] += B.parts; doc["rels"] += [{"source": ROOT if not mesh else FIELDS, "id": f"img{k}", "type": "http://schemas.microsoft.com/3dmanufacturing/2013/01/3dtexture", "target": p["path"]} for k, p in enumerate(B.parts)]
        used = {"v", "i", "fk"} | ({"t"} if any(r.get("sets") for r in B.res) else set()) | ({"b"} if any("beamlattice" in r for r in B.res) else set()); fm = {"path": FIELDS if mesh else ROOT, "xmlns": {k: XMLNS[k] for k in sorted(used)}, "required": ["v", "i"] + (["b"] if "b" in used else []), "attrs": {"unit": "millimeter", "xml:lang": "en-US"}, "metadata": [], "resources": B.res, "build": []}
        if not mesh: fm["build"] = [{"objectid": i} for i in own]; fm["metadata"] = _head(title, metadata) + [{"name": "fk:format", "value": str(FORMAT)}]; doc["models"].append(fm)
    if mesh:
        res, build, uid = [], [], lambda *k: str(uuid.uuid5(uuid.NAMESPACE_URL, FK + "/" + "/".join(map(str, k))))
        for k, b in enumerate(bodies):
            src = b.field.node.args[1].node.attrs["value"] if b.field.node.op == "mesh" and b.field.node.args[0] is pos else None; name = b.name or (src.name if src else f"body {k + 1}"); m = b._file_mesh(h, engine, pieces) if h or src is None else src; m = m.simplify(simplify) if simplify and m is not src else m; o = {"id": k + 1, "kind": "mesh", "attrs": {"type": "model", "name": name}, "vertices": len(bufs), "triangles": len(bufs) + 1}; bufs = bufs + [m.verts, m.tris]
            if src is not None and not h and src.faces: o["sets"] = [{"name": n, "identifier": f"face{j}", "ranges": [a, c - 1]} for j, (n, a, c) in enumerate(src.faces)]
            digest = _digest(m.verts, m.tris); o["attrs"]["p:UUID"] = uid(digest)
            if field: o["extra"] = [{"tag": "pa:alternatives", "attrs": {}, "children": [{"tag": "pa:alternative", "attrs": {"objectid": str(own[k]), "UUID": uid(digest, "field"), "path": FIELDS, "modelresolution": "fullres"}}]}]; o["metadata"] = _meta({"fk:field": own[k], "fk:mesh-sha256": digest, "fk:mesh-cell": f"{m.h:.6g}" if getattr(m, "h", None) else None})
            res.append(o); build.append({"objectid": k + 1, "attrs": {"p:UUID": uid(digest, "item", k)}})
        rm = {"path": ROOT, "xmlns": {k: XMLNS[k] for k in ("p", "pa", "fk") + (("t",) if any(o.get("sets") for o in res) else ())}, "recommended": ["p", "pa"], "attrs": {"unit": "millimeter", "xml:lang": "en-US"}, "metadata": _head(title, metadata) + [{"name": "fk:format", "value": str(FORMAT)}], "resources": res, "build": build, "build_attrs": {"p:UUID": uid("build", *[o["attrs"]["p:UUID"] for o in res])}}
        doc["models"].append(rm)
        if field: doc["models"].append(fm); doc["rels"].append({"source": ROOT, "id": "fields", "type": MODEL, "target": FIELDS})
    return N.write(doc, bufs, level, path)


def _cell(v, t):
    """Size of the cells that a mesh was made with, from its shorter edges (for files that do not name it)"""
    q = v[t[::max(1, len(t) // 50000)]].astype(float); return 1.15 * float(np.quantile(np.linalg.norm(q - np.roll(q, 1, 1), axis=2), .25)) or None
def _digest(v, t): h = hashlib.sha256(np.ascontiguousarray(v)); h.update(np.ascontiguousarray(t)); return h.hexdigest()


def _coarse(b, engine):
    e = b.extent(engine); h = float((e[1] - e[0]).max()) / 200; m = b._with(); m._c = dict(b._c)
    try: n = len(m.mesh(3 * h, False, engine).tris) * 9
    except ValueError: return h
    return h * max(1., (n / 4e5) ** .5)


def _head(title, metadata): return [{"name": "Application", "value": "fieldkit"}] + ([{"name": "Title", "value": title}] if title else []) + [{"name": k if ":" in k or k in ("Designer", "Description", "Copyright", "LicenseTerms", "Rating", "CreationDate", "ModificationDate") else f"fk:{_name(k)}", "value": str(v)} for k, v in (metadata or {}).items()]
def _name(s): import re; return re.sub(r"\W+", "_", str(s)).strip("_") or "part"


class Document:
    """A 3MF file. `bodies` are ready to combine, change and save again; `fittings` are shown with them, but not part of the design; `doc` and `bufs` hold the raw contents."""
    def __init__(s, data, name=None):
        s.doc, s.bufs = N.read(data); s.name = name; s._models = {m["path"]: m for m in s.doc["models"]}; s._parts = {p["path"]: p["data"] for p in s.doc["parts"]}; s._src, s._fn, s.notes = {}, {}, []; s.bodies = []; root = s.doc["models"][0]
        v = next((m["value"] for m in root.get("metadata", []) if m["name"] == "fk:format"), "1"); s.newer = v.isdigit() and int(v) > FORMAT
        if s.newer: s.notes.append(f"the file was written by a newer fieldkit (format {v}, this one knows {FORMAT}). What it does not know is left out")
        for k, it in enumerate(root["build"]):
            b = s._object(it.get("attrs", {}).get("p:path") or root["path"], it["objectid"])
            if b is not None: s.bodies.append(_placed(b, it.get("transform")))
        s.fittings = [s._object(m["path"], r["id"]) for m in s.doc["models"] for r in m["resources"] if r["kind"] == "levelset" and any(q["name"] == "fk:fitting" for q in r.get("metadata", []))]
        for n in s.notes: warnings.warn(n, stacklevel=3)
    def _res(s, path, i):
        for r in s._models[path]["resources"]:
            if r["id"] == i: return r
        raise ValueError(f"resource {i} is missing from {path}")
    def source(s, path, i):
        if (path, i) in s._src: return s._src[path, i]
        r = s._res(path, i); md = {m["name"]: m["value"] for m in r.get("metadata", [])}; name = r["attrs"].get("name") or f"object_{i}"; v = s.bufs[r["vertices"]].reshape(-1, 3)
        if "beamlattice" in r and not s.bufs[r["triangles"]].size:
            l = r["beamlattice"]; b = s.bufs[l["beams"]].reshape(-1, 2); q = s.bufs[l["radii"]].reshape(-1, 2).copy(); d = float(l["attrs"].get("radius", 1)); q[:, 0] = np.where(np.isnan(q[:, 0]), d, q[:, 0]); q[:, 1] = np.where(np.isnan(q[:, 1]), q[:, 0], q[:, 1]); c = s.bufs[l["caps"]].reshape(-1, 2) if "caps" in l else None
            if c is not None: c = np.where(c == 0, {"hemisphere": 2, "butt": 3}.get(l["attrs"].get("cap"), 1), c).astype("u1")
            o = Beams(v, b, q, c, name)
        else:
            o = Source(v, s.bufs[r["triangles"]].reshape(-1, 3), [(q.get("name") or q.get("identifier"), q["ranges"][0], q["ranges"][1] + 1) for q in r.get("sets", []) if len(q["ranges"]) == 2], name=name); p = md.get("fk:step")
            if p:
                b = bytes(s.bufs[s._parts[p]]) if p in s._parts else None; ok = b is not None and hashlib.sha256(b).hexdigest() == md.get("fk:step-sha256") and o.sha() == md.get("fk:mesh-sha256")
                if ok: o.step, o.key, o.tol = b, md["fk:step-sha256"], float(md["fk:tolerance"]) if md.get("fk:tolerance") else None
                else: s.notes.append(f"{name}: the STEP file " + ("was removed by another program" if b is None else "no longer belongs to the stored mesh") + "; using the mesh")
        s._src[path, i] = o; return o
    def function(s, path, i):
        if (path, i) in s._fn: return s._fn[path, i]
        r = s._res(path, i)
        if r["kind"] == "xml":
            im = s._res(path, int(r["attrs"]["image3did"])); ps = [c["attrs"]["path"] for t in im.get("children", []) for c in t.get("children", []) if "path" in c["attrs"]]; f = Image(r["attrs"].get("displayname") or f"image_{i}", [im, r], {p: s.bufs[s._parts[p]] for p in ps if p in s._parts})
        else: f = G.from_record(r, lambda j: s.source(path, j), lambda j: s.function(path, j))
        s._fn[path, i] = f; return f
    def _object(s, path, i, depth=0):
        from .body import Body, INF
        r = s._res(path, i); k = r["kind"]; name = r["attrs"].get("name"); md = {m["name"]: m["value"] for m in r.get("metadata", [])}
        if k == "mesh":
            if "fk:field" in md and FIELDS in s._models:
                v, t = s.bufs[r["vertices"]], s.bufs[r["triangles"]]
                if _digest(v, t) == md.get("fk:mesh-sha256"):
                    try: b = s._object(FIELDS, int(md["fk:field"]))
                    except (ValueError, KeyError, TypeError) as e:
                        if not s.newer: raise
                        from .cad import mesh; s.notes.append(f"{name or 'an object'}: its design needs a newer fieldkit ({e}); using the stored mesh"); return mesh(v.reshape(-1, 3), t.reshape(-1, 3), name)
                    if b is not None: m = b._stored = Mesh(v.reshape(-1, 3), t.reshape(-1, 3)); b._cell = m.h = float(md.get("fk:mesh-cell") or 0) or _cell(m.verts, m.tris)
                    return b
                s.notes.append(f"{name or 'an object'}: the mesh was changed by another program; using it instead of the stored design")
            alt = [a["attrs"] for e in r.get("extra", []) if e["tag"] == "pa:alternatives" for a in e.get("children", [])]
            if alt and "fk:field" not in md and depth == 0 and alt[0].get("modelresolution", "fullres") == "fullres" and alt[0].get("path", path) in s._models: return s._object(alt[0].get("path", path), int(alt[0]["objectid"]), 1)
            if not s.bufs[r["triangles"]].size and "beamlattice" not in r: return None
            o = s.source(path, i); return s._tinted(Body(o.field(), *o.box, name=name), r.get("mesh_attrs", {}).get("v:volumeid"), path)
        if k == "components":
            bs = [_placed(b, c.get("transform")) for c in r["components"] if (b := s._object(c.get("attrs", {}).get("p:path") or path, c["objectid"], depth + 1)) is not None]; return Body.union(*bs).named(name) if bs else None
        if k == "levelset":
            l = r["levelset"]; f = s.function(path, l["functionid"]); q = _affine(pos, l["transform"]) if l.get("transform") else pos; o = f(q); d = o[l["channel"]] if isinstance(o, dict) else o; m = s.source(path, l["meshid"]); lo, hi = m.box
            if md.get("fk:bounds") == "loose": b = Body(d, name=name); b.hint = (lo, hi)
            elif md.get("fk:bounds") == "tight": b = Body(d, lo, hi, name=name)
            else: from .shapes import box; b = Body(d, name=name).intersect(box(hi - lo).move(*(lo + hi) / 2) if l.get("meshbboxonly") else Body(m.field(), lo, hi)); b.name = name
            n = md.get("fk:pieces", "1"); b._apart = int(n) if n.isdigit() and int(n) else 1; return s._tinted(b, l.get("volumeid"), path)
        s.notes.append(f"{name or 'an object'} uses geometry that is not supported and was left out"); return None
    def _tinted(s, b, vid, path):
        if not vid: return b
        for c in s._res(path, int(vid)).get("children", []):
            a = c["attrs"]
            if c["tag"] not in ("v:color", "v:property"): continue
            t = [float(x) for x in a["transform"].split()] if a.get("transform") else None; o = s.function(path, int(a["functionid"]))(_affine(pos, t) if t else pos); v = o[a["channel"]] if isinstance(o, dict) else o; b = b.color(v) if c["tag"] == "v:color" else b.attribute(a["name"].split(":", 1)[-1], v)
        return b
    @property
    def body(s):
        """All bodies of the file as one."""
        if not s.bodies: raise ValueError("the file has nothing to build")
        return s.bodies[0].union(*s.bodies[1:]) if len(s.bodies) > 1 else s.bodies[0]
    @property
    def params(s): return {k: v for b in s.bodies + s.fittings for k, v in b.params.items()}
    @property
    def functions(s): return {r["name"]: s.function(m["path"], r["id"]) for m in s.doc["models"] for r in m["resources"] if r["kind"] == "function"}
    @property
    def sources(s): return {o.name: o for o in s._src.values()}
    @property
    def step(s): """{path: bytes} of the STEP files inside"""; return {p: bytes(s.bufs[d]) for p, d in s._parts.items() if p.lower().endswith((".step", ".stp"))}
    def __len__(s): return len(s.bodies)
    def __getitem__(s, i): return s.bodies[i]
    def __repr__(s): return f"<Document {s.name or ''}: {s.bodies}>"


def _affine(p, t): m = np.eye(4); m[:3, :] = np.array(t, float).reshape(4, 3).T; return G.op("matvecmultiplication", m.tolist(), p)
def _placed(b, t):
    if not t or np.allclose(t, [1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0]): return b
    from .body import INF
    A = np.array(t, float).reshape(4, 3); R = A[:3].T; I = np.linalg.inv(R); k = float(np.linalg.svd(R)[1].min()); m = np.eye(4); m[:3, :3], m[:3, 3] = I, -I @ A[3]; lo = hi = None
    if np.isfinite(b.lo).all() and np.isfinite(b.hi).all(): c, e = R @ ((b.lo + b.hi) / 2) + A[3], np.abs(R) @ ((b.hi - b.lo) / 2); lo, hi = c - e, c + e
    return b.at(G.op("matvecmultiplication", m.tolist(), pos), lo, hi, None if abs(k - 1) < 1e-9 else k)


def load(path):
    """Open a 3MF file (path or bytes). Designs, parameters, imported geometry and STEP files come back as they were saved."""
    if isinstance(path, (bytes, bytearray, memoryview)): return Document(path)
    return Document(Path(path).read_bytes(), Path(path).name)
