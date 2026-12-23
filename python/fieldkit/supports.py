"""Tree supports for filament printers. Beta: names and defaults may change, and nothing was printed yet.

    s = fk.supports(part); print(s)                          # trees below everything that hangs over
    print(s.check())                                         # what still would not print
    s.save("part.3mf")                                     # for PrusaSlicer: one object, whose supports have their own settings

The part is only asked for its distance, so that CAD, meshes and lattices are all treated alike. One grid of distances keeps branches of every thickness clear of the part, a smooth union rounds the forks, and the gap is the part grown by a distance. Where the branches run is a search from top to bottom, layer by layer."""
import math
import numpy as np
from .body import body


class Supports:
    """Tree supports of a part, made by fk.supports.

    body      the supports, with the gap to the part, as a body of its own
    joined    the same without the gap, for checks together with the part
    contact   only the dense layer right below the part, as a body, or None
    tips      points (n, 3) of the part that are held
    sway      how far the top of each tree gives way, in mm, when it is pushed sideways with 1 N (PLA, printed with one wall), largest first
    feet, stands   number of trees on the plate, and of those that stand on the part
    check()   fk.printable for the part with its supports
    save()    a file for PrusaSlicer, with settings"""
    def __init__(s, part, angle, lean, spacing, tip, grow, most, gap, side, pad, blend, plate, within, px, h, wall, roof, contact, foot, sway):
        s.part, s.angle, s.tip, s.grow, s.most, s.gap, s.side, s.plate, s.foot = part, angle, tip, grow, most, gap, side, plate, foot; e = part.extent(); size = e[1] - e[0]
        s.mesh = part.mesh(h or max(.6, float(size.max()) / 300)); s.px = float(px or max(1., (float(np.prod(size + 24)) / 8e6) ** (1 / 3))); s.floor = float(s.mesh.verts[:, 2].min()); s.tips = s._tips(angle, spacing, within)
        s._cones(pad)
        if len(s.tips): s._space(); s._reach(math.tan(math.radians(lean)) * s.px); s._route()
        if not len(s.tips): raise ValueError("no supports: nothing leans further than " + f"{angle:g} degrees" + (" inside `within`" if within is not None else "") + (" and has a free way to the plate" if plate else ""))
        s._thicken(sway); s._settle(40); t, inner, box = s._solid(blend); full = t & box
        if wall is not None: full = full - (inner.offset(-wall) - part.offset(gap + roof))   # hollow, open at the plate, and closed by a roof where it holds the part
        s.trees = full - part.offset(gap); s.contact = None
        if contact:   # what lies within this height straight below the part, around the tips: a closed sheet, and nothing beside or above the part
            under = (part.offset(-.4).move(0, 0, -contact - gap - .4) & s._balls(.75 * spacing) & box) - part.offset(.5 * gap); s.contact = (under - part.offset(gap)).named("Contact layer"); full = full | under
        s.joined = full.named("Supports"); s.body = (full - part.offset(gap)).named("Supports")
        w = wall.node.attrs.get("value") if hasattr(wall, "node") else wall
        if isinstance(w, (int, float)): s.joined._cell = s.body._cell = .7 * float(w)   # cells that show walls this thin, for files and pictures
        c = s.body._cell or max(.3, float(size.max()) / 400); s.body = s.body.apart(s.body.mesh(c).pieces()); s.body._cell = c   # trees are separate on purpose: files say how many
    def __repr__(s): return f"<tree supports (beta): {len(s.tips):,} tips, {s.feet:,} feet on the plate" + (f", {s.stands:,} on the part" if s.stands else "") + ">"
    def save(s, path, h=None, speed=None, contact_extruder=None):
        """A 3MF file for PrusaSlicer (2.x and 3): one object of two or three parts, which therefore stay together. The supports print with one wall, without filling, top or bottom; the contact layer is solid; the slicer's own supports are off. Everything else comes from your profile. Returns the number of bytes.

        h        size of the cells of the meshes, in mm: a number for all, or (part, supports)
        speed    of the walls of the supports, in mm/s (None: as in your profile)
        contact_extruder   number of the extruder or filament for the contact layer, such as one that does not stick to the part"""
        from . import native as N
        from .file import MODEL, ROOT, TYPES, _meta
        from xml.sax.saxutils import quoteattr
        h = h if isinstance(h, (tuple, list)) else (h, h); parts = [(s.part.name or "Part", s.part, h[0], {})]; fast = {} if speed is None else {k: f"{speed:g}" for k in ("perimeter_speed", "external_perimeter_speed", "small_perimeter_speed")}
        parts.append(("Supports", s.trees, h[1] or s.body._cell, dict(perimeters=1, fill_density="0%", top_solid_layers=0, bottom_solid_layers=0, top_solid_min_thickness=0, bottom_solid_min_thickness=0, extra_perimeters=0, ensure_vertical_shell_thickness="disabled") | fast))
        if s.contact is not None: parts.append(("Contact layer", s.contact, min(.25, h[1] or .25), dict(perimeters=1, fill_density="100%", top_solid_layers=0, bottom_solid_layers=0) | ({} if contact_extruder is None else dict(extruder=int(contact_extruder)))))
        V, T, x, n, k = [], [], [], 0, 0; esc = lambda v: quoteattr(str(v)); row = lambda kind, d: "".join(f'  <metadata type="{kind}" key={esc(a)} value={esc(b)}/>\n' for a, b in d.items())
        for name, b, c, keys in parts:
            m = b._file_mesh(c) if b is s.part else _whole(b.mesh(c or .3)); V.append(np.asarray(m.verts, "f4")); T.append(np.asarray(m.tris, "u4") + n); n += len(m.verts); x.append(f' <volume firstid="{k}" lastid="{k + len(m.tris) - 1}">\n' + row("volume", dict(name=name, volume_type="ModelPart", matrix="1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1") | keys) + " </volume>\n"); k += len(m.tris)
        name = s.part.name or "Part"; config = '<?xml version="1.0" encoding="UTF-8"?>\n<config>\n<object id="1" instances_count="1">\n' + row("object", dict(name=name, support_material=0)) + "".join(x) + "</object>\n</config>\n"; types = dict(TYPES) | {"config": "text/xml"}
        model = {"path": ROOT, "xmlns": {"slic3rpe": "http://schemas.slic3r.org/3mf/2017/06"}, "attrs": {"unit": "millimeter", "xml:lang": "en-US"}, "metadata": [{"name": "slic3rpe:Version3mf", "value": "1"}, {"name": "Title", "value": name}], "resources": [{"id": 1, "kind": "mesh", "attrs": {"type": "model", "name": name}, "vertices": 0, "triangles": 1}], "build": [{"objectid": 1}]}
        return N.write({"models": [model], "parts": [{"path": "/Metadata/Slic3r_PE_model.config", "data": 2}], "rels": [{"source": "/", "id": "rel0", "type": MODEL, "target": ROOT}], "types": {"defaults": types, "overrides": {}}}, [np.concatenate(V), np.concatenate(T), config.encode()], path=path)
    def check(s, **options):
        """What still would not print, see fk.printable. The gap is left out, because the first layer above it is meant to sag onto the supports."""
        from .printing import printable
        return printable(s.part | s.joined, how="layers", **({"angle": s.angle + 5} | options))

    def _tips(s, angle, spacing, within):
        """Points under the overhangs: the lowest points and the borders first, then the rest"""
        from scipy.spatial import cKDTree
        v, f = s.mesh.verts, s.mesh.tris; a, b, c = (v[f[:, k]].astype(float) for k in range(3)); n = np.cross(b - a, c - a); area = np.linalg.norm(n, axis=1) / 2; nz = n[:, 2] / np.maximum(2 * area, 1e-12); mid = (a + b + c) / 3
        need = (nz < -math.sin(math.radians(angle)) - 1e-3) & (mid[:, 2] > s.floor + .3); p = mid[need]
        e = np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]); low = np.full(len(v), np.inf); np.minimum.at(low, e[:, 0], v[e[:, 1], 2]); np.minimum.at(low, e[:, 1], v[e[:, 0], 2]); q = v[(v[:, 2] < low) & (v[:, 2] > s.floor + .3)]   # lowest points start in the air: always a tip
        key = np.sort(e, 1); own = np.tile(need, 3); code = key[:, 0].astype(np.int64) * len(v) + key[:, 1]; u, inv = np.unique(code, return_inverse=True); one = np.bincount(inv, own) == 1; rim = key[own & one[inv]]; rim = (v[rim[:, 0]] + v[rim[:, 1]]) / 2; rim = rim[rim[:, 2] > s.floor + .3]
        q = q[np.argsort(q[:, 2])]; near = np.r_[np.full(len(q), spacing * .5), np.full(len(rim), spacing * .7), np.full(len(p), spacing)]; p = np.concatenate([q, rim, p[np.argsort(p[:, 2])]]); tree = cKDTree(p); gone = np.zeros(len(p), bool); keep = []
        for i in range(len(p)):
            if not gone[i]: keep.append(i); gone[tree.query_ball_point(p[i], near[i])] = True
        p = p[keep]; return p if within is None else p[np.asarray(within(p)) < 0]

    def _cones(s, pad):
        """Below every tip a cone goes straight down, as long as there is room: s.start is its lower end, s.pad its radius at the part"""
        n = len(s.tips); s.pad = np.zeros(n); s.start = s.tips.copy()
        if not n or pad <= s.tip: return
        z = np.arange(.25, 1.8 * pad + .25, .25); q = np.repeat(s.tips[:, None], len(z), 1); q[:, :, 2] -= z; d = np.asarray(s.part(q.reshape(-1, 3))).reshape(n, -1); bad = (z > .8) & (d < s.tip) | (q[:, :, 2] < s.floor); l = np.where(bad.any(1), z[np.argmax(bad, 1)] - .25, z[-1]); s.pad = np.maximum(l / 1.8, 0); s.start[:, 2] -= l; s.pad[s.pad <= s.tip] = 0; s.start[s.pad == 0] = s.tips[s.pad == 0]

    def _space(s):
        """One grid of distances; it serves branches of every radius"""
        lo, hi = s.mesh.verts.min(0) - 12, s.mesh.verts.max(0) + 12; lo[2] = s.floor; s.lo = lo.astype(float); s.n = np.ceil((hi - lo) / s.px).astype(int) + 1; g = np.stack(np.meshgrid(*(np.arange(k) for k in s.n), indexing="ij"), -1).reshape(-1, 3) * s.px + s.lo; s.d = s.part(g).reshape(s.n)

    def _reach(s, step):
        """reach[z]: from here a branch gets to the plate without touching the part. The same rule per layer as in a slicer, but on the grid. near: nearest such pixel"""
        from scipy import ndimage
        s.step = step; free = s.d > s.tip + s.side; r = np.zeros_like(free); s.near = np.zeros((2, *s.n), "i2"); a = free[:, :, 0]
        for k in range(s.n[2]):
            if k: a = free[:, :, k] & (ndimage.distance_transform_edt(~a) * s.px <= step * .95)
            r[:, :, k] = a; s.near[:, :, :, k] = ndimage.distance_transform_edt(~a, return_distances=False, return_indices=True)
        s.reach = r

    def _route(s):
        from scipy.spatial import cKDTree
        k = np.clip(((s.start[:, 2] - s.tip - s.lo[2]) / s.px).astype(int), 0, s.n[2] - 1); order = np.argsort(-k); nodes, down, long, rad = [], [], [], []; act = np.zeros(0, int); xy = np.zeros((0, 2)); j = 0; of = {}
        def new(p, l, r): nodes.append(p); down.append(-1); long.append(l); rad.append(r); return len(nodes) - 1
        def cell(p): return tuple(np.clip(np.rint((p - s.lo[:2]) / s.px).astype(int), 0, s.n[:2] - 1).T)
        for z in range(int(k.max()), -1, -1):
            top = []
            while j < len(order) and k[order[j]] == z: p = s.start[order[j]]; top.append(new((p[0], p[1], p[2]), 0., s.tip)); of[top[-1]] = order[j]; j += 1
            act = np.concatenate([act, np.array(top, int)]); xy = np.array([nodes[a][:2] for a in act]).reshape(-1, 2)
            if z == 0: break
            if not len(act): continue
            h = z * s.px; aim = xy.copy()
            if len(act) > 1:
                d, i = cKDTree(xy).query(xy, k=2); d, i = d[:, 1], i[:, 1]; go = d < 1.6 * s.step / s.px * h; v = xy[i] - xy; aim[go] += (v * np.minimum(.5, s.step * .9 / np.maximum(d, 1e-9))[:, None])[go]
            c = cell(aim); ok = s.reach[c[0], c[1], z - 1]; near = s.near[:, c[0], c[1], z - 1].T * s.px + s.lo[:2]; to = np.where(ok[:, None], aim, near); w = to - xy; l = np.linalg.norm(w, axis=1); far = l > s.step * 1.05
            keep, spots = [], []
            for q, a in enumerate(act):
                t = xy[q] + w[q] * min(1, s.step / max(l[q], 1e-9))
                if far[q]:   # no way to the plate from here (yet): go on while there is room, else stand on the part
                    c = cell(t[None])
                    if not s.d[c[0][0], c[1][0], z - 1] > 0: continue
                keep.append(a); spots.append(t)
            spots = np.array(spots).reshape(-1, 2); act = np.array(keep, int); nxt = np.full(len(act), -1); order_ = np.argsort([-long[a] for a in act]) if len(act) else []; tree = cKDTree(spots) if len(act) else None
            for q in order_:
                if nxt[q] >= 0: continue
                a = act[q]; same = [i for i in tree.query_ball_point(spots[q], .8 * s.px) if nxt[i] < 0]; ln = max(long[act[i]] for i in same) + s.px; r = min(s.most, max(s.tip + s.grow * ln, sum(rad[act[i]] ** 3 for i in same) ** (1 / 3))); b = new((*spots[q], s.lo[2] + (z - 1) * s.px), ln, r)
                for i in same: nxt[i] = b; down[act[i]] = b
            act = np.unique(nxt)
        if s.plate:   # whole trees that found no way to the plate go
            root = np.array([k if d < 0 else d for k, d in enumerate(down)])
            while (root[root] != root).any(): root = root[root]
            keep = np.array([nodes[k][2] <= s.floor + 1e-6 for k in root]); new_ = np.cumsum(keep) - 1; t = np.array([i for k, i in of.items() if keep[k]], int); s.tips, s.start, s.pad = s.tips[t], s.start[t], s.pad[t]; down = [int(new_[d]) if d >= 0 else -1 for d, q in zip(down, keep) if q]; nodes, long, rad = ([v for v, q in zip(w, keep) if q] for w in (nodes, long, rad))
        s._stand(nodes, down, long, rad); s.feet = sum(d < 0 and p[2] <= s.floor + .1 for d, p in zip(down, nodes)); s.stands = sum(d < 0 for d in down) - s.feet; s.p, s.down, s.r = np.array(nodes, float).reshape(-1, 3), np.array(down, int), np.array(rad, float)

    def _stand(s, nodes, down, long, rad):
        """Ends above the plate: follow the field straight down to the part or the plate below, by its distance"""
        e = [k for k in range(len(nodes)) if down[k] < 0 and nodes[k][2] > s.floor + 1e-6]
        if not e: return
        p = np.array([nodes[k] for k in e], float); start = p[:, 2].copy(); p[:, 2] -= .8; go = np.ones(len(e), bool)   # leave the surface above first
        for _ in range(200):
            d = s.part(p); go &= (d > .05) & (p[:, 2] > s.floor)
            if not go.any(): break
            p[go, 2] -= np.maximum(d[go] * .95, .05)
        p[:, 2] = np.maximum(p[:, 2], s.floor)
        for q, k in enumerate(e):
            if start[q] - p[q, 2] > .3: nodes.append(tuple(p[q])); down.append(-1); long.append(long[k] + start[q] - p[q, 2]); rad.append(min(s.most, max(rad[k], s.tip + s.grow * long[-1]))); down[k] = len(nodes) - 1

    def _trees(s):
        """Number of the lowest node below every node"""
        root = np.where(s.down < 0, np.arange(len(s.down)), s.down)
        while (root[root] != root).any(): root = root[root]
        return root

    def _thicken(s, sway):
        """How far the top of every tree gives way, as a bent tube with one wall of 0.45 mm; trees that give way too much get thicker towards the bottom"""
        root = s._trees(); s.sway = []; most = 0. if sway is None else float(sway)
        for q in np.unique(root):
            k = np.flatnonzero(root == q); top = k[s.p[k, 2].argmax()]; way = [top]
            while s.down[way[-1]] >= 0: way.append(s.down[way[-1]])
            z = s.p[way, 2]; high = z[0] - z; dz = -np.diff(z); g = (s.p[k, 2].max() - s.p[k, 2]) / max(high[-1], 1e-9)
            def gives(f): r = s.r[way] * (1 + (f - 1) * high / max(high[-1], 1e-9)); i = np.pi / 4 * (r ** 4 - np.maximum(r - .45, 0) ** 4); m = high ** 2 / (2400 * i); return float((dz * (m[1:] + m[:-1]) / 2).sum())
            f = 1.
            if most:
                while gives(f) > most and f < 2: f *= 1.05
            s.sway.append(gives(f)); s.r[k] *= 1 + (f - 1) * g
        s.sway = np.sort(s.sway)[::-1]

    def _balls(s, r):
        """Balls around all tips"""
        from .cad import beams
        n = len(s.tips); return beams(np.r_[s.tips, s.tips - [0, 0, .01]], np.c_[np.arange(n), np.arange(n) + n], float(r))

    def _settle(s, rounds):
        """Smooth the branches and push them off the part, along the gradient of its field"""
        has = s.down >= 0; ups = np.zeros(len(s.p)); np.add.at(ups, s.down[has], 1); fixed = (ups == 0) | (~has & (s.p[:, 2] > s.lo[2] + .5 * s.px)); i, j = np.where(has)[0], s.down[has]
        for _ in range(rounds):
            w = s.r[i]; a, m = np.zeros((len(s.p), 2)), np.zeros(len(s.p)); np.add.at(a, j, w[:, None] * s.p[i, :2]); np.add.at(m, j, w); a[i] += m[i, None].clip(1e-9) * s.p[j, :2]; m[i] += m[i].clip(1e-9); q = s.p.copy(); q[~fixed, :2] = .5 * q[~fixed, :2] + .5 * (a / np.maximum(m, 1e-12)[:, None])[~fixed]
            d = s.part(q); bad = np.where(~fixed & (d < s.r + s.side))[0]
            if len(bad): g = s.part.normals(q[bad])[:, :2]; l = np.linalg.norm(g, axis=1); q[bad, :2] += g / np.maximum(l, .2)[:, None] * np.minimum(s.r[bad] + s.side - d[bad], .5)[:, None]
            for a, b in ((i, j), (j, i)):   # no branch leans further than allowed: pull both ends together
                v = q[i, :2] - q[j, :2]; l = np.linalg.norm(v, axis=1); over = np.maximum(l - s.step * 1.05 * (s.p[i, 2] - s.p[j, 2]) / s.px, 0) / np.maximum(l, 1e-9); mv = np.zeros_like(q[:, :2]); cnt = np.zeros(len(q)); np.add.at(mv, a, (v * over[:, None]) * (-.5 if a is i else .5)); np.add.at(cnt, a, over > 0); q[~fixed, :2] += (mv / np.maximum(cnt, 1)[:, None])[~fixed]
            s.p = q

    def _beams(s):
        """Two sets of beams, so that branches that meet are never in the same one and a smooth union rounds every fork"""
        kind = np.zeros(len(s.p), int); heavy = np.full(len(s.p), -1); i = np.where(s.down >= 0)[0]; i = i[np.argsort(s.r[i])]; heavy[s.down[i]] = i   # the thickest one above goes on in the same set
        for k in np.argsort(s.p[:, 2], kind="stable"):
            if s.down[k] >= 0: kind[k] = kind[s.down[k]] ^ (heavy[s.down[k]] != k)
        e = np.c_[i, s.down[i]]; return [(s.p, e[kind[i] == c], s.r) for c in (0, 1)]

    def _solid(s, blend):
        from .cad import beams
        from .shapes import box
        (p, a, r), (_, b, _) = s._beams(); lo, hi = s.mesh.verts.min(0).astype(float) - 40, s.mesh.verts.max(0).astype(float) + 40; lo[2] = s.floor; k = s.pad > 0; n = int(k.sum())
        if n: q = s.pad[k]; a = np.concatenate([a.reshape(-1, 2), np.c_[np.arange(n), np.arange(n) + n] + len(p)]); p, r = np.concatenate([p, s.tips[k] - q[:, None] * [0, 0, .7], s.start[k]]), np.concatenate([r, q, np.full(n, s.tip)])   # what reaches into the part is cut away with the gap
        if s.foot:   # trees spread at the plate, as far as the part leaves room
            e = np.flatnonzero((s.down < 0) & (s.p[:, 2] <= s.floor + .1)); u = np.minimum(s.foot, s.part(s.p[e] * [1, 1, 0] + [0, 0, s.floor + .2]) - s.r[e] - s.side); e, u = e[u > .3], u[u > .3]; m = len(e)
            if m:   # low caps of 45 degrees, from balls that sit below the plate
                a = np.concatenate([a.reshape(-1, 2) + 2 * m, np.c_[np.arange(m), np.arange(m) + m]]); b = b + 2 * m; low, up = s.p[e].copy(), s.p[e].copy(); low[:, 2] = s.floor - s.r[e] - u; up[:, 2] = s.floor + .5 * u; p, r = np.concatenate([low, up, p]), np.concatenate([2 ** .5 * (s.r[e] + u), s.r[e], r])
        def join(r): t = beams(p, a, r) if len(a) else None; u = beams(p, b, r) if len(b) else None; return u if t is None else t if u is None else t.union(u, smooth=blend) if blend else t | u
        t = inner = join(r)
        if n > 1:   # cavities of cones end halfway to the next one, or they would run together under a roof too wide to print
            from scipy.spatial import cKDTree
            c = r.copy(); c[-2 * n:-n] = np.minimum(q, cKDTree(s.tips[k]).query(s.tips[k], k=2)[0][:, 1] / 2); inner = join(c)
        return t, inner, box(*(hi - lo).tolist()).move(*((hi + lo) / 2).tolist())   # nothing below the plate


def _whole(m):
    """A mesh without crumbs below 1 mm3"""
    from .mesh import Mesh
    r, lab = m.shells(); lab = np.asarray(lab); small = np.flatnonzero(np.asarray(r)[:, 0] < 1.) if len(r) else []; t = m.tris[~np.isin(lab[m.tris[:, 0]], small)]
    if not len(t): return m
    u, i = np.unique(t, return_inverse=True); return Mesh(m.verts[u], i.reshape(-1, 3).astype("u4"), m.h)


def supports(part, angle=45., lean=40., spacing=3.5, tip=.4, pad=2.2, gap=.2, side=.8, most=4., grow=.035, blend=2., wall=None, roof=.8, plate=False, within=None, pixel=None, h=None, contact=.6, foot=3., sway=3.):
    """Tree supports below everything that hangs over, for printing by extrusion of filament. Beta: names and defaults may change; nothing was printed yet.

    angle    how far a surface may lean from upright without support, in degrees
    lean     how far branches may lean, in degrees
    spacing  between the tips, in mm;  tip: radius of a branch at its tip;  pad: radius to which it opens at the part (0: no pads, easier to remove, rougher surface)
    gap      between supports and part, in mm: about one layer;  side: distance that branches keep from the part on their way
    most     largest radius of a branch;  grow: radius added per mm below the tip
    blend    width of the rounding at forks (0: none)
    wall     thickness of the wall of hollow supports, in mm, or a parameter (None: solid). They are open at the plate; what is thinner than two walls stays solid
    roof     thickness of the top of hollow supports below the part, in mm
    contact  height of the dense layer between supports and part, in mm (0: none). Without it the part rests on pads with small gaps between them
    foot     by how much trees spread at the plate, in mm, where the part leaves room (0: not at all)
    sway     by how much the top of a tree may give way when pushed sideways with 1 N, in mm; trees that would give way more get thicker, at most twice as thick (None: as they are). Computed for PLA with one wall
    plate    True: only trees that reach the plate, nothing that stands on the part or is locked in inside it
    within   a body: support only what lies inside it
    pixel, h size of the cells for the search and of the mesh that finds the overhangs, in mm

    The part prints along +z and stands on its lowest point; turn it before. Returns fk.Supports with .body. The branches are laid out for the present values of the parameters: call it again after a change."""
    if not 0 < angle < 90 or not 0 < lean < 70: raise ValueError("angle lies between 0 and 90 degrees, lean between 0 and 70")
    if min(spacing, tip, most) <= 0 or min(gap, side, pad, blend, grow, contact, foot) < 0 or sway is not None and sway <= 0: raise ValueError("spacing, tip, most and sway are above 0, and the other lengths not below")
    if isinstance(wall, (int, float)) and wall <= 0: raise ValueError("wall is above 0, or None for solid supports")
    return Supports(body(part), angle, lean, spacing, tip, grow, max(most, tip), gap, side, pad, blend, plate, None if within is None else body(within), pixel, h, wall, roof, contact, foot, sway)
