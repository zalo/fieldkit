"""Layers for machines: contours cut straight from the field, without a mesh in between, so a lattice needs no STL of gigabytes.

    s = part.slices(layer=.04)            # contours of every layer, sharp corners kept
    print(s, s.areas[:5])
    s.save("part.cli")                    # laser and electron beam machines; also .3mf (slice extension), .svg, .zip or a folder of .png masks for resin printers"""
import io, math, zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from . import native as N

N.L.fk_slices.restype = N.L.fk_slices_xml.restype = N.P; N.L.fk_raster.restype = None


class Slices:
    """Contours of a body in layers. z: top of every layer in mm; `loops(k)`: the closed contours of layer k, outlines counter-clockwise, holes clockwise."""
    def __init__(s, body, layer, h, tolerance, engine):
        lo, hi = body.extent(engine); m = body.mesh(engine=engine).verts; lo, hi = np.maximum(lo, m.min(0)), np.minimum(hi, m.max(0)); n = max(1, math.ceil((hi[2] - lo[2]) / layer - 1e-3))
        if n > 200000: raise ValueError(f"{n:,} layers; use a larger layer")
        s.body, s.layer, s.h, s.tolerance, s.lo, s.hi = body, float(layer), float(h), float(tolerance), lo, hi; s.z = lo[2] + layer * np.arange(1, n + 1); mid = np.ascontiguousarray(s.z - layer / 2, "f4"); lo, hi = np.ascontiguousarray(lo - h, float), np.ascontiguousarray(hi + h, float)
        a = N.take(N.check(N.L.fk_slices(body.tape(engine).h, N.ptr(lo), N.ptr(hi), N.ptr(mid), n, N.D(h), N.F(tolerance)))); c = np.frombuffer(a, "u4", n); k = np.frombuffer(a, "u4", int(c.sum()), 4 * n); s.points = np.frombuffer(a, "f4", offset=4 * (n + len(k))).reshape(-1, 2)
        s.first = np.concatenate([[0], np.cumsum(c)]).astype(int); s.start = np.concatenate([[0], np.cumsum(k)]).astype("u4")
    def __len__(s): return len(s.z)
    def loops(s, k): k = range(len(s))[k]; return [s.points[s.start[i]:s.start[i + 1]] for i in range(s.first[k], s.first[k + 1])]
    @property
    def areas(s):
        """Solid area of every layer in mm2"""
        p, n = s.points.astype(float), len(s.points)
        if not n: return np.zeros(len(s))
        q = np.arange(n) + 1; q[s.start[1:].astype(int) - 1] = s.start[:-1]; c = np.concatenate([[0], np.cumsum(p[:, 0] * p[q, 1] - p[q, 0] * p[:, 1])]) / 2; return np.diff(c[s.start[s.first]])
    @property
    def volume(s): """mm3""" ; return float(s.areas.sum() * s.layer)
    def __repr__(s): return f"<{len(s):,} layers of {s.layer:g} mm: {s.first[-1]:,} contours, {len(s.points):,} points, {s.volume:.6g} mm3>"

    def mask(s, k, pixel=.05, size=None):
        """Layer k as an image for a resin printer: 255 solid, 0 empty, grey where the border crosses a pixel. The first row is at the largest y. size: (width, height) in pixels, with the part in the middle."""
        n = np.ceil((s.hi - s.lo)[:2] / pixel).astype(int) + 2 if size is None else np.asarray(size, int); o = (s.lo + s.hi)[:2] / 2 - n * pixel / 2; r = np.empty((n[1], n[0]), "u1"); a, b = s.first[k], s.first[k + 1]; st = np.ascontiguousarray(s.start[a:b + 1]); N.L.fk_raster(N.ptr(s.points), N.ptr(st), N.U64(b - a), N.D(o[0]), N.D(o[1]), N.D(pixel), int(n[0]), int(n[1]), N.ptr(r)); return r[::-1]
    def save(s, path, **k):
        """Write the layers; the ending chooses the format. Returns the number of bytes.

        .cli   Common Layer Interface 2.0, binary, for laser and electron beam machines
        .3mf   a mesh together with the layers, after the 3MF slice extension
        .svg   one drawing with a group for each layer
        .zip or a folder   PNG masks, one per layer: pixel=.05 (mm), size=(width, height) of the display"""
        p = Path(path); e = p.suffix.lower()
        if e == ".cli": data = s._cli()
        elif e == ".3mf": data = s._threemf(**k)
        elif e == ".svg": data = s._svg()
        elif e in (".zip", ""): return s._png(p, e, **k)
        else: raise ValueError(f"unknown ending {e!r}; use .cli, .3mf, .svg, .zip or a folder")
        p.write_bytes(data); return len(data)
    def _cli(s):
        u = min(1e-3, s.tolerance / 2); head = f"$$HEADERSTART\n$$BINARY\n$$UNITS/{u:.8f}\n$$VERSION/200\n$$LABEL/1,{(s.body.name or 'part').encode('ascii', 'replace').decode().replace(',', ' ')}\n$$DIMENSION/{','.join(f'{v:.6f}' for v in (*s.lo, *s.hi))}\n$$LAYERS/{len(s):06d}\n$$HEADEREND"; out = [head.encode()]; f = lambda *v: np.array(v, "<u2").tobytes()   # 127: layer, 130: long polyline (id, direction, count, points) with 32-bit numbers
        q = np.round(s.points / u).astype("<i4")
        if len(q) and np.abs(s.points).max() / u > 2 ** 31 - 1: raise ValueError("the part is too large for this tolerance")
        for i, z in enumerate(s.z):
            out.append(f(127) + np.array(round(z / u), "<f4").tobytes())
            for j in range(s.first[i], s.first[i + 1]): c = q[s.start[j]:s.start[j + 1]]; c = np.concatenate([c, c[:1]]); area = float((s.points[s.start[j]:s.start[j + 1], 0].astype(float) * (np.roll(s.points[s.start[j]:s.start[j + 1], 1], -1).astype(float) - np.roll(s.points[s.start[j]:s.start[j + 1], 1], 1))).sum()); out.append(f(130) + np.array([1, area > 0, len(c)], "<i4").tobytes() + c.astype("<f4").tobytes())
        return b"".join(out)
    def _svg(s):
        lo, hi = s.lo, s.hi; w, h = hi[0] - lo[0], hi[1] - lo[1]; o = [f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:fk="urn:fieldkit:2026" width="{w:.4f}mm" height="{h:.4f}mm" viewBox="0 0 {w:.4f} {h:.4f}">']
        for i, z in enumerate(s.z): o.append(f'<g id="layer{i}" fk:z="{z:.5f}"><path fill-rule="evenodd" d="' + "".join("M" + "L".join(f"{x:.4f} {y:.4f}" for x, y in np.c_[l[:, 0] - lo[0], hi[1] - l[:, 1]]) + "Z" for l in s.loops(i)) + '"/></g>')
        return "\n".join(o + ["</svg>"]).encode()
    def _png(s, path, kind, pixel=.05, size=None, level=3):
        from PIL import Image
        def one(k): f = io.BytesIO(); Image.fromarray(s.mask(k, pixel, size)).save(f, "PNG", compress_level=level); return f.getvalue()
        d = max(4, len(str(len(s)))); total = 0
        if not kind: path.mkdir(parents=True, exist_ok=True); z = None
        else: z = zipfile.ZipFile(path, "w", zipfile.ZIP_STORED)
        with ThreadPoolExecutor() as pool:
            for a in range(0, len(s), 256):
                for k, b in zip(range(a, len(s)), pool.map(one, range(a, min(len(s), a + 256)))): total += len(b); (z.writestr(f"{k + 1:0{d}d}.png", b) if z else (path / f"{k + 1:0{d}d}.png").write_bytes(b))
        if z: z.close(); return path.stat().st_size
        return total
    def _threemf(s, h=None):
        """The mesh is moved so that it stands on z = 0, as the extension wants"""
        from .file import MODEL, ROOT, TYPES, XMLNS, _coarse, _head
        S = "http://schemas.microsoft.com/3dmanufacturing/slice/2015/07"; m = s.body.mesh(h or _coarse(s.body, None)); v = m.verts - np.array([s.lo[0], s.lo[1], s.lo[2]], "f4"); v[:, 2] = np.maximum(v[:, 2], 0); part = "/2D/slices.model"; first = np.ascontiguousarray(s.first, "u4"); text = N.take(N.L.fk_slices_xml(N.ptr(s.points), N.ptr(s.start), N.ptr(first), len(s), N.D(s.lo[0]), N.D(s.lo[1]), N.D(s.layer))).decode()
        x = f'<?xml version="1.0" encoding="UTF-8"?>\n<model xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" xmlns:s="{S}" unit="millimeter" xml:lang="en-US" requiredextensions="s"><resources><s:slicestack id="1" zbottom="0">' + text + "</s:slicestack></resources><build/></model>"
        name = s.body.name or "part"; doc = {"models": [{"path": ROOT, "xmlns": {"s": S}, "required": [], "recommended": ["s"], "attrs": {"unit": "millimeter", "xml:lang": "en-US"}, "metadata": _head(name, None), "resources": [{"kind": "xml", "id": 1, "tag": "s:slicestack", "attrs": {"id": "1", "zbottom": "0"}, "children": [{"tag": "s:sliceref", "attrs": {"slicestackid": "1", "slicepath": part}}]}, {"id": 2, "kind": "mesh", "attrs": {"type": "model", "name": name, "s:slicestackid": "1", "s:meshresolution": "fullres"}, "vertices": 0, "triangles": 1}], "build": [{"objectid": 2}]}],
            "parts": [{"path": part, "data": 2}], "rels": [{"source": "/", "id": "rel0", "type": MODEL, "target": ROOT}, {"source": ROOT, "id": "slices", "type": MODEL, "target": part}], "types": {"defaults": dict(TYPES), "overrides": {}}}
        return N.write(doc, [np.ascontiguousarray(v, "f4"), m.tris, np.frombuffer(x.encode(), "u1")], 6)
