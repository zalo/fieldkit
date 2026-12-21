"""Pictures for checking a design without a screen: several views on one sheet, cut views, value colours, and slices."""
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from . import graph as G
from .graph import pos, where, lift

VIEWS = {"iso": ((1, -1.3, .85), (0, 0, 1)), "back": ((-1, 1.3, .85), (0, 0, 1)), "below": ((1, -1.3, -.85), (0, 0, 1)), "front": ((0, -1, 0), (0, 0, 1)), "rear": ((0, 1, 0), (0, 0, 1)), "right": ((1, 0, 0), (0, 0, 1)), "left": ((-1, 0, 0), (0, 0, 1)), "top": ((0, 0, 1), (0, 1, 0)), "bottom": ((0, 0, -1), (0, 1, 0))}
INK, SOFT, PAPER = (28, 30, 34), (110, 116, 126), (250, 250, 248)


def _font(n):
    try: return ImageFont.load_default(n)
    except TypeError: return ImageFont.load_default()
def _view(d, up): z = np.array(d, float); z /= np.linalg.norm(z); x = np.cross(up, z); x /= np.linalg.norm(x); return np.stack([x, np.cross(z, x), z])
def _nice(v): p = 10 ** np.floor(np.log10(v)); return float(max(m * p for m in (1, 2, 5) if m * p <= v))


def _cut(b, cut):
    """The body with the half towards the viewer removed, and its colours: a cut face of a body without colours is orange, otherwise it shows the colour inside"""
    from .shapes import plane
    axis, at = cut if isinstance(cut, (tuple, list)) else (cut, None); i = "xyz".index(axis); e = b.extent(); at = float(e.mean(0)[i]) if at is None else at; keep = plane(axis, at) if axis != "y" else ~plane(axis, at); f = keep.field; return (b & keep), b.color_ if b.color_ is not None else where(b.field < f, lift((.93, .42, .16)), lift((.7, .75, .81)))


def sheet(b, views=("iso", "front", "top", "right"), size=480, h=None, cut=None, field=None, range=None, engine=None):
    from .lattice import colormap
    if isinstance(views, str) or views and not isinstance(views[0], (str, tuple, list)): views = (views,)
    if field is not None:
        f = lift(field); 
        if range is None: m = b.mesh(h, engine=engine); v = b._with(field=f, values=b.values)(m.verts[np.random.default_rng(0).integers(0, len(m.verts), 20000)]); range = (float(np.nanquantile(v, .005)), float(np.nanquantile(v, .995)))
        b = b.color(colormap((f - range[0]) / max(range[1] - range[0], 1e-9)))
    if h is None:   # smaller cells where thin walls would look torn or full of holes
        ex = b.extent(engine); m = b._settled(min(float((ex[1] - ex[0]).max()) / 220, b._cell or 1e9), engine, 1.5e6)[0]; h = m.h
        if not b._cell: w = float(np.quantile(b._through(m, 3000, engine)[1], .05)); h = min(h, max(.7 * w, h * (len(m.tris) / 2e6) ** .5)) if w < h else h
    if cut is not None: b, c = _cut(b, cut); b = b.color(c)
    m = b.mesh(h, engine=engine); lo, hi = m.verts.min(0).astype(float), m.verts.max(0).astype(float); c = (lo + hi) / 2; T = b.tape(engine); half = 0; Ms = []
    for v in views: M = _view(*(VIEWS[v] if isinstance(v, str) else (v, (0, 0, 1) if abs(v[2]) < .999 * np.linalg.norm(v) else (0, 1, 0)))); q = (m.verts - c) @ M.T; Ms.append(M); half = max(half, float(np.abs(q[:, :2]).max()))
    half *= 1.12; n = len(views); W = 1 if n == 1 else 2 if n <= 4 else 3; H = -(-n // W); top = 0; out = Image.new("RGB", (W * size, H * size + 26), PAPER); d = ImageDraw.Draw(out); fo = _font(13)
    for k, (v, M) in enumerate(zip(views, Ms)):
        im, _ = T.render(m.verts, m.tris, M, c, half, size * 2, size * 2, h); a = im.astype(np.float32); a[..., :3] *= a[..., 3:] / 255; a = a.reshape(size, 2, size, 2, 4).mean((1, 3)); al = a[..., 3:] / 255; rgb = a[..., :3] + np.array(PAPER) * (1 - al); x, y = k % W * size, k // W * size; out.paste(Image.fromarray(rgb.clip(0, 255).astype("u1")), (x, y)); d.text((x + 10, y + 8), v if isinstance(v, str) else str(tuple(v)), INK, fo)
        o = np.array([x + 30, y + size - 30.])
        for a, col in enumerate(((200, 60, 50), (60, 150, 60), (50, 90, 200))):
            p = M[:2, a] * (20, -20)
            if np.hypot(*p) > 4: d.line([*o, *(o + p)], col, 2); d.text(tuple(o + p * 1.35 - (4, 8)), "xyz"[a], col, _font(12))
    L = _nice(half * .6); px = L / (2 * half) * size; y = H * size + 13; d.line([10, y, 10 + px, y], INK, 2); d.line([10, y - 4, 10, y + 4], INK, 2); d.line([10 + px, y - 4, 10 + px, y + 4], INK, 2); d.text((18 + px, y - 8), f"{L:g} mm    size {' x '.join(f'{x:.4g}' for x in hi - lo)}" + (f"    colour {range[0]:.3g} to {range[1]:.3g}" if field is not None else ""), INK, fo); return out


def section(b, axis="z", at=None, size=640, path=None, engine=None):
    i = "xyz".index(axis); e = b.extent(engine); at = float(e.mean(0)[i]) if at is None else float(at); u, v = [(1, 2), (0, 2), (0, 1)][i]; L = float((e[1] - e[0])[[u, v]].max()) * 1.06; c = e.mean(0); n = size * 2; g = (np.arange(n) + .5) / n * L - L / 2; P = np.empty((n, n, 3), "f4"); P[..., i] = at; P[..., u] = c[u] + g; P[..., v] = (c[v] - g)[:, None]; d = b(P, engine); px = L / n
    area = float(np.clip(.5 - d / px, 0, 1).sum() * px * px); s = _nice(L / 12); band = np.abs((np.abs(d) / s + .5) % 1 - .5) * s; t = np.clip(band / px - .6, 0, 1)[..., None]; base = np.where((d < 0)[..., None], np.array((58, 92, 140.)), np.array((236, 238, 240.))); line = np.where((d < 0)[..., None], np.array((94, 130, 178.)), np.array((208, 213, 219.))); im = line + (base - line) * t; edge = np.clip(np.abs(d) / px - 1.2, 0, 1)[..., None]; im = np.array(INK) + (im - np.array(INK)) * edge; im = Image.fromarray(im.reshape(size, 2, size, 2, 3).mean((1, 3)).clip(0, 255).astype("u1")); q = ImageDraw.Draw(im); q.text((10, 8), f"{axis} = {at:.4g}    area {area:.5g} mm2    lines every {s:g} mm", INK, _font(13))
    if path: im.save(path)
    return {"area": area, "at": at, "image": im}
