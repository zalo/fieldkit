"""Makes the pictures in docs/images, still and moving, for README, guide and website.

    python tools/pictures.py                          all of them, in the standard browser
    python tools/pictures.py --cdp http://localhost:9222     in a tab of a running Chrome that was started with --remote-debugging-port=9222
    python tools/pictures.py cooler drone             only these
    python tools/pictures.py --sheets /tmp/look       and sheets with several frames of each picture on a light and a dark ground, for checking

The pictures come from the field itself, through js/gpu.js, the renderer of the viewer: needs js/fieldkit.wasm and a browser with WebGPU and a graphics card. The frames have no background, so they suit light and dark pages.
Samples are read from web/public/designs, or made there by examples/web_samples.py when they are missing. Delete a file there, or use --fresh, when its sample has changed."""
import argparse, functools, http.server, io, json, math, os, subprocess, sys, tempfile, threading, urllib.request, webbrowser
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "python")); import fieldkit as fk   # noqa: E402
OUT, DESIGNS = ROOT / "docs/images", ROOT / "web/public/designs"; FOV = 22.; MOST = 1.5e6   # bytes for one moving picture
BLUE, ORANGE = (.27, .52, .78), (.92, .46, .13)


# --- parts that are not samples of the viewer
def cooler():
    """The first part of docs/getting-started.md"""
    wall, cell = fk.param("wall", 1.2, min=.6, max=3, unit="mm"), fk.param("cell", 9, min=5, max=16, unit="mm"); case = fk.box(60, 40, 20, round=4); return (case.shell(wall) | (fk.gyroid(cell, .8) & case)).subtract(fk.cylinder(5, 30), round=1).named("Cooler")


def halves():
    """A pod with a gyroid wall, cut by fk.split"""
    pod = fk.ellipsoid(62, 30, 30); skin = pod & ~pod.offset(-9); light = skin & fk.gyroid(13, 1.4); s = fk.split(light, fk.plane("x", 0), within=skin, clearance=.2); g = fk.param("apart", 0, min=0, max=40, unit="mm")
    way = [.5 if p.measure(3)["centroid"][0] > 0 else -.5 for p in s]; return (s[0].move(g * way[0], 0, 0).color(BLUE) | s[1].move(g * way[1], 0, 0).color(ORANGE)).named("Pod in two prints")


def sample(name):
    """A sample of the viewer, made first if its file is missing"""
    f = DESIGNS / f"{name}.3mf"
    if not f.exists(): subprocess.run([sys.executable, ROOT / "examples/web_samples.py", DESIGNS, name], check=True, env=os.environ | {"PYTHONPATH": str(ROOT / "python")})
    return fk.load(f)[0]


def loaded():
    """The lightweight bracket held at its two bolt holes, with 400 N of belt tension in the motor bore, coloured by the stress in the lattice itself"""
    part = fk.step(ROOT / "examples/step/machined_bracket.step"); r = fk.study(sample("bracket"), "AlSi10Mg").fix((part, [49, 54])).load((part, 20), force=(0, -283, 283), bearing=True).solve(); most = .1 * 92 / r.deflection
    return r.deformed(fk.param("deform", round(most / 2, -1), min=0, max=round(most, -1), unit="x")).named("Bracket under load")


def contour():
    """The same cubic lattice on the same freeform face, twice. Blue: a straight grid, cut off by the shape. Orange: cells made with cells_on, whose rows follow the face"""
    import build123d as bd
    f = lambda x, y: 8 * math.sin(x / 70 * 2.1 * math.pi + .5) * math.cos(y / 50 * .8 * math.pi) + 3 * math.sin(y / 50 * math.pi); line = lambda n, w: [w * (i / (n - 1) - .5) for i in range(n)]
    top = bd.Face.make_surface_from_array_of_points([[bd.Vector(x, y, f(x, y)) for y in line(9, 50)] for x in line(13, 70)]); block = (bd.Part() + bd.Solid.extrude(top, bd.Vector(0, 0, -40))) & bd.Box(200, 200, 40).move(bd.Location((0, 0, 4))); size = (7, 7, 5)
    part = fk.cad(block, name="block").color((.3, .35, .41)); cells = fk.cells_on(max((g for g in block.faces() if g.geom_type == bd.GeomType.BSPLINE), key=lambda g: g.area), size, layers=2, side="out")
    follows, straight = part | fk.strut_lattice("cubic", cells.unclipped(), .55).color(ORANGE), part | (fk.strut_lattice("cubic", size, .55) & cells.solid).color(BLUE); return (straight.move(-41, 0, 0) | follows.move(41, 0, 0)).connected(.4, keep=2).named("Straight grid, and following the face")


# --- what is shown. at: angle around the part and height of the eye in degrees; t runs from 0 to 1 over a moving picture and ends where it began
def swing(t, lo, hi): return lo + (hi - lo) * (.5 - .5 * math.cos(2 * math.pi * t))
def ease(t, a, b): q = min(1, max(0, (t - a) / (b - a))); return q * q * (3 - 2 * q)
def hold(t, lo, hi):   # like swing, but it rests at both ends
    q = .5 - .5 * math.cos(2 * math.pi * t); return lo + (hi - lo) * min(1, max(0, (q - .06) / .88))


TILE = (560, 420)
STILLS = {   # name: (design, options)
    n: (n, dict(size=TILE) | o) for n, o in dict(
        insole=dict(at=(-62, 48)), pads=dict(at=(-62, 48)), shoe=dict(at=(-48, 26)), sole=dict(at=(-50, 48)), fan=dict(at=(-50, 58)), trees=dict(at=(-60, 12)), socket=dict(at=(-60, 24)), cover=dict(at=(-50, 12)), brace=dict(at=(-52, 26)), knee=dict(at=(-60, 14)), finger=dict(at=(-50, 22)), hand=dict(at=(-72, 18)), fibres=dict(at=(-55, 28)),
        drone=dict(at=(-58, 32), fit=dict(block=100)), bike=dict(at=(-62, 14)), saddle=dict(at=(-52, 34)), wing=dict(at=(-76, 20)), bracket=dict(at=(-62, 22), cut=("y", .07)), bends=dict(at=(-55, 30)), damper=dict(at=(-52, 20), set=dict(open=0)), silencer=dict(at=(-72, 24), set=dict(open=170)), foot=dict(at=(-55, 16)), exchanger=dict(at=(-55, 28), cut=("y", .5)), mouse=dict(at=(-50, 34)), armadillo=dict(at=(-70, 12)),
    ).items()
} | {"contour": (contour, dict(size=TILE, at=(-62, 34))), "cooler": (cooler, dict(size=(720, 420), at=(-62, 26), cut=("y", .5))), "social": ("bends", dict(size=(1280, 640), at=(-55, 26), margin=.08, ground=(20, 23, 26)))}   # social: for links to the site, and Settings > Social preview on GitHub
MOVING = {   # name: (design, seconds, options of the picture at time t)
    "turntable": ("bends", 5., lambda t: dict(size=(720, 390), at=(-55 + 360 * t, 26))),
    "shaped": ("drone", 5., lambda t: dict(size=TILE, at=(-58, 32), set=dict(block=hold(t, 100, 0)), fit=dict(block=100))),   # the same view as the still picture `drone`
    "carved": ("bike", 5., lambda t: dict(size=TILE, at=(-62, 14), set=dict(block=hold(t, 100, 0)), fit=dict(block=100))),
    "grip": ("hand", 4., lambda t: dict(size=TILE, at=(-58, 16), set=dict(pull=hold(t, 0, 12)), fit=dict(pull=0))),
    "cells": ("bracket", 4., lambda t: dict(size=TILE, at=(-62, 22), cut=("y", .07), set=dict(cell=swing(t, 20, 8)))),
    "section": ("exchanger", 5., lambda t: dict(size=TILE, at=(-55, 28), cut=("y", hold(t, 0, .8)))),
    "seam": (halves, 6., lambda t: dict(size=(680, 340), at=(-57 - 66 * (ease(t, .2, .5) - ease(t, .7, 1)), 18), set=dict(apart=40 * (ease(t, 0, .2) - ease(t, .5, .7))), fit=dict(apart=40))),   # open, look at the other side, close, look back
    "load": (loaded, 3., lambda t: dict(size=TILE, at=(-55, 26), set=dict(deform=swing(t, 0, 1)), share=True)),
}
FPS = 20


def frames(design, body, moving, what):
    """What the browser is told: one camera, cut and set of parameters per frame"""
    n = round(moving * FPS) if moving else 1; opts = [dict(margin=.03) | what(i / n) for i in range(n)]; W, H = opts[0]["size"]; ps = body.params
    full = opts[0].get("fit") or {}; b = body.set(**full) if full else body; v = _surface(b); lo, hi = v.min(0), v.max(0); slope = math.tan(math.radians(FOV / 2)); target = (lo + hi) / 2; r = np.linalg.norm(hi - lo) / 2; far = r / slope; turning = len({o["at"] for o in opts}) > 1
    def axes(at): a, e = map(math.radians, at); back = np.array([math.cos(a) * math.cos(e), math.sin(a) * math.cos(e), math.sin(e)]); right = np.array([-math.sin(a), math.cos(a), 0]); return right, np.cross(back, right), back
    def plane(o):   # the part between the eye and the plane goes away
        if "cut" not in o: return None
        B, k = axes(o["at"])[2], "xyz".index(o["cut"][0]); s = 1 if B[k] > 0 else -1; return [*(s * float(k == j) for j in range(3)), s * (hi if s > 0 else lo)[k] - (hi - lo)[k] * o["cut"][1] + (1e-3 if o["cut"][1] > 0 else 1e3)]
    views = [axes(at) for at in sorted({o["at"] for o in opts})]; planes = [plane(o) for o in opts]
    if len(opts) == 1 and planes[0]: v = v[v @ planes[0][:3] < planes[0][3] + r * .02]; target = (v.min(0) + v.max(0)) / 2
    for _ in range(12):   # move and size the view until the part just fits, in all frames alike
        x, y = [], []
        for R, U, B in views: q = v - target; d = far - q @ B; x += [(q @ R / d / slope * H / W).min(), (q @ R / d / slope * H / W).max()]; y += [(q @ U / d / slope).min(), (q @ U / d / slope).max()]
        R, U, B = views[0]; mx, my = (min(x) + max(x)) / 2, (min(y) + max(y)) / 2; target = target + ((0 if turning else R * mx * W / H) + (np.array([0, 0, 1.]) if turning else U) * my) * slope * far; far *= max((max(x) - min(x)) / 2 + (abs(mx) if turning else 0), (max(y) - min(y)) / 2) / (1 - opts[0]["margin"] * 2)
    out = []
    for o, cut in zip(opts, planes): out.append({"eye": (target + axes(o["at"])[2] * far).tolist(), "target": target.tolist(), "fov": FOV, "near": max(far - 2 * r, far * .02), "far": far + 3 * r, "set": {k: ps[k]["min"] + (ps[k]["max"] - ps[k]["min"]) * x if o.get("share") else x for k, x in o.get("set", {}).items()}, "plane": cut})
    return {"design": design, "width": W, "height": H, "iso": 10 ** math.floor(math.log10(r / 8)), "frames": out}


def _surface(b): m = b.mesh(float(np.ptp(np.array(b.box(), float), axis=0).max()) / 70); return np.asarray(m.verts, float)[:: max(1, len(m.verts) // 20000)]


PAGE = """<!doctype html><meta charset="utf-8"><title>fieldkit pictures</title><body style="font:14px system-ui"><p id="p">Starting</p><script type="module">
import * as fk from '/js/index.js'; import { FieldView, lookAt } from '/js/gpu.js'
const say = s => { document.getElementById('p').textContent = s }, post = (u, b) => fetch(u, { method: 'POST', body: b })
try {
  await fk.init(); const a = await navigator.gpu?.requestAdapter({ powerPreference: 'high-performance' }); if (!a) throw new Error('this browser has no WebGPU')
  const L = a.limits, dev = await a.requestDevice({ requiredFeatures: a.features.has('timestamp-query') ? ['timestamp-query'] : [], requiredLimits: Object.fromEntries(['maxBufferSize', 'maxStorageBufferBindingSize', 'maxStorageBuffersPerShaderStage', 'maxComputeWorkgroupStorageSize', 'maxComputeInvocationsPerWorkgroup'].map(k => [k, L[k]])) }); dev.addEventListener('uncapturederror', e => post('/error', e.error.message))
  const srgb = new Uint8Array(4097).map((_, i) => { const x = i / 4096; return Math.round(255 * (x <= .0031308 ? 12.92 * x : 1.055 * x ** (1 / 2.4) - .055)) }), F16 = new Float32Array(65536).map((_, h) => { const e = h >> 10 & 31, m = h & 1023; return (h & 32768 ? -1 : 1) * (e ? e === 31 ? 0 : 2 ** (e - 15) * (1 + m / 1024) : 2 ** -14 * m / 1024) })
  for (const job of await (await fetch('/jobs')).json()) {
    const D = fk.load(await (await fetch(`/design/${job.name}`)).arrayBuffer()), all = [...D.bodies, ...D.fittings].reduce((x, y) => x.union(y)), spans = Object.fromEntries(Object.entries(D.params).map(([k, p]) => [k, [p.min ?? p.value, p.max ?? p.value]])), { width: W, height: H } = job
    D.set(job.frames[0].set); let d = all.view(spans, true); const names = all.tape().info.params.map(p => p.name), view = await FieldView.create(dev, d.shape); view.setDomain(d.lo, d.hi, d.reach); view.resize(W, H); await view.ready
    const row = Math.ceil(W * 8 / 256) * 256, read = dev.createBuffer({ size: row * H, usage: GPUBufferUsage.COPY_DST | GPUBufferUsage.MAP_READ }); let last = job.frames[0].set
    for (let i = 0; i < job.frames.length; i++) {
      const f = job.frames[i], cam = { ...lookAt(f.eye, f.target, f.fov, W / H, f.near, f.far), plane: f.plane ?? undefined, iso: job.iso }; say(`${job.name}: ${i + 1} of ${job.frames.length}`)
      if (JSON.stringify(f.set) !== JSON.stringify(last)) { last = f.set; D.set(f.set); if (!d.fixed) { d = all.view(spans, false); view.setDomain(d.lo, d.hi, d.reach) } } view.setParams(names.map(n => D.params[n].value)); view.touch()
      while (view.busy || view.samples < job.samples) { view.frame(cam); await dev.queue.onSubmittedWorkDone() }
      const e = dev.createCommandEncoder(); e.copyTextureToBuffer({ texture: view.color }, { buffer: read, bytesPerRow: row }, [W, H]); dev.queue.submit([e.finish()]); await read.mapAsync(GPUMapMode.READ); const h = new Uint16Array(read.getMappedRange()), o = new Uint8Array(W * H * 4)
      for (let y = 0, q = 0; y < H; y++) for (let x = 0, k = y * row / 2; x < W; x++, k += 4, q += 4) { const A = F16[h[k + 3]]; if (A > 0) { for (let c = 0; c < 3; c++) o[q + c] = srgb[Math.round(Math.min(1, F16[h[k + c]] / A) * 4096)]; o[q + 3] = Math.round(Math.min(1, A) * 255) } } read.unmap(); await post(`/frame/${job.name}/${i}`, o)
    }
    read.destroy(); view.destroy(); await post(`/ready/${job.name}`, '')
  }
  await post('/done', ''); say('Done')
} catch (e) { say(e.message); await post('/error', e.stack ?? String(e)) }
</script>"""


class Studio(http.server.BaseHTTPRequestHandler):
    def log_message(s, *a): pass
    def reply(s, data, kind="application/octet-stream", code=200): s.send_response(code); s.send_header("Content-Type", kind); s.send_header("Content-Length", str(len(data))); s.send_header("Cache-Control", "no-store"); s.end_headers(); s.wfile.write(data)
    def do_GET(s):
        p, w = s.path.split("?")[0], s.server.work
        if p == "/": s.reply(PAGE.encode(), "text/html; charset=utf-8")
        elif p == "/jobs": s.reply(json.dumps([{"name": n} | j for n, j in w["jobs"].items()]).encode(), "application/json")
        elif p.startswith("/design/"): s.reply(w["files"][p[8:]].read_bytes())
        elif p.startswith("/js/") and (f := ROOT / "js" / p[4:]).resolve().parent == ROOT / "js" and f.is_file(): s.reply(f.read_bytes(), "text/javascript" if f.suffix == ".js" else "application/wasm")
        else: s.reply(b"", code=404)
    def do_POST(s):
        data = s.rfile.read(int(s.headers.get("Content-Length", 0))); _, kind, *rest = s.path.split("/"); w = s.server.work
        if kind == "frame": w["frames"][rest[0]][int(rest[1])] = data
        elif kind == "ready": w["ready"](rest[0])
        elif kind == "error": w["error"] = data.decode(); w["end"].set()
        elif kind == "done": w["end"].set()
        s.reply(b"")


def encode(name, raw, W, H, fps):
    """The smallest loss that fits the limit, as WebP. (bytes, quality)"""
    ims = [Image.frombytes("RGBA", (W, H), r) for r in raw]
    for q in (90,) if len(ims) == 1 else (80, 72, 64, 56, 48, 40, 32):
        f = io.BytesIO(); more = {} if len(ims) == 1 else dict(save_all=True, append_images=ims[1:], duration=[round((i + 1) * 1000 / fps) - round(i * 1000 / fps) for i in range(len(ims))], loop=0, minimize_size=True, allow_mixed=False, kmin=0, kmax=0)
        ims[0].save(f, "WEBP", quality=q, alpha_quality=q, method=6, **more)
        if len(ims) == 1 or f.tell() <= MOST: break
    return f.getvalue(), q


def sheet(path, to):
    """Several frames of a finished file on a light and a dark ground"""
    im = Image.open(path); n = getattr(im, "n_frames", 1); W, H = im.size; pick = sorted({round(i * n / 6) % n for i in range(6)} | {n - 1}); s = Image.new("RGB", (W * len(pick), 2 * H))
    for i, k in enumerate(pick):
        im.seek(k); f = im.convert("RGBA")
        for j, c in enumerate(((255, 255, 255), (13, 17, 23))): g = Image.new("RGBA", f.size, (*c, 255)); g.alpha_composite(f); s.paste(g.convert("RGB"), (i * W, j * H))
    s.thumbnail((2400, 2400)); to.mkdir(parents=True, exist_ok=True); s.save(to / f"{path.stem}.png")


def main():
    a = argparse.ArgumentParser(description=__doc__.split("\n")[0]); a.add_argument("names", nargs="*"); a.add_argument("--cdp"); a.add_argument("--sheets", type=Path); a.add_argument("--fresh", action="store_true"); a.add_argument("--samples", type=int, default=40); a = a.parse_args()
    every = {n: (d, 0, (lambda t, o=o: o)) for n, (d, o) in STILLS.items()} | MOVING; bad = [n for n in a.names if n not in every]
    if bad: raise SystemExit(f"no picture {', '.join(bad)}; there are {', '.join(every)}")
    if not (ROOT / "js/fieldkit.wasm").exists(): subprocess.run([sys.executable, ROOT / "native/make.py", "wasm"], check=True)
    todo = {n: every[n] for n in a.names or every}; need = sorted({d for d, *_ in todo.values() if isinstance(d, str) and (a.fresh or not (DESIGNS / f"{d}.3mf").exists())})
    if need: subprocess.run([sys.executable, ROOT / "examples/web_samples.py", DESIGNS, *need], check=True, env=os.environ | {"PYTHONPATH": str(ROOT / "python")})
    OUT.mkdir(parents=True, exist_ok=True); total = []
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(4) as pool:
        def plan(n):
            d, moving, what = todo[n]; b = d() if callable(d) else None; f = DESIGNS / f"{d}.3mf" if b is None else Path(tmp) / f"{n}.3mf"
            if b is not None: b.save(f)
            else: D = fk.load(f); s = D.bodies + D.fittings; b = s[0] if len(s) == 1 else sum(s[1:], s[0])
            return n, f, frames(d if isinstance(d, str) else n, b, moving, what) | {"samples": a.samples}
        plans = list(map(plan, todo)); work = {"jobs": {n: j for n, _, j in plans}, "files": {n: f for n, f, _ in plans}, "frames": {n: {} for n in todo}, "error": None, "end": threading.Event()}
        def finish(n):
            j, raw = work["jobs"][n], work["frames"].pop(n); W, H = j["width"], j["height"]; f = OUT / f"{n}.webp"; ground = todo[n][2](0).get("ground")
            if ground: g = Image.new("RGBA", (W, H), (*ground, 255)); g.alpha_composite(Image.frombytes("RGBA", (W, H), raw[0])); b = io.BytesIO(); g.convert("RGB").save(b, "PNG", optimize=True); data, q, f = b.getvalue(), "lossless", f.with_suffix(".png")
            else: data, q = encode(n, [raw[i] for i in range(len(raw))], W, H, FPS)
            f.write_bytes(data)
            if a.sheets: sheet(f, a.sheets)
            im = Image.open(f); print(f"{f.name:16} {im.size[0]} x {im.size[1]}, {getattr(im, 'n_frames', 1):3} frames, quality {q}, {len(data) / 1e3:,.0f} KB", flush=True); return len(data)
        work["ready"] = lambda n: total.append(pool.submit(finish, n)); s = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Studio); s.work = work; threading.Thread(target=s.serve_forever, daemon=True).start(); url = f"http://127.0.0.1:{s.server_address[1]}/"; tab = None
        try:
            if a.cdp: tab = json.load(urllib.request.urlopen(urllib.request.Request(f"{a.cdp}/json/new?{url}", method="PUT")))["id"]
            else: print(f"Opening {url}"); webbrowser.open(url)
            while not work["end"].wait(1): pass
        finally:
            if tab: urllib.request.urlopen(f"{a.cdp}/json/close/{tab}").read()
            s.shutdown()
        if work["error"]: raise SystemExit(f"The browser stopped: {work['error']}")
        print(f"{len(total)} pictures, {sum(t.result() for t in total) / 1e6:.1f} MB")


if __name__ == "__main__": main()
