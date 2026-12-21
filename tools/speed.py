"""Times of a typical design loop, natively and in WebAssembly (node), as a Markdown table:   PYTHONPATH=python python tools/speed.py"""
import json, os, subprocess, tempfile, time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]; tmp = Path(tempfile.mkdtemp()); os.environ["FIELDKIT_CACHE"] = str(tmp / "cache")
import fieldkit as fk
from fieldkit import source

rows = []
def ms(f, n=5, fresh=lambda: None):
    t = []
    for _ in range(n): a = fresh(); s = time.perf_counter(); r = f(a) if a is not None else f(); t.append(1e3 * (time.perf_counter() - s))
    return sorted(t)[n // 2], r
def row(name, native, web=None): rows.append((name, native, web)); print(f"{name:60} {native:9.1f} {'' if web is None else f'{web:9.1f}'}", flush=True)


f = ROOT / "examples/step/machined_bracket.step"; t, part = ms(lambda: fk.step(f), 1); row("Import a STEP part (`machined_bracket`), first time", t); row("The same again, from the cache", ms(lambda: fk.step(f))[0])
row("Build its bricks, once", ms(lambda: fk.sources(part)[0].bricks(), 1)[0]); wall = fk.param("wall", 2., min=1, max=5); cell = fk.param("cell", 9., min=5, max=16)
imported = (part.shell(wall) | (fk.gyroid(cell, 1.) & part)).named("imported"); case = fk.box(92, 66, 74, round=6); plain = (case.shell(wall) | (fk.gyroid(cell, 1.) & case)).named("plain"); web = {}
for n, b in (("plain", plain), ("imported", imported)): fk.save(tmp / f"{n}.3mf", b)
js = """import fs from 'node:fs'; import * as fk from '%s'; await fk.init(); const out = {}, med = (f, n = 5) => { const t = []; for (let i = 0; i < n; i++) { const s = performance.now(); f(i); t.push(performance.now() - s) } return t.sort((a, b) => a - b)[n >> 1] }
for (const n of ['plain', 'imported']) { const d = fs.readFileSync('%s/' + n + '.3mf'), r = out[n] = {}; r.load = med(() => fk.load(d)); const D = fk.load(d), b = D.bodies[0]; b.tape(); b.mesh({ h: 10 }); for (const c of [50, 100, 200]) { r[c] = med(i => b.set({ cell: 9 + i * .01, wall: 2 + i * .01 }).mesh({ h: 92 / c })); r['wall' + c] = med(i => b.set({ wall: 2.2 + i * .1 }).mesh({ h: 92 / c })) } b.set({ wall: 2 }).mesh(); r.save = med(() => D.save({ h: .92 })) } console.log(JSON.stringify(out))""" % ((ROOT / "js/index.js").as_uri(), tmp)
web = json.loads(subprocess.run(["node", "--input-type=module", "-e", js], capture_output=True, text=True, check=True).stdout)
for n, b, engines in (("plain", plain, ["mesh"]), ("imported", imported, ["mesh", "bricks", "exact"])):
    b.mesh(10.)
    for e in engines:
        k = [0]; b.mesh(10., engine=e)
        def nxt(): k[0] += 1; return b.set(wall=2.2 + .1 * k[0])
        for c in (100, 200): label = "Rounded box" if n == "plain" else f"Imported part, `{e}`"; row(f"{label}: shell + gyroid, change the wall, mesh at {c} cells", ms(lambda q: q.mesh(92 / c, engine=e), fresh=nxt)[0], web[n][f"wall{c}"] if e == "mesh" else None)
data = (tmp / "imported.3mf").read_bytes(); row(f"Open the imported design ({len(data) / 1e6:.1f} MB with mesh and STEP)", ms(lambda: fk.load(data))[0], web["imported"]["load"]); m = imported.mesh(.92); row("Save it, mesh already made at 100 cells", ms(lambda: fk.save(None, imported, h=.92))[0], web["imported"]["save"])
row("Measure it at 200 cells, with error estimate", ms(lambda q: q.measure(.46), fresh=lambda: imported.set(wall=2.))[0]); row("Preview, four views", ms(lambda q: q.preview(), 3, fresh=lambda: imported.set(wall=2.))[0])
fk.use_gpu(False); box, end = fk.box(100, 20, 30), dict(force=(0, 0, -200)); beam = lambda b, h, **k: fk.study(b, "AlSi10Mg").fix("-x").load("+x", **end).solve(h, check=False)
js = """import * as fk from '%s'; await fk.init(); const t = f => { const s = performance.now(); f(); return performance.now() - s }; const b = fk.box(100, 20, 30), g = fk.gyroid(10, 1.2).intersect(b), go = (q, h) => t(() => fk.study(q, 'AlSi10Mg').fix('-x').load('+x', { force: [0, 0, -200] }).solve({ h, check: false })); go(b, 5); console.log(JSON.stringify([go(b, 1.4), go(g, 1.4), t(() => fk.effective(fk.gyroid(8, .8), 8, 'AlSi10Mg'))]))""" % (ROOT / "js/index.js").as_uri()
web = json.loads(subprocess.run(["node", "--input-type=module", "-e", js], capture_output=True, text=True, check=True).stdout); beam(box, 5)
r = []; row("Stress in a solid beam, 22 thousand cells", ms(lambda: r.append(beam(box, 1.4)), 3)[0], web[0]); row("Stress in a gyroid beam at the same cell size", ms(lambda: beam(fk.gyroid(10, 1.2) & box, 1.4), 3)[0], web[1]); row("The same with cells of 0.5 mm, 260 thousand cells", ms(lambda: beam(fk.gyroid(10, 1.2) & box, .5), 1)[0])
row("Stiffness of a lattice, `effective`", ms(lambda: fk.effective(fk.gyroid(8, .8), 8, "AlSi10Mg"), 3)[0], web[2]); t = lambda **k: fk.topology(box, "AlSi10Mg").fix("-x").load("+x", **end).solve(.3, **k)
row("Topology optimisation, 60 thousand cells", ms(lambda: t(h=1), 1)[0]); row("The same, printable without supports", ms(lambda: t(h=1, printed="+z"), 1)[0]); row("Gyroid sized by load, 60 thousand mm3", ms(lambda: fk.grade(box, lambda w: fk.gyroid(8, w), 8, (.6, 3)).fix("-x").load("+x", **end).solve(.35), 1)[0])
row("Adaptive surface, 40 mm cube, cells of 10 mm", ms(lambda: fk.adaptive_surface(fk.box(40, 40, 40), 10), 3)[0]); row("The same, cells of 5 to 13 mm", ms(lambda: fk.adaptive_surface(fk.box(40, 40, 40), fk.ramp(fk.z, -20, 20, 5, 13)), 1)[0]); row("110 openings on a sphere", ms(lambda: fk.openings(fk.sphere(30), 10, 2, depth=6), 3)[0])
card = fk.graphics()
if card:   # the first study also starts the card, so one goes ahead
    lattice = fk.gyroid(10, 1.2) & box; fk.use_gpu(True); beam(lattice, 1); arm = lambda: fk.topology(box, "AlSi10Mg").fix("-x").load("+x", **end).solve(.12, h=(2, 1), gradual=True)
    for name, f in (("Stress in the gyroid beam, 260 thousand cells", lambda: beam(lattice, .5)), ("The same with cells of 0.3 mm", lambda: beam(lattice, .3)), ("Topology optimisation, 60 thousand cells", lambda: t(h=1)), ("The same with 12 % of the space, gradually, at 2 and 1 mm", arm)):
        fk.use_gpu(False); slow = ms(f, 1)[0]; fk.use_gpu(True); row(f"{name}: processor, {card}", slow, ms(f, 1)[0])
print("\n| Step | Python, ms | Browser core, ms |\n|---|---:|---:|"); f2 = lambda v: "" if v is None else f"{v:,.0f}" if v >= 10 else f"{v:.1f}"
for a, b, c in rows: print(f"| {a} | {f2(b)} | {f2(c)} |")
