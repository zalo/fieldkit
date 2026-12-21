# JavaScript and the viewer

[Documentation](README.md)

`js/` is a library without dependencies. The compiled core `js/fieldkit.wasm` is not in the repository: build it with `python native/make.py wasm`, or take it from the [viewer's site](https://zalo.github.io/fieldkit/js/fieldkit.wasm), where the matching files of the library lie beside it. Library and core check that they belong together when they load.

## JavaScript

The same core as WebAssembly: 1.24 MB, 0.45 MB compressed. It runs in browsers and in Node, on one thread, so use a worker (see `web/src/design/worker.js`).

```js
import * as fk from './js/index.js'
await fk.init()

const file = fk.load(bytes)                                    // Uint8Array or ArrayBuffer of a .3mf
file.params                                                    // { wall: { value, min, max, unit } }; bodies are in file.bodies, what is only shown with them in file.fittings
file.set({ wall: 2 })
const { verts, tris } = file.bodies[0].mesh({ h: .5 })         // typed arrays for a BufferGeometry
const saved = file.save()

const { pos, param, box, gyroid, Body } = fk                   // building works too, with chained methods as in TSL
const tray = box(40, 30, 12, { round: 2 }).shell(param('wall', 1.5)).union(gyroid(8, 1).intersect(box(40, 30, 12)))
const ripple = new Body(pos.z.sub(pos.x.mul(.5).sin()))
```

JavaScript has the solids, booleans, blends, offsets, transforms, minimal surfaces and fields. `study`, `heat` and `effective` work as in Python, with options in an object: `fk.study(part, 'PLA').fix('-x').load('+x', { force: [0, 0, -50] }).solve({ h: 1 })`. `await study.solveAsync({ h: 1 })` gives the same result from the graphics card through WebGPU, and from the processor where there is none; `device` hands it a device of your own. Strut and Voronoi lattices, adaptive surfaces, patterns, optimisation, thickness, previews and STEP import are in Python only; files that use them open and edit normally. `js/library.js` is generated from the Python functions (`python -m fieldkit.library js/library.js`), and a test compares them.

## Drawing on the GPU

`js/gpu.js` draws a design with WebGPU straight from its field, without a mesh. The graph becomes a shader; parameters and the section plane are numbers in it, so moving a slider only draws the next picture.

```text
const tape = body.tape(), view = await FieldView.create(device, tape.gpu())
view.setDomain(lo, hi, reach)               // from body.view(ranges)
view.resize(width, height)
view.setParams([1.2, 9]); view.frame(camera, moving)
view.color, view.depth                      // textures; web/src/design/field.js places them in a three.js scene
await view.pick(x, y); await view.distance(points)
```

* Interval arithmetic marks the blocks that may hold surface; rays skip the others.
* Imported meshes and beams are read from samples while the view moves, and exactly once it stands still. Distances then agree with the core to about 1e-7 of the size.
* The resolution drops while a slow GPU is moving, and 16 pictures are averaged when it rests.
* The viewer falls back to triangles without WebGPU, and "Show mesh" shows what an export would contain.

| 900 x 700 pixels, RTX 4090 | One picture, ms | First picture after a change, ms | Compiling the shaders, ms |
|---|---:|---:|---:|
| Heat exchanger | 0.2 | 2.5 | 65 |
| Bracket from STEP | 0.7 | 2.2 | 69 |
| Machine foot, foam of beams | 1.0 | | 84 |
| Wing with ribs | 1.0 | 2.8 | 142 |
| Prosthetic socket | 1.9 | 2.8 | 169 |
| Soft hand, 2,900 operations per point | 1.0, bent 3.5 | 2.5, bent 4.8 | 506 |

The change includes the way to the card and back. Compilers copy the field to every place that calls it, and their time grows much faster than the text. The hand took 9.4 s to compile while one shader called it five times; now two short shaders do the work side by side. In `min(x, max(box, part))` the part is only computed where its box is nearer than `x`, so give costly parts of a union a simple box.

Meshing the older samples took 160 to 240 ms per change in the browser. No phone has been measured.

Manifold's `level_set` was tried as a faster mesher and is slower here, because it asks for one point at a time on a complete grid. A gyroid in a 41 mm box with 0.5 mm edges took it 949 ms from Python, of which 541 ms were the callbacks, against 14 ms for our mesher, and it rounds sharp edges (0.10 mm off on a box with a hole, against 0.01 mm). Its strength is exact booleans on finished meshes.
