// Used by tests/test_js.py: reads a 3MF, evaluates it at points, and writes it again.   node roundtrip.mjs in.3mf points.f32 out.3mf values.f32 ['{"wall": 2}']
import fs from 'node:fs'
import * as fk from '../index.js'
await fk.init(); const [, , a, p, o, v, set] = process.argv, d = fk.load(fs.readFileSync(a)); if (set) d.set(JSON.parse(set))
const b = fs.readFileSync(p), pts = new Float32Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.length)), r = d.bodies.map(x => x.distance(pts)); fs.writeFileSync(v, Buffer.concat(r.map(x => Buffer.from(x.buffer))))
fs.writeFileSync(o, d.save()); console.log(JSON.stringify({ params: d.params, notes: d.notes, names: d.bodies.map(b => b.name), step: Object.keys(d.step), box: d.bodies.map(b => b.box()), volume: d.bodies.map(b => b.measure().volume) }))
