import test from 'node:test'
import assert from 'node:assert/strict'
import { createHash } from 'node:crypto'
import * as fk from '../index.js'
await fk.init()
const near = (a, b, e) => assert.ok(Math.abs(a - b) <= e, `${a} is not within ${e} of ${b}`), at = (b, ...p) => b.distance(p.flat())

test('shapes have the right distance and volume', () => {
  assert.deepEqual([...at(fk.box(20, 10, 4), [0, 0, 0], [13, 0, 0], [13, 9, 0])].map(x => +x.toFixed(4)), [-2, 3, 5]); near(at(fk.sphere(5), [0, 0, 9])[0], 4, 1e-6)
  for (const [b, v] of [[fk.box(20, 10, 4), 800], [fk.sphere(5), 4 / 3 * Math.PI * 125], [fk.cylinder(4, 10), Math.PI * 160], [fk.cone(5, 2, 9), Math.PI * 9 * (25 + 10 + 4) / 3], [fk.torus(8, 2), 2 * Math.PI ** 2 * 8 * 4], [fk.rectangle(6, 4).extrude(5), 120], [fk.capsule([0, 0, 0], [0, 0, 6], 2), Math.PI * 4 * 6 + 4 / 3 * Math.PI * 8]]) near(b.measure().volume / v, 1, 5e-3)
})
test('operations', () => {
  const a = fk.box(10), b = fk.sphere(6); near(a.union(b).measure().volume + a.intersect(b).measure().volume, 1000 + 4 / 3 * Math.PI * 216, 6); near(a.subtract(b).measure().volume, 1000 - a.intersect(b).measure().volume, 3)
  near(a.shell(1).measure().volume, 1000 - 512, 2); near(a.move(3, 4, 5).measure().centroid[2], 5, 1e-3); const r = fk.box(20, 4, 4).rotate(90).extent(); near(r[1][1] - r[0][1], 20, 1); near(at(fk.box(20, 4, 4).move(5).rotate(90), [0, 14, 0])[0], -1, 1e-5); near(a.scale(2).measure().volume, 8000, 10)
  near(a.union(fk.box(4, 4, 20), { round: 1 }).measure().volume, 1000 + 160 + 2 * (16 * (1 - Math.PI / 4)), 6); assert.throws(() => a.union(b, { round: 1, smooth: 1 }), RangeError)
  assert.throws(() => a.intersect(fk.box(2).move(30)).mesh(), /empty/); assert.throws(() => fk.gyroid(5, 1).mesh(), /no end/)
})
test('graph rules', () => {
  const p = fk.pos; assert.throws(() => fk.op('dot', p, 1), fk.GraphError); assert.throws(() => p + 1, fk.GraphError); assert.equal(fk.mul(2, 3).node.attrs.value, 6); assert.equal(fk.vec(p.x, p.y, p.z), p)
  const f = fk.fn('wave', { pos: 'vector', k: 'scalar' }, ({ pos, k }) => pos.x.mul(k).sin().add(pos.z)), b = new fk.Body(f(p, fk.param('k', 2))); near(at(b, [.3, 0, 1])[0], Math.sin(.6) + 1, 1e-6); near(at(b.set({ k: 3 }), [.3, 0, 1])[0], Math.sin(.9) + 1, 1e-6); near(at(b, [.3, 0, 1])[0], Math.sin(.6) + 1, 1e-6)
  near(at(new fk.Body(fk.select(fk.lessThan(p.x, 0).or(fk.greaterThan(p.y, 1)), -1, 1)), [1, 2, 0], [1, 0, 0])[0], -1, 0); assert.throws(() => fk.fn('g', { a: 'scalar' }, ({ a }) => a.add(p.x))(1) && new fk.Body(fk.fn('g', { a: 'scalar' }, ({ a }) => a.add(p.x))(1)).tape(), /not one of its inputs/)
})
test('files keep the whole design', () => {
  const wall = fk.param('wall', 1.5, { min: .5, max: 4, unit: 'mm' }), core = fk.sphere(12), red = fk.select(fk.lessThan(fk.pos.z, 0), [1, 0, 0], [0, 0, 1])
  const a = core.shell(wall).union(fk.gyroid(6, .8).intersect(core)).named('ball').color(red).attribute('stiffness', fk.pos.x), b = fk.box(4).move(20).named('cube'), d = fk.load(fk.save([a, b], { title: 'two' })); assert.equal(d.title, 'two'); assert.deepEqual(d.notes, []); assert.deepEqual(d.bodies.map(x => x.name), ['ball', 'cube']); assert.deepEqual(d.params, { wall: { value: 1.5, min: .5, max: 4, unit: 'mm', default: 1.5 } }); assert.deepEqual(Object.keys(d.bodies[0].props), ['stiffness'])
  const p = Float32Array.from({ length: 3000 }, () => Math.random() * 30 - 15), x = a.distance(p), y = d.bodies[0].distance(p); x.forEach((v, i) => near(v, y[i], 1e-5)); assert.deepEqual([...d.bodies[0].colours([0, 0, -1])], [1, 0, 0]); d.set({ wall: 3 }); const e = fk.load(d.save()); assert.equal(e.params.wall.value, 3); const z = a.set({ wall: 3 }).distance(p), w = e.bodies[0].distance(p); z.forEach((v, i) => near(v, w[i], 1e-5))
  const n = fk.load(fk.save(a, { mesh: false })); near(n.bodies[0].distance([0, 0, 11])[0], a.distance([0, 0, 11])[0], 1e-5); assert.equal(n.bodies[0].union(fk.box(3)).mesh().tris.length % 3, 0)
})
test('fittings are kept, but are not part of the design', () => {
  const r = fk.param('r', 5, { min: 3, max: 8 }), d = fk.load(fk.save(fk.sphere(r).named('ball'), { h: .5, fittings: fk.cylinder(1, r.mul(4)).color([.5, .5, .5]).named('axle') })); assert.deepEqual([d.bodies.map(b => b.name), d.fittings.map(b => b.name), Object.keys(d.params)], [['ball'], ['axle'], ['r']])
  d.set({ r: 7 }); const e = fk.load(d.save({ h: .5 })), z = e.fittings[0].distance([0, 0, 13, 0, 0, 15]); assert.ok(z[0] < 0 && z[1] > 0 && e.bodies.length === 1 && e.fittings[0].colour); assert.throws(() => fk.save(fk.sphere(2), { field: false, fittings: fk.sphere(1) }), /field/)
})

test('meshes', () => {
  const m = fk.torus(10, 3).mesh({ h: .4 }), b = fk.mesh(m.verts, m.tris, 'ring'), d = fk.load(fk.save(b.offset(1))); near(d.bodies[0].distance([10, 0, 0])[0], -4, .05); near(d.bodies[0].measure().volume / (2 * Math.PI ** 2 * 10 * 16), 1, .01)
})
test('meshes for slicers show thin walls', () => {
  const b = fk.gyroid(12, .5).intersect(fk.box(60)), torn = b.mesh(), m = b.printMesh(), n = fk.counts(torn)[1]; assert.ok(n > 1000 && m.pieces === 1 && m.crumbs < 5 && m.settled && m.h < torn.h, `${n} crumbs, then ${m.pieces} pieces and ${m.crumbs} crumbs`)
  const thin = fk.gyroid(12, .3).intersect(fk.box(60)).connections(); assert.ok(!thin.settled && !thin.whole && thin.count > 100)   // no mesh of a sensible size shows this wall whole, and that is said
  const two = fk.box(10).union(fk.box(10).move(30)), q = two.printMesh(); assert.equal(q.pieces, 2); assert.ok(q.settled && q.h === two.mesh().h); const s = fk.simplify(q, .02); assert.ok(s.tris.length < q.tris.length / 10); near(fk.mass(s).volume, 2000, 2)
  const g = fk.load(fk.save(fk.gyroid(12, fk.param('wall', .5)).intersect(fk.box(60)))); g.set({ wall: .5001 }); near(g.bodies[0].measure().volume / fk.mass(m).volume, 1, .01)   // measured with cells that suit the walls
  const d = fk.load(fk.save(b)), [e] = d.bodies; assert.equal(fk.pieces(e.stored), 1); near(e.cell, m.h, 1e-6);  assert.deepEqual(e.stored.verts, m.verts); assert.ok(e.connections().whole)
  const z = fk.load(d.save()).bodies[0]; assert.deepEqual(z.stored.tris, m.tris); assert.equal(e.named('x').stored, undefined); assert.equal(e.named('x').cell, e.cell); assert.equal(e.offset(1).cell, undefined)   // the stored mesh is used again only while nothing has changed
})
test('loose pieces are reported', () => {
  const two = fk.box(10).union(fk.box(10).move(30)).union(fk.box(1).move(0, 20)), c = two.connections(), said = []; assert.deepEqual([c.whole, c.count, c.pieces.map(p => p.scrap)], [false, 3, [false, false, true]]); near(c.pieces[2].volume, 1, .02); near(c.pieces[2].centre[1], 20, .05); assert.ok(two.apart(3).connections().whole)
  fk.save(two, { warn: s => said.push(s) }); assert.match(said[0], /3 separate pieces. Loose: 1000 mm3 at \(\S+, \S+, \S+\); 1 mm3/); fk.save(two.apart(3), { warn: s => said.push(s) }); assert.equal(said.length, 1); fk.save(two.apart(4), { warn: s => said.push(s) }); assert.match(said[1], /4 were announced/)
  const d = fk.load(fk.save(two.apart(3))).bodies[0]; assert.equal(d.pieces, 3); assert.equal(d.union(fk.box(1)).pieces, 1)
})
test('progress, and STL in parts', () => {
  const b = fk.box(20, 30, 10).subtract(fk.cylinder(4, 20)), seen = [], m = b.printMesh({ h: .4, tell: s => seen.push(s) }); assert.ok(seen.length > 3 && seen.every(s => s.step === 'mesh' && s.h === .4 && s.done >= 0 && s.done <= 1)); const f = Buffer.concat([...fk.stl(m)]), n = m.tris.length / 3
  assert.equal(f.length, 84 + 50 * n); assert.equal(f.readUInt32LE(80), n); let v = 0; for (let i = 0; i < n; i++) { const p = [0, 1, 2].map(k => [0, 1, 2].map(j => f.readFloatLE(96 + 50 * i + 12 * k + 4 * j))); v += (p[0][0] * (p[1][1] * p[2][2] - p[1][2] * p[2][1]) + p[0][1] * (p[1][2] * p[2][0] - p[1][0] * p[2][2]) + p[0][2] * (p[1][0] * p[2][1] - p[1][1] * p[2][0])) / 6 } near(v, fk.mass(m).volume, .1)
  assert.throws(() => fk.gyroid(4, .5).intersect(fk.box(100)).mesh({ h: .05 }), /million triangles.*browser/)
})
test('broken input gives an error and leaves the core usable', () => {
  assert.throws(() => fk.load(new Uint8Array(100)), fk.FieldkitError); assert.throws(() => fk.load(new Uint8Array(0)), fk.FieldkitError); assert.throws(() => fk.write({ models: 3 }, []), fk.FieldkitError); near(fk.sphere(1).measure({ h: .02 }).volume, 4.18879, .01)
  for (const n of [0, 55, 56, 64, 1000]) { const a = new Uint8Array(n).fill(7); assert.equal(fk.sha256(a.subarray(0, n >> 1), a.subarray(n >> 1)), createHash('sha256').update(a).digest('hex')) }
})
