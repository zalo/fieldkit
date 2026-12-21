import test from 'node:test'
import assert from 'node:assert/strict'
import { existsSync, readFileSync } from 'node:fs'
import * as fk from '../index.js'
await fk.init()
const close = (a, b, e) => assert.ok(Math.abs(a / b - 1) <= e, `${a} is not within ${100 * e} % of ${b}`)

test('a beam bends as in the textbook', () => {
  const r = fk.study(fk.box(60, 8, 8), 'Steel S235', { h: 1 }).fix('-x').load('+x', { force: [0, 0, -100] }).solve(), I = 8 ** 4 / 12, w = 100 * 60 ** 3 / (3 * 210e3 * I) + 100 * 60 / (5 / 6 * 64 * 210e3 / 2.6)
  close(r.deflection, w, .02); close(r.reactions[0][2], 100, .002); close(r.at([0, 0, 3.5]).vonMises[0], 100 * 30 * 3.5 / I, .02); close(r.mass, 60 * 64 * 7.85e-3, 1e-3); assert.ok(r.error.deflection < .01 && r.safety > 3); assert.deepEqual(r.notes, [])
})
test('results are fields that are saved with the design', () => {
  const b = fk.box(30, 6, 6), r = fk.study(b, 'PLA', { h: 1 }).fix('-x').load('+x', { force: [0, 0, -5] }).solve({ check: false }), s = r.deformed(fk.param('deform', 0, { min: 0, max: 20 })), p = [-10, 0, 2.6], v = r.at(p).vonMises[0]
  close(new fk.Body(r.stress).distance(p)[0], v, .03); const c = fk.load(fk.save(s)).bodies[0]; assert.equal(c.params.deform.max, 20); close(c.distance([15, 0, -8])[0], 5, .02); assert.ok(c.set({ deform: 20 }).distance([14.5, 0, -8])[0] < 5 - 10 * r.deflection)
  const wall = fk.ramp(r.stress, 0, r.p99, .5, 2); assert.ok(b.shell(wall).measure().volume < b.measure().volume)
})
test('heat', () => {
  const r = fk.heat(fk.box(10, 10, 40)).hold('-z', 20).load('+z', 10).solve({ h: 1 }); close(r.hottest, 20 + 10 * 40 / (.14 * 100), .01); close(r.flows[0], 10, .005); close(fk.heat(fk.box(10)).cool('+z', 1000, 20).source(5).solve({ h: 1 }).coldest, 20 + 5 / (1e-3 * 100), .01)
})
test('stiffness of a lattice', () => {
  const e = fk.effective(fk.gyroid(8, .8), 8); for (const E of e.E) close(E, 8193, .01); close(e.along([1, 1, 1]), 1 / (e.compliance[0][0] - 2 * (e.compliance[0][0] - e.compliance[0][1] - e.compliance[3][3] / 2) / 3), 5e-3); assert.ok(e.k > 0 && e.k < 140 * e.fill); assert.throws(() => fk.effective(fk.gyroid(8, .8), 7), /repeat/)
  const solid = fk.study(fk.box(16), e.material(), { h: 2 }).fix('-z', { axes: 'z' }).fix([p => p[2] < -7.9 && Math.hypot(p[0], p[1]) < 2]).load('+z', { pressure: 1 }).solve({ check: false }); close(solid.at([4, 4, 7.9]).displacement[2], -16 / e.E[2], .02)
})
test('two materials', () => {
  const r = fk.study(fk.box(40, 10, 10), [[fk.box(20, 20, 20).move(-10), 'Steel S235'], [fk.box(20, 20, 20).move(10), 'Al 6061-T6']], { h: 1 }).fix('-x', { axes: 'n' }).fix('-y', { axes: 'n' }).fix('-z', { axes: 'n' }).load('+x', { force: [1000, 0, 0] }).solve({ check: false }); close(r.at([19.9, 0, 0]).displacement[0], 10 * (20 / 210e3 + 20 / 68.9e3), .02); close(r.mass, 2 * (7.85 + 2.7), .01)
})
test('faces of a CAD part', { skip: !existsSync('web/public/designs/bracket.3mf') }, () => {
  const part = fk.load(readFileSync('web/public/designs/bracket.3mf')).bodies[0]; assert.throws(() => fk.study(part).fix([part, 9999]).load('+z', { pressure: 1 }).solve({ h: 4 }), /has faces 0 to/)
  const r = fk.study(part, 'AlSi10Mg', { h: 3 }).fix('-z').load([part, [0, 1, 2, 3, 4, 5, 6]], { pressure: .1 }).solve({ check: false }); assert.ok(r.maxStress > 0 && r.deflection > 0)
})
test('mistakes are explained', () => {
  assert.throws(() => fk.study(fk.box(10).union(fk.box(10).move(30)), 'PLA').fix('-x').load('+x', { force: [0, 0, -1] }).solve({ h: 1 }), /loose piece/)
  const b = fk.box(10); assert.throws(() => fk.study(b).load('+z', { force: [0, 0, 1] }).solve(), /not held anywhere/); assert.throws(() => fk.study(b).fix('-z', { axes: 'z' }).load('+z', { force: [0, 0, 1] }).solve(), /can still (move|turn)/); assert.throws(() => fk.study(b).fix('-z').solve(), /no load/)
  assert.throws(() => fk.study(b, 'unobtainium'), /unknown material/); assert.throws(() => fk.study(b).fix('down').load('+z', { pressure: 1 }).solve(), /not a side/); assert.throws(() => fk.study(b).fix(fk.box(1).move(50)).load('+z', { pressure: 1 }).solve(), /no surface/)
})
test('fields from data', () => {
  const n = 1500, p = Float64Array.from({ length: 3 * n }, () => Math.random() * 20 - 10), v = Float64Array.from({ length: n }, (_, i) => 3 + p[3 * i] - 2 * p[3 * i + 2]), f = fk.fieldFromPoints(p, v), at = new fk.Body(f).distance([1, 2, 3, -4, 0, 5]); assert.ok(Math.abs(at[0] + 2) < .05 && Math.abs(at[1] + 11) < .05)
  const g = fk.fieldFromGrid(Float32Array.of(0, 1, 2, 3, 4, 5, 6, 7), [2, 2, 2], [0, 0, 0], [1, 1, 1]); assert.ok(Math.abs(new fk.Body(g).distance([.5, .5, .5])[0] - 3.5) < 1e-3)
})
