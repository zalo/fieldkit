// The solver on the graphics card against the one in the core. Needs `npm i webgpu`; skipped when there is no GPU.
import test from 'node:test'
import assert from 'node:assert/strict'
import { existsSync, readFileSync } from 'node:fs'
import * as fk from '../index.js'
import { listing } from '../shaders.js'
import { solveOn } from '../solver.js'
await fk.init()
let gpu, device = null; try { const m = await import('webgpu'); Object.assign(globalThis, m.globals); gpu = globalThis.keepGpu = m.create([]); const a = await gpu.requestAdapter({ powerPreference: process.env.GPU ?? 'high-performance' }); if (a) device = globalThis.keepDevice = await a.requestDevice() } catch { /* not installed */ }
const errors = [], skip = device ? false : 'no WebGPU here'; device?.addEventListener('uncapturederror', e => errors.push(e.error.message)); const near = (a, b, e, what) => assert.ok(Math.abs(a / b - 1) <= e, `${what}: ${a} is not within ${100 * e} % of ${b}`)
const parts = {
  beam: () => fk.study(fk.box(60, 8, 8), 'Steel S235', { h: 1 }).fix('-x').load('+x', { force: [0, 0, -100] }),
  lattice: () => fk.study(fk.gyroid(8, 1.2).intersect(fk.box(24)), 'AlSi10Mg', { h: .8 }).fix('-z').load('+z', { force: [30, 0, -200] }),
  'sliding support, own weight': () => fk.study(fk.box(40, 20, 10).subtract(fk.cylinder(4, 30)), 'PLA', { h: 1 }).fix('-x', { axes: 'n' }).fix('-y', { axes: 'n' }).fix('-z', { axes: 'n' }).load('+x', { pressure: -2 }).gravity(),
  'two materials, imposed movement': () => fk.study(fk.box(40, 10, 10), [[fk.box(20, 20, 20).move(-10), 'Steel S235'], [fk.box(20, 20, 20).move(10), 'Al 6061-T6']], { h: 1 }).fix('-x').fix('+x', { move: [.02, 0, .01] }),
}
for (const [name, make] of Object.entries(parts)) test(`graphics card and processor agree: ${name}`, { skip }, async () => {
  const c = make().solve({ check: false }), g = await make().solveAsync({ check: false, device }); assert.deepEqual(errors, []); assert.equal(c.info.solver, 'CPU'); assert.notEqual(g.info.solver, 'CPU', 'the processor had to take over'); assert.ok(g.info.error < 1e-4 && g.info.steps < 2 * c.info.steps + 6, JSON.stringify(g.info))
  near(g.deflection, c.deflection, 1e-3, 'deflection'); near(g.energy, c.energy, 1e-3, 'energy'); near(g.p99, c.p99, 5e-3, 'stress'); near(g.maxStress, c.maxStress, 2e-2, 'highest stress')
})
test('graphics card: with the check on larger cells, and again on the same grid', { skip }, async () => { const s = parts.beam(), a = await s.solveAsync({ device }), b = await s.solveAsync({ device }); assert.ok(a.error.deflection < .01); near(b.deflection, a.deflection, 1e-4, 'deflection'); assert.deepEqual(errors, []) })
test('several right sides at once: each like alone', { skip }, async () => {
  const s = parts.lattice(), [k, g] = s._prepare(.8); s._rhs(k, g); const b = g.rhs(g.levels()[0].blocks * 1536), steps = []; assert.ok(await solveOn(device, g, [b], {})); steps.push(g.info.steps); assert.ok(await solveOn(device, g, [b, b, b], {})); steps.push(g.info.steps); assert.equal(steps[0], steps[1]); for (const i of [0, 1, 2]) assert.ok(g.proves(i, 1e-4), `case ${i}`); assert.deepEqual(errors, [])
})
test('without a card, or with one that is too small, the processor solves', async () => {
  const c = parts.beam().solve({ check: false }), a = await parts.beam().solveAsync({ check: false, device: false }); assert.equal(a.info.solver, 'CPU'); assert.equal(a.deflection, c.deflection)
  const small = { limits: { maxStorageBufferBindingSize: 1e5, maxBufferSize: 1e5, maxComputeWorkgroupsPerDimension: 65535 } }, b = await parts.beam().solveAsync({ check: false, device: small }); assert.equal(b.info.solver, 'CPU'); assert.equal(b.deflection, c.deflection)
  const { warn } = console, said = []; console.warn = t => said.push(t); try { const d = await parts.beam().solveAsync({ check: false, device: { limits: { ...small.limits, maxStorageBufferBindingSize: 1e9, maxBufferSize: 1e9 } } }); assert.equal(d.info.solver, 'CPU'); assert.equal(d.deflection, c.deflection); assert.equal(said.length, 1) } finally { console.warn = warn }
})
test('Python has the same shaders', { skip: !existsSync(new URL('../../python/fieldkit/solver.wgsl', import.meta.url)) }, () => assert.equal(readFileSync(new URL('../../python/fieldkit/solver.wgsl', import.meta.url), 'utf8'), listing(), 'run node js/shaders.js > python/fieldkit/solver.wgsl'))
test.after(() => setTimeout(() => process.exit(process.exitCode ?? 0), 100))
