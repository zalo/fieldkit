// Solves the equations of study.js on a graphics card with WebGPU. The grid, the loads and the evaluation stay in the core; only the iteration runs here, and in single precision.
// Rounding does not add up, because the residual is computed afresh twice on the way (`fresh`).
import { shaders, STEPS } from './shaders.js'

const BLOCK = 6144, LOCAL = 11 ** 3 * 12   // bytes of a block of a vector, and of its local copy with one more layer
let own = null
/** The graphics card that studies use unless they are given another device: a promise of { device, name } or of null. */
export const graphics = () => own ??= (async () => {
  try {
    const a = await globalThis.navigator?.gpu?.requestAdapter({ powerPreference: 'high-performance' }); if (!a || a.isFallbackAdapter || a.info?.isFallbackAdapter) return null
    const device = await a.requestDevice({ requiredLimits: { maxStorageBufferBindingSize: a.limits.maxStorageBufferBindingSize, maxBufferSize: a.limits.maxBufferSize } }); device.lost.then(() => { own = null }); return { device, name: nameOf(a.info) }
  } catch { return null }
})()
const nameOf = i => i?.description || [i?.vendor, i?.architecture].filter(Boolean).join(' ') || 'graphics card'

const kits = new WeakMap()
/** The compiled shaders of a device */
const kit = device => { let k = kits.get(device); if (!k) kits.set(device, k = compile(device)); return k }
async function compile(device) {
  const size = device.adapterInfo?.vendor === 'amd' ? 64 : 256, list = await Promise.all(Object.entries(shaders(size)).map(async ([k, code]) => [k, await device.createComputePipelineAsync({ layout: 'auto', compute: { module: device.createShaderModule({ code }) } })])); return Object.fromEntries(list)
}
/** Solves for the right sides `bs` of a Fem after build(), into its slots 0, 1, ... -> true, or false when the card cannot do it or did not get there; what it found is then a first guess for the CPU. */
export async function solveOn(device, fem, bs, o) {
  const levels = fem.levels(), n = levels[0]?.blocks, top = Math.min(device.limits.maxStorageBufferBindingSize, device.limits.maxBufferSize), room = Math.floor(top / ((n + 1) * LOCAL)); if (!levels.length || !room || n > device.limits.maxComputeWorkgroupsPerDimension || levels.some(l => l.cut * 256 > top || l.unknowns ** 2 * 4 > top)) return false
  const P = await kit(device); let s = null, ok = true; device.pushErrorScope('validation'); device.pushErrorScope('out-of-memory')
  try { s = new System(device, P, fem, levels, Math.min(room, bs.length)) } finally { const e = [await device.popErrorScope(), await device.popErrorScope()].find(Boolean); if (e) { s?.destroy(); if (e.constructor.name === 'GPUValidationError') throw new Error(e.message); return false } }
  try { for (let i = 0; i < bs.length; i += s.cases) ok = await s.solve(bs.slice(i, i + s.cases), i, o) && ok } finally { s.destroy() } return ok
}

class System {
  constructor(device, P, fem, levels, cases) {
    const U = GPUBufferUsage, S = U.STORAGE | U.COPY_DST | U.COPY_SRC; Object.assign(this, { device, fem, cases, own: [] })
    const buffer = (size, usage = S) => { const b = device.createBuffer({ size: Math.ceil(size / 4) * 4 || 1024, usage }); this.own.push(b); return b }, filled = (a, usage) => { const b = buffer(a.byteLength, usage); if (a.byteLength) device.queue.writeBuffer(b, 0, a); return b }, uni = a => filled(a, U.UNIFORM | U.COPY_DST)
    const group = (p, i, e) => device.createBindGroup({ layout: P[p].getBindGroupLayout(i), entries: Object.entries(e).map(([binding, b]) => ({ binding: +binding, resource: { buffer: b } })) }), n = levels[0].blocks, vec = () => buffer((n + 1) * BLOCK * cases); this.n = n; this.step = (n + 1) * BLOCK
    const V = levels.map((l, i) => {
      const r = { n: l.blocks, unknowns: l.unknowns, T: buffer((l.blocks + 1) * LOCAL * cases), L: uni(new Float32Array([1 / l.x, 1 / l.y, 1 / l.z, l.volume])) }; for (const k of 'xbrd') r[k] = buffer((l.blocks + 1) * BLOCK * cases); fem.level(i, l, (k, a) => { r[k] = filled(a) })
      const hi = l.top, lo = hi / 30, th = (hi + lo) / 2, de = (hi - lo) / 2, sg = th / de, rn = 1 / (2 * sg - 1 / sg); r.c = [[1 / th, 0, 0, 0], [1 / th, rn / sg, 2 * rn / de, 0]].map(c => uni(new Float32Array(c))); return r   // Chebyshev smoothing as on the CPU, two steps over the range top / 30 .. top
    }), F = V[0], last = V.at(-1), { inv, dof } = fem.inverse(last.unknowns), parts = buffer(n * 4 * cases), Q = this.Q = buffer(STEPS * 4 * cases)
    const app = (l, u) => [P.apply, l.n, group('apply', 0, { 0: l.blocks, 1: l.cells, 2: l.quads, 3: l.springs, 4: l.ghost, 5: l.mats, 6: l.L, 7: l.T }), group('apply', 1, { 0: u })], node = (l, p, e) => [P[p], l.n, group(p, 0, { 0: l.blocks, 1: l.T, 2: l.dinv }), group(p, 1, e)], down = [], up = []
    for (const k of ['p', 'q', 'sol', 'base']) F[k] = vec(); this.hold = [vec(), vec()]; this.F = F
    V.forEach((l, i) => {
      if (i) down.push(node(l, 'restrict', { 0: l.b, 1: V[i - 1].r, 8: V[i - 1].blocks })); if (l === last) return down.push([P.coarse, Math.ceil(l.unknowns / 64), group('coarse', 0, { 0: filled(inv), 1: filled(dof), 2: l.b, 3: l.x, 4: uni(new Uint32Array([l.unknowns, (l.n + 1) * 1536, 0, 0])) })])
      const c = V[i + 1], more = [app(l, l.d), node(l, 'step', { 0: l.x, 1: l.d, 2: l.r, 8: l.c[1] })]; down.push(node(l, 'init', { 0: l.b, 1: l.x, 2: l.d, 3: l.r, 8: l.c[0] }), ...more, app(l, l.x), node(l, 'left', { 0: l.b, 1: l.r })); up.unshift(node(l, 'prolong', { 0: l.x, 1: c.x, 8: c.blocks }), app(l, l.x), node(l, 'again', { 0: l.b, 1: l.x, 2: l.d, 3: l.r, 8: l.c[0] }), ...more)
    })
    const sum = k => [P.reduce, 1, group('reduce', 0, { 0: parts, 1: Q, 2: uni(new Uint32Array([n, k, 0, 0])) })]
    this.iteration = [...down, ...up, node(F, 'dotrz', { 0: F.b, 1: F.x, 2: parts }), sum(0), node(F, 'dir', { 0: F.x, 1: F.p, 9: Q }), app(F, F.p), node(F, 'dotpq', { 0: F.p, 1: F.q, 2: parts }), sum(1), node(F, 'move', { 0: F.p, 1: F.q, 2: F.sol, 3: F.b, 9: Q })]
    this.fresh = this.hold.map(h => [app(F, F.sol), node(F, 'fresh', { 0: F.base, 1: F.b, 2: F.sol, 3: h })])
    this.readers = [0, 1].map(() => buffer(STEPS * 4 * cases, U.MAP_READ | U.COPY_DST)); this.big = buffer(this.step * cases, U.MAP_READ | U.COPY_DST)
  }
  run(pass, list, k) { let was = null; for (const [p, n, ...g] of list) { if (p !== was) pass.setPipeline(was = p); g.forEach((e, i) => pass.setBindGroup(i, e)); pass.dispatchWorkgroups(n, k) } }
  async read(b, k) { const e = this.device.createCommandEncoder(), size = this.step * k; e.copyBufferToBuffer(b, 0, this.big, 0, size); this.device.queue.submit([e.finish()]); await this.big.mapAsync(GPUMapMode.READ, 0, size); const o = new Float32Array(this.big.getMappedRange(0, size).slice(0)); this.big.unmap(); return o }
  /** The same steps and the same end as Fem.solve in native/fk/solve.h. Batches of steps are sent while the one before still runs, short enough for the screen of a phone to stay alive. */
  async solve(bs, slot, { tol = 1e-4, most = 1000 } = {}) {
    const { device, F, Q, step } = this, k = bs.length, QS = STEPS * 4, renew = [1e-2, 1e-4], zero = device.createCommandEncoder(); most = Math.min(most, 1990); for (const v of [F.sol, F.p, Q]) zero.clearBuffer(v); device.queue.submit([zero.finish()]); bs.forEach((b, i) => { device.queue.writeBuffer(F.b, step * i, b); device.queue.writeBuffer(F.base, step * i, b) })
    const R = bs.map(() => ({ seen: 0, energy: 0, first: 0, error: 1, done: false, gain: [] })), wait = [], free = [...this.readers]; let sent = 0, held = 0, batch = 2, last = performance.now()
    while (!R.every(r => r.done)) {
      while (wait.length < 2 && sent < most) {
        const e = device.createCommandEncoder(), p = e.beginComputePass(), worst = Math.max(...R.map(r => r.error)), r = free.pop(); if (held < 2 && worst < renew[held] && renew[held] > tol * .99) this.run(p, this.fresh[held++], k); for (let i = 0; i < batch; i++) this.run(p, this.iteration, k); p.end(); sent += batch
        e.copyBufferToBuffer(Q, 0, r, 0, QS * k); device.queue.submit([e.finish()]); wait.push([sent, r, r.mapAsync(GPUMapMode.READ, 0, QS * k), batch])
      }
      if (!wait.length) break; const [upto, r, m, steps] = wait.shift(); await m; const all = r.getMappedRange(0, QS * k), qs = bs.map((_, i) => new Float32Array(all.slice(QS * i, QS * i + 32 + 8 * upto))); r.unmap(); free.push(r); const t = performance.now(); batch = Math.min(6, Math.max(1, Math.floor(80 * steps / (t - last)))); last = t
      R.forEach((o, i) => { for (; o.seen < upto && !o.done; o.seen++) { const rz = qs[i][8 + 2 * o.seen], g = qs[i][9 + 2 * o.seen]; if (!(rz > 0) || !(g > 0)) { o.done = true; break } o.first = Math.max(o.first, rz); o.gain.push(g); o.energy += g; const d = Math.min(5, o.gain.length); let tail = 0; for (let j = 0; j < d; j++) tail += o.gain[o.gain.length - 1 - j]; o.error = Math.sqrt(tail / o.energy); if ((d === 5 && o.error < tol && rz < tol * tol * Math.max(o.first, o.energy)) || g < 1e-24 * o.energy) o.done = o.good = true } })
    }
    for (const [, r, m] of wait) { await m; r.unmap() } const x = [await this.read(F.sol, k)]; for (let j = 0; j < held; j++) x.push(await this.read(this.hold[j], k))
    return R.map((r, i) => this.fem.take(slot + i, x.map(v => v.subarray(step / 4 * i, step / 4 * i + this.n * BLOCK / 4)), r.seen, r.error) && r.good === true).every(Boolean)
  }
  destroy() { for (const b of this.own) b.destroy() }
}
