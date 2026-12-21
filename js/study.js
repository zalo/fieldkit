// Will it hold? Stress, deflection and heat in a body, on a grid straight from its field. Mirrors python/fieldkit/study.py; runs on one thread, so use a worker.
//   const r = fk.study(part, 'AlSi10Mg').fix('-z').load('+z', { force: [0, 0, -500] }).solve()
// Units: mm, N, MPa, g/cm3, W, K. Small deflections of elastic material only: no yielding, contact or buckling.
import { Fem, FieldkitError, Leaf, Leaves, Tape, femThin } from './core.js'
import { Value, add, clamp, fn, lift, mix, mul, params } from './graph.js'
import { Body, Source, body } from './design.js'
import { sampled } from './data.js'
import { graphics, solveOn } from './solver.js'

const VOIGT = [[0, 0], [1, 1], [2, 2], [1, 2], [0, 2], [0, 1]], each = f => [0, 1, 2].map(f), num = v => typeof v === 'number', dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2], cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
const pickRows = (a, w, mask) => { let n = 0; for (const m of mask) n += m; const r = new Float64Array(n * w); for (let i = 0, k = 0; i < mask.length; i++) if (mask[i]) { for (let c = 0; c < w; c++) r[k * w + c] = a[i * w + c]; k++ } return r }, sum = a => { let t = 0; for (const x of a) t += x; return t }
/** Eigenvalues (rising) and vectors (rows) of a small symmetric matrix, by Jacobi rotations */
function eigen(A) {
  const n = A.length, a = A.map(r => [...r]), V = a.map((_, i) => a.map((_, j) => +(i === j)))
  for (let s = 0; s < 60; s++) { let off = 0; for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) { off += a[p][q] ** 2; if (Math.abs(a[p][q]) < 1e-300) continue; const t0 = (a[q][q] - a[p][p]) / (2 * a[p][q]), t = Math.sign(t0 || 1) / (Math.abs(t0) + Math.hypot(1, t0)), c = 1 / Math.hypot(1, t), d = t * c; for (let k = 0; k < n; k++) { const x = a[k][p], y = a[k][q]; a[k][p] = c * x - d * y; a[k][q] = d * x + c * y } for (let k = 0; k < n; k++) { const x = a[p][k], y = a[q][k]; a[p][k] = c * x - d * y; a[q][k] = d * x + c * y; const u = V[p][k], v = V[q][k]; V[p][k] = c * u - d * v; V[q][k] = d * u + c * v } } if (off < 1e-26 * sum(a.map((r, i) => r[i] ** 2))) break }
  const o = a.map((_, i) => i).sort((i, j) => a[i][i] - a[j][j]); return { values: o.map(i => a[i][i]), vectors: o.map(i => V[i]) }
}

export class Material {
  /** E: stiffness (MPa), nu: Poisson's ratio, density (g/cm3), strength (MPa), k: heat conduction (W/m K), expansion (1/K). matrix: 36 stiffness values (xx yy zz yz xz xy, MPa) instead of E and nu. */
  constructor(name, { E, nu = .3, density = 1, strength = null, k = null, expansion = 0, matrix = null } = {}) { Object.assign(this, { name, E, nu, density, strength, k, expansion, matrix }) }
  get stiffness() { if (this.matrix) return Float64Array.from(this.matrix.flat()); const { E, nu } = this; if (!(nu >= 0 && nu < .5)) throw new RangeError(`Poisson's ratio has to be at least 0 and below 0.5, not ${nu}`); const l = E * nu / ((1 + nu) * (1 - 2 * nu)), m = E / (2 * (1 + nu)), A = new Float64Array(36); for (let i = 0; i < 3; i++) { for (let j = 0; j < 3; j++) A[6 * i + j] = l; A[7 * i] += 2 * m; A[7 * (i + 3)] = m } return A }
  but(o) { return new Material(this.name, { ...this, ...o }) }
}
// Typical values from data sheets of printed or wrought material. Give your own strength where it matters.
export const MATERIALS = Object.fromEntries(Object.entries({ 'AlSi10Mg': [70e3, .33, 2.68, 230, 140, 21e-6], 'Ti-6Al-4V': [114e3, .34, 4.43, 880, 6.7, 8.6e-6], 'Steel 316L': [190e3, .3, 7.9, 450, 15, 16e-6], 'Steel S235': [210e3, .3, 7.85, 235, 50, 12e-6], 'Al 6061-T6': [68.9e3, .33, 2.7, 276, 167, 23.6e-6], 'CuCrZr': [120e3, .34, 8.9, 300, 320, 17e-6], 'PLA': [3e3, .35, 1.24, 50, .13, 68e-6], 'PETG': [2.1e3, .38, 1.27, 48, .2, 60e-6], 'ABS': [2.2e3, .35, 1.04, 40, .17, 90e-6], 'Nylon PA12': [1.7e3, .39, 1.01, 45, .25, 100e-6] }).map(([n, [E, nu, density, strength, k, expansion]]) => [n, new Material(n, { E, nu, density, strength, k, expansion })]))
export function material(name) {
  if (name instanceof Material) return name; const c = s => String(s).toLowerCase().replace(/[ -]/g, ''), q = c(name), m = Object.values(MATERIALS).find(m => c(m.name) === q) ?? (q.length > 2 && Object.values(MATERIALS).find(m => c(m.name).includes(q)))
  if (!m) throw new RangeError(`unknown material ${name}; known are ${Object.keys(MATERIALS).join(', ')}, or make one with new Material(name, { E, nu })`); return m
}
/** Von Mises stress of flat rows of six stresses */
export const vonMises = s => Float64Array.from({ length: s.length / 6 }, (_, i) => { const [a, b, c, d, e, f] = s.subarray(6 * i, 6 * i + 6); return Math.sqrt(Math.max(.5 * ((a - b) ** 2 + (b - c) ** 2 + (c - a) ** 2) + 3 * (d * d + e * e + f * f), 0)) })
let colour; /** 0: metal grey, .5: orange, 1: dark red */
export const stressColour = t => (colour ??= fn('stress_colour', { t: 'scalar' }, ({ t }) => mix(mix([.62, .68, .74], [.98, .5, .08], clamp(mul(t, 2), 0, 1)), [.5, .01, .02], clamp(add(mul(t, 2), -1), 0, 1))))(t)

const valueAt = (v, p, values) => { if (num(v)) return new Float64Array(p.length / 3).fill(v); return new Body(lift(v), undefined, undefined, { values }).distance(Float32Array.from(p)) }
/** The meshes with numbered faces that a body is made of */
function sources(b) { const r = [], seen = new Set(), go = n => { if (seen.has(n)) return; seen.add(n); const v = n.attrs?.value; if (v instanceof Source && v.faces.length) r.push(v); for (const a of n.args) go(a.node); const f = n.attrs?.fn; if (f && !seen.has(f)) { seen.add(f); if (f.outputs) for (const o of Object.values(f.outputs)) go(o.node); for (const d of f.deps?.values?.() ?? []) fnDeps(d) } }, fnDeps = d => { if (seen.has(d)) return; seen.add(d); if (d instanceof Source) { if (d.faces.length) r.push(d) } else for (const e of d.deps?.values?.() ?? []) fnDeps(e) }; go(b.field.node); return r }

/** Points spread over the surface of a body, each with its area and outward normal, and the choice of regions among them. */
class Skin {
  constructor(b, h) {
    const { verts: V, tris: T } = b.mesh({ h: h / 2 }), t = b.tape(), k = t.info.outputs, big = V.reduce((a, v) => Math.max(a, Math.abs(v)), 0), e = Math.max(1e-3 * h, 2e-6 * big), p = [], nn = [], A = []; this.h = h
    for (let i = 0; i < T.length; i += 3) { const [a, b, c] = each(j => each(q => V[3 * T[i + j] + q])), n = cross(each(q => b[q] - a[q]), each(q => c[q] - a[q])), l = Math.hypot(...n); if (l / 2 > 1e-9 * h * h) { p.push(...each(q => (a[q] + b[q] + c[q]) / 3)); nn.push(...n.map(x => x / l)); A.push(l / 2) } }
    const back = (p, other) => {   // triangles cut across curved faces, and a vertex can overshoot an edge: go back to the surface
      const n = p.length / 3, q = new Float32Array(21 * n), out = new Float64Array(p), g = new Float64Array(3 * n); for (let j = 0; j < 7; j++) for (let i = 0; i < n; i++) for (let c = 0; c < 3; c++) q[3 * (j * n + i) + c] = p[3 * i + c] + (c === (j - 1) % 3 && j ? j < 4 ? e : -e : 0); const d = t.eval(q)
      for (let i = 0; i < n; i++) { const s = each(c => (d[k * ((1 + c) * n + i)] - d[k * ((4 + c) * n + i)]) / (2 * e)), l = Math.hypot(...s), m = Math.min(.2 * h, Math.max(-.2 * h, d[k * i] / Math.max(l, .2))); for (let c = 0; c < 3; c++) { g[3 * i + c] = l > .2 ? s[c] / l : other[3 * i + c]; out[3 * i + c] -= g[3 * i + c] * m } } return [out, g]
    };[this.p, this.n] = back(p, nn); this.a = Float64Array.from(A); this.lo = [Infinity, Infinity, Infinity]; this.hi = this.lo.map(x => -x); const grow = q => { for (let i = 0; i < q.length; i++) { const c = i % 3; if (q[i] < this.lo[c]) this.lo[c] = q[i]; if (q[i] > this.hi[c]) this.hi[c] = q[i] } }; grow(this.p)
    const far = []; for (let i = 0; i < V.length; i += 3) if (each(c => V[i + c] < this.lo[c] || V[i + c] > this.hi[c]).some(Boolean)) far.push(V[i], V[i + 1], V[i + 2]); if (far.length) { const z = new Float64Array(far.length); grow(back(back(far, z)[0], z)[0]) }
    this.size = Math.max(...each(c => this.hi[c] - this.lo[c])); this.count = this.a.length
  }
  _near(verts, tris) { const L = Leaf.mesh(verts, tris, false), all = new Leaves(); all.put('/m', 1, 1, L); const t = new Tape({ models: [{ path: '/m', resources: [{ id: 1, kind: 'mesh' }, { id: 2, kind: 'function', name: 'd', in: [['pos', 'vector']], nodes: [{ op: 'constresourceid', id: 'm', attrs: { value: 1 }, out: [['value', 'resourceid']] }, { op: 'unsignedmesh', id: 'd', in: [['pos', 'vector', 'inputs.pos'], ['mesh', 'resourceid', 'm.value']], out: [['distance', 'scalar']] }], out: [['distance', 'scalar', 'd.distance']] }], build: [] }], parts: [] }, [], { function: 2, outputs: ['distance'], path: '/m' }, all); const d = t.eval(Float32Array.from(this.p)); t.free(); return d }
  /** Mask of the points in a place: '-z' '+x' ... or 'left right front back bottom top', a body that encloses the surface, [part, face number or numbers], a field that is zero there, a function of [x, y, z], or an array of places */
  pick(w) {
    const n = this.count, r = new Uint8Array(n), tol = Math.max(.01 * this.h, 6e-4 * this.size)
    if (typeof w === 'string') {
      let q = w.trim().toLowerCase(); q = { left: '-x', right: '+x', front: '-y', back: '+y', bottom: '-z', top: '+z' }[q] ?? q; if (!/^[+-][xyz]$/.test(q)) throw new RangeError(`${w} is not a side; use -x +x -y +y -z +z or left right front back bottom top`)
      const i = 'xyz'.indexOf(q[1]), s = q[0] === '+' ? 1 : -1; let far = -Infinity, e = s * (s > 0 ? this.hi[i] : this.lo[i]); for (let k = 0; k < n; k++) if (s * this.n[3 * k + i] > .7) far = Math.max(far, s * this.p[3 * k + i]); if (Math.abs(far - e) < .1 * this.h) e = far; for (let k = 0; k < n; k++) r[k] = +(Math.abs(s * this.p[3 * k + i] - e) < .02 * this.h + 1e-6 * this.size && s * this.n[3 * k + i] > .7); return r
    }
    if (w instanceof Body) { const d = w.distance(Float32Array.from(this.p)); return r.map((_, k) => +(d[k] <= 1e-4 * this.h)) }
    if (w instanceof Value) { const d = valueAt(w, this.p); return r.map((_, k) => +(Math.abs(d[k]) < tol)) }
    if (typeof w === 'function') return r.map((_, k) => +!!w([this.p[3 * k], this.p[3 * k + 1], this.p[3 * k + 2]]))
    if (Array.isArray(w) && w.length === 2 && w[0] instanceof Body && !(w[1] instanceof Body)) {
      const s = sources(w[0])[0]; if (!s) throw new RangeError('this body has no numbered faces; they come with 3MF files that were made from a STEP file'); const ids = [w[1]].flat(); if (ids.some(i => !s.faces[i])) throw new RangeError(`${s.name} has faces 0 to ${s.faces.length - 1}`)
      const t = ids.flatMap(i => [...s.tris.subarray(3 * s.faces[i][1], 3 * s.faces[i][2])]), d = this._near(s.verts, Uint32Array.from(t)); return r.map((_, k) => +(d[k] < tol))
    }
    if (Array.isArray(w)) { for (const q of w) this.pick(q).forEach((v, k) => { r[k] |= v }); return r } throw new TypeError("a place is a side such as '-z', a body that encloses the surface, [part, face number], a field or a function of [x, y, z]")
  }
}
const nameOf = w => typeof w === 'string' ? w : w instanceof Body ? w.name ?? 'a region' : 'a region'
/** Cell size: two and a half cells through a typical wall, within limits that suit one thread. */
const auto = b => { const { volume: v, area } = b.measure(); return Math.min(Math.max(2 * v / area / 2.5, Math.cbrt(v / 4e4)), Math.cbrt(v / 1e4)) }

class Base {
  constructor(part, mat, { h, scale } = {}) { this.body = body(part); this.parts = Array.isArray(mat) ? mat.map(([b, m]) => [body(b), material(m)]) : [[null, material(mat)]]; Object.assign(this, { h, stiffer: scale, supports: [], loads: [], _skin: new Map(), _grid: new Map() }) }
  get material() { return this.parts[0][1] }
  _pick(k, w) { const m = k.pick(w); if (!m.some(Boolean)) throw new RangeError(`no surface of the part lies in ${nameOf(w)}; it may have been cut away`); return { p: pickRows(k.p, 3, m), a: pickRows(k.a, 1, m), n: pickRows(k.n, 3, m) } }
  /** Material number at points */
  _which(p) { const n = p.length / 3, r = new Uint16Array(n).fill(this.parts.length - 1), q = Float32Array.from(p); for (let i = this.parts.length - 2; i >= 0; i--) this.parts[i][0].distance(q).forEach((d, k) => { if (d < .5 * (this.h ?? 1)) r[k] = i }); return r }
  _open(h, comps, matrices) {
    let k = this._skin.get(h); if (!k) this._skin.set(h, k = new Skin(this.body, h)); const e = each(c => Math.max(k.hi[c] - k.lo[c], 1e-9)), n = e.map(x => Math.max(1, Math.ceil(x / h - 1e-3))), g = new Fem(this.body.tape(), comps, k.lo, e.map((x, c) => x / n[c]), n.map(x => Math.ceil(x / 8))); g.materials(matrices)
    if (this.parts.length > 1 || this.stiffer !== undefined) { const c = g.cells().centre; g.assign(this.stiffer !== undefined ? valueAt(this.stiffer, c, this.body.values).map(x => Math.max(x, 1e-6)) : null, this.parts.length > 1 ? this._which(c) : null) } return [k, g]
  }
}

export class Study extends Base {
  /** Hold a part of the surface; where: see Skin.pick. axes: directions that are held, 'n' for sliding along the face. move: displacement [x, y, z] that is imposed instead of zero. */
  fix(where, { axes = 'xyz', move } = {}) { if (axes !== 'n' && !/^[xyz]+$/.test(axes)) throw new RangeError(`axes is made of the letters x, y and z, or 'n' for the direction of the surface, not ${axes}`); this.supports.push({ where, axes, move }); this._grid.clear(); return this }
  /** Elastic support: N/mm for the whole region, in every direction */
  spring(where, stiffness) { this.supports.push({ where, axes: 'xyz', stiffness }); this._grid.clear(); return this }
  /** force: total [x, y, z] in N, with bearing: true like a pin that presses into a hole. pressure: MPa, a number or a field. moment: total [x, y, z] in N mm about the middle of the region or the point `about`. */
  load(where, { force, pressure, moment, about, bearing = false } = {}) { if ([force, pressure, moment].filter(v => v !== undefined).length !== 1) throw new RangeError('give one of force, pressure and moment'); this.loads.push({ kind: 'surface', where, force, pressure, moment, about, bearing }); return this }
  /** Own weight, or any steady acceleration, in m/s2 */
  gravity(g = [0, 0, -9.81]) { this.loads.push({ kind: 'gravity', g }); return this }
  /** Forces of a steady rotation */
  spin(rpm, axis = 'z', about = [0, 0, 0]) { this.loads.push({ kind: 'spin', rpm, axis, about }); return this }
  /** Thermal expansion: temperature rise in K, a number or a field */
  heat(rise) { this.loads.push({ kind: 'heat', rise }); return this }

  _prepare(h) {
    if (this._grid.has(h)) return this._grid.get(h); if (!this.supports.length) throw new RangeError('the part is not held anywhere; call fix() first')
    const [k, g] = this._open(h, 3, this.parts.map(p => p[1].stiffness)), held = VOIGT.map(() => Array(6).fill(0)), mid = each(c => (k.lo[c] + k.hi[c]) / 2), R = k.size / 2, near = []
    this.supports.forEach((s, i) => {
      const { p, a, n } = this._pick(k, s.where), c = a.length, A = new Float64Array(6 * c), all = sum(a), f = s.stiffness !== undefined ? s.stiffness / all : 1; let tr = 0; near.push(p)
      for (let j = 0; j < c; j++) {
        const q = A.subarray(6 * j, 6 * j + 6); if (s.axes === 'n') VOIGT.forEach(([x, y], v) => { q[v] = n[3 * j + x] * n[3 * j + y] * a[j] * f }); else for (const x of s.axes) q['xyz'.indexOf(x)] = a[j] * f
        const r = each(v => (p[3 * j + v] - mid[v]) / R), J = [[1, 0, 0, 0, r[2], -r[1]], [0, 1, 0, -r[2], 0, r[0]], [0, 0, 1, r[1], -r[0], 0]], T = [[q[0], q[5], q[4]], [q[5], q[1], q[3]], [q[4], q[3], q[2]]]; tr += q[0] + q[1] + q[2]
        for (let x = 0; x < 3; x++) for (let y = 0; y < 3; y++) if (T[x][y]) for (let u = 0; u < 6; u++) if (J[x][u]) for (let v = 0; v < 6; v++) held[u][v] += J[x][u] * T[x][y] * J[y][v] / all / f
      }
      g.hold(p, A, n, i, s.stiffness !== undefined)
    })
    const { values, vectors } = eigen(held); if (values[0] < 1e-7) { const v = vectors[0].map(Math.abs), turn = Math.max(...v.slice(3)) > .5 * Math.max(...v.slice(0, 3)), w = turn ? v.slice(3) : v.slice(0, 3); throw new RangeError(`the part is not held completely: it can still ${turn ? 'turn about' : 'move along'} ${'xyz'[w.indexOf(Math.max(...w))]}. Add a support or hold more axes`) }
    g.anchor(); g.build(); const r = [k, g, near]; this._grid.set(h, r); return r
  }
  _rhs(k, g) {
    g.clear(); const total = Array(6).fill(0), touched = [], density = this.parts.map(p => p[1].density * 1e-6), values = this.body.values
    for (const l of this.loads) {
      if (l.kind === 'surface') {
        const { p, a, n } = this._pick(k, l.where), c = a.length, f = new Float64Array(3 * c), at = j => each(q => p[3 * j + q])
        if (l.force) { const w = l.bearing ? a.map((x, j) => x * Math.max(-dot(each(q => n[3 * j + q]), l.force), 0)) : a, t = sum(w); if (!(t > 0)) throw new RangeError(`no surface in ${nameOf(l.where)} faces against the force, so nothing can bear it`); for (let j = 0; j < 3 * c; j++) f[j] = w[j / 3 | 0] / t * l.force[j % 3] }
        else if (l.pressure !== undefined) { const v = valueAt(l.pressure, p, values); for (let j = 0; j < 3 * c; j++) f[j] = -n[j] * a[j / 3 | 0] * v[j / 3 | 0] }
        else {
          const all = sum(a), o = l.about ?? each(q => a.reduce((t, x, j) => t + x * p[3 * j + q], 0) / all), I = each(() => [0, 0, 0]); for (let j = 0; j < c; j++) { const r = at(j).map((x, q) => x - o[q]), s = dot(r, r); for (let x = 0; x < 3; x++) for (let y = 0; y < 3; y++) I[x][y] += a[j] * ((x === y ? s : 0) - r[x] * r[y]) }
          const E = eigen(I); if (!(E.values[0] > 1e-10 * E.values[2])) throw new RangeError(`${nameOf(l.where)} is too small or too thin to carry a moment`); const w = [0, 0, 0]; E.vectors.forEach((v, i) => { const s = dot(v, l.moment) / E.values[i]; for (let q = 0; q < 3; q++) w[q] += s * v[q] }); for (let j = 0; j < c; j++) cross(w, at(j).map((x, q) => x - o[q])).forEach((x, q) => { f[3 * j + q] = x * a[j] })
        }
        g.push(p, f); touched.push(p); for (let j = 0; j < c; j++) { const v = each(q => f[3 * j + q]); [...v, ...cross(at(j), v)].forEach((x, q) => { total[q] += x }) }
      } else if (l.kind === 'gravity') g.fill({ force: l.g.flatMap(x => [x, 0, 0, 0]), density })
      else if (l.kind === 'spin') { let a = typeof l.axis === 'string' ? each(i => +('xyz'[i] === l.axis)) : l.axis; const s = Math.hypot(...a); a = a.map(x => x / s); const w = l.rpm * 2 * Math.PI / 60, Q = each(i => each(j => ((i === j) - a[i] * a[j]) * w * w * 1e-3)); g.fill({ force: Q.flatMap(r => [-dot(r, l.about), ...r]), density }) }
      else { const { centre } = g.cells(), v = valueAt(l.rise, centre, values), w = this.parts.length > 1 ? this._which(centre) : null; this.parts.forEach(([, m], i) => g.fill({ eigen: [1, 1, 1, 0, 0, 0].map(x => x * m.expansion), amount: w ? v.map((x, j) => w[j] === i ? x : 0) : v })) }
    }
    this.supports.forEach((s, i) => { if (s.move) g.move(i, s.move.flatMap(x => [x, 0, 0, 0])) }); if (!this.loads.length && this.supports.every(s => !s.move)) throw new RangeError('there is no load; call load(), gravity(), spin() or heat()'); return [total, touched]
  }
  _solve(h, tol) {
    const [k, g, near] = this._prepare(h), r = this._rhs(k, g); g.device = 'CPU'; try { g.solve(0, tol) } catch (e) { return this._softer(e, h, tol) } return this._held(g, [k, g, near, ...r])
  }
  /** Springs alone at the supports: a little softer, but always solvable */
  _softer(e, h, tol) { if (!(e instanceof FieldkitError)) throw e; const [k, g, near] = this._prepare(h); femThin(2); try { g.build() } finally { femThin(.6) } const r = this._rhs(k, g); g.solve(0, tol); return this._held(g, [k, g, near, ...r]) }
  async _solveOn(card, h, tol) {
    const [k, g, near] = this._prepare(h), r = this._rhs(k, g); g.device = 'CPU'; try { if (await solveOn(card.device, g, [g.rhs(g.levels()[0]?.blocks * 1536 || 0)], { tol }) && g.proves(0, tol)) { g.device = card.name; return this._held(g, [k, g, near, ...r]) } } catch (e) { console.warn(`the graphics card did not solve this, so the processor does: ${e.message}`) }
    try { g.solve(0, tol) } catch (e) { return this._softer(e, h, tol) } return this._held(g, [k, g, near, ...r])
  }
  /** A load on a piece that was left out would be lost without a word */
  _held(g, r) { this.loads.filter(l => l.kind === 'surface').forEach((l, i) => { if (!g.eval(0, r[4][i]).some(Number.isFinite)) throw new RangeError(`the load on ${nameOf(l.where)} acts on a loose piece that no support holds: the part is not connected there`) }); return r }
  /** h: cell size in mm (default: about 2.5 cells through a typical wall). check: also solve on cells 1.5 times as large and report how much the answers differ. */
  solve({ h = this.h, check = true, tol = 1e-4 } = {}) { h ??= auto(this.body); const r = new Result(this, h, ...this._solve(h, tol)); if (check) try { r._compare(new Result(this, 1.5 * h, ...this._solve(1.5 * h, tol))) } catch (e) { if (!usual(e)) throw e } return r }
  /** The same on the graphics card, many times faster in a browser; without one, or where it fails, the processor takes over. device: a GPUDevice, false for the processor alone; default: a card of its own. */
  async solveAsync({ h = this.h, check = true, tol = 1e-4, device } = {}) {
    const card = device === false ? null : device ? { device, name: device.adapterInfo?.description || device.adapterInfo?.vendor || 'graphics card' } : await graphics(); if (!card) return this.solve({ h, check, tol })
    h ??= auto(this.body); const r = new Result(this, h, ...await this._solveOn(card, h, tol)); if (check) try { r._compare(new Result(this, 1.5 * h, ...await this._solveOn(card, 1.5 * h, tol))) } catch (e) { if (!usual(e)) throw e } return r
  }
}
const usual = e => e instanceof FieldkitError || e instanceof RangeError

class Fields { _field(f, ch, name, step = this.h) { const t = this.study.body.tape(), k = t.info.outputs; return sampled(f, ch, this.skin.lo, this.skin.hi, step, name, (p, s) => { const d = t.eval(p); return Uint8Array.from({ length: p.length / 3 }, (_, i) => +(d[k * i] < 1.8 * s)) }) } }

/** What a study found: maxStress, freeStress (away from supports and loads), p99, deflection, safety, mass, reactions, energy, error; stress and displacement are fields. */
export class Result extends Fields {
  constructor(study, h, skin, grid, near, total, touched) {
    super(); Object.assign(this, { study, h, skin, grid, info: { ...grid.info, solver: grid.device }, applied: total, error: {}, growth: null, _c: {} }); const { u, s } = this._at(skin.p), vm = vonMises(s).map(x => Number.isFinite(x) ? x : 0), at = i => each(c => skin.p[3 * i + c]), n = vm.length, box = new Map(), q = 2 * h, key = (x, y, z) => `${x},${y},${z}`; let m = 0, d = 0, best = 0
    for (let i = 0; i < n; i++) { if (vm[i] > vm[m]) m = i; const l = Math.hypot(u[3 * i], u[3 * i + 1], u[3 * i + 2]); if (l > best) { best = l; d = i } } Object.assign(this, { maxStress: vm[m], maxStressAt: at(m), deflection: best, deflectionAt: at(d), surface: { points: skin.p, displacement: u, stress: vm } })
    for (const p of [...near, ...touched]) for (let i = 0; i < p.length; i += 3) { const k = key(...each(c => Math.floor(p[i + c] / q))); (box.get(k) ?? box.set(k, []).get(k)).push([p[i], p[i + 1], p[i + 2]]) }
    let f = -1; const close = p => { const [a, b, c] = p.map(x => Math.floor(x / q)); for (let x = -1; x < 2; x++) for (let y = -1; y < 2; y++) for (let z = -1; z < 2; z++) for (const o of box.get(key(a + x, b + y, c + z)) ?? []) if (Math.hypot(o[0] - p[0], o[1] - p[1], o[2] - p[2]) <= q) return true; return false }
    const o = Array.from(vm.keys()).sort((i, j) => vm[j] - vm[i]), all = sum(skin.a); let t = 0, p99 = 0; for (const i of o) { t += skin.a[i]; if (t >= .01 * all) { p99 = vm[i]; break } } for (const i of o) if (!close(at(i))) { f = i; break } f = f < 0 ? m : f; Object.assign(this, { freeStress: vm[f], freeStressAt: at(f), p99, energy: grid.work() / 2 })
    this.reactions = study.supports.map((s, i) => [...grid.reaction(0, i, s.move?.flatMap(x => [x, 0, 0, 0])).subarray(0, 3)]); const ps = study.parts; if (ps.length === 1) this.mass = (this.info.volume - this.info.looseVolume) * ps[0][1].density * 1e-3; else { const c = grid.cells(), w = study._which(c.centre); this.mass = c.fill.reduce((t, v, i) => t + v * ps[w[i]][1].density, 0) * grid.cell.reduce((a, b) => a * b) * 1e-3 }
    const y = ps.map(p => p[1].strength); this.safety = y.every(Boolean) && this.maxStress > 0 ? Math.min(...y) / this.maxStress : null
  }
  _compare(c) { for (const q of ['maxStress', 'deflection']) this.error[q] = Math.abs(this[q] - c[q]) / Math.max(Math.abs(this[q]), 1e-30); this.growth = this.maxStress / Math.max(c.maxStress, 1e-30) - 1 }
  _at(p) {
    const q = this.study, u = this.grid.eval(0, p), e = this.grid.strain(0, p), n = p.length / 3, s = new Float64Array(6 * n), values = q.body.values, w = q.parts.length > 1 ? q._which(p) : null, D = q.parts.map(m => m[1].stiffness), hot = q.loads.filter(l => l.kind === 'heat').map(l => valueAt(l.rise, p, values)), k = q.stiffer !== undefined ? valueAt(q.stiffer, p, values) : null
    for (let i = 0; i < n; i++) { const m = w ? w[i] : 0, A = D[m], t = hot.reduce((a, v) => a + v[i], 0) * q.parts[m][1].expansion; for (let r = 0; r < 6; r++) { let v = 0; for (let c = 0; c < 6; c++) v += A[6 * r + c] * (e[6 * i + c] - (c < 3 ? t : 0)); s[6 * i + r] = k ? v * Math.max(k[i], 1e-6) : v } } return { u, s }
  }
  /** Values at points x, y, z, x, y, z, ... as flat arrays; stress: xx yy zz yz xz xy. NaN outside the material. */
  at(points) { const { u, s } = this._at(Float64Array.from(points)); return { displacement: u, stress: s, vonMises: vonMises(s) } }
  get stress() { return this._c.stress ??= this._field(p => vonMises(this._at(p).s), 1, 'stress') }
  get displacement() { return this._c.u ??= this._field(p => this._at(p).u, 3, 'displacement', 2 * this.h) }
  /** The body coloured by stress, with its displacement drawn `times` larger (a number or a parameter; default: 6 % of the size of the part). top: stress of the hottest colour. */
  deformed(times = .06 * this.skin.size / Math.max(this.deflection, 1e-30), top = Math.max(this.p99 * 1.25, 1e-9)) {
    const b = this.study.body.color(stressColour(mul(this.stress, 1 / top))); if (times === 0) return b; const w = num(times) ? times : params([times])[times.node.name]?.max ?? 1e9; return b.warp(mul(this.displacement, times), w * this.deflection * 1.02)
  }
  get notes() {
    const n = [], pc = x => `${x > 0 ? '+' : ''}${Math.round(100 * x)}%`; if (this.growth !== null && this.growth > .12) n.push(`the highest stress is still growing with resolution (${pc(this.growth)}). A sharp inside corner or the rim of a support has no finite stress in this theory: judge by p99, or add a fillet and use smaller cells`); else if (this.error.maxStress > .12) n.push('the highest stress is not settled; use smaller cells (h)')
    if (this.error.deflection > .05) n.push('the deflection is not settled; use smaller cells (h)'); if (this.info.loose) n.push(`${this.info.loose} loose pieces (${+this.info.looseVolume.toPrecision(3)} mm3) are not connected to a support and were left out`); if (this.deflection > .05 * this.skin.size) n.push('the deflection is large, so a theory for small deflections is only a rough guide'); if (this.safety !== null && this.safety < 1) n.push('the material yields: the part fails, and stresses above the strength are not real'); return n
  }
  summary() { const { maxStress, maxStressAt, freeStress, p99, deflection, deflectionAt, safety, mass, reactions, error, h, info, notes } = this; return { maxStress, maxStressAt, freeStress, p99, deflection, deflectionAt, safety, mass, reactions, error, cell: h, cells: info.cells, notes } }
}
/** Elastic stress study of a body. material: a name (see MATERIALS), a Material, or [[region body, material], ...], where the last one takes what is left over. h: cell size in mm. scale: number or field that multiplies the stiffness. */
export const study = (part, mat = 'AlSi10Mg', o) => new Study(part, mat, o)

export class Heat extends Base {
  /** Surface kept at a temperature */
  hold(where, temperature) { this.supports.push({ where, t: temperature }); return this }
  /** Heat goes to air or liquid at `ambient`: coefficient in W/m2 K, about 5 to 25 for still air, 50 to 250 for a fan, 500 to 10000 for water. */
  cool(where, coefficient, ambient = 20) { this.supports.push({ where, t: ambient, c: coefficient * 1e-6 }); return this }
  /** W that enter through a part of the surface */
  load(where, power) { this.loads.push({ where, power }); return this }
  /** W made inside the material */
  source(power) { this.loads.push({ power }); return this }
  solve({ h = this.h ?? auto(this.body), tol = 1e-4 } = {}) {
    const bad = this.parts.find(p => !p[1].k); if (bad) throw new RangeError(`${bad[1].name} has no heat conduction; give it with .but({ k })`); if (!this.supports.length) throw new RangeError('no surface has a temperature; call hold() or cool()')
    const [k, g] = this._open(h, 1, this.parts.map(p => [1, 0, 0, 0, 1, 0, 0, 0, 1].map(x => x * p[1].k * 1e-3))), base = Math.min(...this.supports.map(s => s.t)); this.supports.forEach((s, i) => { const { p, a, n } = this._pick(k, s.where), A = new Float64Array(6 * a.length); a.forEach((x, j) => { A[6 * j] = x * (s.c ?? 1) }); g.hold(p, A, n, i, s.c !== undefined) })
    g.anchor(); g.build(); g.clear(); this.supports.forEach((s, i) => g.move(i, [s.t - base, 0, 0, 0])); for (const l of this.loads) if (l.where === undefined) { const f = g.info; g.fill({ force: [l.power / (f.volume - f.looseVolume), 0, 0, 0] }) } else { const { p, a } = this._pick(k, l.where), t = sum(a); g.push(p, a.map(x => x / t * l.power)) } g.solve(0, tol); return new HeatResult(this, h, k, g, base)
  }
}
export class HeatResult extends Fields {
  constructor(study, h, skin, grid, base) { super(); Object.assign(this, { study, h, skin, grid, base, info: grid.info, _c: {} }); const t = this.at(skin.p); let i = 0, j = 0; t.forEach((v, k) => { if (v > t[i] || isNaN(t[i])) i = k; if (v < t[j] || isNaN(t[j])) j = k }); const at = i => each(c => skin.p[3 * i + c]); Object.assign(this, { hottest: t[i], hottestAt: at(i), coldest: t[j], coldestAt: at(j) }); this.flows = study.supports.map((s, k) => -grid.reaction(0, k, [s.t - base, 0, 0, 0])[0]) }
  /** Temperatures at points; NaN outside the material */
  at(points) { return this.grid.eval(0, points).map(x => x + this.base) }
  get temperature() { return this._c.t ??= this._field(p => this.at(p), 1, 'temperature') }
}
/** Steady temperatures in a body: heat(part, 'AlSi10Mg').hold('-z', 20).load('+z', 15).solve() */
export const heat = (part, mat = 'AlSi10Mg', o) => new Heat(part, mat, o)

/** Stiffness of a lattice as if it were solid material. matrix: rows of 6 in MPa (xx yy zz yz xz xy); E, G, nu: along the axes; fill: share of the volume; k: W/m K. */
export class Effective {
  constructor(matrix, fill, base, k) { const { values: w, vectors: v } = eigen(matrix), Q = matrix.map((_, i) => matrix.map((_, j) => v.reduce((t, q, m) => t + q[i] * q[j] / Math.max(w[m], 1e-12 * w[5]), 0))); Object.assign(this, { matrix, fill, base, k, soft: w[0] < 1e-6 * w[5], compliance: Q, E: each(i => 1 / Q[i][i]), G: each(i => 1 / Q[i + 3][i + 3]), nu: { xy: -Q[1][0] / Q[0][0], xz: -Q[2][0] / Q[0][0], yz: -Q[2][1] / Q[1][1] } }) }
  /** Young's modulus in any direction */
  along(d) { const l = Math.hypot(...d), [a, b, c] = d.map(x => x / l), v = [a * a, b * b, c * c, b * c, a * c, a * b]; return 1 / v.reduce((t, x, i) => t + x * v.reduce((s, y, j) => s + this.compliance[i][j] * y, 0), 0) }
  /** 1: the same in all directions */
  get anisotropy() { const A = this.matrix; return 2 * (A[3][3] + A[4][4] + A[5][5]) / (A[0][0] + A[1][1] + A[2][2] - A[0][1] - A[0][2] - A[1][2]) }
  /** As a Material for study(), which can then treat a finely latticed part as solid. Its stresses are averages over cells, not those in the struts. */
  material(name = `lattice of ${this.base.name}`) { return new Material(name, { E: sum(this.E) / 3, density: this.base.density * this.fill, k: this.k, expansion: this.base.expansion, matrix: this.matrix }) }
}
/** Effective stiffness and heat conduction of an endless lattice that repeats with `cell` (a number or [x, y, z] in mm). n: 8, 16, 32 or 64 grid cells along each side. */
export function effective(lattice, cell, mat = 'AlSi10Mg', { n = 16 } = {}) {
  const b = body(lattice), m = material(mat); cell = num(cell) ? [cell, cell, cell] : cell; if (![8, 16, 32, 64, 128].includes(n)) throw new RangeError('n has to be 8, 16, 32, 64 or 128'); const p = Float32Array.from({ length: 1200 }, (_, i) => ((Math.sin(i * 12.9898 + 4.1) * 43758.5453) % 1) / 2 * cell[i % 3]), d = b.distance(p)
  for (let i = 0; i < 3; i++) if (b.distance(p.map((x, j) => j % 3 === i ? x + cell[i] : x)).some((x, j) => Math.abs(x - d[j]) > 1e-2 * Math.max(...cell))) throw new RangeError(`this body does not repeat with a cell of ${cell.join(' x ')} mm`)
  const V = cell[0] * cell[1] * cell[2], run = (comps, D) => { const k = comps === 3 ? 6 : 3, g = new Fem(b.tape(), comps, cell.map(x => -x / 2), cell.map(x => x / n), Array(3).fill(n / 8), [1, 1, 1]), e = i => Array.from({ length: k }, (_, j) => +(i === j)), A = e(0).map(() => Array(k).fill(0)); g.materials([D]); g.build(); for (let i = 0; i < k; i++) { g.clear(); g.fill({ eigen: e(i).map(x => -x) }); g.solve(i, 3e-4) } for (let i = 0; i < k; i++) for (let j = i; j < k; j++) A[i][j] = A[j][i] = sum(g.energy(i, e(i), j, e(j))) / V; const fill = g.info.volume / V; g.free(); return [A, fill] }
  const [A, fill] = run(3, m.stiffness), K = m.k ? run(1, [1, 0, 0, 0, 1, 0, 0, 0, 1].map(x => x * m.k))[0] : null; return new Effective(A, fill, m, K && (K[0][0] + K[1][1] + K[2][2]) / 3)
}
