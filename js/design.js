// Bodies, 3MF files that keep the whole design, and the usual shapes. Mirrors the Python package; the file layout is described in docs/README.md.
import { read, write, sha256, mass, counts, shells, simplify, progress, Leaf, Leaves, Tape } from './core.js'
import { Value, Node, Fn, S, V, R, op, lift, vec, pos, at, constOf, params as paramsOf, order, toRecord, lib, add, sub, mul, div, min, max, abs, sqrt, sin, cos, length, clamp, select, lessThan, transform } from './graph.js'

const FK = 'urn:fieldkit:2026', ROOT = '/3D/3dmodel.model', FIELDS = '/3D/fields.model', MODEL = 'http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel', LIMIT = 1e4, INF3 = [Infinity, Infinity, Infinity], NEG3 = INF3.map(x => -x)
const NS = { p: 'http://schemas.microsoft.com/3dmanufacturing/production/2015/06', pa: 'http://schemas.microsoft.com/3dmanufacturing/production/alternatives/2021/04', t: 'http://schemas.microsoft.com/3dmanufacturing/trianglesets/2021/07', b: 'http://schemas.microsoft.com/3dmanufacturing/beamlattice/2017/02', v: 'http://schemas.3mf.io/3dmanufacturing/volumetric/2022/01', i: 'http://schemas.3mf.io/3dmanufacturing/implicit/2023/12', fk: FK }
const TYPES = { rels: 'application/vnd.openxmlformats-package.relationships+xml', model: 'application/vnd.ms-package.3dmanufacturing-3dmodel+xml', step: 'model/step', png: 'image/png' }
const KINDS = ['mesh', 'unsignedmesh', 'beamlattice'], num = v => typeof v === 'number', each = f => [0, 1, 2].map(f), size = b => Math.max(...each(i => b[1][i] - b[0][i])), meta = o => Object.entries(o).filter(e => e[1] != null).map(([name, v]) => ({ name, value: String(v), preserve: '1' })), mdOf = r => Object.fromEntries((r.metadata ?? []).map(m => [m.name, m.value])), slug = s => String(s).replace(/\W+/g, '_').replace(/^_+|_+$/g, '') || 'part'
const reach = v => { const k = constOf(v); return k === null ? Infinity : k }

/** A closed triangle mesh or a beam lattice, with the STEP file it came from if there is one. */
export class Source {
  constructor(o) { Object.assign(this, { name: 'mesh', faces: [], meta: {}, leaves: {} }, o) }
  get box() { if (!this._box) { const lo = [...INF3], hi = [...NEG3], v = this.verts, r = this.beams ? this.radii.reduce((a, b) => Math.max(a, b), 0) : 0; for (let i = 0; i < v.length; i++) { const k = i % 3; if (v[i] < lo[k]) lo[k] = v[i]; if (v[i] > hi[k]) hi[k] = v[i] } this._box = [lo.map(x => x - r), hi.map(x => x + r)] } return this._box }
  leaf(kind) { return this.leaves[kind] ??= kind === 2 ? Leaf.beams(this.verts, this.beams, this.radii, this.caps) : Leaf.mesh(this.verts, this.tris, kind === 0) }
  field(q = pos) { const k = this.beams ? 'beamlattice' : 'mesh'; return new Value(new Node(k, [lift(q), new Value(new Node('constresourceid', [], { value: this }, [['value', R]]), 'value', R)], {}, [['distance', S]], this.name), 'distance', S) }
}

class Builder {
  constructor(values = {}) { Object.assign(this, { values, res: [], bufs: [], parts: [], ids: new Map(), kinds: new Map(), n: 0 }) }
  id() { return ++this.n }
  buf(a) { return this.bufs.push(a) - 1 }
  part(path, data) { if (!this.parts.some(p => p.path === path)) this.parts.push({ path, data: this.buf(data) }) }
  value(n) { return n.tag?.startsWith('param') && (n.name ?? n.id) in this.values ? { ...n, attrs: { value: this.values[n.name ?? n.id] } } : n }
  use(src, kind) { const k = this.kinds.get(src) ?? this.kinds.set(src, new Set()).get(src); k.add(kind) }
  fid(f) {
    if (this.ids.has(f)) return this.ids.get(f)
    if (f.images) { const m = {}; for (const r of f.images) m[r.id] = String(this.id()); for (const r of f.images) this.res.push({ ...r, id: +m[r.id], attrs: { ...r.attrs, id: m[r.id], ...(r.attrs.image3did && { image3did: m[r.attrs.image3did] }) } }); for (const [p, d] of Object.entries(f.parts)) this.part(p, d); this.ids.set(f, this.n); return this.n }
    if (f.outputs) {
      const ns = order(Object.values(f.outputs)); for (const n of ns) if (n.attrs.fn) this.fid(n.attrs.fn); for (const n of ns) { const k = KINDS.indexOf(n.op); if (n.op === 'constresourceid') this.rid(n.attrs.value); if (k >= 0) this.use(n.args[1].node.attrs.value, k) }
      const i = this.id(), r = toRecord(f, i, s => this.rid(s), g => this.fid(g)); r.nodes = r.nodes.map(n => this.value(n)); this.res.push(r); this.ids.set(f, i); return i
    }
    const m = new Map(); for (const [k, d] of f.deps) m.set(k, d instanceof Fn ? this.fid(d) : this.rid(d)); const i = this.id(), ref = a => m.has(+a) ? m.get(+a) : a
    for (const [k, d] of f.deps) if (d instanceof Source) for (const t of f.uses.get(k) ?? []) this.use(d, t)
    this.res.push({ ...f.record, id: i, nodes: f.record.nodes.map(n => n.op === 'constresourceid' ? { ...n, attrs: { ...n.attrs, value: ref(n.attrs.value) } } : n.attrs?.objectid !== undefined ? { ...n, attrs: { ...n.attrs, objectid: ref(n.attrs.objectid) } } : this.value(n)) }); this.ids.set(f, i); return i
  }
  rid(s) {
    if (this.ids.has(s)) return this.ids.get(s)
    const id = this.id(), o = { id, attrs: { type: 'model', name: s.name }, kind: 'mesh', vertices: this.buf(s.verts), triangles: this.buf(s.tris ?? new Uint32Array(0)) }; this.ids.set(s, id)
    if (s.beams) o.beamlattice = { attrs: { minlength: 1e-4, radius: s.radii.reduce((a, b) => Math.max(a, b), 0), cap: 'sphere' }, beams: this.buf(s.beams), radii: this.buf(s.radii), ...(s.caps && { caps: this.buf(s.caps) }) }
    if (s.faces.length) o.sets = s.faces.map(([name, a, b], k) => ({ name, identifier: `face${k}`, ranges: [a, b - 1] })); this.res.push(o); return id
  }
  tape(outs) {
    const f = this.fid(new Fn('main', [['pos', V]], outs)), L = new Leaves(); for (const [s, ks] of this.kinds) for (const k of ks) L.put(FIELDS, this.ids.get(s), k, s.leaf(k))
    return new Tape({ models: [{ path: FIELDS, resources: this.res.map(r => r.kind === 'mesh' ? { id: r.id, kind: 'mesh' } : r), build: [] }], parts: this.parts }, this.parts.length ? this.bufs : [], { function: f, outputs: Object.keys(outs) }, L)
  }
}

const CRUMBS = 20   // so many specks smaller than a cell are no sign of torn walls
/** A solid: negative inside, positive outside. Every operation returns a new Body and computes nothing until you mesh, measure or save. */
export class Body {
  constructor(field, lo, hi, o = {}) { this.field = lift(field); this.lo = lo ?? NEG3; this.hi = hi ?? INF3; Object.assign(this, { colour: null, props: {}, values: {}, name: undefined, pieces: 1 }, o); this._c = {} }
  _with({ field = this.field, lo = this.lo, hi = this.hi, ...o }) { return new Body(field, lo, hi, { colour: this.colour, props: this.props, values: this.values, name: this.name, hint: this.hint, pieces: this.pieces, cell: field === this.field ? this.cell : undefined, ...o }) }
  /** Announces that this body is meant to be so many separate pieces. Files keep the number. */
  apart(pieces) { return this._with({ pieces }) }
  named(name) { return this._with({ name }) }
  _join(o, field, lo, hi, pick) {
    let colour = this.colour; const g = lift([.7, .75, .81]), props = { ...o.props, ...this.props }; if (pick && (this.colour || o.colour)) colour = pick(this.colour ?? g, o.colour ?? g); if (pick) for (const k in props) if (this.props[k] && o.props[k]) props[k] = pick(this.props[k], o.props[k])
    return new Body(field, lo, hi, { colour, props, values: { ...o.values, ...this.values }, name: this.name })
  }
  _blend(kind, a, b, o = {}) { const r = Object.entries(o).filter(e => e[1] !== undefined && e[1] !== 0); if (r.length > 1) throw new RangeError('choose one of round, chamfer and smooth'); if (r.length && !['round', 'chamfer', 'smooth'].includes(r[0][0])) throw new RangeError(`unknown option ${r[0][0]}`); return r.length ? lib[`${kind}_${r[0][0]}`](a, b, r[0][1]) : (kind === 'union' ? min : max)(a, b) }
  /** options: { round } fillet radius, { chamfer } or { smooth } */
  union(o, opt = {}) { o = body(o); const [k, w] = Object.entries(opt)[0] ?? ['round', 0], pad = reach(w) * { round: .293, chamfer: .5, smooth: .25 }[k], c = lessThan(this.field, o.field); return this._join(o, this._blend('union', this.field, o.field, opt), each(i => Math.min(this.lo[i], o.lo[i]) - pad), each(i => Math.max(this.hi[i], o.hi[i]) + pad), (x, y) => c.select(x, y)) }
  intersect(o, opt) { o = body(o); return this._join(o, this._blend('intersect', this.field, o.field, opt), each(i => Math.max(this.lo[i], o.lo[i])), each(i => Math.min(this.hi[i], o.hi[i]))) }
  subtract(o, opt) { o = body(o); return this._join(o, this._blend('intersect', this.field, o.field.neg(), opt), this.lo, this.hi) }
  invert() { return this._with({ field: this.field.neg(), lo: NEG3, hi: INF3 }) }
  offset(d) { const r = Math.max(reach(d), 0); return this._with({ field: sub(this.field, d), lo: this.lo.map(x => x - r), hi: this.hi.map(x => x + r) }) }
  /** side: "in", "out" or "center" */
  shell(t, side = 'in') { const d = this.field, g = side === 'in' ? 0 : reach(t) / (side === 'center' ? 2 : 1); return this._with({ field: side === 'in' ? max(d, sub(d.neg(), t)) : side === 'out' ? max(sub(d, t), d.neg()) : sub(abs(d), mul(t, .5)), lo: this.lo.map(x => x - g), hi: this.hi.map(x => x + g) }) }
  /** The body read at another position, a function of pos: at(pos.sub([5, 0, 0])) moves it by 5 in x. */
  at(q, lo = NEG3, hi = INF3, scale) { q = vec(q); const f = v => at(v, q), r = f(this.field); return this._with({ field: scale === undefined ? r : mul(r, scale), lo, hi, colour: this.colour && f(this.colour), props: Object.fromEntries(Object.entries(this.props).map(([k, v]) => [k, f(v)])) }) }
  move(x = 0, y = 0, z = 0) { const t = Array.isArray(x) ? x : [x, y, z], k = t.map(constOf); return this.at(sub(pos, t), each(i => k[i] === null ? -Infinity : this.lo[i] + k[i]), each(i => k[i] === null ? Infinity : this.hi[i] + k[i])) }
  /** degrees around "x", "y", "z" or a direction */
  rotate(deg, axis = 'z') {
    let a = typeof axis === 'string' ? each(i => +('xyz'[i] === axis)) : axis; const l = Math.hypot(...a); a = a.map(x => x / l); const t = deg * Math.PI / 180, c = Math.cos(t), s = Math.sin(t), e = (i, j) => (i === j ? c : 0) + (1 - c) * a[i] * a[j] + s * [[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]][i][j]
    const Rm = each(i => each(j => { const v = e(i, j); return Math.abs(v) < 1e-15 ? 0 : v })); return placed(this, [...each(j => each(i => Rm[i][j])).flat(), 0, 0, 0])
  }
  scale(k) { return this.at(div(pos, k), num(k) ? this.lo.map(x => x * k) : NEG3, num(k) ? this.hi.map(x => x * k) : INF3, k) }
  mirror(axis = 'x', at_ = 0) { const i = 'xyz'.indexOf(axis), p = [...pos], lo = [...this.lo], hi = [...this.hi]; p[i] = sub(2 * at_, p[i]); lo[i] = 2 * at_ - this.hi[i]; hi[i] = 2 * at_ - this.lo[i]; return this.at(op('composevector', ...p), lo, hi) }
  twist(degPerUnit) { const t = mul(pos.z, mul(degPerUnit, -Math.PI / 180)), c = cos(t), n = sin(t), r = Math.hypot(...[0, 1].map(i => Math.max(Math.abs(this.lo[i]), Math.abs(this.hi[i])))); return this.at(vec(sub(mul(pos.x, c), mul(pos.y, n)), add(mul(pos.x, n), mul(pos.y, c)), pos.z), [-r, -r, this.lo[2]], [r, r, this.hi[2]]) }
  /** Shift every point of the surface by a vector field; reach is the longest shift, if known. */
  warp(displacement, reach = Infinity) { return this.at(sub(pos, vec(displacement)), this.lo.map(x => x - reach), this.hi.map(x => x + reach)) }
  /** Give a flat profile a height along z, centred. */
  extrude(h) { const w = sub(abs(pos.z), mul(h, .5)), d = this.field, u = max(d, 0), v = max(w, 0), r = reach(h) / 2; return this._with({ field: add(min(max(d, w), 0), sqrt(add(mul(u, u), mul(v, v)))), lo: [this.lo[0], this.lo[1], -r], hi: [this.hi[0], this.hi[1], r] }) }
  color(c) { return this._with({ colour: vec(c) }) }
  attribute(name, v) { return this._with({ props: { ...this.props, [name]: lift(v) } }) }
  bounded(lo, hi) { return this._with({ lo: each(i => Math.max(this.lo[i], lo[i])), hi: each(i => Math.min(this.hi[i], hi[i])) }) }

  get params() { const r = paramsOf([this.field, ...(this.colour ? [this.colour] : []), ...Object.values(this.props)]); for (const k in r) { r[k].default = r[k].value; if (k in this.values) r[k].value = this.values[k] } return r }
  /** The same design with other parameter values. The compiled field is kept, so this is cheap. */
  set(values) { const p = this.params; for (const k in values) if (!(k in p)) throw new RangeError(`no parameter ${k}; this body has ${Object.keys(p)}`); const b = this._with({ values: { ...this.values, ...values }, ...(Object.keys(p).length && { lo: NEG3, hi: INF3 }) }); if (this._c.tape) b._c.tape = this._c.tape; return b }

  tape() {
    this._c.tape ??= new Builder().tape({ distance: this.field, ...(this.colour && { color: this.colour }) }); const t = this._c.tape; for (const p of t.info.params) { p.default ??= p.value; t.set(p.name, this.values[p.name] ?? p.default) } return t
  }
  /** Signed distances at x, y, z, x, y, z, ... */
  distance(points) { const t = this.tape(), k = t.info.outputs, r = t.eval(points); return k === 1 ? r : r.filter((_, i) => i % k === 0) }
  /** Colours (linear RGB) at points, or null. */
  colours(points) { if (!this.colour) return null; const r = this.tape().eval(points); return r.filter((_, i) => i % 4) }
  /** A box around the body: never too small. tol: how closely each side is searched. */
  box(tol) {
    if (this._c.box) return this._c.box; const t = this.tape(); let b = [this.lo.map(x => Math.max(x, -LIMIT)), this.hi.map(x => Math.min(x, LIMIT))]; if (each(i => b[0][i] >= b[1][i]).some(Boolean)) throw new RangeError('the body is empty')
    for (let k = 0; k < 8; k++) { const n = t.bounds(...b, tol && Math.max(tol, size(b) / 4096)); if (!n) throw new RangeError('the body is empty'); const done = size(n) > .5 * size(b); b = n; if (done) break }
    if (b[0].some(x => x <= -LIMIT * .999) || b[1].some(x => x >= LIMIT * .999)) throw new RangeError('the body has no end that can be found; use .bounded(lo, hi)'); if (!tol) this._c.box = b; return b
  }
  /** The box of the actual surface, from a coarse mesh, padded by one of its cells. */
  extent() { if (this._c.extent) return this._c.extent; if (this.stored) { const { verts: v, h } = this.stored, lo = [...INF3], hi = [...NEG3]; for (let i = 0; i < v.length; i++) { const j = i % 3; if (v[i] < lo[j]) lo[j] = v[i]; if (v[i] > hi[j]) hi[j] = v[i] } return this._c.extent = [lo.map(x => x - h), hi.map(x => x + h)] } let b = this.box(); for (let k = 0; k < 3; k++) { const h = size(b) / 64, { verts: v } = this.tape().surface(...b, h, false); if (!v.length) break; const lo = [...INF3], hi = [...NEG3]; for (let i = 0; i < v.length; i++) { const j = i % 3; if (v[i] < lo[j]) lo[j] = v[i]; if (v[i] > hi[j]) hi[j] = v[i] } const n = [each(i => Math.max(lo[i] - h, b[0][i])), each(i => Math.min(hi[i] + h, b[1][i]))], done = size(n) > .6 * size(b); b = n; if (done) break } return this._c.extent = b }
  /** Closed triangle mesh { verts, tris, h }. Default cell size h: 1/100 of the longest side. */
  mesh({ h, sharp = true } = {}) { h ??= size(this.extent()) / 100; const m = this._c.mesh; if (m?.h === h && m.sharp === sharp) return m; const r = this.tape().surface(...this.box(h), h, sharp); if (!r.tris.length) throw new RangeError(`nothing was found with cells of ${h}; the body is empty or thinner than that`); return this._c.mesh = { ...r, h, sharp } }
  /** Volume, area and centroid. h: cell size; default: that of the file it came from, which suits its walls */
  measure({ h = this.cell, ...o } = {}) { return mass(this.mesh({ h, ...o })) }
  /** The mesh for slicers. h: cells to start with, by default those that were fine enough when the file was written. tell({ step, h, done }): hears how far the work is, done from 0 to 1. Where walls are too thin for cells of size h, a mesh falls apart: then smaller cells are used until the number of separate pieces stays the same, up to about `most` triangles, and triangles are merged where the surface is flat (within a tenth of a cell). */
  printMesh({ h = this.cell, most = 2.5e6, tell } = {}) {
    const work = (step, h, f) => tell ? progress(done => tell({ step, h, done }), f) : f(), meant = this.pieces; h ??= size(this.extent()) / 100
    let m = work('mesh', h, () => this.mesh({ h })), [n, c] = counts(m), settled = n === meant && c <= CRUMBS
    while (!settled && 2 * m.tris.length / 3 < most) { h = .7 * m.h; this._c.mesh = null; const f = work('check', h, () => this.mesh({ h })), [k, d] = counts(f); if (Math.abs(k - n) <= .02 * n && Math.abs(d - c) <= .02 * c + CRUMBS) settled = true; else { m = f; n = k; c = d; settled = n === meant && c <= CRUMBS } }
    this._c.mesh = null; if (m.tris.length > 1.2e6) { h = m.h; const { verts, tris } = m; m = null; m = { h, ...work('simplify', h, () => simplify({ verts, tris }, h / 10)) } } else this._c.mesh = m
    return Object.assign(m, { pieces: n, crumbs: c, settled })
  }
  /** Does the body hang together? { whole, count, announced, settled, h, pieces: [{ volume, centre, size, share, scrap }] }, largest first. settled: false when smaller cells still changed the count. */
  connections(o) { const m = this._ready(o), list = shells(m); return { whole: m.settled && list.length <= this.pieces, count: list.length, announced: this.pieces, settled: m.settled, h: m.h, pieces: list } }
  /** The mesh of the file while nothing has changed, otherwise a new one */
  _ready(o = {}) { return this.stored && o.h === undefined ? this._told ??= (([pieces, crumbs]) => ({ ...this.stored, pieces, crumbs, settled: crumbs <= CRUMBS }))(counts(this.stored)) : this.printMesh(o) }
  wgsl(name) { return this.tape().wgsl(name) }
  /** What FieldView (gpu.js) needs to draw the body: { shape, lo, hi, reach, fixed }. ranges: { name: [lo, hi] } of parameters that will change.
   *  fixed: the box holds for all of these values; otherwise it would be much larger than the body is now, so ask again after a change. */
  view(ranges = {}, shape = true) {
    const t = this.tape(), ps = t.info.params, now = ps.map(p => [p.value, p.value]), all = ps.map(p => ranges[p.name] ?? [p.value, p.value])
    const find = q => { let b = [NEG3.map(() => -LIMIT), INF3.map(() => LIMIT)]; for (let k = 0; k < 8; k++) { const n = t.boundsOver(...b, q, size(b) / 512, 3000); if (!n) return null; const done = size(n) > .5 * size(b); b = n; if (done) break } return size(b) < 1.99 * LIMIT ? b : null }
    const clip = b => ps.length ? b : [b[0].map((x, i) => Math.max(x, this.lo[i])), b[1].map((x, i) => Math.min(x, this.hi[i]))], a = find(now); if (!a) throw new RangeError('the body is empty or has no end that can be found; use .bounded(lo, hi)'); const o = ps.length ? find(all) : a, fixed = !!o && size(o) < 2.5 * size(a), [lo, hi] = clip(fixed ? o : a); return { ...(shape && { shape: t.gpu() }), lo, hi, reach: t.reach(lo, hi, all), fixed }
  }
  save(o) { return save([this], o) }
}
export const body = v => v instanceof Body ? v : v instanceof Source ? new Body(v.field(), ...v.box, { name: v.name }) : new Body(v)
export const mesh = (verts, tris, name = 'mesh') => body(new Source({ verts: Float32Array.from(verts), tris: Uint32Array.from(tris), name }))

const affine = (q, t) => transform([...each(r => [t[r], t[3 + r], t[6 + r], t[9 + r]]), [0, 0, 0, 1]], q)
function placed(b, t) {
  if (!t || t.every((x, i) => Math.abs(x - +(i < 9 && i % 4 === 0)) < 1e-9)) return b
  const A = each(r => [t[r], t[3 + r], t[6 + r]]), c = (i, j) => { const [a, b1] = [0, 1, 2].filter(k => k !== i), [d, e] = [0, 1, 2].filter(k => k !== j); return ((i + j) % 2 ? -1 : 1) * (A[a][d] * A[b1][e] - A[a][e] * A[b1][d]) }, det = A[0][0] * c(0, 0) + A[0][1] * c(0, 1) + A[0][2] * c(0, 2), I = each(i => each(j => c(j, i) / det)), T = t.slice(9)
  let g = [1, .7, .4]; for (let k = 0; k < 60; k++) { const u = each(i => each(j => I[j][i] * g[j]).reduce((x, y) => x + y)), w = each(i => each(j => I[i][j] * u[j]).reduce((x, y) => x + y)), l = Math.hypot(...w); g = w.map(x => x / l) } const s = 1 / Math.hypot(...each(i => each(j => I[j][i] * g[j]).reduce((x, y) => x + y)))   // smallest stretch: 1 / the largest singular value of the inverse
  const fin = [...b.lo, ...b.hi].every(Number.isFinite), m = each(i => (b.lo[i] + b.hi[i]) / 2), e = each(i => (b.hi[i] - b.lo[i]) / 2), mc = each(i => each(j => A[i][j] * m[j]).reduce((x, y) => x + y) + T[i]), me = each(i => each(j => Math.abs(A[i][j]) * e[j]).reduce((x, y) => x + y))
  return b.at(transform([...each(i => [...I[i], -each(j => I[i][j] * T[j]).reduce((x, y) => x + y)]), [0, 0, 0, 1]], pos), fin ? each(i => mc[i] - me[i]) : undefined, fin ? each(i => mc[i] + me[i]) : undefined, Math.abs(s - 1) < 1e-6 ? undefined : s)
}

function boxMesh(lo, hi) { const v = []; for (const z of [lo[2], hi[2]]) for (const y of [lo[1], hi[1]]) for (const x of [lo[0], hi[0]]) v.push(x, y, z); return [Float32Array.from(v), Uint32Array.of(0, 2, 1, 1, 2, 3, 4, 5, 6, 5, 7, 6, 0, 1, 4, 1, 5, 4, 2, 6, 3, 3, 6, 7, 0, 4, 2, 2, 4, 6, 1, 3, 5, 3, 7, 5)] }
const uuid = (...k) => { const h = sha256(new TextEncoder().encode(FK + '/' + k.join('/'))); return `${h.slice(0, 8)}-${h.slice(8, 12)}-8${h.slice(13, 16)}-a${h.slice(17, 20)}-${h.slice(20, 32)}` }

/** Text about pieces that nobody announced and about torn walls, or null. m: what printMesh returned */
export function notice(b, m) {
  const name = b.name ?? 'the body', at = p => `${+p.volume.toPrecision(3)} mm3 at (${p.centre.map(x => x.toFixed(1)).join(', ')})`; if (m.pieces === b.pieces && m.settled) return null
  if (m.pieces === b.pieces) return `${name} has walls thinner than the cells of the mesh (${+m.h.toPrecision(2)} mm), which are torn${m.crumbs > CRUMBS ? `: ${m.crumbs} crumbs smaller than a cell are left of them` : ''}. Thicken them, or use a smaller h`
  if (m.pieces < b.pieces) return `${name} is in ${m.pieces} piece${m.pieces === 1 ? '' : 's'}, but ${b.pieces} were announced: parts that should be separate touch each other`
  const l = shells(m), n = l.length - b.pieces; return `${name} is in ${l.length} separate pieces${b.pieces > 1 ? `, ${b.pieces} were announced` : ''}. Loose: ${l.slice(b.pieces, b.pieces + 4).map(at).join('; ')}${n > 4 ? `; and ${n - 4} more` : ''}${m.settled ? '' : '. Some walls are thinner than the cells of the mesh; choose a smaller h'}`
}
const loose = (b, m, warn) => { const s = warn && notice(b, m); if (s) warn(s); return m }
/** Format of the fk: metadata, the same number as `format` in python/fieldkit/_version.py. */
const FORMAT = 1

/** 3MF bytes. warn: called with a text when a body is in more pieces than announced with apart(). h: cell size of the stored mesh, smaller where thin walls need it; meshes: ready ones instead, one per body (the mesh of an opened file is used again while nothing has changed); tell: see printMesh; mesh, field, step: what to include; fittings: bodies that are shown with the design without being part of it (see the Python function of the same name). */
export function save(bodies, { h, meshes, tell, warn = s => console.warn(s), mesh = true, field = true, step = true, title, fittings = [], level = 6 } = {}) {
  bodies = [bodies].flat().map(body); fittings = [fittings].flat().map(body); if (!bodies.length) throw new RangeError('nothing to save'); if (!mesh && !field) throw new RangeError('choose mesh, field or both'); if (fittings.length && !field) throw new RangeError('fittings are stored as fields; leave field on')
  const doc = { models: [], parts: [], rels: [{ source: '/', id: 'rel0', type: MODEL, target: ROOT }], types: { defaults: TYPES, overrides: {} } }, head = [{ name: 'Application', value: 'fieldkit' }, { name: 'fk:format', value: String(FORMAT) }, ...(title ? [{ name: 'Title', value: title }] : [])], own = []; let bufs = [], fm
  if (field) {
    const vals = {}; for (const b of [...bodies, ...fittings]) for (const [k, p] of Object.entries(b.params)) if ((vals[k] ??= p.value) !== p.value) throw new RangeError(`two bodies use different values for the parameter ${k}`)
    const B = new Builder(vals), from = mesh ? FIELDS : ROOT, steps = {}
    ;[...bodies, ...fittings].forEach((b, k) => {
      const [lo, hi] = b.box(), pad = .02 * size([lo, hi]), fit = k >= bodies.length, name = b.name ?? (fit ? `fitting ${k + 1 - bodies.length}` : `body ${k + 1}`)   /* box and not extent: thin struts fall through its coarse mesh, and other programs cut the shape off at this box */, ps = Object.entries(b.props), f = B.fid(new Fn(name, [['pos', V]], { distance: b.field, ...(b.colour && { color: b.colour }), ...Object.fromEntries(ps.map(([, v], i) => [`property_${i}`, v])) })), ls = { functionid: f, channel: 'distance', minfeaturesize: 0, meshbboxonly: true }
      if (b.colour || ps.length) { const id = ls.volumeid = B.id(); B.res.push({ kind: 'xml', id, tag: 'v:volumedata', attrs: { id: String(id) }, children: [...(b.colour ? [{ tag: 'v:color', attrs: { functionid: String(f), channel: 'color' } }] : []), ...ps.map(([n], i) => ({ tag: 'v:property', attrs: { name: `fk:${slug(n)}`, functionid: String(f), channel: `property_${i}` } }))] }) }
      const [v, t] = boxMesh(lo.map(x => x - pad), hi.map(x => x + pad)), m = ls.meshid = B.id(); B.res.push({ id: m, kind: 'mesh', attrs: { type: 'other', name: `${name} bounds` }, vertices: B.buf(v), triangles: B.buf(t) }); const id = B.id(); if (!fit) own.push(id); B.res.push({ id, kind: 'levelset', attrs: { type: fit ? 'other' : 'model', name }, levelset: ls, metadata: meta({ 'fk:bounds': Object.keys(b.params).length ? 'loose' : 'tight', 'fk:fitting': fit ? 1 : undefined, 'fk:pieces': b.pieces === 1 ? undefined : b.pieces }) })
    })
    if (step) for (const [s, id] of B.ids) if (s instanceof Source && s.step) { let p = steps[s.stepSha]; if (!p) { const n = slug(s.name); p = steps[s.stepSha] = `/3D/step/${n}${Object.values(steps).some(q => q.includes(n)) ? '_' + (Object.keys(steps).length + 1) : ''}.step`; doc.parts.push({ path: p, data: B.buf(s.step) }); doc.rels.push({ source: from, id: `step${doc.parts.length}`, type: 'http://schemas.openxmlformats.org/package/2006/relationships/mustpreserve', target: p }) } B.res.find(r => r.id === id).metadata = meta({ 'fk:step': p, 'fk:step-sha256': s.stepSha, 'fk:mesh-sha256': sha256(s.verts, s.tris), 'fk:tolerance': s.tol }) }
    bufs = B.bufs; doc.parts.push(...B.parts); B.parts.forEach((p, k) => doc.rels.push({ source: from, id: `img${k}`, type: 'http://schemas.microsoft.com/3dmanufacturing/2013/01/3dtexture', target: p.path }))
    const used = ['fk', 'i', 'v', ...(B.res.some(r => r.sets) ? ['t'] : []), ...(B.res.some(r => r.beamlattice) ? ['b'] : [])].sort(); fm = { path: from, xmlns: Object.fromEntries(used.map(k => [k, NS[k]])), required: ['v', 'i', ...(used.includes('b') ? ['b'] : [])], attrs: { unit: 'millimeter', 'xml:lang': 'en-US' }, metadata: mesh ? [] : head, resources: B.res, build: mesh ? [] : own.map(objectid => ({ objectid })) }; if (!mesh) doc.models.push(fm)
  }
  if (mesh) {
    const res = [], build = []; bodies.forEach((b, k) => {
      const n = b.field.node, src = n.op === 'mesh' && n.args[0] === pos && h === undefined ? n.args[1].node.attrs.value : null, m = src ?? meshes?.[k] ?? loose(b, b._ready({ h, tell }), warn), digest = sha256(m.verts, m.tris), o = { id: k + 1, kind: 'mesh', attrs: { type: 'model', name: b.name ?? src?.name ?? `body ${k + 1}`, 'p:UUID': uuid(digest) }, vertices: bufs.push(m.verts) - 1, triangles: bufs.push(m.tris) - 1 }
      if (src?.faces.length) o.sets = src.faces.map(([name, a, c], j) => ({ name, identifier: `face${j}`, ranges: [a, c - 1] })); if (field) { o.extra = [{ tag: 'pa:alternatives', attrs: {}, children: [{ tag: 'pa:alternative', attrs: { objectid: String(own[k]), UUID: uuid(digest, 'field'), path: FIELDS, modelresolution: 'fullres' } }] }]; o.metadata = meta({ 'fk:field': own[k], 'fk:mesh-sha256': digest, 'fk:mesh-cell': m.h ? +m.h.toPrecision(6) : undefined }) } res.push(o); build.push({ objectid: k + 1, attrs: { 'p:UUID': uuid(digest, 'item', k) } })
    })
    doc.models.push({ path: ROOT, xmlns: Object.fromEntries(['p', 'pa', 'fk', ...(res.some(o => o.sets) ? ['t'] : [])].map(k => [k, NS[k]])), recommended: ['p', 'pa'], attrs: { unit: 'millimeter', 'xml:lang': 'en-US' }, metadata: head, resources: res, build, build_attrs: { 'p:UUID': uuid('build', ...res.map(o => o.attrs['p:UUID'])) } }); if (field) { doc.models.push(fm); doc.rels.push({ source: ROOT, id: 'fields', type: MODEL, target: FIELDS }) }
  }
  return write(doc, bufs, level)
}

/** Size of the cells that a mesh was made with, from its shorter edges (for files that do not name it) */
function cellOf(v, t) { const e = [], n = 3 * Math.max(1, Math.floor(t.length / 150000)); for (let i = 0; i + 2 < t.length; i += n) for (let k = 0; k < 3; k++) { const a = 3 * t[i + k], b = 3 * t[i + (k + 1) % 3]; e.push(Math.hypot(v[a] - v[b], v[a + 1] - v[b + 1], v[a + 2] - v[b + 2])) } return 1.15 * Float64Array.from(e).sort()[e.length >> 2] || undefined }

/** Binary STL of one or more meshes, as parts for new Blob(parts) or for writing one after the other: the file is several times as large as the mesh. */
export function* stl(meshes) {
  meshes = [meshes].flat(); const head = new Uint8Array(84); new TextEncoder().encodeInto('fieldkit', head); new DataView(head.buffer).setUint32(80, meshes.reduce((a, m) => a + m.tris.length / 3, 0), true); yield head; const B = 65536
  for (const { verts: v, tris: t } of meshes) for (let s = 0; s < t.length; s += 3 * B) {
    const n = Math.min(B, (t.length - s) / 3), o = new DataView(new ArrayBuffer(50 * n)); for (let i = 0, q = 0; i < n; i++, q += 50) {
      const a = 3 * t[s + 3 * i], b = 3 * t[s + 3 * i + 1], c = 3 * t[s + 3 * i + 2], ux = v[b] - v[a], uy = v[b + 1] - v[a + 1], uz = v[b + 2] - v[a + 2], wx = v[c] - v[a], wy = v[c + 1] - v[a + 1], wz = v[c + 2] - v[a + 2], x = uy * wz - uz * wy, y = uz * wx - ux * wz, z = ux * wy - uy * wx, l = Math.sqrt(x * x + y * y + z * z) || 1
      o.setFloat32(q, x / l, true); o.setFloat32(q + 4, y / l, true); o.setFloat32(q + 8, z / l, true); for (let k = 0; k < 3; k++) { o.setFloat32(q + 12 + 4 * k, v[a + k], true); o.setFloat32(q + 24 + 4 * k, v[b + k], true); o.setFloat32(q + 36 + 4 * k, v[c + k], true) }
    } yield new Uint8Array(o.buffer)
  }
}

/** An opened 3MF file: `bodies` can be combined, changed and saved again; `fittings` are shown with them, but not part of the design; `notes` tells what could not be used. */
export class Document {
  constructor(data) {
    Object.assign(this, read(data)); this.notes = []; this.bodies = []; this._s = new Map(); this._f = new Map(); this._m = new Map(this.doc.models.map(m => [m.path, m])); this._p = new Map(this.doc.parts.map(p => [p.path, p.data])); const root = this.doc.models[0]; this.title = root.metadata?.find(m => m.name === 'Title')?.value; const v = root.metadata?.find(m => m.name === 'fk:format')?.value ?? '1'; this.newer = +v > FORMAT; if (this.newer) this.notes.push(`the file was written by a newer fieldkit (format ${v}, this one knows ${FORMAT}). What it does not know is left out`); this.metadata = Object.fromEntries((root.metadata ?? []).map(m => [m.name, m.value]))
    for (const it of root.build) { const b = this._object(it.attrs?.['p:path'] ?? root.path, it.objectid); if (b) this.bodies.push(placed(b, it.transform)) }
    this.fittings = this.doc.models.flatMap(m => m.resources.filter(r => r.kind === 'levelset' && mdOf(r)['fk:fitting']).map(r => this._object(m.path, r.id)))
  }
  _res(path, id) { const m = this._m.get(path); m.byId ??= new Map(m.resources.map(r => [r.id, r])); const r = m.byId.get(+id); if (!r) throw new RangeError(`resource ${id} is missing from ${path}`); return r }
  source(path, id) {
    const key = path + '#' + id; if (this._s.has(key)) return this._s.get(key); const r = this._res(path, id), md = mdOf(r), B = this.bufs, l = r.beamlattice, o = new Source({ name: r.attrs.name ?? `object_${id}`, verts: B[r.vertices], tris: B[r.triangles], faces: (r.sets ?? []).filter(q => q.ranges.length === 2).map(q => [q.name ?? q.identifier, q.ranges[0], q.ranges[1] + 1]) }), p = md['fk:step']
    if (l && !o.tris.length) { const d = +(l.attrs.radius ?? 1); o.beams = B[l.beams]; o.radii = B[l.radii].slice(); for (let i = 0; i < o.radii.length; i += 2) { if (isNaN(o.radii[i])) o.radii[i] = d; if (isNaN(o.radii[i + 1])) o.radii[i + 1] = o.radii[i] } if (l.caps !== undefined) o.caps = B[l.caps].map(c => c || ({ hemisphere: 2, butt: 3 }[l.attrs.cap] ?? 1)) }
    if (p) { const b = this._p.has(p) ? B[this._p.get(p)] : null; if (b && sha256(b) === md['fk:step-sha256'] && sha256(o.verts, o.tris) === md['fk:mesh-sha256']) Object.assign(o, { step: b, stepSha: md['fk:step-sha256'], tol: md['fk:tolerance'] }); else this.notes.push(`${o.name}: the STEP file ${b ? 'no longer belongs to the stored mesh' : 'was removed by another program'}; using the mesh`) }
    this._s.set(key, o); return o
  }
  function(path, id) {
    const key = path + '#' + id; if (this._f.has(key)) return this._f.get(key); const r = this._res(path, id); let f
    if (r.kind === 'xml') { const im = this._res(path, r.attrs.image3did), parts = {}; for (const t of im.children ?? []) for (const c of t.children ?? []) if (this._p.has(c.attrs.path)) parts[c.attrs.path] = this.bufs[this._p.get(c.attrs.path)]; f = new Fn(r.attrs.displayname ?? `image_${id}`, [['pos', V]], null, { images: [im, r], parts, record: {}, deps: new Map(), outTypes: [['color', V], ...['red', 'green', 'blue', 'alpha'].map(c => [c, S])] }) }
    else {
      const deps = new Map(), uses = new Map(), ids = new Map(); f = new Fn(r.name, r.in.map(i => [i[0], i[1]]), null, { record: r, deps, uses, outTypes: r.out.map(o => [o[0], o[1]]) }); const res = i => { if (!deps.has(i)) { const k = this._res(path, i).kind; deps.set(i, k === 'function' || k === 'xml' ? this.function(path, i) : this.source(path, i)) } }
      for (const n of r.nodes) if (n.op === 'constresourceid') { ids.set(n.id, +n.attrs.value); res(+n.attrs.value) }
      for (const n of r.nodes) { const k = KINDS.indexOf(n.op); if (k < 0) continue; const i = n.attrs?.objectid !== undefined ? +n.attrs.objectid : ids.get(n.in.find(a => a[1] === R)?.[2].split('.')[0]); if (i === undefined) continue; res(i); uses.set(i, (uses.get(i) ?? new Set()).add(k)) }
    }
    this._f.set(key, f); return f
  }
  _object(path, id, depth = 0) {
    const r = this._res(path, id), name = r.attrs?.name, md = mdOf(r)
    if (r.kind === 'mesh') {
      if (md['fk:field'] && this._m.has(FIELDS)) { if (sha256(this.bufs[r.vertices], this.bufs[r.triangles]) === md['fk:mesh-sha256']) { let b; try { b = this._object(FIELDS, +md['fk:field']) } catch (e) { if (!this.newer) throw e; this.notes.push(`${name ?? 'an object'}: its design needs a newer fieldkit (${e.message}); using the stored mesh`); return mesh(this.bufs[r.vertices], this.bufs[r.triangles], name) } if (b) { const verts = this.bufs[r.vertices], tris = this.bufs[r.triangles]; b.cell = +md['fk:mesh-cell'] || cellOf(verts, tris); b.stored = { verts, tris, h: b.cell } } return b } this.notes.push(`${name ?? 'an object'}: the mesh was changed by another program; using it instead of the stored design`) }
      const alt = (r.extra ?? []).filter(e => e.tag === 'pa:alternatives').flatMap(e => e.children ?? [])[0]?.attrs; if (alt && !md['fk:field'] && !depth && (alt.modelresolution ?? 'fullres') === 'fullres' && this._m.has(alt.path ?? path)) return this._object(alt.path ?? path, +alt.objectid, 1)
      if (!this.bufs[r.triangles].length && !r.beamlattice) return null
      const s = this.source(path, id); return this._tint(body(s).named(name), r.mesh_attrs?.['v:volumeid'], path)
    }
    if (r.kind === 'components') { const bs = r.components.map(c => { const b = this._object(c.attrs?.['p:path'] ?? path, c.objectid, depth + 1); return b && placed(b, c.transform) }).filter(Boolean); return bs.length ? bs.reduce((a, b) => a.union(b)).named(name) : null }
    if (r.kind === 'levelset') {
      const l = r.levelset, d = this.function(path, l.functionid).call(l.transform ? affine(pos, l.transform) : pos)[l.channel], [lo, hi] = this.source(path, l.meshid).box; let b
      if (md['fk:bounds'] === 'loose') { b = new Body(d); b.hint = [lo, hi] } else if (md['fk:bounds'] === 'tight') b = new Body(d, lo, hi); else b = new Body(d).intersect(l.meshbboxonly ? box(...each(i => hi[i] - lo[i])).move(...each(i => (lo[i] + hi[i]) / 2)) : body(this.source(path, l.meshid)))
      const t = this._tint(b.named(name), l.volumeid, path); t.hint = b.hint; t.pieces = +md['fk:pieces'] || 1; return t
    }
    this.notes.push(`${name ?? 'an object'} uses geometry that is not supported and was left out`); return null
  }
  _tint(b, vid, path) { if (vid) for (const c of this._res(path, vid).children ?? []) { const a = c.attrs, t = a.transform?.split(/\s+/).map(Number); if (c.tag !== 'v:color' && c.tag !== 'v:property') continue; const v = this.function(path, a.functionid).call(t ? affine(pos, t) : pos)[a.channel]; b = c.tag === 'v:color' ? b.color(v) : b.attribute(a.name.split(':').pop(), v) } return b }
  get params() { return Object.assign({}, ...[...this.bodies, ...this.fittings].map(b => b.params)) }
  /** New parameter values for all bodies that have them. */
  set(values) { const one = b => { const p = b.params, v = Object.fromEntries(Object.entries(values).filter(([k]) => k in p)); return Object.keys(v).length ? b.set(v) : b }; this.bodies = this.bodies.map(one); this.fittings = this.fittings.map(one) }
  /** { path: bytes } of the STEP files inside */
  get step() { return Object.fromEntries([...this._p].filter(([p]) => /\.ste?p$/i.test(p)).map(([p, i]) => [p, this.bufs[i]])) }
  save(o) { return save(this.bodies, { title: this.title, fittings: this.fittings, ...o }) }
}
/** Open a 3MF file from its bytes. */
export const load = data => new Document(data)

// --- shapes, centred on the origin; sizes may be numbers, parameters or fields
export function box(x, y = x, z = x, { round = 0 } = {}) { const h = [x, y, z].map(c => reach(c) / 2); return new Body(lib.box(pos, vec(...[x, y, z].map(c => mul(c, .5))), round), h.map(c => -c), h, { name: 'box' }) }
export function sphere(r) { const k = reach(r); return new Body(sub(length(pos), r), each(() => -k), each(() => k), { name: 'sphere' }) }
export function cylinder(r, height, { round = 0 } = {}) { const k = reach(r), h = reach(height) / 2; return new Body(lib.cylinder(pos, r, mul(height, .5), round), [-k, -k, -h], [k, k, h], { name: 'cylinder' }) }
export function cone(bottom, top, height) { const k = Math.max(reach(bottom), reach(top)), h = reach(height) / 2; return new Body(lib.cone(pos, bottom, top, mul(height, .5)), [-k, -k, -h], [k, k, h], { name: 'cone' }) }
export function capsule(a, b, r, r2 = r) { const k = Math.max(reach(r), reach(r2)), c = each(i => [constOf(a[i]), constOf(b[i])]), ok = c.every(q => q[0] !== null && q[1] !== null); return new Body(lib.capsule(pos, a, b, r, r2), ok ? c.map(q => Math.min(...q) - k) : undefined, ok ? c.map(q => Math.max(...q) + k) : undefined, { name: 'capsule' }) }
export function torus(r, tube) { const t = reach(tube), k = reach(r) + t; return new Body(lib.torus(pos, r, tube), [-k, -k, -t], [k, k, t], { name: 'torus' }) }
export function rectangle(x, y, { round = 0 } = {}) { const a = reach(x) / 2, b = reach(y) / 2; return new Body(lib.rectangle(pos, mul(x, .5), mul(y, .5), round), [-a, -b, -Infinity], [a, b, Infinity], { name: 'rectangle' }) }
export function circle(r) { const k = reach(r); return new Body(sub(sqrt(add(mul(pos.x, pos.x), mul(pos.y, pos.y))), r), [-k, -k, -Infinity], [k, k, Infinity], { name: 'circle' }) }
/** Everything below axis = at. */
export function plane(axis = 'z', at_ = 0) { const i = 'xyz'.indexOf(axis), hi = [...INF3]; hi[i] = reach(at_); return new Body(sub([...pos][i], at_), undefined, hi, { name: 'plane' }) }
/** Wall along a periodic minimal surface: gyroid, schwarz, diamond, iwp, neovius, frd, lidinoid or split_p. solid instead of thickness fills one side. */
export function tpms(kind, cell = 10, thickness = 1, { solid } = {}) { const d = mul(lib[kind](mul(pos, div(2 * Math.PI, cell))).distance, cell).named(kind); return new Body(solid !== undefined ? sub(d, solid) : sub(abs(d), mul(thickness, .5)), undefined, undefined, { name: kind }) }
export const gyroid = (cell, thickness, o) => tpms('gyroid', cell, thickness, o)
/** low where the field is below start, high above end, and a straight transition between. */
export const ramp = (field, start, end, low = 0, high = 1) => add(low, mul(sub(high, low), clamp(div(sub(field, start), sub(end, start)), 0, 1)))
export const noise = (scale = 10) => lib.noise(add(div(pos, scale), [0, .5, .25]))
