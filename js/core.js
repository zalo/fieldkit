// Binding to fieldkit.wasm, the same C++ core that the Python package uses. One thread; call it from a worker for large parts.
let X, U8, U32, F32, F64, DV, watch = null
const enc = new TextEncoder(), dec = new TextDecoder()
const CORE = 2   // the interface this file was written for; the same number as `core` in python/fieldkit/_version.py
export class FieldkitError extends Error {}

/** Load the WebAssembly core. source: URL, Response, bytes or WebAssembly.Module; default: fieldkit.wasm next to this file. */
export async function init(source) {
  if (X) return
  source ??= new URL('./fieldkit.wasm', import.meta.url)
  if (source instanceof URL && source.protocol === 'file:') source = await (await import(/* @vite-ignore */ 'node:' + 'fs/promises')).readFile(source)
  if (typeof source === 'string' || source instanceof URL) source = await fetch(source)
  if (typeof Response !== 'undefined' && source instanceof Response) { if (!source.ok) throw new FieldkitError(`fieldkit.wasm: ${source.status}`); source = await source.arrayBuffer() }
  const mod = source instanceof WebAssembly.Module ? source : await WebAssembly.compile(source), no = () => 8
  const e = (await WebAssembly.instantiate(mod, { wasi_snapshot_preview1: { fd_close: no, fd_seek: no, fd_write: no }, env: { progress: x => watch?.(x) } })).exports
  e._initialize(); const has = e.fk_core?.() ?? 0; if (has !== CORE) throw new FieldkitError(`fieldkit.wasm has interface ${has}, but this JavaScript needs ${CORE}: they come from different versions. Take both files from the same release, or run: python native/make.py wasm`)
  X = e
}
/** Runs f; tell(x) hears from the long steps inside, from 0 to 1, while they work. */
export function progress(tell, f) { const was = watch; watch = tell; try { return f() } finally { watch = was } }
function view() { const b = X.memory.buffer; if (!U8 || U8.buffer !== b) { U8 = new Uint8Array(b); U32 = new Uint32Array(b); F32 = new Float32Array(b); F64 = new Float64Array(b); DV = new DataView(b) } }
const bytesOf = a => a instanceof Uint8Array ? a : ArrayBuffer.isView(a) ? new Uint8Array(a.buffer, a.byteOffset, a.byteLength) : new Uint8Array(a)

/** Runs f with put(typed array or string) -> address; everything put is freed afterwards. */
function scope(f) {
  const own = [], room = n => { const p = X.fk_alloc(n) >>> 0; if (!p) throw new FieldkitError('out of memory'); own.push(p); view(); return p }
  const put = a => { const b = typeof a === 'string' ? enc.encode(a) : bytesOf(a), p = room(b.length + 8); U8.set(b, p); return p }
  try { if (!X) throw new FieldkitError('call await init() first'); return f(put, room) } finally { for (const p of own) X.fk_dealloc(p) }
}
const list = (put, bufs) => { const b = bufs.map(bytesOf); return [b.length, put(Uint32Array.from(b, put)), put(BigUint64Array.from(b, a => BigInt(a.length)))] }
function cstr(p) { view(); let e = p >>>= 0; while (U8[e]) e++; return dec.decode(U8.subarray(p, e)) }
const check = h => { if (!h) throw new FieldkitError(cstr(X.fk_error())); return h }
const u64 = p => { view(); return Number(DV.getBigUint64(p, true)) }
const text = s => { const b = enc.encode(s); return [b, BigInt(b.length)] }
function take(room, h) { const n = room(8), p = X.fk_blob(h, n) >>> 0, r = U8.slice(p, p + u64(n)); X.fk_blob_free(h); return r }

/** 3MF bytes -> { doc, bufs }: the contents as plain objects, with meshes and attached files as typed arrays. */
export const read = data => scope((put, room) => {
  const b = bytesOf(data), h = check(X.fk_read(put(b), BigInt(b.length)))
  try {
    const n = room(8), t = room(4); let p = X.fk_doc_json(h, n) >>> 0; const doc = JSON.parse(dec.decode(U8.subarray(p, p + u64(n)))), bufs = []
    for (let i = 0, k = X.fk_doc_buffers(h); i < k; i++) { p = X.fk_doc_buffer(h, i, n, t) >>> 0; const c = U8.slice(p, p + u64(n)), y = String.fromCharCode(DV.getInt32(t, true)); bufs.push(y === 'f' ? new Float32Array(c.buffer) : y === 'I' ? new Uint32Array(c.buffer) : c) }
    return { doc, bufs }
  } finally { X.fk_doc_free(h) }
})

/** The reverse of read. level: compression 1 (fast) to 12 (small). */
export const write = (doc, bufs, level = 6) => scope((put, room) => { const [j, n] = text(JSON.stringify(doc)); return take(room, check(X.fk_write(put(j), n, ...list(put, bufs), level))) })

/** SHA-256 of some arrays in a row, in hexadecimal. */
export const sha256 = (...bufs) => scope((put, room) => { const o = room(64); X.fk_sha256(...list(put, bufs), o); return dec.decode(U8.subarray(o, o + 64)) })

/** { volume, area, centroid, inertia (about the centroid), box } of a closed mesh with density 1. */
export const mass = ({ verts, tris }) => scope((put, room) => { const o = room(17 * 8); X.fk_mass(put(verts), put(tris), BigInt(tris.length / 3), o); view(); const r = Array.from(F64.subarray(o / 8, o / 8 + 17)), [x, y, z, xy, yz, zx] = r.slice(5, 11); return { volume: r[0], area: r[1], centroid: r.slice(2, 5), inertia: [[x, xy, zx], [xy, y, yz], [zx, yz, z]], box: [r.slice(11, 14), r.slice(14)] } })

/** Number of separate solids in a closed mesh, without specks smaller than one of its cells. More than expected means loose scraps, or walls thinner than the cells of the mesh. */
export const pieces = m => counts(m)[0]
/** [pieces, crumbs]. Crumbs are specks smaller than a cell: more than a few mean that some walls are thinner than the cells, so that the mesh is torn. */
export const counts = ({ verts, tris, h = 0 }) => scope((put, room) => { const c = room(8), n = X.fk_shells(put(verts), BigInt(verts.length / 3), put(tris), BigInt(tris.length / 3), h ** 3, 0, 0, 0n, c); return [Number(n), u64(c)] })

/** The separate solids of a closed mesh, largest first: [{ volume, centre, size, share, scrap }], scrap: below 1 % of the largest. */
export const shells = ({ verts, tris, h = 0 }) => scope((put, room) => {
  const v = put(verts), t = put(tris), nv = BigInt(verts.length / 3), nt = BigInt(tris.length / 3), n = Number(X.fk_shells(v, nv, t, nt, h ** 3, 0, 0, 0n, 0)), o = room(80 * n + 8); X.fk_shells(v, nv, t, nt, h ** 3, 0, o, BigInt(n), 0); view()
  const r = Array.from({ length: n }, (_, i) => Array.from(F64.subarray(o / 8 + 10 * i, o / 8 + 10 * i + 10))), all = r.reduce((a, q) => a + q[0], 0); return r.map(q => ({ volume: q[0], centre: q.slice(1, 4), size: [0, 1, 2].map(k => q[7 + k] - q[4 + k]), share: q[0] / all, scrap: q[0] < .01 * r[0][0] }))
})

/** Takes a surface out of the core. */
const surfaceOf = (room, s, more) => { const n = room(8); try { let p = X.fk_surface_verts(s, n) >>> 0; const m = u64(n), verts = F32.slice(p / 4, p / 4 + 3 * m); p = X.fk_surface_tris(s, n) >>> 0; const k = u64(n); return { verts, tris: U32.slice(p / 4, p / 4 + 3 * k), ...more?.() } } finally { X.fk_surface_free(s) } }
/** The same closed surface within a tolerance, with fewer triangles. */
export const simplify = ({ verts, tris }, tolerance) => { let s; scope(put => { s = X.fk_simplify(put(verts), BigInt(verts.length / 3), put(tris), BigInt(tris.length / 3), 0) }); X.fk_surface_simplify(s, tolerance); return scope((_, room) => surfaceOf(room, s)) }

const reg = typeof FinalizationRegistry === 'undefined' ? null : new FinalizationRegistry(f => f())
class Handle { constructor(h, free) { this.h = h; let live = true; this.free = () => { if (live) { live = false; X[free](h) } }; reg?.register(this, this.free) } }

/** The search structure of one mesh or beam lattice, which can serve many documents. */
export class Leaf extends Handle {
  static mesh(verts, tris, signed = true) { return new Leaf(scope(put => X.fk_leaf_mesh(put(verts), verts.length / 3, put(tris), tris.length / 3, +signed)), 'fk_leaf_free') }
  static beams(nodes, beams, radii, caps) { return new Leaf(scope(put => X.fk_leaf_beams(put(nodes), put(beams), beams.length / 2, put(radii), caps ? put(caps) : 0)), 'fk_leaf_free') }
}
/** The geometry that a compiled field refers to, by model part and resource id. */
export class Leaves extends Handle {
  constructor() { if (!X) throw new FieldkitError('call await init() first'); super(X.fk_leaves_new(), 'fk_leaves_free'); this.keep = [] }
  /** kind: 0 mesh, 1 unsigned mesh, 2 beams */
  put(part, id, kind, leaf) { this.keep.push(leaf); scope(put => X.fk_leaves_put(this.h, put(part + '\0'), 4 * id + kind, leaf.h)) }
}

/** A compiled field. what: { function: id, outputs, path } or { object: id, path } or { build: index }, optionally with color: true. */
export class Tape extends Handle {
  constructor(doc, bufs, what, leaves = new Leaves()) {
    super(scope(put => { const [j, n] = text(typeof doc === 'string' ? doc : JSON.stringify(doc)), [w, m] = text(JSON.stringify(what)); return check(X.fk_compile(put(j), n, put(w), m, leaves.h, ...list(put, bufs))) }), 'fk_tape_free')
    this.leaves = leaves; this.info = scope((put, room) => JSON.parse(dec.decode(take(room, X.fk_tape_info(this.h)))))
  }
  set(name, value) { const i = this.info.params.findIndex(p => p.name === name); if (i < 0) throw new FieldkitError(`no parameter ${name}`); if (this.info.params[i].value !== value) { X.fk_tape_param(this.h, i, value); this.info.params[i].value = value } }
  /** points: x, y, z, x, y, z, ... Returns the outputs in the same order. */
  eval(points) { const p = points instanceof Float32Array ? points : Float32Array.from(points), n = p.length / this.info.inputs; return scope((put, room) => { const o = room(n * this.info.outputs * 4), a = put(p); X.fk_tape_eval(this.h, BigInt(n), a, o); view(); return F32.slice(o / 4, o / 4 + n * this.info.outputs) }) }
  /** A box around the solid within [lo, hi], or null when it is empty. */
  bounds(lo, hi, tol = Math.max(...hi.map((h, i) => h - lo[i])) / 4096, budget = 20000) { return scope(put => { const b = put(Float32Array.of(...lo, ...hi)); return X.fk_tape_bounds(this.h, b, tol, budget) ? (view(), [Array.from(F32.subarray(b / 4, b / 4 + 3)), Array.from(F32.subarray(b / 4 + 3, b / 4 + 6))]) : null }) }
  /** Closed triangle mesh of the solid, with cells of size h. */
  surface(lo, hi, h, sharp = true) {
    return scope((put, room) => { const s = check(X.fk_surface(this.h, put(Float32Array.from(lo)), put(Float32Array.from(hi)), h, +sharp)); return surfaceOf(room, s, () => ({ samples: X.fk_surface_samples(s) })) })
  }
  /** The box that bounds() gives when every parameter may lie anywhere in ranges: [[lo, hi], ...] in the order of info.params. */
  boundsOver(lo, hi, ranges, tol = Math.max(...hi.map((h, i) => h - lo[i])) / 1024, budget = 4000) { return scope(put => { const b = put(Float32Array.of(...lo, ...hi)), r = k => put(Float64Array.of(...ranges.map(q => q[k]), 0)); return X.fk_tape_bounds_over(this.h, r(0), r(1), b, tol, budget) ? (view(), [Array.from(F32.subarray(b / 4, b / 4 + 3)), Array.from(F32.subarray(b / 4 + 3, b / 4 + 6))]) : null }) }
  /** Where each source is evaluated while the field is evaluated within a box: [[lo, hi], ...]; null for sources that are not used. */
  reach(lo, hi, ranges) { const n = this.info.leaves; return scope((put, room) => { const o = room(24 * n + 4), r = k => put(Float64Array.of(...ranges.map(q => q[k]), 0)); X.fk_tape_reach(this.h, r(0), r(1), put(Float32Array.of(...lo, ...hi)), o); view(); return Array.from({ length: n }, (_, i) => { const b = Array.from(F32.subarray(o / 4 + 6 * i, o / 4 + 6 * i + 6)); return b[0] <= b[3] ? [b.slice(0, 3), b.slice(3)] : null }) }) }
  /** What FieldView needs to draw the field: { wgsl, colour, distances, ops, leaves, data }. Throws when a source has no GPU version. */
  gpu() { return scope((put, room) => { const r = JSON.parse(dec.decode(take(room, check(X.fk_tape_gpu(this.h))))); return { ...r, data: new Uint32Array(take(room, check(X.fk_tape_sources(this.h))).buffer), params: this.info.params.map(p => p.value) } }) }
  /** WGSL source. Parameters appear as PARAM(i), meshes as LEAFi(p, output). */
  wgsl(name = 'field') { return scope((put, room) => dec.decode(take(room, X.fk_tape_wgsl(this.h, put(name + '\0'))))) }
}

/** Samples on a grid of [w, h, d] cells with ch channels: where known is 0, the nearest known values go on. Returns v. */
export const fillGaps = (v, dims, ch, known) => scope(put => { const a = put(v); X.fk_fill(put(Int32Array.from(dims)), ch, a, put(known)); view(); v.set(F32.subarray(a / 4, a / 4 + v.length)); return v })
/** Values given at scattered points, on a grid that fills the box. method: 0 nearest, 1 average, 2 linear */
export const scatter = (points, values, ch, box, dims, method = 2, near = 16, smooth = 0) => scope((put, room) => { const n = dims[0] * dims[1] * dims[2] * ch, o = room(4 * n); X.fk_scatter(BigInt(points.length / 3), ch, put(Float64Array.from(points)), put(Float64Array.from(values)), put(Float64Array.from(box)), put(Int32Array.from(dims)), method, near, smooth, o); view(); return F32.slice(o / 4, o / 4 + n) })
/** 16-bit PNG of an image with 1, 3 or 4 channels, whose last row comes first. */
export const png16 = (v, w, h, ch, level = 6) => scope((put, room) => take(room, X.fk_png16(put(v), w, h, ch, level)))

const f8 = a => a instanceof Float64Array ? a : Float64Array.from(a)
/** The equations of one body on one grid of 8 x 8 x 8 cell blocks; what study.js is made of. comps: 3 for elasticity, 1 for heat conduction. Points and results are flat arrays. */
export class Fem extends Handle {
  constructor(tape, comps, lo, h, blocks, wrap = [0, 0, 0]) { super(scope(put => check(X.fk_fem_new(tape.h, comps, put(Int32Array.from(blocks)), put(Int32Array.from(wrap)), put(f8(lo)), put(f8(h)), 1))), 'fk_fem_free'); Object.assign(this, { tape, comps, lo, cell: h }) }
  _get(n, f) { return scope((put, room) => { const o = room(8 * n); f(put, o); view(); return F64.slice(o / 8, o / 8 + n) }) }
  get info() { const o = this._get(10, (_, p) => X.fk_fem_info(this.h, p)); return { cells: o[0], cut: o[1], volume: o[2], nodes: o[3], levels: o[4], steps: o[5], error: o[6], loose: o[7], looseVolume: o[8] } }
  materials(list) { scope(put => X.fk_fem_materials(this.h, list.length, put(f8(list.flatMap(m => [...m]))))) }
  cells() { const n = this.info.cells; return scope((put, room) => { const c = room(12 * n), f = room(4 * n); X.fk_fem_cells(this.h, c, f); view(); return { centre: F32.slice(c / 4, c / 4 + 3 * n), fill: F32.slice(f / 4, f / 4 + n) } }) }
  assign(scale, mat) { scope(put => X.fk_fem_assign(this.h, scale ? put(Float32Array.from(scale)) : 0, mat ? put(Uint16Array.from(mat)) : 0)) }
  hold(points, area, normals, tag, plain = false) { scope(put => X.fk_fem_springs(this.h, BigInt(points.length / 3), put(f8(points)), put(f8(area)), put(f8(normals)), +plain, tag)) }
  anchor() { X.fk_fem_anchor(this.h) }
  build(ghost = 5e-4, grip = 25, smooth = 2) { check(X.fk_fem_build(this.h, ghost, grip, smooth)) }
  clear() { X.fk_fem_rhs(this.h, 0, 0n, 0, 0) }
  push(points, forces) { scope(put => X.fk_fem_rhs(this.h, 1, BigInt(points.length / 3), put(f8(points)), put(f8(forces)))) }
  fill({ force, eigen, amount, density }) { scope(put => X.fk_fem_volume(this.h, force ? put(f8(force)) : 0, eigen ? put(f8(eigen)) : 0, amount ? put(Float32Array.from(amount)) : 0, density ? put(f8(density)) : 0)) }
  move(tag, value) { scope(put => X.fk_fem_support_load(this.h, tag, put(f8(value)))) }
  reaction(slot, tag, value) { return this._get(6, (put, o) => X.fk_fem_reaction(this.h, slot, tag, value ? put(f8(value)) : 0, o)) }
  solve(slot = 0, tol = 1e-4, most = 1000) { check(X.fk_fem_solve(this.h, slot, tol, most)) }
  work(slot = 0) { return X.fk_fem_work(this.h, slot) }
  eval(slot, points) { const n = points.length / 3, c = this.comps; return scope((put, room) => { const v = room(8 * n * c), g = room(24 * n * c); X.fk_fem_eval(this.h, slot, BigInt(n), put(f8(points)), v, g); view(); return F64.slice(v / 8, v / 8 + n * c) }) }
  strain(slot, points) { const n = points.length / 3; return this._get(n * (this.comps === 3 ? 6 : 3), (put, o) => X.fk_fem_strain(this.h, slot, BigInt(n), put(f8(points)), o)) }
  energy(a, ea, b, eb) { return this._get(this.info.cells, (put, o) => X.fk_fem_energy(this.h, a, ea ? put(f8(ea)) : 0, b, eb ? put(f8(eb)) : 0, o)) }
  // For js/solver.js, after build(). Vectors there: blocks of 512 nodes with x, y, z each, in single precision
  /** Sizes of the levels, or [] when this system has to stay on the CPU */
  levels() { const n = X.fk_gpu_levels(this.h), k = ['blocks', 'cells', 'cut', 'springs', 'ghost', 'nodes', 'unknowns', 'x', 'y', 'z', 'volume', 'top', 'materials']; return Array.from({ length: n }, (_, i) => { const o = this._get(13, (_, p) => X.fk_gpu_info(this.h, i, p)); return Object.fromEntries(k.map((q, j) => [q, o[j]])) }) }
  /** f(name, bytes) for every array of a level l = levels()[i]; the bytes are only there during the call */
  level(i, l, f) {
    scope((put, room) => {
      const size = { blocks: l.blocks * 256, cells: l.cells * 16, quads: l.cut * 256, springs: l.springs * 544, ghost: l.ghost * 6144, dinv: (l.blocks + 1) * 12288, mats: l.materials * 144 }, at = Object.values(size).map(n => room(Math.max(16, n)))
      U8.fill(0, at[5] + l.blocks * 12288, at[5] + size.dinv); X.fk_gpu_level(this.h, i, ...at); view(); const D = F32.slice(at[6] / 4, at[6] / 4 + l.materials * 36), M = new Float32Array(l.materials * 48); for (let m = 0; m < l.materials; m++) for (let r = 0; r < 6; r++) for (let c = 0; c < 6; c++) M[m * 48 + ((r > 2) * 2 + (c > 2)) * 12 + (c % 3) * 4 + r % 3] = D[m * 36 + r * 6 + c]
      Object.entries(size).forEach(([k, n], j) => f(k, k === 'mats' ? bytesOf(M) : U8.subarray(at[j], at[j] + n)))
    })
  }
  /** Inverse of the last level and the place of each of its n unknowns in a vector */
  inverse(n) { return scope((put, room) => { const a = room(4 * n * n), d = room(4 * n); X.fk_gpu_coarse(this.h, a, d); view(); return { inv: F32.slice(a / 4, a / 4 + n * n), dof: U32.slice(d / 4, d / 4 + n) } }) }
  /** The right side as it is now; n: numbers in a vector */
  rhs(n) { return scope((put, room) => { const p = room(4 * n); X.fk_gpu_rhs(this.h, p); view(); return F32.slice(p / 4, p / 4 + n) }) }
  /** Is this the solution? Residual in double precision, by the operator of the core */
  proves(slot, tol) { return !!X.fk_gpu_check(this.h, slot, tol, 0) }
  /** Takes a solution, the sum of the given vectors. false: it holds numbers that are not finite */
  take(slot, parts, steps, error) { return parts.reduce((ok, v, i) => ok && scope(put => !!X.fk_gpu_set(this.h, slot, put(v), i, steps, error)), true) }
}
/** Supports as springs alone (2) or as exact as possible (.6, the default). */
export const femThin = v => X.fk_fem_thin(v)
export const memory = () => X.memory.buffer.byteLength
