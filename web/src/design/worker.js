// Runs the fieldkit core off the main thread: opens designs, meshes, slices, measures and saves them.
import * as fk from '../../../js/index.js'
const ready = fk.init(); let D, h0 = []
const box = v => { const lo = [1 / 0, 1 / 0, 1 / 0], hi = [-1 / 0, -1 / 0, -1 / 0]; for (let i = 0; i < v.length; i++) { const k = i % 3; if (v[i] < lo[k]) lo[k] = v[i]; if (v[i] > hi[k]) hi[k] = v[i] } return [lo, hi] }

/** Normals that are smooth across curved surfaces and split where faces meet at more than about 35 degrees. */
function shade(v, t) {
  const n = v.length / 3, m = t.length / 3, F = new Float32Array(t.length), N = new Float32Array(v.length)
  for (let i = 0; i < m; i++) {
    const a = 3 * t[3 * i], b = 3 * t[3 * i + 1], c = 3 * t[3 * i + 2], ux = v[b] - v[a], uy = v[b + 1] - v[a + 1], uz = v[b + 2] - v[a + 2], wx = v[c] - v[a], wy = v[c + 1] - v[a + 1], wz = v[c + 2] - v[a + 2], x = uy * wz - uz * wy, y = uz * wx - ux * wz, z = ux * wy - uy * wx
    F[3 * i] = x; F[3 * i + 1] = y; F[3 * i + 2] = z; for (const k of [a, b, c]) { N[k] += x; N[k + 1] += y; N[k + 2] += z }
  }
  const unit = (A, k) => { const l = Math.hypot(A[k], A[k + 1], A[k + 2]) || 1; A[k] /= l; A[k + 1] /= l; A[k + 2] /= l }; const W = new Float32Array(m); for (let i = 0; i < m; i++) { W[i] = Math.hypot(F[3 * i], F[3 * i + 1], F[3 * i + 2]); unit(F, 3 * i) } for (let k = 0; k < v.length; k += 3) unit(N, k)
  const sharp = new Uint8Array(n); for (let i = 0; i < m; i++) if (W[i] > 0) for (let q = 0; q < 3; q++) { const k = t[3 * i + q]; if (F[3 * i] * N[3 * k] + F[3 * i + 1] * N[3 * k + 1] + F[3 * i + 2] * N[3 * k + 2] < .94) sharp[k] = 1 }
  const at = new Map(); for (let i = 0; i < m; i++) for (let q = 0; q < 3; q++) { const k = t[3 * i + q]; if (sharp[k]) (at.get(k) ?? at.set(k, []).get(k)).push(3 * i + q) }
  const idx = t.slice(), src = [], nn = []; for (const [k, cs] of at) { const made = []; for (const c of cs) { const f = 3 * Math.floor(c / 3); let x = 0, y = 0, z = 0; for (const o of cs) { const g = 3 * Math.floor(o / 3); if (F[f] * F[g] + F[f + 1] * F[g + 1] + F[f + 2] * F[g + 2] > .82) { const w = W[g / 3]; x += F[g] * w; y += F[g + 1] * w; z += F[g + 2] * w } } const l = Math.hypot(x, y, z) || 1; x /= l; y /= l; z /= l; let j = made.find(e => e[1] * x + e[2] * y + e[3] * z > .9995); if (!j) { j = [n + src.length, x, y, z]; made.push(j); src.push(k); nn.push(x, y, z) } idx[c] = j[0] } }
  const V = new Float32Array(v.length + 3 * src.length), M = new Float32Array(V.length); V.set(v); M.set(N); src.forEach((k, i) => V.set(v.subarray(3 * k, 3 * k + 3), v.length + 3 * i)); M.set(nn, v.length); return { verts: V, normals: M, tris: idx }
}
/** numbers about a mesh and, unless the field itself is drawn, the mesh */
function shown(b, m, final, draw) { const s = draw ? shade(m.verts, m.tris) : null; return { ...s, colors: s && b.colours(s.verts), box: box(m.verts), count: m.tris.length / 3, mass: final ? fk.mass(m) : null } }
/** range of the slider of a parameter */
const span = p => [p.min ?? Math.min(0, p.value * 3), p.max ?? Math.max(1, p.value * 3)]
let all = null, spans = {}, fitted = true   // fitted: the fittings are shown
const seen = () => fitted ? [...D.bodies, ...D.fittings] : D.bodies, whole = () => seen().reduce((a, b) => a.union(b))
/** Fittings for the screen: they are drawn, but not measured. draw: triangles of a size that suits thin parts, for pages without WebGPU; otherwise only their box */
const extra = draw => !fitted ? [] : D.fittings.map(b => { const d = b.box(); if (!draw) return { extra: true, box: d, count: 0 }; const L = long(Float32Array.of(...d[0], ...d[1])), n = b.mesh({ h: L / 150 }).tris.length / 3; return { ...shown(b, b.mesh({ h: L / Math.min(600, Math.max(150, 150 * Math.sqrt(4e5 / n))) }), false, true), extra: true } })
const buffers = o => { const r = new Set(), go = v => { if (ArrayBuffer.isView(v)) r.add(v.buffer); else if (v && typeof v === 'object') Object.values(v).forEach(go) }; go(o); return [...r] }

/** The mesh that came with the file, as long as nothing has changed */
const given = b => { const n = b.field.node; return b.stored ?? (n.op === 'mesh' && n.args[0] === fk.pos ? n.args[1].node.attrs.value : null) }
const long = v => { const [lo, hi] = box(v); return Math.max(...hi.map((x, k) => x - lo[k])) }
/** With the cells that suited the body when it was saved, or larger ones where a parameter has made it too big for that */
const finest = (b, most) => { for (let h = b.cell; ; h *= 1.4) try { return b.mesh({ h: Math.min(h, most) }) } catch (e) { if (!/larger cells/.test(e.message) || h >= most) throw e } }
/** Triangles for the screen: those of the file while nothing has changed; otherwise with smaller cells than h where the walls of the design need them, up to about a million triangles */
const drawn = (b, h) => { if (b.stored) return { verts: b.stored.verts.slice(), tris: b.stored.tris.slice() }; const m = b.mesh({ h }), g = Math.max(b.cell || h, h * Math.sqrt(m.tris.length / 3e6)); if (g > .8 * h) return m; try { return b.mesh({ h: g }) } catch { return m } }
/** Size of the cells to start with for a level of detail. The cells that the file was made with are fine enough for its walls. */
const cell = (b, i, cells) => { const c = b.cell, L = h0[i]; if (!c) return L / cells; return cells === 100 ? c : cells > 100 ? c * (cells > 200 ? .64 : .8) : c < .95 * L / 200 ? 1.4 * c : L / cells }
/** What the page says about the pieces of a body */
const report = (b, m) => { const l = fk.shells(m).slice(b.pieces); return { name: b.name, count: m.pieces, meant: b.pieces, settled: m.settled, h: m.h, scraps: l.filter(p => p.scrap).length, loose: [...l.filter(p => !p.scrap).slice(0, 3), ...l.filter(p => p.scrap).slice(0, 1)] } }
/** STL as a blob that grows part by part, so that the file is never in memory as a whole */
const stl = meshes => { const parts = []; for (const p of fk.stl(meshes)) parts.push(new Blob([p])); return new Blob(parts, { type: 'model/stl' }) }

const run = {
  open({ data, draw }) {
    D = fk.load(data); fitted = true; if (!D.bodies.length) throw new Error('the file has no objects to build'); const outs = []
    D.bodies.forEach((b, i) => { const m = b.stored ? { verts: b.stored.verts.slice(), tris: b.stored.tris.slice() } : b.mesh(), L = h0[i] = long(m.verts); outs.push(shown(b, m, true, draw)) }); spans = Object.fromEntries(Object.entries(D.params).map(([k, p]) => [k, span(p)]))
    const fns = D.doc.models.flatMap(m => m.resources.filter(r => r.kind === 'function').map(r => ({ name: r.name, nodes: r.nodes.length }))), geo = [...D._s.values()].map(s => ({ name: s.name, count: (s.tris?.length ?? 0) / 3 || s.beams?.length / 2, beams: !!s.beams, faces: s.faces.length, step: !!s.step }))
    all = null; return { title: D.title, about: D.metadata.Description, material: D.metadata['fk:material'] ?? D.metadata['fk:Material'], params: Object.fromEntries(Object.entries(D.params).map(([k, p]) => [k, { ...p, min: spans[k][0], max: spans[k][1] }])), notes: D.notes, bodies: D.bodies.map(b => b.name), fittings: D.fittings.map(b => b.name), meshes: [...outs, ...extra(draw)], functions: fns, geometry: geo.filter(g => !/ bounds$/.test(g.name)), step: Object.entries(D.step).map(([p, b]) => ({ name: p.split('/').pop(), bytes: b.length })) }
  },
  /** what the GPU needs to draw all bodies as one field; names: the parameters in the order it wants them */
  view({ shape, values, fittings }) { if (values) D.set(values); if (fittings !== undefined) fitted = fittings; all = whole(); return { ...all.view(spans, shape), names: all.tape().info.params.map(p => p.name) } },
  set({ values, cells, final, draw, fittings }) { D.set(values); if (fittings !== undefined) fitted = fittings; return [...D.bodies.map((b, i) => { try { const h = h0[i] / cells, fine = b.cell && b.cell < h; return fine && final ? draw ? shown(b, drawn(b, h), !!b.stored, true) : shown(b, finest(b, h), true) : shown(b, b.mesh({ h }), final && !fine, draw) } catch (e) { if (e instanceof RangeError) return { error: e.message }; throw e } }), ...extra(draw)] },
  /** Volume, area and centre of every body, with the cells that the file was made with: thin walls get lost in the coarser ones that are drawn */
  mass() { return D.bodies.map((b, i) => fk.mass(b.cell ? finest(b, h0[i] / 100) : b.mesh({}))) },
  /** Distances of the union of all that is shown on a plane: n x n values over [u0, u1] x [v0, v1]. */
  slice({ axis, at, u, v, n }) { const p = new Float32Array(3 * n * n), a = (axis + 1) % 3, b = (axis + 2) % 3; for (let j = 0, k = 0; j < n; j++) for (let i = 0; i < n; i++, k += 3) { p[k + axis] = at; p[k + a] = u[0] + (u[1] - u[0]) * (i + .5) / n; p[k + b] = v[0] + (v[1] - v[0]) * (j + .5) / n } let r; for (const q of seen()) { const d = q.distance(p); if (!r) r = d; else for (let i = 0; i < r.length; i++) if (d[i] < r[i]) r[i] = d[i] } return r },
  /** Material straight behind a surface point. */
  wall({ point, normal, length }) { const n = 1500, p = new Float32Array(3 * n); for (let i = 0; i < n; i++) for (let k = 0; k < 3; k++) p[3 * i + k] = point[k] - normal[k] * length * (i + 1) / n; let r = null; for (const b of seen()) { const d = b.distance(p); let i = 0; while (i < n && i < 8 && d[i] > 0) i++; if (i === 8) continue; while (i < n && d[i] <= 0) i++; if (i < n) r = Math.max(r ?? 0, length * (i + (i ? d[i - 1] / (d[i - 1] - d[i]) : 0)) / n) } return r },
  /** Pieces of the bodies as the file has them; null for a body without a mesh */
  pieces() { return D.bodies.map(b => { const m = given(b); if (!m) return null; const [pieces, crumbs] = fk.counts(m); return report(b, { ...m, h: b.cell, pieces, settled: crumbs <= 20 }) }) },
  /** STL of the meshes in the file, or null when there are none */
  stl() { const ms = D.bodies.map(given); return ms.every(Boolean) ? { blob: stl(ms), count: ms.reduce((a, m) => a + m.tris.length / 3, 0) } : null },
  /** For a worker of its own: opens the file again, makes meshes with cells small enough for the walls (unless they are given) and writes a file. type: "3mf", "stl" or nothing. */
  async make({ file, values, cells, type, meshes, pieces }) {
    let last = 0; const tell = s => { const t = performance.now(); if (t - last > 80 || !s.done) { last = t; postMessage({ tell: s }) } }
    if (!meshes || type === '3mf') { tell({ step: 'open' }); D = fk.load(new Uint8Array(await file.arrayBuffer())); D.bodies.forEach((b, i) => { const m = given(b); h0[i] = m ? long(m.verts) : Math.max(...b.box().reduce((lo, hi) => hi.map((x, k) => x - lo[k]))) }); D.set(values) }
    if (!meshes) { const of = D.bodies.length; meshes = D.bodies.map((b, i) => b.printMesh({ h: cell(b, i, cells), tell: s => tell({ ...s, done: (i + s.done) / of }) })); pieces = D.bodies.map((b, i) => report(b, meshes[i])) }
    if (type) tell({ step: 'write' }); const blob = type === '3mf' ? new Blob([D.save({ meshes })], { type: 'model/3mf' }) : type ? stl(meshes) : null; return { blob, meshes, pieces, count: meshes.reduce((a, m) => a + m.tris.length / 3, 0) }
  },
  step(name) { return Object.entries(D.step).find(([p]) => p.endsWith('/' + name))[1].slice() },
}
onmessage = async ({ data: { id, cmd, arg } }) => { const t = performance.now(); try { await ready; const r = await run[cmd](arg); postMessage({ id, r, ms: performance.now() - t }, buffers(r)) } catch (e) { postMessage({ id, error: e instanceof WebAssembly.RuntimeError ? 'the browser did not give enough memory for this; choose less detail' : e.message ?? String(e) }) } }
