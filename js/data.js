// Fields from data: values at scattered points or on a regular grid. Mirrors python/fieldkit/points.py; stored in the 3MF as image stacks.
import { fillGaps, png16, scatter, sha256 } from './core.js'
import { Fn, S, V, add, div, lift, mul, pos, sub, vec } from './graph.js'

/** Graph values, one per channel, from samples ordered channel, x, y, z that fill the box lo..hi. dims: [nx, ny, nz]. Linear in between, constant outside. */
export function volume(data, dims, ch, lo, hi, name = 'volume', at = pos) {
  const [w, h, d] = dims, count = w * h * d, low = Array(ch).fill(Infinity), top = Array(ch).fill(-Infinity), got = []; if (data.length !== count * ch) throw new RangeError(`${data.length} samples do not fill ${dims.join(' x ')} cells`)
  for (let i = 0; i < data.length; i++) { const v = data[i], c = i % ch; if (!Number.isFinite(v)) throw new RangeError('the samples of a field have to be finite numbers'); if (v < low[c]) low[c] = v; if (v > top[c]) top[c] = v }
  const live = low.map((_, i) => i).filter(i => top[i] - low[i] > 1e-9 * Math.max(Math.abs(low[i]), Math.abs(top[i]), 1e-30)), q = div(sub(at, [...lo]), hi.map((x, i) => x - lo[i]))
  for (let g = 0; g < live.length; g += 4) {
    const c = live.slice(g, g + 4), n = c.length === 2 ? 3 : c.length, u = new Uint16Array(count * n); c.forEach((k, j) => { const s = 65535 / (top[k] - low[k]); for (let i = 0; i < count; i++) u[i * n + j] = Math.min(65535, (data[i * ch + k] - low[k]) * s + .5) })
    const key = sha256(u).slice(0, 12), label = live.length > 4 ? `${name}_${g / 4 + 1}` : name, parts = {}, sheets = Array.from({ length: d }, (_, k) => `/3D/images/${key}/${String(k).padStart(3, '0')}.png`); sheets.forEach((p, k) => { parts[p] = png16(u.subarray(k * w * h * n, (k + 1) * w * h * n), w, h, n) })
    const stack = { tag: 'v:imagestack', attrs: { rowcount: String(h), columncount: String(w), sheetcount: String(d) }, children: sheets.map(path => ({ tag: 'v:imagesheet', attrs: { path } })) }
    const images = [{ id: 1, kind: 'xml', tag: 'v:image3d', attrs: { id: '1', name: label }, children: [stack] }, { id: 2, kind: 'xml', tag: 'v:functionfromimage3d', attrs: { id: '2', displayname: label, image3did: '1', valueoffset: '0', valuescale: '1', filter: 'linear', tilestyleu: 'clamp', tilestylev: 'clamp', tilestylew: 'clamp' } }]
    const r = new Fn(label, [['pos', V]], null, { images, parts, record: {}, deps: new Map(), outTypes: [['color', V], ...['red', 'green', 'blue', 'alpha'].map(k => [k, S])] }).call(q); c.forEach((k, j) => { got[k] = add(mul(r[['red', 'green', 'blue', 'alpha'][j]], top[k] - low[k]), low[k]) })
  }
  return low.map((v, i) => got[i] ?? lift(v))
}
const one = r => r.length === 1 ? r[0] : vec(...r)

/** A field from samples ordered (channel,) x, y, z on a grid of dims = [nx, ny, nz]: the first one lies at the corner lo, the last one at hi. */
export function fieldFromGrid(values, dims, lo, hi, name = 'data') { const ch = values.length / (dims[0] * dims[1] * dims[2]); if (ch !== 1 && ch !== 3) throw new RangeError('values have to be numbers or vectors of 3'); const s = dims.map((n, i) => n > 1 ? (hi[i] - lo[i]) / (n - 1) / 2 : .5); return one(volume(values, dims, ch, lo.map((x, i) => x - s[i]), hi.map((x, i) => x + s[i]), name)) }

/** A field through values at scattered points (flat arrays). method: "linear", "average" or "nearest"; voxel: size of the stored samples; smooth: distance over which noise is evened out; within: [lo, hi] or a body. */
export function fieldFromPoints(points, values, { method = 'linear', near = 16, smooth = 0, voxel, within, name = 'data' } = {}) {
  const n = points.length / 3, ch = values.length / n, m = ['nearest', 'average', 'linear'].indexOf(method); if (!(n > 0) || ch !== 1 && ch !== 3) throw new RangeError('one number or one vector of 3 is needed for every point'); if (m < 0) throw new RangeError(`method has to be nearest, average or linear, not ${method}`)
  let [lo, hi] = within?.extent ? within.extent() : within ?? [[0, 1, 2].map(k => { let v = Infinity; for (let i = k; i < points.length; i += 3) v = Math.min(v, points[i]); return v }), [0, 1, 2].map(k => { let v = -Infinity; for (let i = k; i < points.length; i += 3) v = Math.max(v, points[i]); return v })]
  let e = hi.map((x, i) => x - lo[i]); voxel ??= .5 * Math.cbrt(Math.max(...e) ** 3 * e.map(x => Math.max(x / Math.max(...e), 1e-3)).reduce((a, b) => a * b) / n); e = e.map(x => Math.max(x, voxel)); voxel = Math.max(voxel, Math.cbrt(e[0] * e[1] * e[2] / 5e5), Math.max(...e) / 1000)
  const dims = e.map(x => Math.max(Math.ceil(x / voxel - 1e-6) + 1, 2)), a = lo.map((x, i) => (x + hi[i]) / 2 - dims[i] * voxel / 2), b = lo.map((x, i) => (x + hi[i]) / 2 + dims[i] * voxel / 2); return one(volume(scatter(points, values, ch, [...a, ...b], dims, m, near, smooth), dims, ch, a, b, name))
}
/** Samples f(points) -> flat array (NaN: unknown) on a grid over the box [lo, hi] as a field; unknown values are filled from their nearest neighbours. wanted(points) -> mask of samples to compute. */
export function sampled(f, ch, lo, hi, step, name, wanted) {
  const e = hi.map((x, i) => Math.max(x - lo[i], 1e-9)); step = Math.max(step, Math.cbrt(e[0] * e[1] * e[2] / 1e6)); const dims = e.map(x => Math.max(Math.ceil(x / step), 1) + 1), a = lo.map((x, i) => x - (dims[i] * step - e[i]) / 2), b = a.map((x, i) => x + dims[i] * step), n = dims[0] * dims[1] * dims[2], p = new Float32Array(3 * n)
  for (let z = 0, i = 0; z < dims[2]; z++) for (let y = 0; y < dims[1]; y++) for (let x = 0; x < dims[0]; x++) { p[i++] = a[0] + (x + .5) * step; p[i++] = a[1] + (y + .5) * step; p[i++] = a[2] + (z + .5) * step }
  const mask = wanted(p, step), at = []; for (let i = 0; i < n; i++) if (mask[i]) at.push(i); const q = new Float64Array(3 * at.length); at.forEach((i, k) => { for (let c = 0; c < 3; c++) q[3 * k + c] = p[3 * i + c] })
  const u = f(q), v = new Float32Array(n * ch), known = new Uint8Array(n); at.forEach((i, k) => { let ok = 1; for (let c = 0; c < ch; c++) { const w = u[k * ch + c]; if (Number.isFinite(w)) v[i * ch + c] = w; else ok = 0 } known[i] = ok }); return one(volume(fillGaps(v, dims, ch, known), dims, ch, a, b, name))
}
