// The raw compute graph. Nodes are the nodes of 3MF implicit functions, the same as in the Python package (python/fieldkit/graph.py).
// Values have methods, like TSL:   abs(p.x.sin().mul(p.y.cos()).add(p.z)).sub(wall)
import library from './library.js'
export const S = 'scalar', V = 'vector', M = 'matrix', R = 'resourceid'
export class GraphError extends TypeError {}
const ONE = 'sin cos tan asin acos atan abs sqrt exp log log2 log10 cosh sinh tanh round ceil floor sign fract'.split(' '), TWO = 'addition subtraction multiplication division atan2 min max fmod mod pow'.split(' ')
const mat = Array.from({ length: 16 }, (_, i) => `m${i >> 2}${i & 3}`)
/** node name -> [input names, result type ("=": like the inputs), output names, type every input needs] */
export const OPS = { ...Object.fromEntries(ONE.map(k => [k, [['A'], '=', ['result']]])), ...Object.fromEntries(TWO.map(k => [k, [['A', 'B'], '=', ['result']]])),
  select: [['A', 'B', 'C', 'D'], '=', ['result']], clamp: [['A', 'min', 'max'], '=', ['result']], dot: [['A', 'B'], S, ['result'], V], cross: [['A', 'B'], V, ['result'], V], length: [['A'], S, ['result'], V],
  matvecmultiplication: [['A', 'B'], V, ['result']], transpose: [['A'], M, ['result'], M], inverse: [['A'], M, ['result'], M], constant: [[], S, ['value']], constvec: [[], V, ['vector']], constmat: [[], M, ['matrix']], constresourceid: [[], R, ['value']],
  composevector: [['x', 'y', 'z'], V, ['result'], S], vectorfromscalar: [['A'], V, ['result'], S], decomposevector: [['A'], S, ['x', 'y', 'z'], V], composematrix: [mat, M, ['result'], S], matrixfromcolumns: [['A', 'B', 'C', 'D'], M, ['result'], V], matrixfromrows: [['A', 'B', 'C', 'D'], M, ['result'], V],
  mesh: [['pos', 'mesh'], S, ['distance']], unsignedmesh: [['pos', 'mesh'], S, ['distance']], beamlattice: [['pos', 'beamlattice'], S, ['distance']] }

export class Node { constructor(op, args = [], attrs = {}, outs = [], name, tag) { Object.assign(this, { op, args, attrs, outs, name, tag }) } }
export class Cond {
  constructor(pick) { this.pick = pick }
  and(o) { return new Cond((x, y) => this.pick(o.pick(x, y), y)) }
  or(o) { return new Cond((x, y) => this.pick(x, o.pick(x, y))) }
  not() { return new Cond((x, y) => this.pick(y, x)) }
  select(a, b) { return this.pick(lift(a), lift(b)) }
}
export class Value {
  constructor(node, out, type) { this.node = node; this.out = out; this.type = type }
  _c(i) {
    if (this.type !== V) throw new GraphError(`a ${this.type} has no x, y, z`)
    const n = this.node; if (n.op === 'constvec') return constant(n.attrs['xyz'[i]]); if (n.op === 'composevector') return n.args[i]; if (n.op === 'vectorfromscalar') return n.args[0]
    n.parts ??= {}; const d = n.parts[this.out] ??= new Node('decomposevector', [this], {}, [['x', S], ['y', S], ['z', S]]); return new Value(d, 'xyz'[i], S)
  }
  get x() { return this._c(0) } get y() { return this._c(1) } get z() { return this._c(2) }
  *[Symbol.iterator]() { yield this.x; yield this.y; yield this.z }
  named(name) { this.node.name = name; return this }
  toString() { return `<${this.type} ${this.node.name ?? this.node.op}>` }
  valueOf() { throw new GraphError('a field value is not one number; use .add, .mul, .lessThan ... or the functions of fieldkit') }
}
const num = v => typeof v === 'number'
export const constant = v => new Value(new Node('constant', [], { value: +v }, [['value', S]]), 'value', S)
const kv = a => a.node.op === 'constant' && !a.node.tag && !a.node.name ? a.node.attrs.value : null
export const constOf = v => num(v) ? v : v instanceof Value ? kv(v) : null
/** Numbers, [x, y, z], 4x4 nested arrays (rows) and bodies as graph values. */
export function lift(v) {
  if (v instanceof Value) return v
  if (num(v)) return constant(v)
  if (v?.field instanceof Value) return v.field
  if (Array.isArray(v) && v.length === 4 && v.every(Array.isArray)) return new Value(new Node('constmat', [], { matrix: v.flat() }, [['matrix', M]]), 'matrix', M)
  if (Array.isArray(v) && v.length === 3) return v.every(num) ? new Value(new Node('constvec', [], { x: v[0], y: v[1], z: v[2] }, [['vector', V]]), 'vector', V) : op('composevector', ...v)
  throw new GraphError(`cannot use ${v === undefined ? 'undefined' : JSON.stringify(v)} in a graph`)
}
const FOLD = { addition: (a, b) => a + b, subtraction: (a, b) => a - b, multiplication: (a, b) => a * b, division: (a, b) => b ? a / b : null, min: Math.min, max: Math.max, abs: Math.abs, sqrt: a => a >= 0 ? Math.sqrt(a) : null, sin: Math.sin, cos: Math.cos }
/** Add any 3MF node by name: op('fmod', a, b). Results of plain numbers are folded. */
export function op(kind, ...args) {
  const o = OPS[kind]; if (!o) throw new GraphError(`unknown node ${kind}`); const [names, rule, outs, want] = o; args = args.map(lift)
  if (args.length !== names.length) throw new GraphError(`${kind} takes the inputs ${names}`)
  if (rule === '=') { const t = new Set(args.map(a => a.type)); if (t.size === 2 && t.has(S) && t.has(V)) args = args.map(a => vec(a)); else if (t.size > 1) throw new GraphError(`${kind} of a ${[...t].join(' and a ')}`) }
  if (want && args.some(a => a.type !== want)) throw new GraphError(`${kind} needs ${want} inputs, got ${args.map(a => a.type)}`)
  const t = rule === '=' ? args[0].type : rule
  if (t === S && rule === '=') {
    const k = args.map(kv); if (!k.includes(null) && FOLD[kind]) { const r = FOLD[kind](...k); if (r !== null) return constant(r) }
    if (kind === 'addition' && k.includes(0)) return args[+(k[0] === 0)]
    if (kind === 'subtraction' && k[1] === 0 || (kind === 'multiplication' || kind === 'division') && k[1] === 1) return args[0]
    if (kind === 'multiplication' && k[0] === 1) return args[1]
    if (kind === 'multiplication' && k.includes(0)) return constant(0)
  }
  if (kind === 'composevector') { const k = args.map(kv); if (!k.includes(null)) return lift(k); const d = args[0].node; if (d.op === 'decomposevector' && args.every((a, i) => a.node === d && a.out === 'xyz'[i])) return d.args[0] }
  return new Value(new Node(kind, args, {}, outs.map(n => [n, t])), outs[0], t)
}
/** vec(1, 2, 3), vec([a, b, c]) or vec(a) */
export function vec(a, y, z) { if (y !== undefined) return op('composevector', a, y, z); a = lift(a); return a.type !== S ? a : kv(a) !== null ? lift([kv(a), kv(a), kv(a)]) : op('vectorfromscalar', a) }
const un = k => a => op(k, a), bi = k => (a, b) => op(k, a, b), many = k => (a, ...b) => b.reduce((x, y) => op(k, x, y), lift(a))
export const sin = un('sin'), cos = un('cos'), tan = un('tan'), asin = un('asin'), acos = un('acos'), atan = un('atan'), abs = un('abs'), sqrt = un('sqrt'), exp = un('exp'), log = un('log'), log2 = un('log2'), log10 = un('log10'), sinh = un('sinh'), cosh = un('cosh'), tanh = un('tanh'), round = un('round'), ceil = un('ceil'), floor = un('floor'), sign = un('sign'), fract = un('fract')
export const add = many('addition'), sub = bi('subtraction'), mul = many('multiplication'), div = bi('division'), mod = bi('mod'), fmod = bi('fmod'), pow = bi('pow'), atan2 = bi('atan2'), min = many('min'), max = many('max'), dot = bi('dot'), cross = bi('cross')
export const length = a => op('length', a), clamp = (a, lo, hi) => op('clamp', a, lo, hi), mix = (a, b, t) => add(a, mul(sub(b, a), t)), transform = (m, p) => op('matvecmultiplication', m, p)
export const lessThan = (a, b) => { a = lift(a); b = lift(b); return new Cond((x, y) => op('select', a, b, x, y)) }, greaterThan = (a, b) => lessThan(b, a), select = (c, a, b) => c.select(a, b)
for (const [k, f] of Object.entries({ sin, cos, tan, asin, acos, atan, abs, sqrt, exp, log, log2, log10, sinh, cosh, tanh, round, ceil, floor, sign, fract, add, sub, mul, div, mod, fmod, pow, atan2, min, max, dot, cross, length, clamp, mix, lessThan, greaterThan })) Value.prototype[k] = function (...a) { return f(this, ...a) }
Value.prototype.neg = function () { return mul(this, -1) }

/** A named number that stays editable after saving, with a slider in the viewer. */
export const param = (name, value, { min, max, unit } = {}) => new Value(new Node('constant', [], { value: +value }, [['value', S]], name, ['param', ...Object.entries({ min, max, unit }).filter(e => e[1] !== undefined).map(e => e.join('='))].join(' ')), 'value', S)
const info = n => { const d = Object.fromEntries((n.tag.match(/\S+=\S+/g) ?? []).map(x => x.split('='))), r = { value: +n.attrs.value }; for (const k of ['min', 'max']) if (k in d) r[k] = +d[k]; if (d.unit) r.unit = d.unit; return r }
/** The point being evaluated. */
export const pos = new Value(new Node('input', [], {}, [['pos', V]], 'pos'), 'pos', V)

/** A named, reusable graph. `outputs` holds values built here; functions from files keep their `record` instead, with the functions and geometry they use in `deps`. */
export class Fn {
  constructor(name, inputs, outputs, extra = {}) { Object.assign(this, { name, inputs, outputs }, extra) }
  get outs() { return this.outputs ? Object.entries(this.outputs).map(([n, v]) => [n, v.type]) : this.outTypes }
  call(...a) {
    if (a.length === 1 && a[0]?.constructor === Object) a = this.inputs.map(([n]) => a[0][n])
    a = this.inputs.map(([n, t], i) => { if (a[i] === undefined) throw new GraphError(`${this.name} needs ${n}`); let v = lift(a[i]); if (t === V && v.type === S) v = vec(v); if (v.type !== t) throw new GraphError(`${n} of ${this.name} has to be a ${t}, not a ${v.type}`); return v })
    const n = new Node('functioncall', a, { fn: this }, this.outs); return Object.fromEntries(this.outs.map(([o, t]) => [o, new Value(n, o, t)]))
  }
}
/** Trace a JavaScript function once into a named 3MF function:  const f = fn('wave', { pos: 'vector', cell: 'scalar' }, ({ pos, cell }) => pos.x.div(cell).sin())
 *  Returns a function; the body may return one value or an object of named values. */
export function fn(name, inputs, build) {
  const ins = Object.entries(inputs), r = build(Object.fromEntries(ins.map(([n, t]) => [n, new Value(new Node('input', [], {}, [[n, t]], n), n, t)]))), one = r instanceof Value || num(r) || Array.isArray(r)
  return caller(new Fn(name, ins, one ? { result: lift(r) } : Object.fromEntries(Object.entries(r).map(([k, v]) => [k, lift(v)]))))
}
export const caller = f => Object.assign((...a) => { const r = f.call(...a), k = Object.keys(r); return k.length === 1 ? r[k[0]] : r }, { fn: f })
/** The named functions of the Python package: lib.box, lib.gyroid, lib.union_round, ... */
export const lib = Object.fromEntries(library.map(r => [r.name, caller(new Fn(r.name, r.in, null, { record: r, deps: new Map(), outTypes: r.out.map(o => [o[0], o[1]]) }))]))

export function order(outs) {
  const seen = new Set(), r = [], st = outs.map(v => [v.node, 0]).reverse()
  while (st.length) { const [n, done] = st.pop(); if (done) { r.push(n); continue } if (seen.has(n)) continue; seen.add(n); st.push([n, 1]); for (let i = n.args.length; i--;) if (!seen.has(n.args[i].node)) st.push([n.args[i].node, 0]) }
  return r
}
/** The same field read at another position. Small graphs are copied, larger ones become a function that is called. */
export function at(v, q) {
  const ns = order([v]); if (ns.length > 16) { v.node.wrap ??= {}; const f = v.node.wrap[v.out] ??= new Fn(v.node.name ?? v.node.attrs.fn?.name ?? 'body', [['pos', V]], { result: v }); return f.call(q).result }
  const m = new Map(); for (const n of ns) m.set(n, n.op === 'input' && n.name === 'pos' ? { pos: q } : (() => { const a = n.args.map(x => m.get(x.node)[x.out]); if (a.every((x, i) => x === n.args[i])) return Object.fromEntries(n.outs.map(([o, t]) => [o, new Value(n, o, t)])); if (n.op === 'decomposevector') return { x: a[0].x, y: a[0].y, z: a[0].z }; const c = new Node(n.op, a, n.attrs, n.outs, n.name, n.tag); return Object.fromEntries(n.outs.map(([o, t]) => [o, new Value(c, o, t)])) })()); return m.get(v.node)[v.out]
}
const isParam = n => n.tag?.startsWith('param')
/** { name: { value, min, max, unit } } of every parameter below some values, called functions included. */
export function params(outs) {
  const r = {}, seen = new Set(), put = n => { r[n.name ?? n.id] ??= info(n) }
  const fnp = f => { if (seen.has(f)) return; seen.add(f); if (f.outputs) go(Object.values(f.outputs)); else { for (const n of f.record.nodes ?? []) if (isParam(n)) put(n); for (const d of f.deps.values()) if (d instanceof Fn) fnp(d) } }
  const go = vs => { for (const n of order(vs)) { if (isParam(n)) put(n); if (n.attrs.fn) fnp(n.attrs.fn) } }; go(outs); return r
}
/** JSON record of a function built here; rid and fid give the ids of geometry and of called functions. */
export function toRecord(f, id, rid, fid) {
  const ids = new Map(), by = new Map(), used = new Set(['inputs']), nodes = [], names = new Set(f.inputs.map(i => i[0])), clean = s => (s ?? '').replace(/\W+/g, '_').replace(/^_+|_+$/g, '')
  const ref = v => { if (v.node.op !== 'input') return ids.get(v.node) + '.' + v.out; if (!names.has(v.out)) throw new GraphError(`function ${f.name} uses ${v.out}, which is not one of its inputs; pass it as an argument`); return 'inputs.' + v.out }
  const put = (kind, attrs, args, outs, name, tag) => {
    const key = JSON.stringify([kind, attrs, args, name]); if (!tag && by.has(key)) return by.get(key); const base = clean(name) || kind; let i = name && !used.has(base) ? base : null; for (let k = name ? 2 : 1; !i; k++) if (!used.has(`${base}_${k}`)) i = `${base}_${k}`
    used.add(i); nodes.push({ op: kind, id: i, ...(name && name !== i && { name }), ...(tag && { tag }), ...(Object.keys(attrs).length && { attrs }), ...(args.length && { in: args }), out: outs }); if (!tag) by.set(key, i); return i
  }
  for (const n of order(Object.values(f.outputs))) {
    if (n.op === 'input') continue; let { fn: g, ...attrs } = n.attrs, args
    if (g) { const c = put('constresourceid', { value: fid(g) }, [], [['value', R]], g.name + '_id'); args = [['functionID', R, c + '.value'], ...n.args.map((v, i) => [g.inputs[i]?.[0] ?? 'step', v.type, ref(v)])] }
    else { if (n.op === 'constresourceid') attrs = { value: rid(attrs.value) }; args = n.args.map((v, i) => [OPS[n.op][0][i], v.type, ref(v)]) }
    ids.set(n, put(n.op, attrs, args, n.outs, n.name, n.tag))
  }
  return { id, kind: 'function', name: f.name, in: f.inputs, nodes, out: Object.entries(f.outputs).map(([o, v]) => [o, v.type, ref(v)]) }
}
