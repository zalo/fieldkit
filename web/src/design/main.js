import * as THREE from 'three/webgpu'
import { abs, attribute, color, dot, float, fract, frontFacing, fwidth, min, mix, positionWorld, select, smoothstep, texture, uniform, uv, vec3 } from 'three/tsl'
import { OrbitControls } from 'three/addons/controls/OrbitControls.js'
import { FieldLayer } from './field.js'

const $ = id => document.getElementById(id), view = $('view'), num = (x, d = 4) => x === 0 ? '0' : Math.abs(x) >= 1000 ? Math.round(x).toLocaleString('en') : String(+x.toPrecision(d)), state = s => { $('state').textContent = s }
const renderer = new THREE.WebGPURenderer({ antialias: true }); await renderer.init();  renderer.setPixelRatio(Math.min(devicePixelRatio, 2)); view.prepend(renderer.domElement)
const scene = new THREE.Scene(); scene.background = new THREE.Color(0x14171a); const camera = new THREE.PerspectiveCamera(30, 1, 1, 1e4); camera.up.set(0, 0, 1); const controls = new OrbitControls(camera, renderer.domElement); controls.enableDamping = false
scene.add(new THREE.HemisphereLight(0xc9d6e6, 0x2e2a27, 1.15)); const sun = new THREE.DirectionalLight(0xfff6ea, 2.7), rim = new THREE.DirectionalLight(0x9db8d8, .7); camera.add(sun, rim, rim.target); sun.position.set(-1.1, 1.3, .8); rim.position.set(1.4, -.3, .4); scene.add(camera, sun.target)
let dirty = true, moved = 0; const draw = () => { dirty = true; moved = performance.now(); layer?.view?.touch() }; controls.addEventListener('change', draw)
// The field is drawn directly on the GPU (layer). Without WebGPU, or with ?mesh, or when a design has something the GPU cannot evaluate, the worker's triangles are drawn.
let layer = null, direct = false; const able = renderer.backend.isWebGPUBackend && !new URLSearchParams(location.search).has('mesh'); if (able) { layer = new FieldLayer(renderer, scene); camera.coordinateSystem = THREE.WebGPUCoordinateSystem; camera.updateProjectionMatrix() }
new ResizeObserver(() => { const w = view.clientWidth, h = view.clientHeight; if (!w || !h) return; renderer.setSize(w, h); camera.aspect = w / h; camera.updateProjectionMatrix(); layer?.resize(); draw() }).observe(view)

// --- worker, one request at a time per kind of work
const hire = () => new Worker(new URL('./worker.js', import.meta.url), { type: 'module' }), worker = hire(), wait = new Map(); let uid = 0
worker.onmessage = ({ data }) => { const w = wait.get(data.id); wait.delete(data.id); if (data.error) w[1](new Error(data.error)); else { w[0](data.r); window.timing = { ...window.timing, [w[2]]: data.ms } } }; worker.onerror = e => { for (const w of wait.values()) w[1](new Error(e.message || 'the worker stopped')); wait.clear() }
const ask = (cmd, arg, move = []) => new Promise((a, b) => { wait.set(++uid, [a, b, cmd]); worker.postMessage({ id: uid, cmd, arg }, move) })
/** Runs f with the latest arguments; calls that arrive while it is busy replace each other. */
const latest = f => { let busy = false, next = null; return async (...a) => { next = a; if (busy) return; busy = true; try { while (next) { const q = next; next = null; await f(...q) } } catch (e) { console.error(e); state(e.message) } finally { busy = false } } }

// --- materials
const planeN = uniform(new THREE.Vector3(0, 1, 0)), planeC = uniform(1e9), keep = dot(positionWorld, planeN).lessThanEqual(planeC), body = new THREE.Group(); scene.add(body)
function material(tinted) { const m = new THREE.MeshStandardNodeMaterial({ roughness: .55, metalness: .05, side: THREE.DoubleSide }), c = tinted ? attribute('color', 'vec3') : color(0xaeb8c2); m.colorNode = select(frontFacing, c, c.mul(vec3(.62, .5, .4))); m.maskNode = keep; return m }
const plain = material(false), tinted = material(true)
const N = 384, half = new Uint16Array(N * N), slice = new THREE.DataTexture(half, N, N, THREE.RedFormat, THREE.HalfFloatType); slice.magFilter = slice.minFilter = THREE.LinearFilter
const step = uniform(1), capM = new THREE.MeshBasicNodeMaterial({ side: THREE.DoubleSide, toneMapped: false }); { const d = texture(slice, uv()).r, px = fwidth(d).max(1e-6), t = d.div(step), line = smoothstep(0, 1.2, min(abs(fract(t.sub(.5)).sub(.5)), .5).div(fwidth(t).max(1e-6))); capM.colorNode = mix(vec3(.42, .17, .03), vec3(.9, .5, .16), line.mul(.35).add(.65)).mul(mix(float(.55), float(1), smoothstep(0, 2, d.negate().div(px)))); capM.maskNode = d.lessThan(0) }
const cap = new THREE.Mesh(new THREE.PlaneGeometry(1, 1), capM); cap.visible = false; scene.add(cap)

// --- showing meshes
let info = null, box = new THREE.Box3(), values = {}, name = 'design', total = null
const add = (t, m) => { t.volume += m.volume; t.area += m.area; m.centroid.forEach((x, k) => { t.c[k] += x * m.volume }) }
/** Numbers that were left out because the mesh on the screen is too coarse for them */
async function weigh() { const t = total, k = key(); if (!t || t.has) return; const all = await ask('mass').catch(e => { console.warn(e.message) }); if (!all || t !== total || k !== key() || t.has) return; Object.assign(t, { volume: 0, area: 0, c: [0, 0, 0], has: true }); for (const m of all) add(t, m); measured() }
function show(list, frame) {
  const bad = list.find(m => m.error); if (bad) { state(bad.error); return false } const sum = { count: 0, volume: 0, area: 0, c: [0, 0, 0], has: true }; const b = new THREE.Box3(), rest = new THREE.Box3()
  list.forEach((m, i) => { sum.count += m.count; (m.extra ? rest : b).union(new THREE.Box3(new THREE.Vector3(...m.box[0]), new THREE.Vector3(...m.box[1]))); if (m.mass) add(sum, m.mass); else if (!m.extra) sum.has = false; if (!m.verts) return; const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(m.verts, 3)); g.setAttribute('normal', new THREE.BufferAttribute(m.normals, 3)); if (m.colors) g.setAttribute('color', new THREE.BufferAttribute(m.colors, 3)); g.setIndex(new THREE.BufferAttribute(m.tris, 1)); g.boundingBox = new THREE.Box3(new THREE.Vector3(...m.box[0]), new THREE.Vector3(...m.box[1])); g.boundingSphere = g.boundingBox.getBoundingSphere(new THREE.Sphere());
    let o = body.children[i]; if (!o) body.add(o = new THREE.Mesh(g, plain)); else { o.geometry.dispose(); o.geometry = g } o.material = m.colors ? tinted : plain; })
  while (body.children.length > (list[0].verts ? list.length : 0)) { const o = body.children.at(-1); body.remove(o); o.geometry.dispose() } box = b; total = sum; body.visible = !direct; measured()
  if (frame) { const all = b.clone().union(rest), c = all.getCenter(new THREE.Vector3()), r = all.getSize(new THREE.Vector3()).length() / 2, f = THREE.MathUtils.degToRad(camera.fov / 2), k = r / Math.sin(Math.atan(Math.tan(f) * Math.min(1, camera.aspect))); controls.target.copy(c); camera.position.set(.62, -1, .6).normalize().multiplyScalar(k * 1.02).add(c); camera.near = r * .02; camera.far = k + r * 12; camera.updateProjectionMatrix(); controls.update(); step.value = 10 ** Math.floor(Math.log10(r / 8)) } draw(); return true
}
function rows(el, list) { el.replaceChildren(...list.map(([a, ...b]) => { const tr = document.createElement('tr'), x = document.createElement('td'), y = document.createElement('td'); x.textContent = a; y.append(...b); tr.append(x, y); return tr })) }
function measured() { if (!total) return; const s = box.getSize(new THREE.Vector3()).toArray(), v = total.volume; rows($('mass'), total.has ? [['Size, mm', s.map(x => num(x, 4)).join(' × ')], ['Volume', num(v / 1000) + ' cm³'], ['Surface', num(total.area / 100) + ' cm²'], ['Mass', num(v / 1000 * +$('mat').value, 3) + ' g'], ['Centre of mass', total.c.map(x => num(+(x / v).toFixed(2))).join(', ')], pieces()] : [['Size, mm', s.map(x => num(x, 4)).join(' × ')], ['Volume', '…'], ['Surface', '…'], ['Mass', '…'], ['Centre of mass', '…'], pieces()]) }
$('mat').onchange = measured

// --- pieces: does the part hang together? Known from the mesh in the file; for other parameter values the button makes a mesh that is fine enough
const known = new Map(), key = () => JSON.stringify(Object.entries(values).filter(([k, v]) => v !== info.params[k].value).sort()), many = (n, one, more) => n === 1 ? one : `${n.toLocaleString('en')} ${more}`
const spot = p => `${p.volume < 1000 ? `${num(p.volume, 2)} mm³` : `${num(p.volume / 1000, 3)} cm³`} near ${p.centre.map(x => num(+x.toFixed(0))).join(', ')}`
/** short and long text about the pieces */
function verdict(list) {
  if (list.some(r => !r)) return ['…', '']; const n = list.reduce((a, r) => a + r.count, 0), meant = list.reduce((a, r) => a + r.meant, 0), scraps = list.reduce((a, r) => a + r.scraps, 0), large = Math.max(0, n - meant - scraps), all = list.flatMap(r => r.loose), big = all.filter(p => !p.scrap), small = all.filter(p => p.scrap), torn = list.find(r => !r.settled), t = []
  if (large) t.push(`${many(large, 'A large piece is', 'large pieces are')} not connected to the rest: ${big.map(spot).join('; ')}${large > big.length ? '; and more' : ''}. What should hold ${large === 1 ? 'it' : 'them'} is too thin or missing.`)
  if (scraps) t.push(`${many(scraps, 'A small scrap hangs', 'small scraps hang')} on nothing and will fall off${small[0] ? `: ${scraps > 1 ? 'the largest has ' : ''}${spot(small[0])}` : ''}.`)
  if (n < meant) t.push(`${many(meant - n, 'One part that should be separate touches', 'parts that should be separate touch')} another one.`)
  if (torn) t.push(`Some walls are thinner than this mesh can show (cells of ${num(torn.h, 2)} mm) and look torn. Make them thicker, or choose more detail.`)
  return [n > meant ? `${n.toLocaleString('en')}, ${(n - meant).toLocaleString('en')} loose` : torn ? `${n}, torn walls` : n < meant ? `${n} instead of ${meant}` : n === 1 ? '1, all connected' : `${n}, as intended`, t.join(' ')]
}
function pieces() {
  const r = known.get(key()), [a, b] = r ? verdict(r) : ['', '']; $('loose').textContent = b; if (r) return ['Pieces', a]; if (r === null) return ['Pieces', '…']
  const c = document.createElement('button'); c.textContent = 'Check'; c.disabled = !!job; c.onclick = () => make(null); return ['Pieces', 'not checked', c]
}

// --- section
const cutAxis = () => +$('axis').value; let cut = null
const section = latest(async () => {
  const k = cutAxis(), on = k >= 0; $('cut').disabled = $('flip').disabled = !on; if (!on) { planeC.value = 1e9; cut = null; cap.visible = false; $('cutv').textContent = ''; draw(); return }
  const lo = box.min.toArray(), hi = box.max.toArray(), at = lo[k] + (hi[k] - lo[k]) * +$('cut').value, s = $('flip').ariaPressed === 'true' ? -1 : 1, a = (k + 1) % 3, b = (k + 2) % 3, dir = k === 1 ? -s : s, pad = i => (hi[i] - lo[i]) * .01, u = [lo[a] - pad(a), hi[a] + pad(a)], v = [lo[b] - pad(b), hi[b] + pad(b)]; $('cutv').textContent = `${num(Math.round(at * 1e3) / 1e3)} mm`
  planeN.value.set(0, 0, 0).setComponent(k, dir); planeC.value = at * dir; cut = [...planeN.value, planeC.value]; if (direct) { cap.visible = false; draw(); return }
  const d = await ask('slice', { axis: k, at, u, v, n: N }); for (let i = 0; i < d.length; i++) half[i] = THREE.DataUtils.toHalfFloat(Math.max(-6e4, Math.min(6e4, d[i]))); slice.needsUpdate = true
  const X = new THREE.Vector3().setComponent(a, u[1] - u[0]), Y = new THREE.Vector3().setComponent(b, v[1] - v[0]), Z = new THREE.Vector3().setComponent(k, 1), P = new THREE.Vector3().setComponent(k, at).setComponent(a, (u[0] + u[1]) / 2).setComponent(b, (v[0] + v[1]) / 2); cap.matrixAutoUpdate = false; cap.matrix.makeBasis(X, Y, Z).setPosition(P); cap.matrixWorldNeedsUpdate = true; cap.visible = true; draw()
}); for (const [id, e] of [['axis', 'change'], ['cut', 'input']]) $(id).addEventListener(e, () => section()); $('flip').onclick = () => { $('flip').ariaPressed = String($('flip').ariaPressed !== 'true'); section() }

// --- parameters: coarse while a slider moves, then in full detail
let refine = 0, later = 0, names = [], fixed = true; const gpuValues = () => names.map(n => values[n] ?? info.params[n].value), fit = latest(async () => { const d = await ask('view', { shape: false, values: { ...values } }); if (direct) { layer.fit(d); fixed = d.fixed; draw() } })
const remesh = latest(async final => { const t = performance.now(), n = final ? +$('cells').value : 45; if (show(await ask('set', { values: { ...values }, cells: n, final, draw: !direct }))) state(direct ? note() : `${total.count.toLocaleString('en')} triangles, updated in ${(performance.now() - t).toFixed(0)} ms`); if (final && !total?.has) later = setTimeout(weigh, 700); if (cutAxis() >= 0) await section() })
const note = () => 'Measured'
function changed(final) { clearTimeout(refine); clearTimeout(later); if (kept && kept.key !== key()) kept = null; if (direct) { layer.view.setParams(gpuValues()); draw(); if (total?.has) { total.has = false; measured() } if (!fixed) fit(); refine = setTimeout(() => remesh(true), final ? 60 : 350); return } if (final) remesh(true); else { remesh(false); refine = setTimeout(() => remesh(true), 350) } }
$('cells').onchange = () => changed(true)
function sliders() {
  $('psec').hidden = !Object.keys(info.params).length; $('params').replaceChildren(...Object.entries(info.params).map(([k, p]) => {
    const lo = p.min, hi = p.max, st = 10 ** Math.floor(Math.log10((hi - lo) / 50)), d = document.createElement('div'); d.className = 'param'; const l = document.createElement('label'), n = document.createElement('input'), r = document.createElement('input'); l.textContent = k.replaceAll('_', ' '); if (p.unit) { const u = document.createElement('small'); u.textContent = ` ${p.unit}`; l.append(u) } l.htmlFor = n.id = `p-${k}`
    Object.assign(n, { type: 'number', step: 'any', min: lo, max: hi, value: String(+p.value.toPrecision(6)) }); Object.assign(r, { type: 'range', min: lo, max: hi, step: st, value: p.value }); r.ariaLabel = `${k} slider`; r.oninput = () => { n.value = r.value; values[k] = +r.value; changed(false) }; r.onchange = () => changed(true)
    n.onchange = () => { const v = Math.min(hi, Math.max(lo, +n.value)); if (n.value === '' || !Number.isFinite(v)) { n.value = String(+(values[k] ?? p.value).toPrecision(6)); return } n.value = r.value = v; values[k] = v; changed(true) }; d.append(l, n, r); return d
  }))
}

// --- files
async function open(blob, file) {
  job?.stop(); clearTimeout(refine); clearTimeout(later); const data = await blob.arrayBuffer(); state('Opening'); $('note').textContent = ''; const t = performance.now(), size = data.byteLength; let r; try { r = await ask('open', { data: new Uint8Array(data), draw: !able }, [data]) } catch (e) { state(''); $('note').textContent = `This file could not be opened: ${e.message}`; return }
  info = r; values = {}; source = blob; kept = null; known.clear(); known.set('[]', null); $('fit').ariaPressed = 'true'; const seen = await start(); if (!seen) return; name = file.replace(/\.3mf$/i, ''); $('title').textContent = r.title || r.bodies[0] || name; const made = [...$('mat').options].find(o => o.text === r.material); if (made) $('mat').value = made.value; $('sub').textContent = `${file}, ${num(size / 1048576, 2)} MB`; $('note').textContent = r.notes.join('. '); $('text').textContent = r.about ?? ''; $('about').hidden = !r.about; $('around').hidden = !r.fittings.length; const what = r.fittings.map(n => n ?? 'other parts').join(', '); $('fit').textContent = `Show ${what[0]?.toLowerCase()}${what.slice(1)}`; clear(); show(r.meshes, true); weigh(); r.meshes = null; sliders(); ask('pieces').then(l => { if (info !== r) return; if (l.every(Boolean)) known.set('[]', l); else known.delete('[]'); measured() }, console.error); section(); state(direct ? `Opened in ${(performance.now() - t).toFixed(0)} ms` : `${total.count.toLocaleString('en')} triangles, opened in ${(performance.now() - t).toFixed(0)} ms`)
  const link = s => { const b = document.createElement('button'); b.textContent = `${s.name} (${num(s.bytes / 1024, 3)} KB)`; b.onclick = async () => give(new Blob([await ask('step', s.name)], { type: 'model/step' }), s.name); return b }
  rows($('parts'), [...r.bodies.map(b => ['Body', b ?? 'unnamed']), ...r.fittings.map(b => ['Shown with it', b ?? 'unnamed']), ...r.geometry.map(g => [g.beams ? 'Beam lattice' : 'Imported mesh', `${g.name}: ${g.count.toLocaleString('en')} ${g.beams ? 'beams' : 'triangles'}${g.faces ? `, ${g.faces} CAD faces` : ''}`]), ...r.step.map(s => ['STEP file', link(s)]), ...r.functions.map(f => ['Function', `${f.name}: ${f.nodes} nodes`])])
}
/** Drawing for a design that was just opened: from the field, or from triangles when that is not possible. False when another one was opened meanwhile. */
async function start() {
  direct = false; $('mesh').hidden = !able; $('mesh').ariaPressed = 'false'; if (!able) return true
  try { const d = await ask('view', { shape: true, values: { ...values }, fittings: fitted() }); names = d.names; fixed = d.fixed; if (d.shape.data.byteLength > layer.device.limits.maxStorageBufferBindingSize) throw new Error('the imported geometry is too large'); if (!await layer.load(d)) return false; direct = true; layer.hide(true); return true }
  catch (e) { console.warn('drawing triangles instead of the field:', e.message); layer.close(); $('mesh').hidden = true; info.meshes = await ask('set', { values, cells: +$('cells').value, final: true, draw: true, fittings: fitted() }); return true }
}
const fitted = () => $('fit').ariaPressed === 'true'
/** The parts that show how the design is used: drawn or not. The view stays where it is */
$('fit').onclick = async () => { $('fit').ariaPressed = String(!fitted()); $('fit').disabled = true; const r = info, on = $('mesh').ariaPressed === 'true'; try { if (direct || on) { if (!await start()) return; if (on) { $('mesh').ariaPressed = 'true'; direct = false; layer.hide(false) } else layer.view.setParams(gpuValues()) } if (r !== info) return; if (direct) draw(); else { info.meshes = null; show(await ask('set', { values: { ...values }, cells: +$('cells').value, final: true, draw: true, fittings: fitted() })); weigh() } if (cutAxis() >= 0) await section() } catch (e) { console.error(e); state(e.message) } finally { $('fit').disabled = false } }
$('mesh').onclick = async () => { const on = $('mesh').ariaPressed !== 'true'; $('mesh').ariaPressed = String(on); direct = !on; layer.hide(direct); if (direct) layer.view.setParams(gpuValues()); await remesh(true); await section() }
const load = async (url, file) => { state('Downloading'); const q = await fetch(url); if (!q.ok) { $('note').textContent = `${file} could not be downloaded (${q.status})`; state(''); return } await open(await q.blob(), file) }
$('about').open = innerWidth > 760; const sample = v => { $('sample').value = v; const o = $('sample').selectedOptions[0]; $('axis').value = o.dataset.cut ?? '-1'; $('cut').value = .5; $('flip').ariaPressed = 'false'; return load(`./designs/${v}.3mf`, `${v}.3mf`) }   // closed parts open with a section
$('sample').onchange = () => { const v = $('sample').value; if (v) sample(v) }; $('open').onchange = async () => { const f = $('open').files[0]; if (f) { $('sample').value = ''; await open(f, f.name) } $('open').value = '' }
addEventListener('dragover', e => { e.preventDefault(); document.body.classList.add('drag') }); addEventListener('dragleave', e => { if (!e.relatedTarget) document.body.classList.remove('drag') }); addEventListener('drop', async e => { e.preventDefault(); document.body.classList.remove('drag'); const f = e.dataTransfer.files[0]; if (f) { $('sample').value = ''; open(f, f.name) } })
function give(blob, file) { const u = URL.createObjectURL(blob), a = document.createElement('a'); a.href = u; a.download = file; a.click(); setTimeout(() => URL.revokeObjectURL(u), 6e4) }

// --- long work: a worker of its own, so that the page stays usable, stopping is immediate and the memory is given back
let job = null, kept = null, source = null   // the running job; the last meshes, for a second file with the same values; the opened file
const STEPS = { open: 'Reading the design', mesh: 'Making the mesh', check: 'Trying smaller cells', simplify: 'Merging flat triangles', write: 'Writing the file' }
function hand(arg) {
  return new Promise((ok, no) => {
    const w = hire(), me = { stop() { end(); no(null) } }, end = () => { w.terminate(); if (job === me) job = null; for (const id of ['save', 'stl']) $(id).disabled = false; $('job').hidden = true; measured() }
    job = me; for (const id of ['save', 'stl']) $(id).disabled = true; $('job').hidden = false; $('what').textContent = STEPS.open; $('bar').removeAttribute('value'); measured()
    w.onmessage = ({ data }) => { if (!data.tell) { end(); if (data.error) no(new Error(data.error)); else ok(data.r); return } const { step, done } = data.tell; $('what').textContent = STEPS[step] + (done === undefined ? '' : ` ${Math.round(100 * done)} %`); if (done === undefined) $('bar').removeAttribute('value'); else $('bar').value = done }
    w.onerror = e => { end(); no(new Error(e.message || 'the worker stopped')) }; w.postMessage({ id: 1, cmd: 'make', arg })
  })
}
$('stop').onclick = () => job?.stop()
/** Meshes for the present values and, with a type, the file */
async function make(type) {
  if (job) return; const k = key(), cells = +$('cells').value, done = r => { state(`Saved with ${r.count.toLocaleString('en')} triangles`); measured() }
  try {
    if (type && k === '[]' && cells === 100) { const r = type === '3mf' ? { blob: source, count: total.count } : await ask('stl'); if (r) { give(r.blob, `${name}.${type}`); if (type === '3mf') { state('Saved, the same as the opened file'); measured() } else done(r); return } }   // nothing to compute
    const old = kept?.key === k && kept.cells === cells ? kept : null; kept = null; const r = await hand({ file: source, values: { ...values }, cells, type, meshes: old?.meshes, pieces: old?.pieces }); kept = { key: k, cells, meshes: r.meshes, pieces: r.pieces }; known.set(k, r.pieces); if (type) { give(r.blob, `${name}.${type}`); done(r) } else { state('Checked'); measured() }
  } catch (e) { state(e ? e.message : 'Stopped') }
}
$('save').onclick = () => make('3mf'); $('stl').onclick = () => make('stl')

// --- picking points
const dots = new THREE.Group(), ray = new THREE.Raycaster(), dotM = new THREE.MeshBasicNodeMaterial({ color: 0xf2a33a, depthTest: false }), dotG = new THREE.SphereGeometry(1, 16, 12); let line = null, picks = []; scene.add(dots); dots.renderOrder = 9
function clear() { picks = []; for (const o of [...dots.children]) dots.remove(o); line?.geometry.dispose(); line = null; $('pick').textContent = ''; draw() }
$('tape').onclick = () => { const on = $('tape').ariaPressed !== 'true'; $('tape').ariaPressed = String(on); clear(); if (on) $('pick').textContent = 'Tap a point for its wall thickness, then a second one for the distance.' }
let down = null; renderer.domElement.addEventListener('pointerdown', e => { down = [e.clientX, e.clientY] }); renderer.domElement.addEventListener('pointerup', async e => {
  if (!down || $('tape').ariaPressed !== 'true' || Math.hypot(e.clientX - down[0], e.clientY - down[1]) > 6) return; const q = renderer.domElement.getBoundingClientRect(); ray.setFromCamera(new THREE.Vector2((e.clientX - q.left) / q.width * 2 - 1, 1 - (e.clientY - q.top) / q.height * 2), camera)
  let hit; if (direct) { const f = renderer.getPixelRatio(), h = await layer.view.pick((e.clientX - q.left) * f, (e.clientY - q.top) * f); hit = h && { point: new THREE.Vector3(...h.point), normal: new THREE.Vector3(...h.normal) } } else { hit = ray.intersectObjects(body.children).find(h => h.point.dot(planeN.value) <= planeC.value); if (hit) hit.normal = hit.face.normal } if (!hit) return; if (picks.length === 2) clear(); picks.push(hit.point); const m = new THREE.Mesh(dotG, dotM); m.position.copy(hit.point); m.scale.setScalar(box.getSize(new THREE.Vector3()).length() * .004); m.renderOrder = 9; dots.add(m); const p = hit.point.toArray(), s = x => num(+x.toFixed(3))
  if (picks.length === 1) { $('pick').textContent = `Point ${p.map(s).join(', ')}`; draw(); const n = hit.normal.clone(); if (n.dot(ray.ray.direction) > 0) n.negate(); const w = await ask('wall', { point: p, normal: n.toArray(), length: box.getSize(new THREE.Vector3()).length() }); if (picks.length === 1) $('pick').textContent += w === null ? '' : `. Wall ${num(w, 3)} mm` }
  else { const d = picks[1].clone().sub(picks[0]); $('pick').textContent = `Distance ${num(d.length())} mm. X ${s(Math.abs(d.x))}, Y ${s(Math.abs(d.y))}, Z ${s(Math.abs(d.z))}`; line = new THREE.Line(new THREE.BufferGeometry().setFromPoints(picks), new THREE.LineBasicNodeMaterial({ color: 0xf2a33a, depthTest: false })); line.renderOrder = 9; dots.add(line); draw() }
})
let told = 0; renderer.setAnimationLoop(() => {
  if (!direct) { if (dirty) { dirty = false; renderer.render(scene, camera) } return }
  const now = performance.now(), moving = now - moved < 140; if (layer.view.idle && !dirty) return; camera.updateMatrixWorld(); if (!layer.frame(camera, moving, cut, step.value)) return; dirty = false; renderer.render(scene, camera); if (moving && now - told > 250 && layer.view.ms) { told = now; state(`${layer.view.ms.toFixed(1)} ms per picture`) }
})
const query = new URLSearchParams(location.search), src = query.get('src'), first = [...$('sample').options].some(o => o.value && o.value === query.get('sample')) ? query.get('sample') : 'exchanger'; if (src) $('sample').value = ''; window.ready = src ? load(src, src.split('/').pop()) : sample(first); Object.assign(window, { app: { layer, get direct() { return direct }, camera, controls, renderer, draw, ask, get total() { return total }, get values() { return values } } })
