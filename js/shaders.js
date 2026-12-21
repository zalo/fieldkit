// The compute shaders of the elasticity solver: conjugate gradients with one multigrid cycle per step, in single precision. js/solver.js and python/fieldkit/gpu.py run them.
// Python reads them from solver.wgsl, which `node js/shaders.js > python/fieldkit/solver.wgsl` writes.
//
// Vectors hold three numbers per node, 512 nodes per block, and one block of zeros at the end for neighbours that do not exist. Several load cases follow one another;
// the second index of a dispatch is the case. All sizes come from the length of `blocks`.
const N3 = [...Array(27).keys()].map(n => [n % 3, (n / 3 | 0) % 3, n / 9 | 0]), S = 11, LN = S * S * S
/** Length of the record of a case: 8 numbers, then two per step */
export const STEPS = 4008
const BLOCK = `struct Block { up: array<u32, 8>, down: array<u32, 8>, c0: u32, full: u32, c1: u32, s0: u32, s1: u32, ghost: i32, idle: u32, parent: u32, place: u32, turns: u32, pad: array<u32, 2>, kids: array<u32, 27>, more: array<u32, 9> }\n`
const at = (b, x, y, z) => `(${b} * 512u + (((${z}) & 7u) * 8u + ((${y}) & 7u)) * 8u + ((${x}) & 7u)) * 3u`

// Forces of a cell from the displacements u0..u26 relative to its middle node, added to o0..o26. One integration point t (position), w (weight times stiffness scale and volume)
function point() {
  const lin = (w, f) => [0, 1, 2].map(i => `${w}.${'xyz'[i]} * ${f(i)}`).join(' + '), n = (i, j, k) => i + 3 * j + 9 * k; let s = `
    let r = 1. - t; let nn0 = r * r * .5; let nn1 = .5 + t * r; let nn2 = t * t * .5; let d0 = -r * ih; let d1 = (1. - 2. * t) * ih; let d2 = t * ih;
    let nx = vec3f(nn0.x, nn1.x, nn2.x); let ny = vec3f(nn0.y, nn1.y, nn2.y); let nz = vec3f(nn0.z, nn1.z, nn2.z); let dx = vec3f(d0.x, d1.x, d2.x); let dy = vec3f(d0.y, d1.y, d2.y); let dz = vec3f(d0.z, d1.z, d2.z);\n`
  for (let k = 0; k < 3; k++) { for (let j = 0; j < 3; j++) s += `    let s${j}${k} = ${lin('nx', i => 'u' + n(i, j, k))}; let e${j}${k} = ${lin('dx', i => 'u' + n(i, j, k))};\n`; s += `    let p${k} = ${lin('ny', j => `e${j}${k}`)}; let q${k} = ${lin('dy', j => `s${j}${k}`)}; let r${k} = ${lin('ny', j => `s${j}${k}`)};\n` }
  s += `    let gx = ${lin('nz', k => 'p' + k)}; let gy = ${lin('nz', k => 'q' + k)}; let gz = ${lin('dz', k => 'r' + k)};
    let a = vec3f(gx.x, gy.y, gz.z); let b = vec3f(gy.z + gz.y, gz.x + gx.z, gx.y + gy.x); let f = (M.aa * a + M.ab * b) * w; let g = (M.ba * a + M.bb * b) * w;
    let hx = vec3f(f.x, g.z, g.y); let hy = vec3f(g.z, f.y, g.x); let hz = vec3f(g.y, g.x, f.z);\n`
  for (let k = 0; k < 3; k++) { const z = 'xyz'[k]; s += `    let P${k} = nz.${z} * hx; let Q${k} = nz.${z} * hy; let R${k} = dz.${z} * hz;\n`; for (let j = 0; j < 3; j++) { const y = 'xyz'[j]; s += `    let D${j}${k} = ny.${y} * P${k}; let T${j}${k} = dy.${y} * Q${k} + ny.${y} * R${k};${[0, 1, 2].map(i => ` o${n(i, j, k)} += nx.${'xyz'[i]} * T${j}${k} + dx.${'xyz'[i]} * D${j}${k};`).join('')}\n` } }
  return s
}
// The same for a full cell: 2 x 2 x 2 Gauss points, one axis after the other
function full() {
  const g = [.21132486540518712, .78867513459481288], nn = g.map(t => [(1 - t) ** 2 / 2, .5 + t * (1 - t), t * t / 2]), dd = g.map(t => [t - 1, 1 - 2 * t, t]), n = (i, j, k) => i + 3 * j + 9 * k, R = [0, 1, 2], lin = (w, f) => R.map(i => `${w[i].toPrecision(9)} * ${f(i)}`).join(' + '); let s = ''
  for (let p = 0; p < 2; p++) {
    s += `      {\n`; for (const k of R) for (const j of R) s += `        let s${j}${k} = ${lin(nn[p], i => 'u' + n(i, j, k))}; let e${j}${k} = (${lin(dd[p], i => 'u' + n(i, j, k))}) * ih.x; var S${j}${k} = vec3f(0.); var E${j}${k} = vec3f(0.);\n`
    for (let q = 0; q < 2; q++) { s += `        {\n`; for (const k of R) s += `          let X${k} = ${lin(nn[q], j => `e${j}${k}`)}; let Y${k} = (${lin(dd[q], j => `s${j}${k}`)}) * ih.y; let Z${k} = ${lin(nn[q], j => `s${j}${k}`)}; var A${k} = vec3f(0.); var B${k} = vec3f(0.);\n`
      for (let r = 0; r < 2; r++) s += `          { let gx = ${lin(nn[r], k => 'X' + k)}; let gy = ${lin(nn[r], k => 'Y' + k)}; let gz = (${lin(dd[r], k => 'Z' + k)}) * ih.z; let a = vec3f(gx.x, gy.y, gz.z); let b = vec3f(gy.z + gz.y, gz.x + gx.z, gx.y + gy.x); let f = (M.aa * a + M.ab * b) * w; let g = (M.ba * a + M.bb * b) * w;
            let hx = vec3f(f.x, g.z, g.y) * ih.x; let hy = vec3f(g.z, f.y, g.x) * ih.y; let hz = vec3f(g.y, g.x, f.z) * ih.z;${R.map(k => ` A${k} += ${nn[r][k].toPrecision(9)} * hx; B${k} += vec3f(0.) + ${nn[r][k].toPrecision(9)} * hy; C${k} += ${dd[r][k].toPrecision(9)} * hz;`).join('')} }\n`
      for (const k of R) for (const j of R) s += `          E${j}${k} += ${nn[q][j].toPrecision(9)} * A${k}; S${j}${k} += ${dd[q][j].toPrecision(9)} * B${k} + ${nn[q][j].toPrecision(9)} * C${k};\n`; s += `        }\n` }
    for (const k of R) for (const j of R) s += `       ${R.map(i => ` o${n(i, j, k)} += ${nn[p][i].toPrecision(9)} * S${j}${k} + ${dd[p][i].toPrecision(9)} * E${j}${k};`).join('')}\n`; s += `      }\n`
  }
  return s.replaceAll('var B0 = vec3f(0.);', 'var B0 = vec3f(0.); var C0 = vec3f(0.);').replaceAll('var B1 = vec3f(0.);', 'var B1 = vec3f(0.); var C1 = vec3f(0.);').replaceAll('var B2 = vec3f(0.);', 'var B2 = vec3f(0.); var C2 = vec3f(0.);').replaceAll('vec3f(0.) + ', '')
}
const MAT = `struct Mat { aa: mat3x3f, ab: mat3x3f, ba: mat3x3f, bb: mat3x3f }\n`
// y = K x: every group works on one block. It has the layer of nodes around the block too, in a local copy of 11 x 11 x 11 nodes, and each thread adds one cell to it at a time.
// All threads write the same corner of their cell between two barriers, so no two of them ever meet. Several springs can sit in one cell, so they take turns.
function applyShader() {
  const load = N3.map(([i, j, k], n) => `  { let X = x + ${i}u; let Y = y + ${j}u; let Z = z + ${k}u; let a = ${at('blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)]', 'X', 'Y', 'Z')}; u${n} = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }`).join('\n')
  const zero = N3.map((_, n) => `o${n} = vec3f(0.);`).join(' '), vars = N3.map((_, n) => `var u${n}: vec3f; var o${n}: vec3f;`).join(' ')
  const store = N3.map(([i, j, k], n) => `    if (on) { let a = l + ${(k * S * S + j * S + i) * 3}u; R[a] += o${n}.x; R[a + 1u] += o${n}.y; R[a + 2u] += o${n}.z; } workgroupBarrier();`).join('\n')
  const rel = N3.map((_, n) => n === 13 ? '' : `u${n} -= u13;`).join(' ') + ' u13 = vec3f(0.);'
  return BLOCK + MAT + `struct Spring { id: u32, mat: u32, plain: u32, turn: u32, trac: f32, scale: f32, grip: f32, pad2: f32, p: array<array<vec4f, 4>, 8> }
@group(0) @binding(0) var<storage, read> blocks: array<Block>; @group(0) @binding(1) var<storage, read> cells: array<vec4u>; @group(0) @binding(2) var<storage, read> quads: array<array<vec4f, 16>>;
@group(0) @binding(3) var<storage, read> springs: array<Spring>; @group(0) @binding(4) var<storage, read> ghost: array<f32>; @group(0) @binding(5) var<storage, read> mats: array<Mat>;
@group(0) @binding(6) var<uniform> L: vec4f; @group(0) @binding(7) var<storage, read_write> T: array<f32>; @group(1) @binding(0) var<storage, read> u: array<f32>;
var<workgroup> R: array<f32, ${LN * 3}>;
@compute @workgroup_size(WG) fn main(@builtin(workgroup_id) wid: vec3u, @builtin(local_invocation_index) lid: u32) {
  let b = wid.x; if (blocks[b].idle != 0u) { return; } let ih = L.xyz; for (var i = lid; i < ${LN * 3}u; i += WG) { R[i] = 0.; } workgroupBarrier(); let O = wid.y * (arrayLength(&blocks) + 1u) * 1536u; let OT = wid.y * (arrayLength(&blocks) + 1u) * ${LN * 3}u; ${vars}
  let n = blocks[b].c1 - blocks[b].c0;
  for (var s = 0u; s < n; s += WG) { let c = blocks[b].c0 + s + lid; let on = c < blocks[b].c1; var l = 0u;
    if (on) { let C = cells[c]; let x = C.x & 7u; let y = (C.x >> 3u) & 7u; let z = C.x >> 6u; l = ((z * ${S}u + y) * ${S}u + x) * 3u; let cut = c >= blocks[b].full; let W = bitcast<f32>(C.w) * L.w; let M = mats[C.y];
${load}
      ${rel} ${zero}
      if (cut) { for (var q = 0u; q < 16u; q++) { let v = quads[C.z][q]; if (v.w == 0.) { break; } let t = v.xyz; let w = W * v.w;
${point()}      } } else { let w = W * .125;
${full()}      }
    }
${store}
  }
  let m = blocks[b].s1 - blocks[b].s0;
  for (var s = 0u; s < m; s += WG) { let c = blocks[b].s0 + s + lid; let on = c < blocks[b].s1; var l = 0u;
    if (on) { let id = springs[c].id; let x = id & 7u; let y = (id >> 3u) & 7u; let z = id >> 6u; l = ((z * ${S}u + y) * ${S}u + x) * 3u; let M = mats[springs[c].mat]; let plain = springs[c].plain != 0u; let trac = springs[c].trac; let bt = springs[c].grip; let sc = springs[c].scale;
${load}
      let mid = u13; ${rel} ${zero}
      for (var q = 0u; q < 8u; q++) { let t = springs[c].p[q][0].xyz; let A = springs[c].p[q][1].xyz; let E = springs[c].p[q][2].xyz; let nor = springs[c].p[q][3].xyz; if (A.x + A.y + A.z == 0.) { continue; }
${spring()}      }
    }
    for (var turn = 0u; turn < blocks[b].turns; turn++) { let mine = on && springs[min(c, blocks[b].s1 - 1u)].turn == turn;
${store.replaceAll('if (on)', 'if (mine)')}
    }
  }
  if (blocks[b].ghost >= 0) { let g0 = u32(blocks[b].ghost) * 1536u;
    for (var d = 0u; d < 3u; d++) { for (var s = 0u; s < 512u; s += WG) { let i = s + lid; var w = 0.; if (i < 512u) { w = ghost[g0 + d * 512u + i]; } let on = w != 0.; let x = i & 7u; let y = (i >> 3u) & 7u; let z = i >> 6u; let l = ((z * ${S}u + y) * ${S}u + x) * 3u; let st = array<u32, 3>(3u, ${S * 3}u, ${S * S * 3}u)[d]; var f = vec3f(0.);
      if (on) { var v: array<vec3f, 4>; for (var e = 0u; e < 4u; e++) { let X = x + select(0u, e, d == 0u); let Y = y + select(0u, e, d == 1u); let Z = z + select(0u, e, d == 2u); let a = ${at('blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)]', 'X', 'Y', 'Z')}; v[e] = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); } f = w * ((v[3] - v[0]) + 3. * (v[1] - v[2])); }
      if (on) { R[l] -= f.x; R[l + 1u] -= f.y; R[l + 2u] -= f.z; } workgroupBarrier();
      if (on) { let a = l + st; R[a] += 3. * f.x; R[a + 1u] += 3. * f.y; R[a + 2u] += 3. * f.z; } workgroupBarrier();
      if (on) { let a = l + 2u * st; R[a] -= 3. * f.x; R[a + 1u] -= 3. * f.y; R[a + 2u] -= 3. * f.z; } workgroupBarrier();
      if (on) { let a = l + 3u * st; R[a] += f.x; R[a + 1u] += f.y; R[a + 2u] += f.z; } workgroupBarrier(); } } }
  for (var i = lid; i < ${LN * 3}u; i += WG) { T[OT + b * ${LN * 3}u + i] = R[i]; }
}`
}
// Supports: soft spring and traction (see springApply in solve.h), again from displacements relative to the middle node: where a part slides along its support, strains would drown in rounding otherwise
function spring() {
  const n = (i, j, k) => i + 3 * j + 9 * k, X = 'xyz'; let s = `        let r = 1. - t; let n0 = r * r * .5; let n1 = .5 + t * r; let n2 = t * t * .5; let d0 = -r * ih; let d1 = (1. - 2. * t) * ih; let d2 = t * ih; var v = mid; var gx = vec3f(0.); var gy = vec3f(0.); var gz = vec3f(0.);\n`
  for (const [i, j, k] of N3) s += `        { let a = u${n(i, j, k)}; v += n${i}.x * n${j}.y * n${k}.z * a; gx += d${i}.x * n${j}.y * n${k}.z * a; gy += n${i}.x * d${j}.y * n${k}.z * a; gz += n${i}.x * n${j}.y * d${k}.z * a; }\n`
  s += `        let K = mat3x3f(A.x, E.z, E.y, E.z, A.y, E.x, E.y, E.x, A.z); var f = K * v; var hx = vec3f(0.); var hy = vec3f(0.); var hz = vec3f(0.);
        if (!plain) { let a = vec3f(gx.x, gy.y, gz.z); let c2 = vec3f(gy.z + gz.y, gz.x + gx.z, gx.y + gy.x); let e = (M.aa * a + M.ab * c2) * sc; let g = (M.ba * a + M.bb * c2) * sc; let tr = vec3f(e.x * nor.x + g.z * nor.y + g.y * nor.z, g.z * nor.x + e.y * nor.y + g.x * nor.z, g.y * nor.x + g.x * nor.y + e.z * nor.z);
          let w = f; let zz = K * tr; f = w * bt - zz * trac; let m = mat3x3f(w * nor.x, w * nor.y, w * nor.z); let ea = vec3f(m[0].x, m[1].y, m[2].z); let eb = vec3f(m[1].z + m[2].y, m[2].x + m[0].z, m[0].y + m[1].x); let sa = (M.aa * ea + M.ab * eb) * (-sc * trac); let sb = (M.ba * ea + M.bb * eb) * (-sc * trac); hx = vec3f(sa.x, sb.z, sb.y); hy = vec3f(sb.z, sa.y, sb.x); hz = vec3f(sb.y, sb.x, sa.z); }\n`
  for (const [i, j, k] of N3) s += `        o${n(i, j, k)} += n${i}.x * n${j}.y * n${k}.z * f + d${i}.x * n${j}.y * n${k}.z * hx + n${i}.x * d${j}.y * n${k}.z * hy + n${i}.x * n${j}.y * d${k}.z * hz;\n`
  return s
}
// Everything else goes through the nodes of a block. gather: the sum of what this block and its neighbours left in T for one node
const HEAD = BLOCK + `@group(0) @binding(0) var<storage, read> blocks: array<Block>; @group(0) @binding(1) var<storage, read_write> T: array<f32>; @group(0) @binding(2) var<storage, read> dinv: array<f32>;
var<private> OT: u32;
fn gather(b: u32, x: u32, y: u32, z: u32) -> vec3f { var r = vec3f(0.); for (var q = 0u; q < 8u; q++) { if (((q & 1u) != 0u && x > 2u) || ((q & 2u) != 0u && y > 2u) || ((q & 4u) != 0u && z > 2u)) { continue; } let a = (blocks[b].down[q] * ${LN}u + ((z + (q >> 2u) * 8u) * ${S}u + y + ((q >> 1u) & 1u) * 8u) * ${S}u + x + (q & 1u) * 8u) * 3u + OT; r += vec3f(T[a], T[a + 1u], T[a + 2u]); } return r; }
fn scaled(n: u32, r: vec3f) -> vec3f { let a = n * 6u; let d = vec3f(dinv[a], dinv[a + 1u], dinv[a + 2u]); let e = vec3f(dinv[a + 3u], dinv[a + 4u], dinv[a + 5u]); return vec3f(d.x * r.x + e.z * r.y + e.y * r.z, e.z * r.x + d.y * r.y + e.x * r.z, e.y * r.x + e.x * r.y + d.z * r.z); }
fn live(n: u32) -> f32 { return select(0., 1., dinv[n * 6u] != 0.); }
`
const get = (v, a) => `vec3f(${v}[${a}], ${v}[${a} + 1u], ${v}[${a} + 2u])`, set = (v, a, e) => `{ let _v = ${e}; ${v}[${a}] = _v.x; ${v}[${a} + 1u] = _v.y; ${v}[${a} + 2u] = _v.z; }`
const nodes = (vars, body, extra = '', after = '') => HEAD + vars.map((v, i) => `@group(1) @binding(${i}) var<storage, read_write> ${v}: array<f32>;`).join(' ') + `\n${extra}@compute @workgroup_size(128) fn main(@builtin(workgroup_id) wid: vec3u, @builtin(local_invocation_index) lid: u32) { let b = wid.x; let O = wid.y * (arrayLength(&blocks) + 1u) * 1536u; OT = wid.y * (arrayLength(&blocks) + 1u) * ${LN * 3}u; var part = 0.; for (var i = lid; i < 512u; i += 128u) { let n = b * 512u + i; let m = n * 3u + O; let x = i & 7u; let y = (i >> 3u) & 7u; let z = i >> 6u; ${body} } ${after} }`
const SUM = `var<workgroup> sums: array<f32, 128>;\n`, summed = `sums[lid] = part; workgroupBarrier(); for (var s = 64u; s > 0u; s /= 2u) { if (lid < s) { sums[lid] += sums[lid + s]; } workgroupBarrier(); } if (lid == 0u) { P[wid.y * arrayLength(&blocks) + b] = sums[0]; }`
const SC = `@group(1) @binding(9) var<storage, read_write> Q: array<f32>;\n`, C4 = `@group(1) @binding(8) var<uniform> C: vec4f;\n`

/** Name -> WGSL. The first line sets the size of a group: 256 is best where it is allowed, integrated AMD chips prefer 64. */
export const shaders = (size = 256) => ({
  apply: `const WG = ${size}u;\n` + applyShader(),
  init: nodes(['b0', 'x0', 'd0', 'r0'], `let r = ${get('b0', 'm')}; let d = scaled(n, r) * C.x; ${set('r0', 'm', 'r')} ${set('d0', 'm', 'd')} ${set('x0', 'm', 'd')} _ = T[0];`, C4),
  again: nodes(['b0', 'x0', 'd0', 'r0'], `let r = (${get('b0', 'm')} - gather(b, x, y, z)) * live(n); let d = scaled(n, r) * C.x; ${set('r0', 'm', 'r')} ${set('d0', 'm', 'd')} ${set('x0', 'm', `${get('x0', 'm')} + d`)}`, C4),
  step: nodes(['x0', 'd0', 'r0'], `let r = (${get('r0', 'm')} - gather(b, x, y, z)) * live(n); let d = C.y * ${get('d0', 'm')} + C.z * scaled(n, r); ${set('r0', 'm', 'r')} ${set('d0', 'm', 'd')} ${set('x0', 'm', `${get('x0', 'm')} + d`)}`, C4),
  left: nodes(['b0', 'r0'], `let r = (${get('b0', 'm')} - gather(b, x, y, z)) * live(n); ${set('r0', 'm', 'r')}`),
  // coarse right side: fine nodes 2 i - 2 .. 2 i + 1 with weights 1/4 3/4 3/4 1/4
  restrict: nodes(['b0', 'fine'], `let OF = wid.y * (arrayLength(&fb) + 1u) * 1536u; var r = vec3f(0.); if (live(n) != 0.) { for (var k = 0u; k < 4u; k++) { let Z = 2u * z + 6u + k; for (var j = 0u; j < 4u; j++) { let Y = 2u * y + 6u + j; for (var l = 0u; l < 4u; l++) { let X = 2u * x + 6u + l; let f = blocks[b].kids[((Z >> 3u) * 3u + (Y >> 3u)) * 3u + (X >> 3u)]; let a = ${at('f', 'X', 'Y', 'Z')}; r += w[k] * w[j] * w[l] * ${get('fine', 'OF + a')}; } } } } ${set('b0', 'm', 'r')} _ = T[0];`, `@group(1) @binding(8) var<storage, read> fb: array<Block>;\nconst w = array<f32, 4>(.25, .75, .75, .25);\n`),
  prolong: nodes(['x0', 'coarse'], `let OF = wid.y * (arrayLength(&cb) + 1u) * 1536u; if (live(n) != 0.) { let p = blocks[b].place; let c = blocks[b].parent; let X = (p & 1u) * 4u + (x >> 1u); let Y = ((p >> 1u) & 1u) * 4u + (y >> 1u); let Z = (p >> 2u) * 4u + (z >> 1u); let W = vec3f(select(.25, .75, (x & 1u) != 0u), select(.25, .75, (y & 1u) != 0u), select(.25, .75, (z & 1u) != 0u)); var r = vec3f(0.);
    for (var q = 0u; q < 8u; q++) { let A = X + (q & 1u); let D = Y + ((q >> 1u) & 1u); let E = Z + (q >> 2u); let f = cb[c].up[(A >> 3u) | ((D >> 3u) << 1u) | ((E >> 3u) << 2u)]; let a = ${at('f', 'A', 'D', 'E')}; r += select(1. - W.x, W.x, (q & 1u) != 0u) * select(1. - W.y, W.y, (q & 2u) != 0u) * select(1. - W.z, W.z, (q & 4u) != 0u) * ${get('coarse', 'OF + a')}; } ${set('x0', 'm', `${get('x0', 'm')} + r`)} } _ = T[0];`, `@group(1) @binding(8) var<storage, read> cb: array<Block>;\n`),
  dotrz: nodes(['r0', 'z0', 'P'], `part += dot(${get('r0', 'm')}, ${get('z0', 'm')}); _ = T[0]; _ = dinv[0];`, SUM, summed),
  dir: nodes(['z0', 'p0'], `${set('p0', 'm', `${get('z0', 'm')} + Q[wid.y * ${STEPS}u + 1u] * ${get('p0', 'm')}`)} _ = T[0]; _ = dinv[0];`, SC),
  dotpq: nodes(['p0', 'q0', 'P'], `let q = gather(b, x, y, z) * live(n); ${set('q0', 'm', 'q')} part += dot(q, ${get('p0', 'm')});`, SUM, summed),
  move: nodes(['p0', 'q0', 'x0', 'r0'], `${set('x0', 'm', `${get('x0', 'm')} + Q[wid.y * ${STEPS}u + 2u] * ${get('p0', 'm')}`)} ${set('r0', 'm', `${get('r0', 'm')} - Q[wid.y * ${STEPS}u + 2u] * ${get('q0', 'm')}`)} _ = T[0]; _ = dinv[0];`, SC),
  // the true residual of what is solved so far; the sum in `s0` is put aside and starts again from zero, so its rounding no longer counts
  fresh: nodes(['base', 'r0', 's0', 'hold'], `let r = (${get('base', 'm')} - gather(b, x, y, z)) * live(n); ${set('base', 'm', 'r')} ${set('r0', 'm', 'r')} ${set('hold', 'm', get('s0', 'm'))} ${set('s0', 'm', 'vec3f(0.)')}`),
  // Q, the numbers of the iteration, STEPS per case: 0 r.z, 1 beta, 2 alpha, 3 step number, then per step r.z and alpha r.z
  reduce: `@group(0) @binding(0) var<storage, read> P: array<f32>; @group(0) @binding(1) var<storage, read_write> Q: array<f32>; @group(0) @binding(2) var<uniform> C: vec4u; var<workgroup> s: array<f32, 256>;
@compute @workgroup_size(256) fn main(@builtin(workgroup_id) wid: vec3u, @builtin(local_invocation_index) lid: u32) { let o = wid.y * ${STEPS}u; var t = 0.; for (var i = lid; i < C.x; i += 256u) { t += P[wid.y * C.x + i]; } s[lid] = t; workgroupBarrier(); for (var k = 128u; k > 0u; k /= 2u) { if (lid < k) { s[lid] += s[lid + k]; } workgroupBarrier(); }
  if (lid == 0u) { let v = s[0]; if (C.y == 0u) { Q[o + 1u] = select(v / Q[o + 0u], 0., Q[o + 3u] == 0. || Q[o + 0u] == 0.); Q[o + 0u] = v; } else { Q[o + 2u] = select(0., Q[o + 0u] / v, v > 0.); let i = u32(Q[o + 3u]); Q[o + 8u + 2u * i] = Q[o + 0u]; Q[o + 9u + 2u * i] = Q[o + 2u] * Q[o + 0u]; Q[o + 3u] += 1.; } } }`,
  coarse: `@group(0) @binding(0) var<storage, read> inv: array<f32>; @group(0) @binding(1) var<storage, read> dof: array<u32>; @group(0) @binding(2) var<storage, read> b0: array<f32>; @group(0) @binding(3) var<storage, read_write> x0: array<f32>; @group(0) @binding(4) var<uniform> C: vec4u;
@compute @workgroup_size(64, 1) fn main(@builtin(global_invocation_id) g: vec3u) { let O = g.y * C.y; let i = g.x; if (i >= C.x) { return; } var t = 0.; for (var j = 0u; j < C.x; j++) { t += inv[i * C.x + j] * b0[O + dof[j]]; } x0[O + dof[i]] = t; }`,
})

/** All of them in one text, for solver.wgsl */
export const listing = () => '// Written by js/shaders.js; do not edit.\n' + Object.entries(shaders()).map(([k, v]) => `//// ${k}\n${v}\n`).join('')
if (typeof process !== 'undefined' && process.argv?.[1]?.endsWith('shaders.js')) process.stdout.write(listing())
