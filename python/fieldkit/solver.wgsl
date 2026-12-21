// Written by js/shaders.js; do not edit.
//// apply
const WG = 256u;
struct Block { up: array<u32, 8>, down: array<u32, 8>, c0: u32, full: u32, c1: u32, s0: u32, s1: u32, ghost: i32, idle: u32, parent: u32, place: u32, turns: u32, pad: array<u32, 2>, kids: array<u32, 27>, more: array<u32, 9> }
struct Mat { aa: mat3x3f, ab: mat3x3f, ba: mat3x3f, bb: mat3x3f }
struct Spring { id: u32, mat: u32, plain: u32, turn: u32, trac: f32, scale: f32, grip: f32, pad2: f32, p: array<array<vec4f, 4>, 8> }
@group(0) @binding(0) var<storage, read> blocks: array<Block>; @group(0) @binding(1) var<storage, read> cells: array<vec4u>; @group(0) @binding(2) var<storage, read> quads: array<array<vec4f, 16>>;
@group(0) @binding(3) var<storage, read> springs: array<Spring>; @group(0) @binding(4) var<storage, read> ghost: array<f32>; @group(0) @binding(5) var<storage, read> mats: array<Mat>;
@group(0) @binding(6) var<uniform> L: vec4f; @group(0) @binding(7) var<storage, read_write> T: array<f32>; @group(1) @binding(0) var<storage, read> u: array<f32>;
var<workgroup> R: array<f32, 3993>;
@compute @workgroup_size(WG) fn main(@builtin(workgroup_id) wid: vec3u, @builtin(local_invocation_index) lid: u32) {
  let b = wid.x; if (blocks[b].idle != 0u) { return; } let ih = L.xyz; for (var i = lid; i < 3993u; i += WG) { R[i] = 0.; } workgroupBarrier(); let O = wid.y * (arrayLength(&blocks) + 1u) * 1536u; let OT = wid.y * (arrayLength(&blocks) + 1u) * 3993u; var u0: vec3f; var o0: vec3f; var u1: vec3f; var o1: vec3f; var u2: vec3f; var o2: vec3f; var u3: vec3f; var o3: vec3f; var u4: vec3f; var o4: vec3f; var u5: vec3f; var o5: vec3f; var u6: vec3f; var o6: vec3f; var u7: vec3f; var o7: vec3f; var u8: vec3f; var o8: vec3f; var u9: vec3f; var o9: vec3f; var u10: vec3f; var o10: vec3f; var u11: vec3f; var o11: vec3f; var u12: vec3f; var o12: vec3f; var u13: vec3f; var o13: vec3f; var u14: vec3f; var o14: vec3f; var u15: vec3f; var o15: vec3f; var u16: vec3f; var o16: vec3f; var u17: vec3f; var o17: vec3f; var u18: vec3f; var o18: vec3f; var u19: vec3f; var o19: vec3f; var u20: vec3f; var o20: vec3f; var u21: vec3f; var o21: vec3f; var u22: vec3f; var o22: vec3f; var u23: vec3f; var o23: vec3f; var u24: vec3f; var o24: vec3f; var u25: vec3f; var o25: vec3f; var u26: vec3f; var o26: vec3f;
  let n = blocks[b].c1 - blocks[b].c0;
  for (var s = 0u; s < n; s += WG) { let c = blocks[b].c0 + s + lid; let on = c < blocks[b].c1; var l = 0u;
    if (on) { let C = cells[c]; let x = C.x & 7u; let y = (C.x >> 3u) & 7u; let z = C.x >> 6u; l = ((z * 11u + y) * 11u + x) * 3u; let cut = c >= blocks[b].full; let W = bitcast<f32>(C.w) * L.w; let M = mats[C.y];
  { let X = x + 0u; let Y = y + 0u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u0 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 0u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u1 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 0u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u2 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 0u; let Y = y + 1u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u3 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 1u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u4 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 1u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u5 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 0u; let Y = y + 2u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u6 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 2u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u7 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 2u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u8 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 0u; let Y = y + 0u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u9 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 0u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u10 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 0u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u11 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 0u; let Y = y + 1u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u12 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 1u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u13 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 1u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u14 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 0u; let Y = y + 2u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u15 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 2u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u16 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 2u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u17 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 0u; let Y = y + 0u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u18 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 0u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u19 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 0u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u20 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 0u; let Y = y + 1u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u21 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 1u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u22 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 1u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u23 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 0u; let Y = y + 2u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u24 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 2u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u25 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 2u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u26 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
      u0 -= u13; u1 -= u13; u2 -= u13; u3 -= u13; u4 -= u13; u5 -= u13; u6 -= u13; u7 -= u13; u8 -= u13; u9 -= u13; u10 -= u13; u11 -= u13; u12 -= u13;  u14 -= u13; u15 -= u13; u16 -= u13; u17 -= u13; u18 -= u13; u19 -= u13; u20 -= u13; u21 -= u13; u22 -= u13; u23 -= u13; u24 -= u13; u25 -= u13; u26 -= u13; u13 = vec3f(0.); o0 = vec3f(0.); o1 = vec3f(0.); o2 = vec3f(0.); o3 = vec3f(0.); o4 = vec3f(0.); o5 = vec3f(0.); o6 = vec3f(0.); o7 = vec3f(0.); o8 = vec3f(0.); o9 = vec3f(0.); o10 = vec3f(0.); o11 = vec3f(0.); o12 = vec3f(0.); o13 = vec3f(0.); o14 = vec3f(0.); o15 = vec3f(0.); o16 = vec3f(0.); o17 = vec3f(0.); o18 = vec3f(0.); o19 = vec3f(0.); o20 = vec3f(0.); o21 = vec3f(0.); o22 = vec3f(0.); o23 = vec3f(0.); o24 = vec3f(0.); o25 = vec3f(0.); o26 = vec3f(0.);
      if (cut) { for (var q = 0u; q < 16u; q++) { let v = quads[C.z][q]; if (v.w == 0.) { break; } let t = v.xyz; let w = W * v.w;

    let r = 1. - t; let nn0 = r * r * .5; let nn1 = .5 + t * r; let nn2 = t * t * .5; let d0 = -r * ih; let d1 = (1. - 2. * t) * ih; let d2 = t * ih;
    let nx = vec3f(nn0.x, nn1.x, nn2.x); let ny = vec3f(nn0.y, nn1.y, nn2.y); let nz = vec3f(nn0.z, nn1.z, nn2.z); let dx = vec3f(d0.x, d1.x, d2.x); let dy = vec3f(d0.y, d1.y, d2.y); let dz = vec3f(d0.z, d1.z, d2.z);
    let s00 = nx.x * u0 + nx.y * u1 + nx.z * u2; let e00 = dx.x * u0 + dx.y * u1 + dx.z * u2;
    let s10 = nx.x * u3 + nx.y * u4 + nx.z * u5; let e10 = dx.x * u3 + dx.y * u4 + dx.z * u5;
    let s20 = nx.x * u6 + nx.y * u7 + nx.z * u8; let e20 = dx.x * u6 + dx.y * u7 + dx.z * u8;
    let p0 = ny.x * e00 + ny.y * e10 + ny.z * e20; let q0 = dy.x * s00 + dy.y * s10 + dy.z * s20; let r0 = ny.x * s00 + ny.y * s10 + ny.z * s20;
    let s01 = nx.x * u9 + nx.y * u10 + nx.z * u11; let e01 = dx.x * u9 + dx.y * u10 + dx.z * u11;
    let s11 = nx.x * u12 + nx.y * u13 + nx.z * u14; let e11 = dx.x * u12 + dx.y * u13 + dx.z * u14;
    let s21 = nx.x * u15 + nx.y * u16 + nx.z * u17; let e21 = dx.x * u15 + dx.y * u16 + dx.z * u17;
    let p1 = ny.x * e01 + ny.y * e11 + ny.z * e21; let q1 = dy.x * s01 + dy.y * s11 + dy.z * s21; let r1 = ny.x * s01 + ny.y * s11 + ny.z * s21;
    let s02 = nx.x * u18 + nx.y * u19 + nx.z * u20; let e02 = dx.x * u18 + dx.y * u19 + dx.z * u20;
    let s12 = nx.x * u21 + nx.y * u22 + nx.z * u23; let e12 = dx.x * u21 + dx.y * u22 + dx.z * u23;
    let s22 = nx.x * u24 + nx.y * u25 + nx.z * u26; let e22 = dx.x * u24 + dx.y * u25 + dx.z * u26;
    let p2 = ny.x * e02 + ny.y * e12 + ny.z * e22; let q2 = dy.x * s02 + dy.y * s12 + dy.z * s22; let r2 = ny.x * s02 + ny.y * s12 + ny.z * s22;
    let gx = nz.x * p0 + nz.y * p1 + nz.z * p2; let gy = nz.x * q0 + nz.y * q1 + nz.z * q2; let gz = dz.x * r0 + dz.y * r1 + dz.z * r2;
    let a = vec3f(gx.x, gy.y, gz.z); let b = vec3f(gy.z + gz.y, gz.x + gx.z, gx.y + gy.x); let f = (M.aa * a + M.ab * b) * w; let g = (M.ba * a + M.bb * b) * w;
    let hx = vec3f(f.x, g.z, g.y); let hy = vec3f(g.z, f.y, g.x); let hz = vec3f(g.y, g.x, f.z);
    let P0 = nz.x * hx; let Q0 = nz.x * hy; let R0 = dz.x * hz;
    let D00 = ny.x * P0; let T00 = dy.x * Q0 + ny.x * R0; o0 += nx.x * T00 + dx.x * D00; o1 += nx.y * T00 + dx.y * D00; o2 += nx.z * T00 + dx.z * D00;
    let D10 = ny.y * P0; let T10 = dy.y * Q0 + ny.y * R0; o3 += nx.x * T10 + dx.x * D10; o4 += nx.y * T10 + dx.y * D10; o5 += nx.z * T10 + dx.z * D10;
    let D20 = ny.z * P0; let T20 = dy.z * Q0 + ny.z * R0; o6 += nx.x * T20 + dx.x * D20; o7 += nx.y * T20 + dx.y * D20; o8 += nx.z * T20 + dx.z * D20;
    let P1 = nz.y * hx; let Q1 = nz.y * hy; let R1 = dz.y * hz;
    let D01 = ny.x * P1; let T01 = dy.x * Q1 + ny.x * R1; o9 += nx.x * T01 + dx.x * D01; o10 += nx.y * T01 + dx.y * D01; o11 += nx.z * T01 + dx.z * D01;
    let D11 = ny.y * P1; let T11 = dy.y * Q1 + ny.y * R1; o12 += nx.x * T11 + dx.x * D11; o13 += nx.y * T11 + dx.y * D11; o14 += nx.z * T11 + dx.z * D11;
    let D21 = ny.z * P1; let T21 = dy.z * Q1 + ny.z * R1; o15 += nx.x * T21 + dx.x * D21; o16 += nx.y * T21 + dx.y * D21; o17 += nx.z * T21 + dx.z * D21;
    let P2 = nz.z * hx; let Q2 = nz.z * hy; let R2 = dz.z * hz;
    let D02 = ny.x * P2; let T02 = dy.x * Q2 + ny.x * R2; o18 += nx.x * T02 + dx.x * D02; o19 += nx.y * T02 + dx.y * D02; o20 += nx.z * T02 + dx.z * D02;
    let D12 = ny.y * P2; let T12 = dy.y * Q2 + ny.y * R2; o21 += nx.x * T12 + dx.x * D12; o22 += nx.y * T12 + dx.y * D12; o23 += nx.z * T12 + dx.z * D12;
    let D22 = ny.z * P2; let T22 = dy.z * Q2 + ny.z * R2; o24 += nx.x * T22 + dx.x * D22; o25 += nx.y * T22 + dx.y * D22; o26 += nx.z * T22 + dx.z * D22;
      } } else { let w = W * .125;
      {
        let s00 = 0.311004234 * u0 + 0.666666667 * u1 + 0.0223290994 * u2; let e00 = (-0.788675135 * u0 + 0.577350269 * u1 + 0.211324865 * u2) * ih.x; var S00 = vec3f(0.); var E00 = vec3f(0.);
        let s10 = 0.311004234 * u3 + 0.666666667 * u4 + 0.0223290994 * u5; let e10 = (-0.788675135 * u3 + 0.577350269 * u4 + 0.211324865 * u5) * ih.x; var S10 = vec3f(0.); var E10 = vec3f(0.);
        let s20 = 0.311004234 * u6 + 0.666666667 * u7 + 0.0223290994 * u8; let e20 = (-0.788675135 * u6 + 0.577350269 * u7 + 0.211324865 * u8) * ih.x; var S20 = vec3f(0.); var E20 = vec3f(0.);
        let s01 = 0.311004234 * u9 + 0.666666667 * u10 + 0.0223290994 * u11; let e01 = (-0.788675135 * u9 + 0.577350269 * u10 + 0.211324865 * u11) * ih.x; var S01 = vec3f(0.); var E01 = vec3f(0.);
        let s11 = 0.311004234 * u12 + 0.666666667 * u13 + 0.0223290994 * u14; let e11 = (-0.788675135 * u12 + 0.577350269 * u13 + 0.211324865 * u14) * ih.x; var S11 = vec3f(0.); var E11 = vec3f(0.);
        let s21 = 0.311004234 * u15 + 0.666666667 * u16 + 0.0223290994 * u17; let e21 = (-0.788675135 * u15 + 0.577350269 * u16 + 0.211324865 * u17) * ih.x; var S21 = vec3f(0.); var E21 = vec3f(0.);
        let s02 = 0.311004234 * u18 + 0.666666667 * u19 + 0.0223290994 * u20; let e02 = (-0.788675135 * u18 + 0.577350269 * u19 + 0.211324865 * u20) * ih.x; var S02 = vec3f(0.); var E02 = vec3f(0.);
        let s12 = 0.311004234 * u21 + 0.666666667 * u22 + 0.0223290994 * u23; let e12 = (-0.788675135 * u21 + 0.577350269 * u22 + 0.211324865 * u23) * ih.x; var S12 = vec3f(0.); var E12 = vec3f(0.);
        let s22 = 0.311004234 * u24 + 0.666666667 * u25 + 0.0223290994 * u26; let e22 = (-0.788675135 * u24 + 0.577350269 * u25 + 0.211324865 * u26) * ih.x; var S22 = vec3f(0.); var E22 = vec3f(0.);
        {
          let X0 = 0.311004234 * e00 + 0.666666667 * e10 + 0.0223290994 * e20; let Y0 = (-0.788675135 * s00 + 0.577350269 * s10 + 0.211324865 * s20) * ih.y; let Z0 = 0.311004234 * s00 + 0.666666667 * s10 + 0.0223290994 * s20; var A0 = vec3f(0.); var B0 = vec3f(0.); var C0 = vec3f(0.);
          let X1 = 0.311004234 * e01 + 0.666666667 * e11 + 0.0223290994 * e21; let Y1 = (-0.788675135 * s01 + 0.577350269 * s11 + 0.211324865 * s21) * ih.y; let Z1 = 0.311004234 * s01 + 0.666666667 * s11 + 0.0223290994 * s21; var A1 = vec3f(0.); var B1 = vec3f(0.); var C1 = vec3f(0.);
          let X2 = 0.311004234 * e02 + 0.666666667 * e12 + 0.0223290994 * e22; let Y2 = (-0.788675135 * s02 + 0.577350269 * s12 + 0.211324865 * s22) * ih.y; let Z2 = 0.311004234 * s02 + 0.666666667 * s12 + 0.0223290994 * s22; var A2 = vec3f(0.); var B2 = vec3f(0.); var C2 = vec3f(0.);
          { let gx = 0.311004234 * X0 + 0.666666667 * X1 + 0.0223290994 * X2; let gy = 0.311004234 * Y0 + 0.666666667 * Y1 + 0.0223290994 * Y2; let gz = (-0.788675135 * Z0 + 0.577350269 * Z1 + 0.211324865 * Z2) * ih.z; let a = vec3f(gx.x, gy.y, gz.z); let b = vec3f(gy.z + gz.y, gz.x + gx.z, gx.y + gy.x); let f = (M.aa * a + M.ab * b) * w; let g = (M.ba * a + M.bb * b) * w;
            let hx = vec3f(f.x, g.z, g.y) * ih.x; let hy = vec3f(g.z, f.y, g.x) * ih.y; let hz = vec3f(g.y, g.x, f.z) * ih.z; A0 += 0.311004234 * hx; B0 += 0.311004234 * hy; C0 += -0.788675135 * hz; A1 += 0.666666667 * hx; B1 += 0.666666667 * hy; C1 += 0.577350269 * hz; A2 += 0.0223290994 * hx; B2 += 0.0223290994 * hy; C2 += 0.211324865 * hz; }
          { let gx = 0.0223290994 * X0 + 0.666666667 * X1 + 0.311004234 * X2; let gy = 0.0223290994 * Y0 + 0.666666667 * Y1 + 0.311004234 * Y2; let gz = (-0.211324865 * Z0 + -0.577350269 * Z1 + 0.788675135 * Z2) * ih.z; let a = vec3f(gx.x, gy.y, gz.z); let b = vec3f(gy.z + gz.y, gz.x + gx.z, gx.y + gy.x); let f = (M.aa * a + M.ab * b) * w; let g = (M.ba * a + M.bb * b) * w;
            let hx = vec3f(f.x, g.z, g.y) * ih.x; let hy = vec3f(g.z, f.y, g.x) * ih.y; let hz = vec3f(g.y, g.x, f.z) * ih.z; A0 += 0.0223290994 * hx; B0 += 0.0223290994 * hy; C0 += -0.211324865 * hz; A1 += 0.666666667 * hx; B1 += 0.666666667 * hy; C1 += -0.577350269 * hz; A2 += 0.311004234 * hx; B2 += 0.311004234 * hy; C2 += 0.788675135 * hz; }
          E00 += 0.311004234 * A0; S00 += -0.788675135 * B0 + 0.311004234 * C0;
          E10 += 0.666666667 * A0; S10 += 0.577350269 * B0 + 0.666666667 * C0;
          E20 += 0.0223290994 * A0; S20 += 0.211324865 * B0 + 0.0223290994 * C0;
          E01 += 0.311004234 * A1; S01 += -0.788675135 * B1 + 0.311004234 * C1;
          E11 += 0.666666667 * A1; S11 += 0.577350269 * B1 + 0.666666667 * C1;
          E21 += 0.0223290994 * A1; S21 += 0.211324865 * B1 + 0.0223290994 * C1;
          E02 += 0.311004234 * A2; S02 += -0.788675135 * B2 + 0.311004234 * C2;
          E12 += 0.666666667 * A2; S12 += 0.577350269 * B2 + 0.666666667 * C2;
          E22 += 0.0223290994 * A2; S22 += 0.211324865 * B2 + 0.0223290994 * C2;
        }
        {
          let X0 = 0.0223290994 * e00 + 0.666666667 * e10 + 0.311004234 * e20; let Y0 = (-0.211324865 * s00 + -0.577350269 * s10 + 0.788675135 * s20) * ih.y; let Z0 = 0.0223290994 * s00 + 0.666666667 * s10 + 0.311004234 * s20; var A0 = vec3f(0.); var B0 = vec3f(0.); var C0 = vec3f(0.);
          let X1 = 0.0223290994 * e01 + 0.666666667 * e11 + 0.311004234 * e21; let Y1 = (-0.211324865 * s01 + -0.577350269 * s11 + 0.788675135 * s21) * ih.y; let Z1 = 0.0223290994 * s01 + 0.666666667 * s11 + 0.311004234 * s21; var A1 = vec3f(0.); var B1 = vec3f(0.); var C1 = vec3f(0.);
          let X2 = 0.0223290994 * e02 + 0.666666667 * e12 + 0.311004234 * e22; let Y2 = (-0.211324865 * s02 + -0.577350269 * s12 + 0.788675135 * s22) * ih.y; let Z2 = 0.0223290994 * s02 + 0.666666667 * s12 + 0.311004234 * s22; var A2 = vec3f(0.); var B2 = vec3f(0.); var C2 = vec3f(0.);
          { let gx = 0.311004234 * X0 + 0.666666667 * X1 + 0.0223290994 * X2; let gy = 0.311004234 * Y0 + 0.666666667 * Y1 + 0.0223290994 * Y2; let gz = (-0.788675135 * Z0 + 0.577350269 * Z1 + 0.211324865 * Z2) * ih.z; let a = vec3f(gx.x, gy.y, gz.z); let b = vec3f(gy.z + gz.y, gz.x + gx.z, gx.y + gy.x); let f = (M.aa * a + M.ab * b) * w; let g = (M.ba * a + M.bb * b) * w;
            let hx = vec3f(f.x, g.z, g.y) * ih.x; let hy = vec3f(g.z, f.y, g.x) * ih.y; let hz = vec3f(g.y, g.x, f.z) * ih.z; A0 += 0.311004234 * hx; B0 += 0.311004234 * hy; C0 += -0.788675135 * hz; A1 += 0.666666667 * hx; B1 += 0.666666667 * hy; C1 += 0.577350269 * hz; A2 += 0.0223290994 * hx; B2 += 0.0223290994 * hy; C2 += 0.211324865 * hz; }
          { let gx = 0.0223290994 * X0 + 0.666666667 * X1 + 0.311004234 * X2; let gy = 0.0223290994 * Y0 + 0.666666667 * Y1 + 0.311004234 * Y2; let gz = (-0.211324865 * Z0 + -0.577350269 * Z1 + 0.788675135 * Z2) * ih.z; let a = vec3f(gx.x, gy.y, gz.z); let b = vec3f(gy.z + gz.y, gz.x + gx.z, gx.y + gy.x); let f = (M.aa * a + M.ab * b) * w; let g = (M.ba * a + M.bb * b) * w;
            let hx = vec3f(f.x, g.z, g.y) * ih.x; let hy = vec3f(g.z, f.y, g.x) * ih.y; let hz = vec3f(g.y, g.x, f.z) * ih.z; A0 += 0.0223290994 * hx; B0 += 0.0223290994 * hy; C0 += -0.211324865 * hz; A1 += 0.666666667 * hx; B1 += 0.666666667 * hy; C1 += -0.577350269 * hz; A2 += 0.311004234 * hx; B2 += 0.311004234 * hy; C2 += 0.788675135 * hz; }
          E00 += 0.0223290994 * A0; S00 += -0.211324865 * B0 + 0.0223290994 * C0;
          E10 += 0.666666667 * A0; S10 += -0.577350269 * B0 + 0.666666667 * C0;
          E20 += 0.311004234 * A0; S20 += 0.788675135 * B0 + 0.311004234 * C0;
          E01 += 0.0223290994 * A1; S01 += -0.211324865 * B1 + 0.0223290994 * C1;
          E11 += 0.666666667 * A1; S11 += -0.577350269 * B1 + 0.666666667 * C1;
          E21 += 0.311004234 * A1; S21 += 0.788675135 * B1 + 0.311004234 * C1;
          E02 += 0.0223290994 * A2; S02 += -0.211324865 * B2 + 0.0223290994 * C2;
          E12 += 0.666666667 * A2; S12 += -0.577350269 * B2 + 0.666666667 * C2;
          E22 += 0.311004234 * A2; S22 += 0.788675135 * B2 + 0.311004234 * C2;
        }
        o0 += 0.311004234 * S00 + -0.788675135 * E00; o1 += 0.666666667 * S00 + 0.577350269 * E00; o2 += 0.0223290994 * S00 + 0.211324865 * E00;
        o3 += 0.311004234 * S10 + -0.788675135 * E10; o4 += 0.666666667 * S10 + 0.577350269 * E10; o5 += 0.0223290994 * S10 + 0.211324865 * E10;
        o6 += 0.311004234 * S20 + -0.788675135 * E20; o7 += 0.666666667 * S20 + 0.577350269 * E20; o8 += 0.0223290994 * S20 + 0.211324865 * E20;
        o9 += 0.311004234 * S01 + -0.788675135 * E01; o10 += 0.666666667 * S01 + 0.577350269 * E01; o11 += 0.0223290994 * S01 + 0.211324865 * E01;
        o12 += 0.311004234 * S11 + -0.788675135 * E11; o13 += 0.666666667 * S11 + 0.577350269 * E11; o14 += 0.0223290994 * S11 + 0.211324865 * E11;
        o15 += 0.311004234 * S21 + -0.788675135 * E21; o16 += 0.666666667 * S21 + 0.577350269 * E21; o17 += 0.0223290994 * S21 + 0.211324865 * E21;
        o18 += 0.311004234 * S02 + -0.788675135 * E02; o19 += 0.666666667 * S02 + 0.577350269 * E02; o20 += 0.0223290994 * S02 + 0.211324865 * E02;
        o21 += 0.311004234 * S12 + -0.788675135 * E12; o22 += 0.666666667 * S12 + 0.577350269 * E12; o23 += 0.0223290994 * S12 + 0.211324865 * E12;
        o24 += 0.311004234 * S22 + -0.788675135 * E22; o25 += 0.666666667 * S22 + 0.577350269 * E22; o26 += 0.0223290994 * S22 + 0.211324865 * E22;
      }
      {
        let s00 = 0.0223290994 * u0 + 0.666666667 * u1 + 0.311004234 * u2; let e00 = (-0.211324865 * u0 + -0.577350269 * u1 + 0.788675135 * u2) * ih.x; var S00 = vec3f(0.); var E00 = vec3f(0.);
        let s10 = 0.0223290994 * u3 + 0.666666667 * u4 + 0.311004234 * u5; let e10 = (-0.211324865 * u3 + -0.577350269 * u4 + 0.788675135 * u5) * ih.x; var S10 = vec3f(0.); var E10 = vec3f(0.);
        let s20 = 0.0223290994 * u6 + 0.666666667 * u7 + 0.311004234 * u8; let e20 = (-0.211324865 * u6 + -0.577350269 * u7 + 0.788675135 * u8) * ih.x; var S20 = vec3f(0.); var E20 = vec3f(0.);
        let s01 = 0.0223290994 * u9 + 0.666666667 * u10 + 0.311004234 * u11; let e01 = (-0.211324865 * u9 + -0.577350269 * u10 + 0.788675135 * u11) * ih.x; var S01 = vec3f(0.); var E01 = vec3f(0.);
        let s11 = 0.0223290994 * u12 + 0.666666667 * u13 + 0.311004234 * u14; let e11 = (-0.211324865 * u12 + -0.577350269 * u13 + 0.788675135 * u14) * ih.x; var S11 = vec3f(0.); var E11 = vec3f(0.);
        let s21 = 0.0223290994 * u15 + 0.666666667 * u16 + 0.311004234 * u17; let e21 = (-0.211324865 * u15 + -0.577350269 * u16 + 0.788675135 * u17) * ih.x; var S21 = vec3f(0.); var E21 = vec3f(0.);
        let s02 = 0.0223290994 * u18 + 0.666666667 * u19 + 0.311004234 * u20; let e02 = (-0.211324865 * u18 + -0.577350269 * u19 + 0.788675135 * u20) * ih.x; var S02 = vec3f(0.); var E02 = vec3f(0.);
        let s12 = 0.0223290994 * u21 + 0.666666667 * u22 + 0.311004234 * u23; let e12 = (-0.211324865 * u21 + -0.577350269 * u22 + 0.788675135 * u23) * ih.x; var S12 = vec3f(0.); var E12 = vec3f(0.);
        let s22 = 0.0223290994 * u24 + 0.666666667 * u25 + 0.311004234 * u26; let e22 = (-0.211324865 * u24 + -0.577350269 * u25 + 0.788675135 * u26) * ih.x; var S22 = vec3f(0.); var E22 = vec3f(0.);
        {
          let X0 = 0.311004234 * e00 + 0.666666667 * e10 + 0.0223290994 * e20; let Y0 = (-0.788675135 * s00 + 0.577350269 * s10 + 0.211324865 * s20) * ih.y; let Z0 = 0.311004234 * s00 + 0.666666667 * s10 + 0.0223290994 * s20; var A0 = vec3f(0.); var B0 = vec3f(0.); var C0 = vec3f(0.);
          let X1 = 0.311004234 * e01 + 0.666666667 * e11 + 0.0223290994 * e21; let Y1 = (-0.788675135 * s01 + 0.577350269 * s11 + 0.211324865 * s21) * ih.y; let Z1 = 0.311004234 * s01 + 0.666666667 * s11 + 0.0223290994 * s21; var A1 = vec3f(0.); var B1 = vec3f(0.); var C1 = vec3f(0.);
          let X2 = 0.311004234 * e02 + 0.666666667 * e12 + 0.0223290994 * e22; let Y2 = (-0.788675135 * s02 + 0.577350269 * s12 + 0.211324865 * s22) * ih.y; let Z2 = 0.311004234 * s02 + 0.666666667 * s12 + 0.0223290994 * s22; var A2 = vec3f(0.); var B2 = vec3f(0.); var C2 = vec3f(0.);
          { let gx = 0.311004234 * X0 + 0.666666667 * X1 + 0.0223290994 * X2; let gy = 0.311004234 * Y0 + 0.666666667 * Y1 + 0.0223290994 * Y2; let gz = (-0.788675135 * Z0 + 0.577350269 * Z1 + 0.211324865 * Z2) * ih.z; let a = vec3f(gx.x, gy.y, gz.z); let b = vec3f(gy.z + gz.y, gz.x + gx.z, gx.y + gy.x); let f = (M.aa * a + M.ab * b) * w; let g = (M.ba * a + M.bb * b) * w;
            let hx = vec3f(f.x, g.z, g.y) * ih.x; let hy = vec3f(g.z, f.y, g.x) * ih.y; let hz = vec3f(g.y, g.x, f.z) * ih.z; A0 += 0.311004234 * hx; B0 += 0.311004234 * hy; C0 += -0.788675135 * hz; A1 += 0.666666667 * hx; B1 += 0.666666667 * hy; C1 += 0.577350269 * hz; A2 += 0.0223290994 * hx; B2 += 0.0223290994 * hy; C2 += 0.211324865 * hz; }
          { let gx = 0.0223290994 * X0 + 0.666666667 * X1 + 0.311004234 * X2; let gy = 0.0223290994 * Y0 + 0.666666667 * Y1 + 0.311004234 * Y2; let gz = (-0.211324865 * Z0 + -0.577350269 * Z1 + 0.788675135 * Z2) * ih.z; let a = vec3f(gx.x, gy.y, gz.z); let b = vec3f(gy.z + gz.y, gz.x + gx.z, gx.y + gy.x); let f = (M.aa * a + M.ab * b) * w; let g = (M.ba * a + M.bb * b) * w;
            let hx = vec3f(f.x, g.z, g.y) * ih.x; let hy = vec3f(g.z, f.y, g.x) * ih.y; let hz = vec3f(g.y, g.x, f.z) * ih.z; A0 += 0.0223290994 * hx; B0 += 0.0223290994 * hy; C0 += -0.211324865 * hz; A1 += 0.666666667 * hx; B1 += 0.666666667 * hy; C1 += -0.577350269 * hz; A2 += 0.311004234 * hx; B2 += 0.311004234 * hy; C2 += 0.788675135 * hz; }
          E00 += 0.311004234 * A0; S00 += -0.788675135 * B0 + 0.311004234 * C0;
          E10 += 0.666666667 * A0; S10 += 0.577350269 * B0 + 0.666666667 * C0;
          E20 += 0.0223290994 * A0; S20 += 0.211324865 * B0 + 0.0223290994 * C0;
          E01 += 0.311004234 * A1; S01 += -0.788675135 * B1 + 0.311004234 * C1;
          E11 += 0.666666667 * A1; S11 += 0.577350269 * B1 + 0.666666667 * C1;
          E21 += 0.0223290994 * A1; S21 += 0.211324865 * B1 + 0.0223290994 * C1;
          E02 += 0.311004234 * A2; S02 += -0.788675135 * B2 + 0.311004234 * C2;
          E12 += 0.666666667 * A2; S12 += 0.577350269 * B2 + 0.666666667 * C2;
          E22 += 0.0223290994 * A2; S22 += 0.211324865 * B2 + 0.0223290994 * C2;
        }
        {
          let X0 = 0.0223290994 * e00 + 0.666666667 * e10 + 0.311004234 * e20; let Y0 = (-0.211324865 * s00 + -0.577350269 * s10 + 0.788675135 * s20) * ih.y; let Z0 = 0.0223290994 * s00 + 0.666666667 * s10 + 0.311004234 * s20; var A0 = vec3f(0.); var B0 = vec3f(0.); var C0 = vec3f(0.);
          let X1 = 0.0223290994 * e01 + 0.666666667 * e11 + 0.311004234 * e21; let Y1 = (-0.211324865 * s01 + -0.577350269 * s11 + 0.788675135 * s21) * ih.y; let Z1 = 0.0223290994 * s01 + 0.666666667 * s11 + 0.311004234 * s21; var A1 = vec3f(0.); var B1 = vec3f(0.); var C1 = vec3f(0.);
          let X2 = 0.0223290994 * e02 + 0.666666667 * e12 + 0.311004234 * e22; let Y2 = (-0.211324865 * s02 + -0.577350269 * s12 + 0.788675135 * s22) * ih.y; let Z2 = 0.0223290994 * s02 + 0.666666667 * s12 + 0.311004234 * s22; var A2 = vec3f(0.); var B2 = vec3f(0.); var C2 = vec3f(0.);
          { let gx = 0.311004234 * X0 + 0.666666667 * X1 + 0.0223290994 * X2; let gy = 0.311004234 * Y0 + 0.666666667 * Y1 + 0.0223290994 * Y2; let gz = (-0.788675135 * Z0 + 0.577350269 * Z1 + 0.211324865 * Z2) * ih.z; let a = vec3f(gx.x, gy.y, gz.z); let b = vec3f(gy.z + gz.y, gz.x + gx.z, gx.y + gy.x); let f = (M.aa * a + M.ab * b) * w; let g = (M.ba * a + M.bb * b) * w;
            let hx = vec3f(f.x, g.z, g.y) * ih.x; let hy = vec3f(g.z, f.y, g.x) * ih.y; let hz = vec3f(g.y, g.x, f.z) * ih.z; A0 += 0.311004234 * hx; B0 += 0.311004234 * hy; C0 += -0.788675135 * hz; A1 += 0.666666667 * hx; B1 += 0.666666667 * hy; C1 += 0.577350269 * hz; A2 += 0.0223290994 * hx; B2 += 0.0223290994 * hy; C2 += 0.211324865 * hz; }
          { let gx = 0.0223290994 * X0 + 0.666666667 * X1 + 0.311004234 * X2; let gy = 0.0223290994 * Y0 + 0.666666667 * Y1 + 0.311004234 * Y2; let gz = (-0.211324865 * Z0 + -0.577350269 * Z1 + 0.788675135 * Z2) * ih.z; let a = vec3f(gx.x, gy.y, gz.z); let b = vec3f(gy.z + gz.y, gz.x + gx.z, gx.y + gy.x); let f = (M.aa * a + M.ab * b) * w; let g = (M.ba * a + M.bb * b) * w;
            let hx = vec3f(f.x, g.z, g.y) * ih.x; let hy = vec3f(g.z, f.y, g.x) * ih.y; let hz = vec3f(g.y, g.x, f.z) * ih.z; A0 += 0.0223290994 * hx; B0 += 0.0223290994 * hy; C0 += -0.211324865 * hz; A1 += 0.666666667 * hx; B1 += 0.666666667 * hy; C1 += -0.577350269 * hz; A2 += 0.311004234 * hx; B2 += 0.311004234 * hy; C2 += 0.788675135 * hz; }
          E00 += 0.0223290994 * A0; S00 += -0.211324865 * B0 + 0.0223290994 * C0;
          E10 += 0.666666667 * A0; S10 += -0.577350269 * B0 + 0.666666667 * C0;
          E20 += 0.311004234 * A0; S20 += 0.788675135 * B0 + 0.311004234 * C0;
          E01 += 0.0223290994 * A1; S01 += -0.211324865 * B1 + 0.0223290994 * C1;
          E11 += 0.666666667 * A1; S11 += -0.577350269 * B1 + 0.666666667 * C1;
          E21 += 0.311004234 * A1; S21 += 0.788675135 * B1 + 0.311004234 * C1;
          E02 += 0.0223290994 * A2; S02 += -0.211324865 * B2 + 0.0223290994 * C2;
          E12 += 0.666666667 * A2; S12 += -0.577350269 * B2 + 0.666666667 * C2;
          E22 += 0.311004234 * A2; S22 += 0.788675135 * B2 + 0.311004234 * C2;
        }
        o0 += 0.0223290994 * S00 + -0.211324865 * E00; o1 += 0.666666667 * S00 + -0.577350269 * E00; o2 += 0.311004234 * S00 + 0.788675135 * E00;
        o3 += 0.0223290994 * S10 + -0.211324865 * E10; o4 += 0.666666667 * S10 + -0.577350269 * E10; o5 += 0.311004234 * S10 + 0.788675135 * E10;
        o6 += 0.0223290994 * S20 + -0.211324865 * E20; o7 += 0.666666667 * S20 + -0.577350269 * E20; o8 += 0.311004234 * S20 + 0.788675135 * E20;
        o9 += 0.0223290994 * S01 + -0.211324865 * E01; o10 += 0.666666667 * S01 + -0.577350269 * E01; o11 += 0.311004234 * S01 + 0.788675135 * E01;
        o12 += 0.0223290994 * S11 + -0.211324865 * E11; o13 += 0.666666667 * S11 + -0.577350269 * E11; o14 += 0.311004234 * S11 + 0.788675135 * E11;
        o15 += 0.0223290994 * S21 + -0.211324865 * E21; o16 += 0.666666667 * S21 + -0.577350269 * E21; o17 += 0.311004234 * S21 + 0.788675135 * E21;
        o18 += 0.0223290994 * S02 + -0.211324865 * E02; o19 += 0.666666667 * S02 + -0.577350269 * E02; o20 += 0.311004234 * S02 + 0.788675135 * E02;
        o21 += 0.0223290994 * S12 + -0.211324865 * E12; o22 += 0.666666667 * S12 + -0.577350269 * E12; o23 += 0.311004234 * S12 + 0.788675135 * E12;
        o24 += 0.0223290994 * S22 + -0.211324865 * E22; o25 += 0.666666667 * S22 + -0.577350269 * E22; o26 += 0.311004234 * S22 + 0.788675135 * E22;
      }
      }
    }
    if (on) { let a = l + 0u; R[a] += o0.x; R[a + 1u] += o0.y; R[a + 2u] += o0.z; } workgroupBarrier();
    if (on) { let a = l + 3u; R[a] += o1.x; R[a + 1u] += o1.y; R[a + 2u] += o1.z; } workgroupBarrier();
    if (on) { let a = l + 6u; R[a] += o2.x; R[a + 1u] += o2.y; R[a + 2u] += o2.z; } workgroupBarrier();
    if (on) { let a = l + 33u; R[a] += o3.x; R[a + 1u] += o3.y; R[a + 2u] += o3.z; } workgroupBarrier();
    if (on) { let a = l + 36u; R[a] += o4.x; R[a + 1u] += o4.y; R[a + 2u] += o4.z; } workgroupBarrier();
    if (on) { let a = l + 39u; R[a] += o5.x; R[a + 1u] += o5.y; R[a + 2u] += o5.z; } workgroupBarrier();
    if (on) { let a = l + 66u; R[a] += o6.x; R[a + 1u] += o6.y; R[a + 2u] += o6.z; } workgroupBarrier();
    if (on) { let a = l + 69u; R[a] += o7.x; R[a + 1u] += o7.y; R[a + 2u] += o7.z; } workgroupBarrier();
    if (on) { let a = l + 72u; R[a] += o8.x; R[a + 1u] += o8.y; R[a + 2u] += o8.z; } workgroupBarrier();
    if (on) { let a = l + 363u; R[a] += o9.x; R[a + 1u] += o9.y; R[a + 2u] += o9.z; } workgroupBarrier();
    if (on) { let a = l + 366u; R[a] += o10.x; R[a + 1u] += o10.y; R[a + 2u] += o10.z; } workgroupBarrier();
    if (on) { let a = l + 369u; R[a] += o11.x; R[a + 1u] += o11.y; R[a + 2u] += o11.z; } workgroupBarrier();
    if (on) { let a = l + 396u; R[a] += o12.x; R[a + 1u] += o12.y; R[a + 2u] += o12.z; } workgroupBarrier();
    if (on) { let a = l + 399u; R[a] += o13.x; R[a + 1u] += o13.y; R[a + 2u] += o13.z; } workgroupBarrier();
    if (on) { let a = l + 402u; R[a] += o14.x; R[a + 1u] += o14.y; R[a + 2u] += o14.z; } workgroupBarrier();
    if (on) { let a = l + 429u; R[a] += o15.x; R[a + 1u] += o15.y; R[a + 2u] += o15.z; } workgroupBarrier();
    if (on) { let a = l + 432u; R[a] += o16.x; R[a + 1u] += o16.y; R[a + 2u] += o16.z; } workgroupBarrier();
    if (on) { let a = l + 435u; R[a] += o17.x; R[a + 1u] += o17.y; R[a + 2u] += o17.z; } workgroupBarrier();
    if (on) { let a = l + 726u; R[a] += o18.x; R[a + 1u] += o18.y; R[a + 2u] += o18.z; } workgroupBarrier();
    if (on) { let a = l + 729u; R[a] += o19.x; R[a + 1u] += o19.y; R[a + 2u] += o19.z; } workgroupBarrier();
    if (on) { let a = l + 732u; R[a] += o20.x; R[a + 1u] += o20.y; R[a + 2u] += o20.z; } workgroupBarrier();
    if (on) { let a = l + 759u; R[a] += o21.x; R[a + 1u] += o21.y; R[a + 2u] += o21.z; } workgroupBarrier();
    if (on) { let a = l + 762u; R[a] += o22.x; R[a + 1u] += o22.y; R[a + 2u] += o22.z; } workgroupBarrier();
    if (on) { let a = l + 765u; R[a] += o23.x; R[a + 1u] += o23.y; R[a + 2u] += o23.z; } workgroupBarrier();
    if (on) { let a = l + 792u; R[a] += o24.x; R[a + 1u] += o24.y; R[a + 2u] += o24.z; } workgroupBarrier();
    if (on) { let a = l + 795u; R[a] += o25.x; R[a + 1u] += o25.y; R[a + 2u] += o25.z; } workgroupBarrier();
    if (on) { let a = l + 798u; R[a] += o26.x; R[a + 1u] += o26.y; R[a + 2u] += o26.z; } workgroupBarrier();
  }
  let m = blocks[b].s1 - blocks[b].s0;
  for (var s = 0u; s < m; s += WG) { let c = blocks[b].s0 + s + lid; let on = c < blocks[b].s1; var l = 0u;
    if (on) { let id = springs[c].id; let x = id & 7u; let y = (id >> 3u) & 7u; let z = id >> 6u; l = ((z * 11u + y) * 11u + x) * 3u; let M = mats[springs[c].mat]; let plain = springs[c].plain != 0u; let trac = springs[c].trac; let bt = springs[c].grip; let sc = springs[c].scale;
  { let X = x + 0u; let Y = y + 0u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u0 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 0u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u1 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 0u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u2 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 0u; let Y = y + 1u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u3 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 1u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u4 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 1u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u5 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 0u; let Y = y + 2u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u6 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 2u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u7 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 2u; let Z = z + 0u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u8 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 0u; let Y = y + 0u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u9 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 0u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u10 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 0u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u11 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 0u; let Y = y + 1u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u12 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 1u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u13 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 1u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u14 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 0u; let Y = y + 2u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u15 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 2u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u16 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 2u; let Z = z + 1u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u17 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 0u; let Y = y + 0u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u18 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 0u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u19 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 0u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u20 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 0u; let Y = y + 1u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u21 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 1u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u22 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 1u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u23 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 0u; let Y = y + 2u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u24 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 1u; let Y = y + 2u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u25 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
  { let X = x + 2u; let Y = y + 2u; let Z = z + 2u; let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; u26 = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); }
      let mid = u13; u0 -= u13; u1 -= u13; u2 -= u13; u3 -= u13; u4 -= u13; u5 -= u13; u6 -= u13; u7 -= u13; u8 -= u13; u9 -= u13; u10 -= u13; u11 -= u13; u12 -= u13;  u14 -= u13; u15 -= u13; u16 -= u13; u17 -= u13; u18 -= u13; u19 -= u13; u20 -= u13; u21 -= u13; u22 -= u13; u23 -= u13; u24 -= u13; u25 -= u13; u26 -= u13; u13 = vec3f(0.); o0 = vec3f(0.); o1 = vec3f(0.); o2 = vec3f(0.); o3 = vec3f(0.); o4 = vec3f(0.); o5 = vec3f(0.); o6 = vec3f(0.); o7 = vec3f(0.); o8 = vec3f(0.); o9 = vec3f(0.); o10 = vec3f(0.); o11 = vec3f(0.); o12 = vec3f(0.); o13 = vec3f(0.); o14 = vec3f(0.); o15 = vec3f(0.); o16 = vec3f(0.); o17 = vec3f(0.); o18 = vec3f(0.); o19 = vec3f(0.); o20 = vec3f(0.); o21 = vec3f(0.); o22 = vec3f(0.); o23 = vec3f(0.); o24 = vec3f(0.); o25 = vec3f(0.); o26 = vec3f(0.);
      for (var q = 0u; q < 8u; q++) { let t = springs[c].p[q][0].xyz; let A = springs[c].p[q][1].xyz; let E = springs[c].p[q][2].xyz; let nor = springs[c].p[q][3].xyz; if (A.x + A.y + A.z == 0.) { continue; }
        let r = 1. - t; let n0 = r * r * .5; let n1 = .5 + t * r; let n2 = t * t * .5; let d0 = -r * ih; let d1 = (1. - 2. * t) * ih; let d2 = t * ih; var v = mid; var gx = vec3f(0.); var gy = vec3f(0.); var gz = vec3f(0.);
        { let a = u0; v += n0.x * n0.y * n0.z * a; gx += d0.x * n0.y * n0.z * a; gy += n0.x * d0.y * n0.z * a; gz += n0.x * n0.y * d0.z * a; }
        { let a = u1; v += n1.x * n0.y * n0.z * a; gx += d1.x * n0.y * n0.z * a; gy += n1.x * d0.y * n0.z * a; gz += n1.x * n0.y * d0.z * a; }
        { let a = u2; v += n2.x * n0.y * n0.z * a; gx += d2.x * n0.y * n0.z * a; gy += n2.x * d0.y * n0.z * a; gz += n2.x * n0.y * d0.z * a; }
        { let a = u3; v += n0.x * n1.y * n0.z * a; gx += d0.x * n1.y * n0.z * a; gy += n0.x * d1.y * n0.z * a; gz += n0.x * n1.y * d0.z * a; }
        { let a = u4; v += n1.x * n1.y * n0.z * a; gx += d1.x * n1.y * n0.z * a; gy += n1.x * d1.y * n0.z * a; gz += n1.x * n1.y * d0.z * a; }
        { let a = u5; v += n2.x * n1.y * n0.z * a; gx += d2.x * n1.y * n0.z * a; gy += n2.x * d1.y * n0.z * a; gz += n2.x * n1.y * d0.z * a; }
        { let a = u6; v += n0.x * n2.y * n0.z * a; gx += d0.x * n2.y * n0.z * a; gy += n0.x * d2.y * n0.z * a; gz += n0.x * n2.y * d0.z * a; }
        { let a = u7; v += n1.x * n2.y * n0.z * a; gx += d1.x * n2.y * n0.z * a; gy += n1.x * d2.y * n0.z * a; gz += n1.x * n2.y * d0.z * a; }
        { let a = u8; v += n2.x * n2.y * n0.z * a; gx += d2.x * n2.y * n0.z * a; gy += n2.x * d2.y * n0.z * a; gz += n2.x * n2.y * d0.z * a; }
        { let a = u9; v += n0.x * n0.y * n1.z * a; gx += d0.x * n0.y * n1.z * a; gy += n0.x * d0.y * n1.z * a; gz += n0.x * n0.y * d1.z * a; }
        { let a = u10; v += n1.x * n0.y * n1.z * a; gx += d1.x * n0.y * n1.z * a; gy += n1.x * d0.y * n1.z * a; gz += n1.x * n0.y * d1.z * a; }
        { let a = u11; v += n2.x * n0.y * n1.z * a; gx += d2.x * n0.y * n1.z * a; gy += n2.x * d0.y * n1.z * a; gz += n2.x * n0.y * d1.z * a; }
        { let a = u12; v += n0.x * n1.y * n1.z * a; gx += d0.x * n1.y * n1.z * a; gy += n0.x * d1.y * n1.z * a; gz += n0.x * n1.y * d1.z * a; }
        { let a = u13; v += n1.x * n1.y * n1.z * a; gx += d1.x * n1.y * n1.z * a; gy += n1.x * d1.y * n1.z * a; gz += n1.x * n1.y * d1.z * a; }
        { let a = u14; v += n2.x * n1.y * n1.z * a; gx += d2.x * n1.y * n1.z * a; gy += n2.x * d1.y * n1.z * a; gz += n2.x * n1.y * d1.z * a; }
        { let a = u15; v += n0.x * n2.y * n1.z * a; gx += d0.x * n2.y * n1.z * a; gy += n0.x * d2.y * n1.z * a; gz += n0.x * n2.y * d1.z * a; }
        { let a = u16; v += n1.x * n2.y * n1.z * a; gx += d1.x * n2.y * n1.z * a; gy += n1.x * d2.y * n1.z * a; gz += n1.x * n2.y * d1.z * a; }
        { let a = u17; v += n2.x * n2.y * n1.z * a; gx += d2.x * n2.y * n1.z * a; gy += n2.x * d2.y * n1.z * a; gz += n2.x * n2.y * d1.z * a; }
        { let a = u18; v += n0.x * n0.y * n2.z * a; gx += d0.x * n0.y * n2.z * a; gy += n0.x * d0.y * n2.z * a; gz += n0.x * n0.y * d2.z * a; }
        { let a = u19; v += n1.x * n0.y * n2.z * a; gx += d1.x * n0.y * n2.z * a; gy += n1.x * d0.y * n2.z * a; gz += n1.x * n0.y * d2.z * a; }
        { let a = u20; v += n2.x * n0.y * n2.z * a; gx += d2.x * n0.y * n2.z * a; gy += n2.x * d0.y * n2.z * a; gz += n2.x * n0.y * d2.z * a; }
        { let a = u21; v += n0.x * n1.y * n2.z * a; gx += d0.x * n1.y * n2.z * a; gy += n0.x * d1.y * n2.z * a; gz += n0.x * n1.y * d2.z * a; }
        { let a = u22; v += n1.x * n1.y * n2.z * a; gx += d1.x * n1.y * n2.z * a; gy += n1.x * d1.y * n2.z * a; gz += n1.x * n1.y * d2.z * a; }
        { let a = u23; v += n2.x * n1.y * n2.z * a; gx += d2.x * n1.y * n2.z * a; gy += n2.x * d1.y * n2.z * a; gz += n2.x * n1.y * d2.z * a; }
        { let a = u24; v += n0.x * n2.y * n2.z * a; gx += d0.x * n2.y * n2.z * a; gy += n0.x * d2.y * n2.z * a; gz += n0.x * n2.y * d2.z * a; }
        { let a = u25; v += n1.x * n2.y * n2.z * a; gx += d1.x * n2.y * n2.z * a; gy += n1.x * d2.y * n2.z * a; gz += n1.x * n2.y * d2.z * a; }
        { let a = u26; v += n2.x * n2.y * n2.z * a; gx += d2.x * n2.y * n2.z * a; gy += n2.x * d2.y * n2.z * a; gz += n2.x * n2.y * d2.z * a; }
        let K = mat3x3f(A.x, E.z, E.y, E.z, A.y, E.x, E.y, E.x, A.z); var f = K * v; var hx = vec3f(0.); var hy = vec3f(0.); var hz = vec3f(0.);
        if (!plain) { let a = vec3f(gx.x, gy.y, gz.z); let c2 = vec3f(gy.z + gz.y, gz.x + gx.z, gx.y + gy.x); let e = (M.aa * a + M.ab * c2) * sc; let g = (M.ba * a + M.bb * c2) * sc; let tr = vec3f(e.x * nor.x + g.z * nor.y + g.y * nor.z, g.z * nor.x + e.y * nor.y + g.x * nor.z, g.y * nor.x + g.x * nor.y + e.z * nor.z);
          let w = f; let zz = K * tr; f = w * bt - zz * trac; let m = mat3x3f(w * nor.x, w * nor.y, w * nor.z); let ea = vec3f(m[0].x, m[1].y, m[2].z); let eb = vec3f(m[1].z + m[2].y, m[2].x + m[0].z, m[0].y + m[1].x); let sa = (M.aa * ea + M.ab * eb) * (-sc * trac); let sb = (M.ba * ea + M.bb * eb) * (-sc * trac); hx = vec3f(sa.x, sb.z, sb.y); hy = vec3f(sb.z, sa.y, sb.x); hz = vec3f(sb.y, sb.x, sa.z); }
        o0 += n0.x * n0.y * n0.z * f + d0.x * n0.y * n0.z * hx + n0.x * d0.y * n0.z * hy + n0.x * n0.y * d0.z * hz;
        o1 += n1.x * n0.y * n0.z * f + d1.x * n0.y * n0.z * hx + n1.x * d0.y * n0.z * hy + n1.x * n0.y * d0.z * hz;
        o2 += n2.x * n0.y * n0.z * f + d2.x * n0.y * n0.z * hx + n2.x * d0.y * n0.z * hy + n2.x * n0.y * d0.z * hz;
        o3 += n0.x * n1.y * n0.z * f + d0.x * n1.y * n0.z * hx + n0.x * d1.y * n0.z * hy + n0.x * n1.y * d0.z * hz;
        o4 += n1.x * n1.y * n0.z * f + d1.x * n1.y * n0.z * hx + n1.x * d1.y * n0.z * hy + n1.x * n1.y * d0.z * hz;
        o5 += n2.x * n1.y * n0.z * f + d2.x * n1.y * n0.z * hx + n2.x * d1.y * n0.z * hy + n2.x * n1.y * d0.z * hz;
        o6 += n0.x * n2.y * n0.z * f + d0.x * n2.y * n0.z * hx + n0.x * d2.y * n0.z * hy + n0.x * n2.y * d0.z * hz;
        o7 += n1.x * n2.y * n0.z * f + d1.x * n2.y * n0.z * hx + n1.x * d2.y * n0.z * hy + n1.x * n2.y * d0.z * hz;
        o8 += n2.x * n2.y * n0.z * f + d2.x * n2.y * n0.z * hx + n2.x * d2.y * n0.z * hy + n2.x * n2.y * d0.z * hz;
        o9 += n0.x * n0.y * n1.z * f + d0.x * n0.y * n1.z * hx + n0.x * d0.y * n1.z * hy + n0.x * n0.y * d1.z * hz;
        o10 += n1.x * n0.y * n1.z * f + d1.x * n0.y * n1.z * hx + n1.x * d0.y * n1.z * hy + n1.x * n0.y * d1.z * hz;
        o11 += n2.x * n0.y * n1.z * f + d2.x * n0.y * n1.z * hx + n2.x * d0.y * n1.z * hy + n2.x * n0.y * d1.z * hz;
        o12 += n0.x * n1.y * n1.z * f + d0.x * n1.y * n1.z * hx + n0.x * d1.y * n1.z * hy + n0.x * n1.y * d1.z * hz;
        o13 += n1.x * n1.y * n1.z * f + d1.x * n1.y * n1.z * hx + n1.x * d1.y * n1.z * hy + n1.x * n1.y * d1.z * hz;
        o14 += n2.x * n1.y * n1.z * f + d2.x * n1.y * n1.z * hx + n2.x * d1.y * n1.z * hy + n2.x * n1.y * d1.z * hz;
        o15 += n0.x * n2.y * n1.z * f + d0.x * n2.y * n1.z * hx + n0.x * d2.y * n1.z * hy + n0.x * n2.y * d1.z * hz;
        o16 += n1.x * n2.y * n1.z * f + d1.x * n2.y * n1.z * hx + n1.x * d2.y * n1.z * hy + n1.x * n2.y * d1.z * hz;
        o17 += n2.x * n2.y * n1.z * f + d2.x * n2.y * n1.z * hx + n2.x * d2.y * n1.z * hy + n2.x * n2.y * d1.z * hz;
        o18 += n0.x * n0.y * n2.z * f + d0.x * n0.y * n2.z * hx + n0.x * d0.y * n2.z * hy + n0.x * n0.y * d2.z * hz;
        o19 += n1.x * n0.y * n2.z * f + d1.x * n0.y * n2.z * hx + n1.x * d0.y * n2.z * hy + n1.x * n0.y * d2.z * hz;
        o20 += n2.x * n0.y * n2.z * f + d2.x * n0.y * n2.z * hx + n2.x * d0.y * n2.z * hy + n2.x * n0.y * d2.z * hz;
        o21 += n0.x * n1.y * n2.z * f + d0.x * n1.y * n2.z * hx + n0.x * d1.y * n2.z * hy + n0.x * n1.y * d2.z * hz;
        o22 += n1.x * n1.y * n2.z * f + d1.x * n1.y * n2.z * hx + n1.x * d1.y * n2.z * hy + n1.x * n1.y * d2.z * hz;
        o23 += n2.x * n1.y * n2.z * f + d2.x * n1.y * n2.z * hx + n2.x * d1.y * n2.z * hy + n2.x * n1.y * d2.z * hz;
        o24 += n0.x * n2.y * n2.z * f + d0.x * n2.y * n2.z * hx + n0.x * d2.y * n2.z * hy + n0.x * n2.y * d2.z * hz;
        o25 += n1.x * n2.y * n2.z * f + d1.x * n2.y * n2.z * hx + n1.x * d2.y * n2.z * hy + n1.x * n2.y * d2.z * hz;
        o26 += n2.x * n2.y * n2.z * f + d2.x * n2.y * n2.z * hx + n2.x * d2.y * n2.z * hy + n2.x * n2.y * d2.z * hz;
      }
    }
    for (var turn = 0u; turn < blocks[b].turns; turn++) { let mine = on && springs[min(c, blocks[b].s1 - 1u)].turn == turn;
    if (mine) { let a = l + 0u; R[a] += o0.x; R[a + 1u] += o0.y; R[a + 2u] += o0.z; } workgroupBarrier();
    if (mine) { let a = l + 3u; R[a] += o1.x; R[a + 1u] += o1.y; R[a + 2u] += o1.z; } workgroupBarrier();
    if (mine) { let a = l + 6u; R[a] += o2.x; R[a + 1u] += o2.y; R[a + 2u] += o2.z; } workgroupBarrier();
    if (mine) { let a = l + 33u; R[a] += o3.x; R[a + 1u] += o3.y; R[a + 2u] += o3.z; } workgroupBarrier();
    if (mine) { let a = l + 36u; R[a] += o4.x; R[a + 1u] += o4.y; R[a + 2u] += o4.z; } workgroupBarrier();
    if (mine) { let a = l + 39u; R[a] += o5.x; R[a + 1u] += o5.y; R[a + 2u] += o5.z; } workgroupBarrier();
    if (mine) { let a = l + 66u; R[a] += o6.x; R[a + 1u] += o6.y; R[a + 2u] += o6.z; } workgroupBarrier();
    if (mine) { let a = l + 69u; R[a] += o7.x; R[a + 1u] += o7.y; R[a + 2u] += o7.z; } workgroupBarrier();
    if (mine) { let a = l + 72u; R[a] += o8.x; R[a + 1u] += o8.y; R[a + 2u] += o8.z; } workgroupBarrier();
    if (mine) { let a = l + 363u; R[a] += o9.x; R[a + 1u] += o9.y; R[a + 2u] += o9.z; } workgroupBarrier();
    if (mine) { let a = l + 366u; R[a] += o10.x; R[a + 1u] += o10.y; R[a + 2u] += o10.z; } workgroupBarrier();
    if (mine) { let a = l + 369u; R[a] += o11.x; R[a + 1u] += o11.y; R[a + 2u] += o11.z; } workgroupBarrier();
    if (mine) { let a = l + 396u; R[a] += o12.x; R[a + 1u] += o12.y; R[a + 2u] += o12.z; } workgroupBarrier();
    if (mine) { let a = l + 399u; R[a] += o13.x; R[a + 1u] += o13.y; R[a + 2u] += o13.z; } workgroupBarrier();
    if (mine) { let a = l + 402u; R[a] += o14.x; R[a + 1u] += o14.y; R[a + 2u] += o14.z; } workgroupBarrier();
    if (mine) { let a = l + 429u; R[a] += o15.x; R[a + 1u] += o15.y; R[a + 2u] += o15.z; } workgroupBarrier();
    if (mine) { let a = l + 432u; R[a] += o16.x; R[a + 1u] += o16.y; R[a + 2u] += o16.z; } workgroupBarrier();
    if (mine) { let a = l + 435u; R[a] += o17.x; R[a + 1u] += o17.y; R[a + 2u] += o17.z; } workgroupBarrier();
    if (mine) { let a = l + 726u; R[a] += o18.x; R[a + 1u] += o18.y; R[a + 2u] += o18.z; } workgroupBarrier();
    if (mine) { let a = l + 729u; R[a] += o19.x; R[a + 1u] += o19.y; R[a + 2u] += o19.z; } workgroupBarrier();
    if (mine) { let a = l + 732u; R[a] += o20.x; R[a + 1u] += o20.y; R[a + 2u] += o20.z; } workgroupBarrier();
    if (mine) { let a = l + 759u; R[a] += o21.x; R[a + 1u] += o21.y; R[a + 2u] += o21.z; } workgroupBarrier();
    if (mine) { let a = l + 762u; R[a] += o22.x; R[a + 1u] += o22.y; R[a + 2u] += o22.z; } workgroupBarrier();
    if (mine) { let a = l + 765u; R[a] += o23.x; R[a + 1u] += o23.y; R[a + 2u] += o23.z; } workgroupBarrier();
    if (mine) { let a = l + 792u; R[a] += o24.x; R[a + 1u] += o24.y; R[a + 2u] += o24.z; } workgroupBarrier();
    if (mine) { let a = l + 795u; R[a] += o25.x; R[a + 1u] += o25.y; R[a + 2u] += o25.z; } workgroupBarrier();
    if (mine) { let a = l + 798u; R[a] += o26.x; R[a + 1u] += o26.y; R[a + 2u] += o26.z; } workgroupBarrier();
    }
  }
  if (blocks[b].ghost >= 0) { let g0 = u32(blocks[b].ghost) * 1536u;
    for (var d = 0u; d < 3u; d++) { for (var s = 0u; s < 512u; s += WG) { let i = s + lid; var w = 0.; if (i < 512u) { w = ghost[g0 + d * 512u + i]; } let on = w != 0.; let x = i & 7u; let y = (i >> 3u) & 7u; let z = i >> 6u; let l = ((z * 11u + y) * 11u + x) * 3u; let st = array<u32, 3>(3u, 33u, 363u)[d]; var f = vec3f(0.);
      if (on) { var v: array<vec3f, 4>; for (var e = 0u; e < 4u; e++) { let X = x + select(0u, e, d == 0u); let Y = y + select(0u, e, d == 1u); let Z = z + select(0u, e, d == 2u); let a = (blocks[b].up[(X >> 3u) | ((Y >> 3u) << 1u) | ((Z >> 3u) << 2u)] * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; v[e] = vec3f(u[O + a], u[O + a + 1u], u[O + a + 2u]); } f = w * ((v[3] - v[0]) + 3. * (v[1] - v[2])); }
      if (on) { R[l] -= f.x; R[l + 1u] -= f.y; R[l + 2u] -= f.z; } workgroupBarrier();
      if (on) { let a = l + st; R[a] += 3. * f.x; R[a + 1u] += 3. * f.y; R[a + 2u] += 3. * f.z; } workgroupBarrier();
      if (on) { let a = l + 2u * st; R[a] -= 3. * f.x; R[a + 1u] -= 3. * f.y; R[a + 2u] -= 3. * f.z; } workgroupBarrier();
      if (on) { let a = l + 3u * st; R[a] += f.x; R[a + 1u] += f.y; R[a + 2u] += f.z; } workgroupBarrier(); } } }
  for (var i = lid; i < 3993u; i += WG) { T[OT + b * 3993u + i] = R[i]; }
}
//// init
struct Block { up: array<u32, 8>, down: array<u32, 8>, c0: u32, full: u32, c1: u32, s0: u32, s1: u32, ghost: i32, idle: u32, parent: u32, place: u32, turns: u32, pad: array<u32, 2>, kids: array<u32, 27>, more: array<u32, 9> }
@group(0) @binding(0) var<storage, read> blocks: array<Block>; @group(0) @binding(1) var<storage, read_write> T: array<f32>; @group(0) @binding(2) var<storage, read> dinv: array<f32>;
var<private> OT: u32;
fn gather(b: u32, x: u32, y: u32, z: u32) -> vec3f { var r = vec3f(0.); for (var q = 0u; q < 8u; q++) { if (((q & 1u) != 0u && x > 2u) || ((q & 2u) != 0u && y > 2u) || ((q & 4u) != 0u && z > 2u)) { continue; } let a = (blocks[b].down[q] * 1331u + ((z + (q >> 2u) * 8u) * 11u + y + ((q >> 1u) & 1u) * 8u) * 11u + x + (q & 1u) * 8u) * 3u + OT; r += vec3f(T[a], T[a + 1u], T[a + 2u]); } return r; }
fn scaled(n: u32, r: vec3f) -> vec3f { let a = n * 6u; let d = vec3f(dinv[a], dinv[a + 1u], dinv[a + 2u]); let e = vec3f(dinv[a + 3u], dinv[a + 4u], dinv[a + 5u]); return vec3f(d.x * r.x + e.z * r.y + e.y * r.z, e.z * r.x + d.y * r.y + e.x * r.z, e.y * r.x + e.x * r.y + d.z * r.z); }
fn live(n: u32) -> f32 { return select(0., 1., dinv[n * 6u] != 0.); }
@group(1) @binding(0) var<storage, read_write> b0: array<f32>; @group(1) @binding(1) var<storage, read_write> x0: array<f32>; @group(1) @binding(2) var<storage, read_write> d0: array<f32>; @group(1) @binding(3) var<storage, read_write> r0: array<f32>;
@group(1) @binding(8) var<uniform> C: vec4f;
@compute @workgroup_size(128) fn main(@builtin(workgroup_id) wid: vec3u, @builtin(local_invocation_index) lid: u32) { let b = wid.x; let O = wid.y * (arrayLength(&blocks) + 1u) * 1536u; OT = wid.y * (arrayLength(&blocks) + 1u) * 3993u; var part = 0.; for (var i = lid; i < 512u; i += 128u) { let n = b * 512u + i; let m = n * 3u + O; let x = i & 7u; let y = (i >> 3u) & 7u; let z = i >> 6u; let r = vec3f(b0[m], b0[m + 1u], b0[m + 2u]); let d = scaled(n, r) * C.x; { let _v = r; r0[m] = _v.x; r0[m + 1u] = _v.y; r0[m + 2u] = _v.z; } { let _v = d; d0[m] = _v.x; d0[m + 1u] = _v.y; d0[m + 2u] = _v.z; } { let _v = d; x0[m] = _v.x; x0[m + 1u] = _v.y; x0[m + 2u] = _v.z; } _ = T[0]; }  }
//// again
struct Block { up: array<u32, 8>, down: array<u32, 8>, c0: u32, full: u32, c1: u32, s0: u32, s1: u32, ghost: i32, idle: u32, parent: u32, place: u32, turns: u32, pad: array<u32, 2>, kids: array<u32, 27>, more: array<u32, 9> }
@group(0) @binding(0) var<storage, read> blocks: array<Block>; @group(0) @binding(1) var<storage, read_write> T: array<f32>; @group(0) @binding(2) var<storage, read> dinv: array<f32>;
var<private> OT: u32;
fn gather(b: u32, x: u32, y: u32, z: u32) -> vec3f { var r = vec3f(0.); for (var q = 0u; q < 8u; q++) { if (((q & 1u) != 0u && x > 2u) || ((q & 2u) != 0u && y > 2u) || ((q & 4u) != 0u && z > 2u)) { continue; } let a = (blocks[b].down[q] * 1331u + ((z + (q >> 2u) * 8u) * 11u + y + ((q >> 1u) & 1u) * 8u) * 11u + x + (q & 1u) * 8u) * 3u + OT; r += vec3f(T[a], T[a + 1u], T[a + 2u]); } return r; }
fn scaled(n: u32, r: vec3f) -> vec3f { let a = n * 6u; let d = vec3f(dinv[a], dinv[a + 1u], dinv[a + 2u]); let e = vec3f(dinv[a + 3u], dinv[a + 4u], dinv[a + 5u]); return vec3f(d.x * r.x + e.z * r.y + e.y * r.z, e.z * r.x + d.y * r.y + e.x * r.z, e.y * r.x + e.x * r.y + d.z * r.z); }
fn live(n: u32) -> f32 { return select(0., 1., dinv[n * 6u] != 0.); }
@group(1) @binding(0) var<storage, read_write> b0: array<f32>; @group(1) @binding(1) var<storage, read_write> x0: array<f32>; @group(1) @binding(2) var<storage, read_write> d0: array<f32>; @group(1) @binding(3) var<storage, read_write> r0: array<f32>;
@group(1) @binding(8) var<uniform> C: vec4f;
@compute @workgroup_size(128) fn main(@builtin(workgroup_id) wid: vec3u, @builtin(local_invocation_index) lid: u32) { let b = wid.x; let O = wid.y * (arrayLength(&blocks) + 1u) * 1536u; OT = wid.y * (arrayLength(&blocks) + 1u) * 3993u; var part = 0.; for (var i = lid; i < 512u; i += 128u) { let n = b * 512u + i; let m = n * 3u + O; let x = i & 7u; let y = (i >> 3u) & 7u; let z = i >> 6u; let r = (vec3f(b0[m], b0[m + 1u], b0[m + 2u]) - gather(b, x, y, z)) * live(n); let d = scaled(n, r) * C.x; { let _v = r; r0[m] = _v.x; r0[m + 1u] = _v.y; r0[m + 2u] = _v.z; } { let _v = d; d0[m] = _v.x; d0[m + 1u] = _v.y; d0[m + 2u] = _v.z; } { let _v = vec3f(x0[m], x0[m + 1u], x0[m + 2u]) + d; x0[m] = _v.x; x0[m + 1u] = _v.y; x0[m + 2u] = _v.z; } }  }
//// step
struct Block { up: array<u32, 8>, down: array<u32, 8>, c0: u32, full: u32, c1: u32, s0: u32, s1: u32, ghost: i32, idle: u32, parent: u32, place: u32, turns: u32, pad: array<u32, 2>, kids: array<u32, 27>, more: array<u32, 9> }
@group(0) @binding(0) var<storage, read> blocks: array<Block>; @group(0) @binding(1) var<storage, read_write> T: array<f32>; @group(0) @binding(2) var<storage, read> dinv: array<f32>;
var<private> OT: u32;
fn gather(b: u32, x: u32, y: u32, z: u32) -> vec3f { var r = vec3f(0.); for (var q = 0u; q < 8u; q++) { if (((q & 1u) != 0u && x > 2u) || ((q & 2u) != 0u && y > 2u) || ((q & 4u) != 0u && z > 2u)) { continue; } let a = (blocks[b].down[q] * 1331u + ((z + (q >> 2u) * 8u) * 11u + y + ((q >> 1u) & 1u) * 8u) * 11u + x + (q & 1u) * 8u) * 3u + OT; r += vec3f(T[a], T[a + 1u], T[a + 2u]); } return r; }
fn scaled(n: u32, r: vec3f) -> vec3f { let a = n * 6u; let d = vec3f(dinv[a], dinv[a + 1u], dinv[a + 2u]); let e = vec3f(dinv[a + 3u], dinv[a + 4u], dinv[a + 5u]); return vec3f(d.x * r.x + e.z * r.y + e.y * r.z, e.z * r.x + d.y * r.y + e.x * r.z, e.y * r.x + e.x * r.y + d.z * r.z); }
fn live(n: u32) -> f32 { return select(0., 1., dinv[n * 6u] != 0.); }
@group(1) @binding(0) var<storage, read_write> x0: array<f32>; @group(1) @binding(1) var<storage, read_write> d0: array<f32>; @group(1) @binding(2) var<storage, read_write> r0: array<f32>;
@group(1) @binding(8) var<uniform> C: vec4f;
@compute @workgroup_size(128) fn main(@builtin(workgroup_id) wid: vec3u, @builtin(local_invocation_index) lid: u32) { let b = wid.x; let O = wid.y * (arrayLength(&blocks) + 1u) * 1536u; OT = wid.y * (arrayLength(&blocks) + 1u) * 3993u; var part = 0.; for (var i = lid; i < 512u; i += 128u) { let n = b * 512u + i; let m = n * 3u + O; let x = i & 7u; let y = (i >> 3u) & 7u; let z = i >> 6u; let r = (vec3f(r0[m], r0[m + 1u], r0[m + 2u]) - gather(b, x, y, z)) * live(n); let d = C.y * vec3f(d0[m], d0[m + 1u], d0[m + 2u]) + C.z * scaled(n, r); { let _v = r; r0[m] = _v.x; r0[m + 1u] = _v.y; r0[m + 2u] = _v.z; } { let _v = d; d0[m] = _v.x; d0[m + 1u] = _v.y; d0[m + 2u] = _v.z; } { let _v = vec3f(x0[m], x0[m + 1u], x0[m + 2u]) + d; x0[m] = _v.x; x0[m + 1u] = _v.y; x0[m + 2u] = _v.z; } }  }
//// left
struct Block { up: array<u32, 8>, down: array<u32, 8>, c0: u32, full: u32, c1: u32, s0: u32, s1: u32, ghost: i32, idle: u32, parent: u32, place: u32, turns: u32, pad: array<u32, 2>, kids: array<u32, 27>, more: array<u32, 9> }
@group(0) @binding(0) var<storage, read> blocks: array<Block>; @group(0) @binding(1) var<storage, read_write> T: array<f32>; @group(0) @binding(2) var<storage, read> dinv: array<f32>;
var<private> OT: u32;
fn gather(b: u32, x: u32, y: u32, z: u32) -> vec3f { var r = vec3f(0.); for (var q = 0u; q < 8u; q++) { if (((q & 1u) != 0u && x > 2u) || ((q & 2u) != 0u && y > 2u) || ((q & 4u) != 0u && z > 2u)) { continue; } let a = (blocks[b].down[q] * 1331u + ((z + (q >> 2u) * 8u) * 11u + y + ((q >> 1u) & 1u) * 8u) * 11u + x + (q & 1u) * 8u) * 3u + OT; r += vec3f(T[a], T[a + 1u], T[a + 2u]); } return r; }
fn scaled(n: u32, r: vec3f) -> vec3f { let a = n * 6u; let d = vec3f(dinv[a], dinv[a + 1u], dinv[a + 2u]); let e = vec3f(dinv[a + 3u], dinv[a + 4u], dinv[a + 5u]); return vec3f(d.x * r.x + e.z * r.y + e.y * r.z, e.z * r.x + d.y * r.y + e.x * r.z, e.y * r.x + e.x * r.y + d.z * r.z); }
fn live(n: u32) -> f32 { return select(0., 1., dinv[n * 6u] != 0.); }
@group(1) @binding(0) var<storage, read_write> b0: array<f32>; @group(1) @binding(1) var<storage, read_write> r0: array<f32>;
@compute @workgroup_size(128) fn main(@builtin(workgroup_id) wid: vec3u, @builtin(local_invocation_index) lid: u32) { let b = wid.x; let O = wid.y * (arrayLength(&blocks) + 1u) * 1536u; OT = wid.y * (arrayLength(&blocks) + 1u) * 3993u; var part = 0.; for (var i = lid; i < 512u; i += 128u) { let n = b * 512u + i; let m = n * 3u + O; let x = i & 7u; let y = (i >> 3u) & 7u; let z = i >> 6u; let r = (vec3f(b0[m], b0[m + 1u], b0[m + 2u]) - gather(b, x, y, z)) * live(n); { let _v = r; r0[m] = _v.x; r0[m + 1u] = _v.y; r0[m + 2u] = _v.z; } }  }
//// restrict
struct Block { up: array<u32, 8>, down: array<u32, 8>, c0: u32, full: u32, c1: u32, s0: u32, s1: u32, ghost: i32, idle: u32, parent: u32, place: u32, turns: u32, pad: array<u32, 2>, kids: array<u32, 27>, more: array<u32, 9> }
@group(0) @binding(0) var<storage, read> blocks: array<Block>; @group(0) @binding(1) var<storage, read_write> T: array<f32>; @group(0) @binding(2) var<storage, read> dinv: array<f32>;
var<private> OT: u32;
fn gather(b: u32, x: u32, y: u32, z: u32) -> vec3f { var r = vec3f(0.); for (var q = 0u; q < 8u; q++) { if (((q & 1u) != 0u && x > 2u) || ((q & 2u) != 0u && y > 2u) || ((q & 4u) != 0u && z > 2u)) { continue; } let a = (blocks[b].down[q] * 1331u + ((z + (q >> 2u) * 8u) * 11u + y + ((q >> 1u) & 1u) * 8u) * 11u + x + (q & 1u) * 8u) * 3u + OT; r += vec3f(T[a], T[a + 1u], T[a + 2u]); } return r; }
fn scaled(n: u32, r: vec3f) -> vec3f { let a = n * 6u; let d = vec3f(dinv[a], dinv[a + 1u], dinv[a + 2u]); let e = vec3f(dinv[a + 3u], dinv[a + 4u], dinv[a + 5u]); return vec3f(d.x * r.x + e.z * r.y + e.y * r.z, e.z * r.x + d.y * r.y + e.x * r.z, e.y * r.x + e.x * r.y + d.z * r.z); }
fn live(n: u32) -> f32 { return select(0., 1., dinv[n * 6u] != 0.); }
@group(1) @binding(0) var<storage, read_write> b0: array<f32>; @group(1) @binding(1) var<storage, read_write> fine: array<f32>;
@group(1) @binding(8) var<storage, read> fb: array<Block>;
const w = array<f32, 4>(.25, .75, .75, .25);
@compute @workgroup_size(128) fn main(@builtin(workgroup_id) wid: vec3u, @builtin(local_invocation_index) lid: u32) { let b = wid.x; let O = wid.y * (arrayLength(&blocks) + 1u) * 1536u; OT = wid.y * (arrayLength(&blocks) + 1u) * 3993u; var part = 0.; for (var i = lid; i < 512u; i += 128u) { let n = b * 512u + i; let m = n * 3u + O; let x = i & 7u; let y = (i >> 3u) & 7u; let z = i >> 6u; let OF = wid.y * (arrayLength(&fb) + 1u) * 1536u; var r = vec3f(0.); if (live(n) != 0.) { for (var k = 0u; k < 4u; k++) { let Z = 2u * z + 6u + k; for (var j = 0u; j < 4u; j++) { let Y = 2u * y + 6u + j; for (var l = 0u; l < 4u; l++) { let X = 2u * x + 6u + l; let f = blocks[b].kids[((Z >> 3u) * 3u + (Y >> 3u)) * 3u + (X >> 3u)]; let a = (f * 512u + (((Z) & 7u) * 8u + ((Y) & 7u)) * 8u + ((X) & 7u)) * 3u; r += w[k] * w[j] * w[l] * vec3f(fine[OF + a], fine[OF + a + 1u], fine[OF + a + 2u]); } } } } { let _v = r; b0[m] = _v.x; b0[m + 1u] = _v.y; b0[m + 2u] = _v.z; } _ = T[0]; }  }
//// prolong
struct Block { up: array<u32, 8>, down: array<u32, 8>, c0: u32, full: u32, c1: u32, s0: u32, s1: u32, ghost: i32, idle: u32, parent: u32, place: u32, turns: u32, pad: array<u32, 2>, kids: array<u32, 27>, more: array<u32, 9> }
@group(0) @binding(0) var<storage, read> blocks: array<Block>; @group(0) @binding(1) var<storage, read_write> T: array<f32>; @group(0) @binding(2) var<storage, read> dinv: array<f32>;
var<private> OT: u32;
fn gather(b: u32, x: u32, y: u32, z: u32) -> vec3f { var r = vec3f(0.); for (var q = 0u; q < 8u; q++) { if (((q & 1u) != 0u && x > 2u) || ((q & 2u) != 0u && y > 2u) || ((q & 4u) != 0u && z > 2u)) { continue; } let a = (blocks[b].down[q] * 1331u + ((z + (q >> 2u) * 8u) * 11u + y + ((q >> 1u) & 1u) * 8u) * 11u + x + (q & 1u) * 8u) * 3u + OT; r += vec3f(T[a], T[a + 1u], T[a + 2u]); } return r; }
fn scaled(n: u32, r: vec3f) -> vec3f { let a = n * 6u; let d = vec3f(dinv[a], dinv[a + 1u], dinv[a + 2u]); let e = vec3f(dinv[a + 3u], dinv[a + 4u], dinv[a + 5u]); return vec3f(d.x * r.x + e.z * r.y + e.y * r.z, e.z * r.x + d.y * r.y + e.x * r.z, e.y * r.x + e.x * r.y + d.z * r.z); }
fn live(n: u32) -> f32 { return select(0., 1., dinv[n * 6u] != 0.); }
@group(1) @binding(0) var<storage, read_write> x0: array<f32>; @group(1) @binding(1) var<storage, read_write> coarse: array<f32>;
@group(1) @binding(8) var<storage, read> cb: array<Block>;
@compute @workgroup_size(128) fn main(@builtin(workgroup_id) wid: vec3u, @builtin(local_invocation_index) lid: u32) { let b = wid.x; let O = wid.y * (arrayLength(&blocks) + 1u) * 1536u; OT = wid.y * (arrayLength(&blocks) + 1u) * 3993u; var part = 0.; for (var i = lid; i < 512u; i += 128u) { let n = b * 512u + i; let m = n * 3u + O; let x = i & 7u; let y = (i >> 3u) & 7u; let z = i >> 6u; let OF = wid.y * (arrayLength(&cb) + 1u) * 1536u; if (live(n) != 0.) { let p = blocks[b].place; let c = blocks[b].parent; let X = (p & 1u) * 4u + (x >> 1u); let Y = ((p >> 1u) & 1u) * 4u + (y >> 1u); let Z = (p >> 2u) * 4u + (z >> 1u); let W = vec3f(select(.25, .75, (x & 1u) != 0u), select(.25, .75, (y & 1u) != 0u), select(.25, .75, (z & 1u) != 0u)); var r = vec3f(0.);
    for (var q = 0u; q < 8u; q++) { let A = X + (q & 1u); let D = Y + ((q >> 1u) & 1u); let E = Z + (q >> 2u); let f = cb[c].up[(A >> 3u) | ((D >> 3u) << 1u) | ((E >> 3u) << 2u)]; let a = (f * 512u + (((E) & 7u) * 8u + ((D) & 7u)) * 8u + ((A) & 7u)) * 3u; r += select(1. - W.x, W.x, (q & 1u) != 0u) * select(1. - W.y, W.y, (q & 2u) != 0u) * select(1. - W.z, W.z, (q & 4u) != 0u) * vec3f(coarse[OF + a], coarse[OF + a + 1u], coarse[OF + a + 2u]); } { let _v = vec3f(x0[m], x0[m + 1u], x0[m + 2u]) + r; x0[m] = _v.x; x0[m + 1u] = _v.y; x0[m + 2u] = _v.z; } } _ = T[0]; }  }
//// dotrz
struct Block { up: array<u32, 8>, down: array<u32, 8>, c0: u32, full: u32, c1: u32, s0: u32, s1: u32, ghost: i32, idle: u32, parent: u32, place: u32, turns: u32, pad: array<u32, 2>, kids: array<u32, 27>, more: array<u32, 9> }
@group(0) @binding(0) var<storage, read> blocks: array<Block>; @group(0) @binding(1) var<storage, read_write> T: array<f32>; @group(0) @binding(2) var<storage, read> dinv: array<f32>;
var<private> OT: u32;
fn gather(b: u32, x: u32, y: u32, z: u32) -> vec3f { var r = vec3f(0.); for (var q = 0u; q < 8u; q++) { if (((q & 1u) != 0u && x > 2u) || ((q & 2u) != 0u && y > 2u) || ((q & 4u) != 0u && z > 2u)) { continue; } let a = (blocks[b].down[q] * 1331u + ((z + (q >> 2u) * 8u) * 11u + y + ((q >> 1u) & 1u) * 8u) * 11u + x + (q & 1u) * 8u) * 3u + OT; r += vec3f(T[a], T[a + 1u], T[a + 2u]); } return r; }
fn scaled(n: u32, r: vec3f) -> vec3f { let a = n * 6u; let d = vec3f(dinv[a], dinv[a + 1u], dinv[a + 2u]); let e = vec3f(dinv[a + 3u], dinv[a + 4u], dinv[a + 5u]); return vec3f(d.x * r.x + e.z * r.y + e.y * r.z, e.z * r.x + d.y * r.y + e.x * r.z, e.y * r.x + e.x * r.y + d.z * r.z); }
fn live(n: u32) -> f32 { return select(0., 1., dinv[n * 6u] != 0.); }
@group(1) @binding(0) var<storage, read_write> r0: array<f32>; @group(1) @binding(1) var<storage, read_write> z0: array<f32>; @group(1) @binding(2) var<storage, read_write> P: array<f32>;
var<workgroup> sums: array<f32, 128>;
@compute @workgroup_size(128) fn main(@builtin(workgroup_id) wid: vec3u, @builtin(local_invocation_index) lid: u32) { let b = wid.x; let O = wid.y * (arrayLength(&blocks) + 1u) * 1536u; OT = wid.y * (arrayLength(&blocks) + 1u) * 3993u; var part = 0.; for (var i = lid; i < 512u; i += 128u) { let n = b * 512u + i; let m = n * 3u + O; let x = i & 7u; let y = (i >> 3u) & 7u; let z = i >> 6u; part += dot(vec3f(r0[m], r0[m + 1u], r0[m + 2u]), vec3f(z0[m], z0[m + 1u], z0[m + 2u])); _ = T[0]; _ = dinv[0]; } sums[lid] = part; workgroupBarrier(); for (var s = 64u; s > 0u; s /= 2u) { if (lid < s) { sums[lid] += sums[lid + s]; } workgroupBarrier(); } if (lid == 0u) { P[wid.y * arrayLength(&blocks) + b] = sums[0]; } }
//// dir
struct Block { up: array<u32, 8>, down: array<u32, 8>, c0: u32, full: u32, c1: u32, s0: u32, s1: u32, ghost: i32, idle: u32, parent: u32, place: u32, turns: u32, pad: array<u32, 2>, kids: array<u32, 27>, more: array<u32, 9> }
@group(0) @binding(0) var<storage, read> blocks: array<Block>; @group(0) @binding(1) var<storage, read_write> T: array<f32>; @group(0) @binding(2) var<storage, read> dinv: array<f32>;
var<private> OT: u32;
fn gather(b: u32, x: u32, y: u32, z: u32) -> vec3f { var r = vec3f(0.); for (var q = 0u; q < 8u; q++) { if (((q & 1u) != 0u && x > 2u) || ((q & 2u) != 0u && y > 2u) || ((q & 4u) != 0u && z > 2u)) { continue; } let a = (blocks[b].down[q] * 1331u + ((z + (q >> 2u) * 8u) * 11u + y + ((q >> 1u) & 1u) * 8u) * 11u + x + (q & 1u) * 8u) * 3u + OT; r += vec3f(T[a], T[a + 1u], T[a + 2u]); } return r; }
fn scaled(n: u32, r: vec3f) -> vec3f { let a = n * 6u; let d = vec3f(dinv[a], dinv[a + 1u], dinv[a + 2u]); let e = vec3f(dinv[a + 3u], dinv[a + 4u], dinv[a + 5u]); return vec3f(d.x * r.x + e.z * r.y + e.y * r.z, e.z * r.x + d.y * r.y + e.x * r.z, e.y * r.x + e.x * r.y + d.z * r.z); }
fn live(n: u32) -> f32 { return select(0., 1., dinv[n * 6u] != 0.); }
@group(1) @binding(0) var<storage, read_write> z0: array<f32>; @group(1) @binding(1) var<storage, read_write> p0: array<f32>;
@group(1) @binding(9) var<storage, read_write> Q: array<f32>;
@compute @workgroup_size(128) fn main(@builtin(workgroup_id) wid: vec3u, @builtin(local_invocation_index) lid: u32) { let b = wid.x; let O = wid.y * (arrayLength(&blocks) + 1u) * 1536u; OT = wid.y * (arrayLength(&blocks) + 1u) * 3993u; var part = 0.; for (var i = lid; i < 512u; i += 128u) { let n = b * 512u + i; let m = n * 3u + O; let x = i & 7u; let y = (i >> 3u) & 7u; let z = i >> 6u; { let _v = vec3f(z0[m], z0[m + 1u], z0[m + 2u]) + Q[wid.y * 4008u + 1u] * vec3f(p0[m], p0[m + 1u], p0[m + 2u]); p0[m] = _v.x; p0[m + 1u] = _v.y; p0[m + 2u] = _v.z; } _ = T[0]; _ = dinv[0]; }  }
//// dotpq
struct Block { up: array<u32, 8>, down: array<u32, 8>, c0: u32, full: u32, c1: u32, s0: u32, s1: u32, ghost: i32, idle: u32, parent: u32, place: u32, turns: u32, pad: array<u32, 2>, kids: array<u32, 27>, more: array<u32, 9> }
@group(0) @binding(0) var<storage, read> blocks: array<Block>; @group(0) @binding(1) var<storage, read_write> T: array<f32>; @group(0) @binding(2) var<storage, read> dinv: array<f32>;
var<private> OT: u32;
fn gather(b: u32, x: u32, y: u32, z: u32) -> vec3f { var r = vec3f(0.); for (var q = 0u; q < 8u; q++) { if (((q & 1u) != 0u && x > 2u) || ((q & 2u) != 0u && y > 2u) || ((q & 4u) != 0u && z > 2u)) { continue; } let a = (blocks[b].down[q] * 1331u + ((z + (q >> 2u) * 8u) * 11u + y + ((q >> 1u) & 1u) * 8u) * 11u + x + (q & 1u) * 8u) * 3u + OT; r += vec3f(T[a], T[a + 1u], T[a + 2u]); } return r; }
fn scaled(n: u32, r: vec3f) -> vec3f { let a = n * 6u; let d = vec3f(dinv[a], dinv[a + 1u], dinv[a + 2u]); let e = vec3f(dinv[a + 3u], dinv[a + 4u], dinv[a + 5u]); return vec3f(d.x * r.x + e.z * r.y + e.y * r.z, e.z * r.x + d.y * r.y + e.x * r.z, e.y * r.x + e.x * r.y + d.z * r.z); }
fn live(n: u32) -> f32 { return select(0., 1., dinv[n * 6u] != 0.); }
@group(1) @binding(0) var<storage, read_write> p0: array<f32>; @group(1) @binding(1) var<storage, read_write> q0: array<f32>; @group(1) @binding(2) var<storage, read_write> P: array<f32>;
var<workgroup> sums: array<f32, 128>;
@compute @workgroup_size(128) fn main(@builtin(workgroup_id) wid: vec3u, @builtin(local_invocation_index) lid: u32) { let b = wid.x; let O = wid.y * (arrayLength(&blocks) + 1u) * 1536u; OT = wid.y * (arrayLength(&blocks) + 1u) * 3993u; var part = 0.; for (var i = lid; i < 512u; i += 128u) { let n = b * 512u + i; let m = n * 3u + O; let x = i & 7u; let y = (i >> 3u) & 7u; let z = i >> 6u; let q = gather(b, x, y, z) * live(n); { let _v = q; q0[m] = _v.x; q0[m + 1u] = _v.y; q0[m + 2u] = _v.z; } part += dot(q, vec3f(p0[m], p0[m + 1u], p0[m + 2u])); } sums[lid] = part; workgroupBarrier(); for (var s = 64u; s > 0u; s /= 2u) { if (lid < s) { sums[lid] += sums[lid + s]; } workgroupBarrier(); } if (lid == 0u) { P[wid.y * arrayLength(&blocks) + b] = sums[0]; } }
//// move
struct Block { up: array<u32, 8>, down: array<u32, 8>, c0: u32, full: u32, c1: u32, s0: u32, s1: u32, ghost: i32, idle: u32, parent: u32, place: u32, turns: u32, pad: array<u32, 2>, kids: array<u32, 27>, more: array<u32, 9> }
@group(0) @binding(0) var<storage, read> blocks: array<Block>; @group(0) @binding(1) var<storage, read_write> T: array<f32>; @group(0) @binding(2) var<storage, read> dinv: array<f32>;
var<private> OT: u32;
fn gather(b: u32, x: u32, y: u32, z: u32) -> vec3f { var r = vec3f(0.); for (var q = 0u; q < 8u; q++) { if (((q & 1u) != 0u && x > 2u) || ((q & 2u) != 0u && y > 2u) || ((q & 4u) != 0u && z > 2u)) { continue; } let a = (blocks[b].down[q] * 1331u + ((z + (q >> 2u) * 8u) * 11u + y + ((q >> 1u) & 1u) * 8u) * 11u + x + (q & 1u) * 8u) * 3u + OT; r += vec3f(T[a], T[a + 1u], T[a + 2u]); } return r; }
fn scaled(n: u32, r: vec3f) -> vec3f { let a = n * 6u; let d = vec3f(dinv[a], dinv[a + 1u], dinv[a + 2u]); let e = vec3f(dinv[a + 3u], dinv[a + 4u], dinv[a + 5u]); return vec3f(d.x * r.x + e.z * r.y + e.y * r.z, e.z * r.x + d.y * r.y + e.x * r.z, e.y * r.x + e.x * r.y + d.z * r.z); }
fn live(n: u32) -> f32 { return select(0., 1., dinv[n * 6u] != 0.); }
@group(1) @binding(0) var<storage, read_write> p0: array<f32>; @group(1) @binding(1) var<storage, read_write> q0: array<f32>; @group(1) @binding(2) var<storage, read_write> x0: array<f32>; @group(1) @binding(3) var<storage, read_write> r0: array<f32>;
@group(1) @binding(9) var<storage, read_write> Q: array<f32>;
@compute @workgroup_size(128) fn main(@builtin(workgroup_id) wid: vec3u, @builtin(local_invocation_index) lid: u32) { let b = wid.x; let O = wid.y * (arrayLength(&blocks) + 1u) * 1536u; OT = wid.y * (arrayLength(&blocks) + 1u) * 3993u; var part = 0.; for (var i = lid; i < 512u; i += 128u) { let n = b * 512u + i; let m = n * 3u + O; let x = i & 7u; let y = (i >> 3u) & 7u; let z = i >> 6u; { let _v = vec3f(x0[m], x0[m + 1u], x0[m + 2u]) + Q[wid.y * 4008u + 2u] * vec3f(p0[m], p0[m + 1u], p0[m + 2u]); x0[m] = _v.x; x0[m + 1u] = _v.y; x0[m + 2u] = _v.z; } { let _v = vec3f(r0[m], r0[m + 1u], r0[m + 2u]) - Q[wid.y * 4008u + 2u] * vec3f(q0[m], q0[m + 1u], q0[m + 2u]); r0[m] = _v.x; r0[m + 1u] = _v.y; r0[m + 2u] = _v.z; } _ = T[0]; _ = dinv[0]; }  }
//// fresh
struct Block { up: array<u32, 8>, down: array<u32, 8>, c0: u32, full: u32, c1: u32, s0: u32, s1: u32, ghost: i32, idle: u32, parent: u32, place: u32, turns: u32, pad: array<u32, 2>, kids: array<u32, 27>, more: array<u32, 9> }
@group(0) @binding(0) var<storage, read> blocks: array<Block>; @group(0) @binding(1) var<storage, read_write> T: array<f32>; @group(0) @binding(2) var<storage, read> dinv: array<f32>;
var<private> OT: u32;
fn gather(b: u32, x: u32, y: u32, z: u32) -> vec3f { var r = vec3f(0.); for (var q = 0u; q < 8u; q++) { if (((q & 1u) != 0u && x > 2u) || ((q & 2u) != 0u && y > 2u) || ((q & 4u) != 0u && z > 2u)) { continue; } let a = (blocks[b].down[q] * 1331u + ((z + (q >> 2u) * 8u) * 11u + y + ((q >> 1u) & 1u) * 8u) * 11u + x + (q & 1u) * 8u) * 3u + OT; r += vec3f(T[a], T[a + 1u], T[a + 2u]); } return r; }
fn scaled(n: u32, r: vec3f) -> vec3f { let a = n * 6u; let d = vec3f(dinv[a], dinv[a + 1u], dinv[a + 2u]); let e = vec3f(dinv[a + 3u], dinv[a + 4u], dinv[a + 5u]); return vec3f(d.x * r.x + e.z * r.y + e.y * r.z, e.z * r.x + d.y * r.y + e.x * r.z, e.y * r.x + e.x * r.y + d.z * r.z); }
fn live(n: u32) -> f32 { return select(0., 1., dinv[n * 6u] != 0.); }
@group(1) @binding(0) var<storage, read_write> base: array<f32>; @group(1) @binding(1) var<storage, read_write> r0: array<f32>; @group(1) @binding(2) var<storage, read_write> s0: array<f32>; @group(1) @binding(3) var<storage, read_write> hold: array<f32>;
@compute @workgroup_size(128) fn main(@builtin(workgroup_id) wid: vec3u, @builtin(local_invocation_index) lid: u32) { let b = wid.x; let O = wid.y * (arrayLength(&blocks) + 1u) * 1536u; OT = wid.y * (arrayLength(&blocks) + 1u) * 3993u; var part = 0.; for (var i = lid; i < 512u; i += 128u) { let n = b * 512u + i; let m = n * 3u + O; let x = i & 7u; let y = (i >> 3u) & 7u; let z = i >> 6u; let r = (vec3f(base[m], base[m + 1u], base[m + 2u]) - gather(b, x, y, z)) * live(n); { let _v = r; base[m] = _v.x; base[m + 1u] = _v.y; base[m + 2u] = _v.z; } { let _v = r; r0[m] = _v.x; r0[m + 1u] = _v.y; r0[m + 2u] = _v.z; } { let _v = vec3f(s0[m], s0[m + 1u], s0[m + 2u]); hold[m] = _v.x; hold[m + 1u] = _v.y; hold[m + 2u] = _v.z; } { let _v = vec3f(0.); s0[m] = _v.x; s0[m + 1u] = _v.y; s0[m + 2u] = _v.z; } }  }
//// reduce
@group(0) @binding(0) var<storage, read> P: array<f32>; @group(0) @binding(1) var<storage, read_write> Q: array<f32>; @group(0) @binding(2) var<uniform> C: vec4u; var<workgroup> s: array<f32, 256>;
@compute @workgroup_size(256) fn main(@builtin(workgroup_id) wid: vec3u, @builtin(local_invocation_index) lid: u32) { let o = wid.y * 4008u; var t = 0.; for (var i = lid; i < C.x; i += 256u) { t += P[wid.y * C.x + i]; } s[lid] = t; workgroupBarrier(); for (var k = 128u; k > 0u; k /= 2u) { if (lid < k) { s[lid] += s[lid + k]; } workgroupBarrier(); }
  if (lid == 0u) { let v = s[0]; if (C.y == 0u) { Q[o + 1u] = select(v / Q[o + 0u], 0., Q[o + 3u] == 0. || Q[o + 0u] == 0.); Q[o + 0u] = v; } else { Q[o + 2u] = select(0., Q[o + 0u] / v, v > 0.); let i = u32(Q[o + 3u]); Q[o + 8u + 2u * i] = Q[o + 0u]; Q[o + 9u + 2u * i] = Q[o + 2u] * Q[o + 0u]; Q[o + 3u] += 1.; } } }
//// coarse
@group(0) @binding(0) var<storage, read> inv: array<f32>; @group(0) @binding(1) var<storage, read> dof: array<u32>; @group(0) @binding(2) var<storage, read> b0: array<f32>; @group(0) @binding(3) var<storage, read_write> x0: array<f32>; @group(0) @binding(4) var<uniform> C: vec4u;
@compute @workgroup_size(64, 1) fn main(@builtin(global_invocation_id) g: vec3u) { let O = g.y * C.y; let i = g.x; if (i >= C.x) { return; } var t = 0.; for (var j = 0u; j < C.x; j++) { t += inv[i * C.x + j] * b0[O + dof[j]]; } x0[O + dof[i]] = t; }
