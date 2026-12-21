// Draws a field directly on the GPU, without a mesh. Plain WebGPU: works with the device of three.js, in any page, and in Node with a WebGPU package.
//
//   domain   A grid of up to 128^3 blocks. Interval arithmetic in a compute shader marks the blocks that can hold surface; rays skip all others.
//            It runs again when a parameter changes, which takes less than a millisecond on a desktop GPU. Moving a section plane needs no rebuild at all.
//   sources  Distances to imported meshes and beams come from a lattice of samples, refined with bricks of 5^3 samples where the field is not linear.
//            Bricks are made on first use, only near the surface being drawn, and stay valid when parameters change.
//   exact    Once the picture stands still, hits and normals are recomputed from the triangles themselves, and 16 frames are averaged.
const STACK = 48   // depth of the search in a tree of boxes

const COMMON = (np, nl) => /* wgsl */`
struct Leaf { org: vec3f, size: f32, dims: vec3u, dense: u32, state: u32, src: u32, bricks: u32, kind: u32 }
struct Uni { inv: mat4x4f, vp: mat4x4f, grid: vec4f, dims: vec4u, plane: vec4f, view: vec4f, foot: vec4f, right: vec4f, up: vec4f, back: vec4f, base: vec4f, ground: vec4f, more: vec4u, room: vec4u, params: array<vec4f, ${np}>, leaf: array<Leaf, ${nl}> }
@group(0) @binding(0) var<uniform> U: Uni;
@group(0) @binding(1) var<storage, read> SRC: array<u32>;
@group(0) @binding(7) var<uniform> J: vec4u;      // what this dispatch has to do
fn PARAM(i: u32) -> f32 { return U.params[i >> 2u][i & 3u]; }
fn v3(i: u32) -> vec3f { return vec3f(bitcast<f32>(SRC[i]), bitcast<f32>(SRC[i + 1u]), bitcast<f32>(SRC[i + 2u])); }
fn f1(i: u32) -> f32 { return bitcast<f32>(SRC[i]); }

// --- exact distance to a mesh: the search of MeshPart in native/fk/leaves.h
struct Tri { d: f32, reg: u32, v: vec3f }
fn triangle(t: u32, p: vec3f) -> Tri {
  let e0 = v3(t + 3u); let e1 = v3(t + 6u); let q0 = p - v3(t); let q1 = q0 - e0; let q2 = q1 - e1;
  if (dot(v3(t + 12u), q0) <= 0.0 && dot(v3(t + 15u), q1) <= 0.0 && dot(v3(t + 18u), q2) <= 0.0) { let n = v3(t + 9u); let h = dot(n, q0); return Tri(h * h, 0u, n * h); }
  let e2 = -(e0 + e1); let s = vec3f(dot(e0, q0), dot(e1, q1), dot(e2, q2)) * v3(t + 21u); var r = Tri(1e30, 0u, vec3f(0));
  let u0 = select(select(q0 - e0 * s.x, q1, s.x >= 1.0), q0, s.x <= 0.0); r = Tri(dot(u0, u0), select(select(1u, 5u, s.x >= 1.0), 4u, s.x <= 0.0), u0);
  let u1 = select(select(q1 - e1 * s.y, q2, s.y >= 1.0), q1, s.y <= 0.0); let d1 = dot(u1, u1); if (d1 < r.d) { r = Tri(d1, select(select(2u, 6u, s.y >= 1.0), 5u, s.y <= 0.0), u1); }
  let u2 = select(select(q2 - e2 * s.z, q0, s.z >= 1.0), q2, s.z <= 0.0); let d2 = dot(u2, u2); if (d2 < r.d) { r = Tri(d2, select(select(3u, 4u, s.z >= 1.0), 6u, s.z <= 0.0), u2); }
  return r;
}
fn inner(t: u32, vn: u32, r: Tri) -> bool { var n = t + 9u; if (r.reg > 3u) { n = vn + 3u * SRC[t + 29u + r.reg]; } else if (r.reg > 0u) { n = t + 21u + 3u * r.reg; } return dot(r.v, v3(n)) < 0.0; }
fn gap(n: u32, p: vec3f) -> f32 { let e = max(max(v3(n) - p, p - v3(n + 4u)), vec3f(0)); return dot(e, e); }
var<private> near_t: u32; var<private> near_r: Tri; var<private> hit_t: u32; var<private> hit_r: Tri;   // the nearest triangle of a part and of the whole mesh
fn mesh_part(o: u32, p: vec3f, lim: f32, closed: bool) -> f32 {
  let nodes = o + SRC[o + 2u]; let tris = o + SRC[o + 3u]; let vn = o + SRC[o + 4u]; var best = lim; var inside = false; var found = false; if (SRC[o + 1u] == 0u || gap(nodes, p) > best) { return 1e30; }
  var st: array<u32, ${STACK}>; var sd: array<f32, ${STACK}>; var sp = 0u; var n = nodes;
  loop {
    let c = SRC[n + 7u]; var next = 0u; let l = SRC[n + 3u];
    if (c > 0u) {
      for (var i = l; i < l + c; i++) { let t = tris + 39u * i; let r = triangle(t, p); if (r.d < best * 0.999999) { best = r.d; found = true; near_t = t; near_r = r; inside = closed && inner(t, vn, r); } else if (closed && !inside && r.d <= best * 1.000001 && inner(t, vn, r)) { inside = true; found = true; } }
    } else {
      let a = nodes + 8u * l; let b = a + 8u; let da = gap(a, p); let db = gap(b, p); let near = select(b, a, da < db); let dn = min(da, db); let df = max(da, db);
      if (df <= best && sp < ${STACK}u) { st[sp] = select(a, b, da < db); sd[sp] = df; sp++; } if (dn <= best) { next = near; }
    }
    loop { if (next != 0u || sp == 0u) { break; } sp--; if (sd[sp] <= best) { next = st[sp]; } }
    if (next == 0u) { break; } n = next;
  }
  if (!found) { return 1e30; } let d = sqrt(best); return select(d, -d, inside);
}
fn mesh_all(o: u32, p: vec3f, lim: f32, closed: bool) -> f32 { var r = 1e30; for (var k = 0u; k < SRC[o]; k++) { let d = mesh_part(o + SRC[o + 1u + k], p, min(lim, select(1e30, r * r, r > 0.0 && r < 1e15)), closed); if (d < r) { r = d; hit_t = near_t; hit_r = near_r; } } return r; }
fn mesh(o: u32, p: vec3f, lim: f32, closed: bool) -> f32 { var r = 1e30; var m = lim; for (var k = 0; k < 2 && r > 1e29; k++) { r = mesh_all(o, p, m, closed); m = 1e30; } return r; }   // written as loops so that the search is compiled once per call

// --- exact distance to a beam lattice
fn beam(k: u32, p: vec3f) -> f32 {
  let v = p - v3(k); let e = v3(k + 3u); let l = f1(k + 6u); let r1 = f1(k + 7u); let r2 = f1(k + 8u); let s = f1(k + 9u); let c = f1(k + 10u); let caps = SRC[k + 11u]; let y = dot(v, e); let x = sqrt(max(0.0, dot(v, v) - y * y)); let u = y - x * s / c;
  if (l <= abs(r1 - r2)) { return select(length(v - e * l) - r2, length(v) - r1, r1 > r2); } var d = x * c + y * s - r1; if (u <= 0.0) { d = length(vec2f(x, y)) - r1; } else if (u >= l) { d = length(vec2f(x, y - l)) - r2; }
  if ((caps & 255u) == 3u) { d = max(d, -y); } if ((caps >> 8u) == 3u) { d = max(d, y - l); } return d;
}
fn beams_all(o: u32, p: vec3f, lim: f32) -> f32 {
  let nodes = o + 2u; let list = o + SRC[o + 1u]; var best = lim; var st: array<u32, ${STACK}>; var sd: array<f32, ${STACK}>; var sp = 0u; var n = nodes; var found = false;
  loop {
    let c = SRC[n + 7u]; let l = SRC[n + 3u]; var next = 0u; let b2 = select(0.0, best * best, best > 0.0);
    if (c > 0u) { for (var i = l; i < l + c; i++) { let d = beam(list + 12u * i, p); if (d < best) { best = d; found = true; } } }
    else { let a = nodes + 8u * l; let b = a + 8u; let da = gap(a, p); let db = gap(b, p); if (max(da, db) <= b2 && sp < ${STACK}u) { st[sp] = select(a, b, da < db); sd[sp] = max(da, db); sp++; } if (min(da, db) <= b2) { next = select(b, a, da < db); } }
    loop { if (next != 0u || sp == 0u) { break; } sp--; if (sd[sp] <= select(0.0, best * best, best > 0.0)) { next = st[sp]; } }
    if (next == 0u) { break; } n = next;
  }
  return select(1e30, best, found);
}
fn beams(o: u32, p: vec3f, lim: f32) -> f32 { var r = 1e30; var m = lim; for (var k = 0; k < 2 && r > 1e29; k++) { r = beams_all(o, p, m); m = 1e15; } return r; }

// --- image stacks
fn wrap(s: f32, m: u32) -> f32 { if (m == 0u) { return fract(s); } if (m == 1u) { return 1.0 - abs(s - 2.0 * floor(s * 0.5) - 1.0); } return clamp(s, 0.0, 1.0); }
fn index(i: i32, n: i32, m: u32) -> u32 { if (i >= 0 && i < n) { return u32(i); } if (m == 0u) { return u32((i % n + n) % n); } return select(u32(n - 1), 0u, i < 0); }
fn channel(c: u32, ch: u32) -> u32 { let k = select(c - 3u, c, c < 3u); if (ch < 3u) { if (c == 6u) { return select(99u, 1u, ch == 2u); } return 0u; } return select(k, 99u, k >= ch); }
// All channels of an image stack at a place in texture coordinates, as fractions of their range.
fn texels(o: u32, ch: u32, p: vec3f) -> vec4f {
  let n = vec3i(i32(SRC[o]), i32(SRC[o + 1u]), i32(SRC[o + 2u])); let m = vec3u(SRC[o + 4u], SRC[o + 5u], SRC[o + 6u]);
  var u = vec3f(wrap(p.x, m.x), wrap(p.y, m.y), wrap(p.z, m.z)) * vec3f(n) - 0.5; let near = SRC[o + 7u] == 1u; if (near) { u = ceil(u - 0.5); } let a = floor(u); let f = u - a; let b = vec3i(a); let base = o + SRC[o + 13u]; var r = vec4f(0);
  for (var q = 0; q < select(8, 1, near); q++) {
    let e = vec3i(q & 1, (q >> 1u) & 1, q >> 2u); let w = select(1.0 - f, f, e == vec3i(1)); let t = (index(b.z + e.z, n.z, m.z) * u32(n.y) + index(b.y + e.y, n.y, m.y)) * u32(n.x) + index(b.x + e.x, n.x, m.x); let j = t * ch; var v = vec4f(0);
    if (ch == 4u) { v = vec4f(unpack2x16unorm(SRC[base + (j >> 1u)]), unpack2x16unorm(SRC[base + (j >> 1u) + 1u])); } else { for (var k = 0u; k < ch; k++) { let g = unpack2x16unorm(SRC[base + ((j + k) >> 1u)]); v[k] = select(g.x, g.y, ((j + k) & 1u) == 1u); } }
    r += w.x * w.y * w.z * v;
  }
  return r;
}

// --- sources from the sample lattice and its bricks
fn cached(i: u32, q: vec3f) -> f32 {
  let L = U.leaf[i]; let g0 = (q - L.org) / L.size; let g = clamp(g0, vec3f(0), vec3f(L.dims)); let b = min(vec3u(g), L.dims - 1u); let f = g - vec3f(b); let s = STATE_(L.state + (b.z * L.dims.y + b.y) * L.dims.x + b.x); var base: u32; var st: vec3u; var w = f;
  if (s > 2u) { let h = f * 4.0; let c = min(vec3u(h), vec3u(3)); w = h - vec3f(c); base = U.more.w + (s - 3u) * 125u + (c.z * 5u + c.y) * 5u + c.x; st = vec3u(1, 5, 25); }
  else { st = vec3u(1, L.dims.x + 1u, (L.dims.x + 1u) * (L.dims.y + 1u)); base = L.dense + dot(b, st); }
  let x = mix(vec4f(CACHE[base], CACHE[base + st.y], CACHE[base + st.z], CACHE[base + st.y + st.z]), vec4f(CACHE[base + 1u], CACHE[base + 1u + st.y], CACHE[base + 1u + st.z], CACHE[base + 1u + st.y + st.z]), w.x); let y = mix(x.xz, x.yw, w.y); let d = mix(y.x, y.y, w.z);
  let e = length(g0 - g) * L.size; return select(d, sqrt(d * d + e * e), e > 0.0);
}
`
const LEAFS = leaves => leaves.map((l, i) => !l.used || l.kind === 4 ? '' : `fn CACHED${i}(p: vec3f, c: u32) -> f32 { return cached(${i}u, p); }\nfn EXACT${i}(p: vec3f, c: u32) -> f32 { return exact(${i}u, p, abs(cached(${i}u, p)) + U.leaf[${i}].size * ${l.kind === 3 ? '.9' : '.3'}); }\n`).join('')
// Distance and shading normal of a source. The normal is that of the smooth surface which the triangles stand for, unless the nearest point is on a sharp edge.
const EVEN = (leaves, reads) => `var<private> even: bool; var<private> even_at: array<vec3f, ${Math.max(1, reads)}>; var<private> even_n: array<vec4f, ${Math.max(1, reads)}>;
fn unoct(u: u32) -> vec3f { let e = unpack2x16snorm(u); var n = vec3f(e, 1.0 - abs(e.x) - abs(e.y)); if (n.z < 0.0) { n = vec3f((1.0 - abs(n.yx)) * select(vec2f(-1), vec2f(1), n.xy >= vec2f(0)), n.z); } return normalize(n); }
fn mesh_normal(o: u32, p: vec3f, lim: f32, closed: bool, size: f32) -> vec4f {
  let d = mesh(o, p, lim, closed); let t = hit_t; let v = hit_r.v; let e0 = v3(t + 3u); let e1 = v3(t + 6u); let q = p - v - v3(t); let n = cross(e0, e1); let nn = max(dot(n, n), 1e-30); let wc = clamp(dot(cross(e0, q), n) / nn, 0.0, 1.0); let wa = clamp(dot(cross(e1, q - e0), n) / nn, 0.0, 1.0);
  var u = normalize(unoct(SRC[t + 36u]) * wa + unoct(SRC[t + 37u]) * max(0.0, 1.0 - wa - wc) + unoct(SRC[t + 38u]) * wc); let l = length(v); if (l > 1e-3 * size) { let g = v / select(l, -l, d < 0.0); if (!closed && dot(u, g) < 0.0) { u = -u; } if (hit_r.reg > 0u && dot(u, g) < 0.9) { u = g; } } return vec4f(u, d);
}
fn beams_normal(o: u32, p: vec3f, lim: f32, size: f32) -> vec4f { let h = 0.02 * size; var g = vec3f(0); for (var i = 0u; i < 4u; i++) { let k = corner(i); g += k * beams(o, p + k * h, lim); } return vec4f(g / max(length(g), 1e-20), beams(o, p, lim)); }
` + leaves.map((l, i) => !l.used || l.kind === 4 ? '' : `fn EVEN${i}(p: vec3f, c: u32, k: u32) -> f32 { if (even) { let L = U.leaf[${i}]; let m = abs(cached(${i}u, p)) + L.size * ${l.kind === 3 ? '.9' : '.3'}; let v = ${l.kind === 3 ? 'beams_normal(L.src, p, m, L.size)' : `mesh_normal(L.src, p, m * m, ${l.kind === 1}, L.size)`}; even_at[k] = p; even_n[k] = v; return v.w; } return even_n[k].w + dot(even_n[k].xyz, p - even_at[k]); }\n`).join('')
const EXACT = leaves => `fn exact(i: u32, p: vec3f, near: f32) -> f32 { let o = U.leaf[i].src; ${leaves.map((l, i) => !l.used || l.kind === 4 ? '' : `if (i == ${i}u) { return ${l.kind === 3 ? 'beams(o, p, near)' : `mesh(o, p, near * near, ${l.kind === 1})`}; } `).join('')}return 1e30; }\n`

// --- marking blocks and filling the caches
const BUILD = (leaves, reads) => /* wgsl */`
@group(0) @binding(2) var<storage, read_write> OCC: array<atomic<u32>>;
@group(0) @binding(3) var<storage, read_write> STATE: array<atomic<u32>>;
@group(0) @binding(4) var<storage, read_write> CACHE: array<f32>;
@group(0) @binding(5) var<storage, read_write> Q: array<atomic<u32>>;      // counters, then lists: see offsets in U.more
@group(1) @binding(0) var<storage, read_write> ARGS: array<u32>;
fn STATE_(i: u32) -> u32 { return atomicLoad(&STATE[i]); }
const BIG = 1e18; const FULL = vec2f(-BIG, BIG);
fn iv(a: vec2f) -> vec2f { return clamp(a, vec2f(-BIG), vec2f(BIG)); }
fn iAny(a: vec2f) -> vec2f { return FULL; }
fn iScale(a: vec2f, k: f32) -> vec2f { let r = a * k; return iv(select(r, r.yx, k < 0.0)); }
fn iMul(a: vec2f, b: vec2f) -> vec2f { let p = iv(a) .xxyy * iv(b).xyxy; return iv(vec2f(min(min(p.x, p.y), min(p.z, p.w)), max(max(p.x, p.y), max(p.z, p.w)))); }
fn iAbs(a: vec2f) -> vec2f { return vec2f(max(0.0, max(a.x, -a.y)), max(-a.x, a.y)); }
fn iSqr(a: vec2f) -> vec2f { let m = iAbs(iv(a)); return iv(m * m); }
fn iDiv(a: vec2f, b: vec2f) -> vec2f { if (b.x <= 0.0 && b.y >= 0.0) { return FULL; } let p = iv(a).xxyy / b.xyxy; return iv(vec2f(min(min(p.x, p.y), min(p.z, p.w)), max(max(p.x, p.y), max(p.z, p.w)))); }
fn iSqrt(a: vec2f) -> vec2f { return sqrt(max(a, vec2f(0))); }
fn iSin(a: vec2f) -> vec2f { if (!(a.y - a.x < 6.2831853)) { return vec2f(-1, 1); } let s = sin(a.x); let e = sin(a.y); let t = floor((a.xyxy + vec4f(-1.5707963, -1.5707963, 1.5707963, 1.5707963)) / 6.2831853 + vec4f(-1e-5, 1e-5, -1e-5, 1e-5)); return vec2f(select(min(s, e) - 2e-5, -1.0, t.w > t.z), select(max(s, e) + 2e-5, 1.0, t.y > t.x)); }
fn iCos(a: vec2f) -> vec2f { return iSin(a + 1.5707963); }
fn iAsin(a: vec2f) -> vec2f { return asin(clamp(a, vec2f(-1), vec2f(1))) + vec2f(-1e-4, 1e-4); }
fn iAcos(a: vec2f) -> vec2f { return acos(clamp(a.yx, vec2f(-1), vec2f(1))) + vec2f(-1e-4, 1e-4); }
fn iAtan2(y: vec2f, x: vec2f) -> vec2f { if (x.x <= 0.0 && y.x <= 0.0 && y.y >= 0.0) { return vec2f(-3.1415928, 3.1415928); } let c = atan2(y.xxyy, x.xyxy); return vec2f(min(min(c.x, c.y), min(c.z, c.w)) - 1e-5, max(max(c.x, c.y), max(c.z, c.w)) + 1e-5); }
fn iMod(a: vec2f, b: vec2f) -> vec2f { if (b.x == b.y && b.x > 0.0) { let k = floor(a / b.x); return select(vec2f(0, b.x), max(a - k * b.x, vec2f(0)), k.x == k.y); } return vec2f(min(0.0, b.x), max(0.0, b.y)); }
fn iFmod(a: vec2f, b: vec2f) -> vec2f { let m = max(abs(b.x), abs(b.y)); return vec2f(select(max(-m, a.x), 0.0, a.x >= 0.0), select(min(m, a.y), 0.0, a.y <= 0.0)); }
fn iFract(a: vec2f) -> vec2f { let k = floor(a); return select(vec2f(0, 1), a - k, k.x == k.y); }
fn iPow(a: vec2f, b: vec2f) -> vec2f { if (a.x <= 0.0) { return FULL; } let p = pow(a.xxyy, b.xyxy); return iv(vec2f(min(min(p.x, p.y), min(p.z, p.w)), max(max(p.x, p.y), max(p.z, p.w)))); }
fn iExp(a: vec2f) -> vec2f { return exp(clamp(a, vec2f(-80), vec2f(41))); }
fn iLog(a: vec2f) -> vec2f { return select(FULL, log(max(a, vec2f(1e-30))), a.x > 0.0); }
fn iLog2(a: vec2f) -> vec2f { return iScale(iLog(a), 1.442695); }
fn iLog10(a: vec2f) -> vec2f { return iScale(iLog(a), 0.4342944819); }
fn iSinh(a: vec2f) -> vec2f { return sinh(clamp(a, vec2f(-41), vec2f(41))); }
fn iCosh(a: vec2f) -> vec2f { return cosh(min(iAbs(a), vec2f(41))); }
fn iRound(a: vec2f) -> vec2f { return sign(a) * floor(abs(a) + 0.5); }
fn iSel(a: vec2f, b: vec2f, c: vec2f, d: vec2f) -> vec2f { if (a.y < b.x) { return c; } if (a.x >= b.y) { return d; } return vec2f(min(c.x, d.x), max(c.y, d.y)); }
fn near_range(i: u32, lo: vec3f, hi: vec3f) -> vec2f {
  let L = U.leaf[i]; let c = (lo + hi) * 0.5; let r = length(hi - lo) * 0.5; if (!(r < 1e15)) { return FULL; } let top = L.org + vec3f(L.dims) * L.size; let q = clamp(c, L.org, top); let e = length(c - q); let g = vec3u(clamp((q - L.org) / L.size, vec3f(0), vec3f(L.dims) - 1.0));
  let slack = L.size * select(0.87, 0.22, atomicLoad(&STATE[L.state + (g.z * L.dims.y + g.y) * L.dims.x + g.x]) > 2u); let d = cached(i, q); return vec2f(select(d, sqrt(d * d + e * e), e > 0.0 && d > 0.0) - r - slack, d + e + r + slack);   // samples of a distance are off by less than half the diagonal of a cell
}
fn image_range(i: u32, lo: vec3f, hi: vec3f, c: u32) -> vec2f {
  let o = SRC[i]; let ch = SRC[o + 3u]; let k = channel(c, ch); if (k == 99u) { return vec2f(1); } let n = vec3i(i32(SRC[o]), i32(SRC[o + 1u]), i32(SRC[o + 2u])); var a = vec3i(0); var b = n - 1;
  for (var q = 0; q < 3; q++) { let m = SRC[o + 4u + u32(q)]; let l = clamp(lo[q], 0.0, 1.0) * f32(n[q]) - 0.5; let h = clamp(hi[q], 0.0, 1.0) * f32(n[q]) - 0.5; if ((m != 2u && !(lo[q] >= 0.0 && hi[q] <= 1.0)) || (m == 0u && (l < 0.0 || h > f32(n[q] - 1)))) { continue; } a[q] = clamp(i32(floor(l - 1e-3)), 0, n[q] - 1); b[q] = clamp(i32(floor(h + 1e-3)) + 1, 0, n[q] - 1); }
  var s = 1u; loop { if (all((b >> vec3u(s)) - (a >> vec3u(s)) <= vec3i(1)) || s + 1u >= SRC[o + 12u]) { break; } s++; } let w = ((n - 1) >> vec3u(s)) + 1; let base = o + SRC[o + 14u + s]; var r = vec2f(1, 0); let a1 = a >> vec3u(s); let b1 = b >> vec3u(s);
  for (var z = a1.z; z <= b1.z; z++) { for (var y = a1.y; y <= b1.y; y++) { for (var x = a1.x; x <= b1.x; x++) { let v = unpack2x16unorm(SRC[base + u32((z * w.y + y) * w.x + x) * ch + k]); r = vec2f(min(r.x, v.x), max(r.y, v.y)); } } }
  let v = (f1(o + 10u) + f1(o + 11u) * r) * f1(o + 9u) + f1(o + 8u); return vec2f(min(v.x, v.y), max(v.x, v.y));
}
fn MARK(i: u32, lo: vec3f, hi: vec3f) {
  let L = U.leaf[i]; let a = floor((lo - L.org) / L.size); let b = floor((hi - L.org) / L.size); if (any(b < vec3f(0)) || any(a >= vec3f(L.dims)) || any(b - a > vec3f(4))) { return; } let x = vec3u(max(a, vec3f(0))); let y = min(vec3u(b), L.dims - 1u);
  for (var k = x.z; k <= y.z; k++) { for (var j = x.y; j <= y.y; j++) { for (var h = x.x; h <= y.x; h++) { let c = (k * L.dims.y + j) * L.dims.x + h; if (atomicLoad(&STATE[L.state + c]) == 0u && atomicExchange(&STATE[L.state + c], 1u) == 0u) { atomicStore(&Q[U.more.y + atomicAdd(&Q[1], 1u)], (i << 24u) | c); } } } }
}
${leaves.map((l, i) => l.used ? `fn RANGE${i}(lo: vec3f, hi: vec3f, c: u32) -> vec2f { return ${l.kind === 4 ? `image_range(${i}u, lo, hi, c)` : `near_range(${i}u, lo, hi)`}; }` : '').join('\n')}
fn block(lo: vec3f, n: f32) -> bool { let m = U.grid.w * 0.06; let r = field_range(lo - m, lo + U.grid.w * n + m); let e = 2e-6 * (length(lo) + U.grid.w * n); return !(r.x > e || r.y < -e); }
@compute @workgroup_size(64) fn supers(@builtin(global_invocation_id) g: vec3u) {
  let i = g.x; let n = U.dims.xyz / 8u; if (i >= U.dims.w) { return; } let b = vec3u(i % n.x, i / n.x % n.y, i / n.x / n.y); if (block(U.grid.xyz + vec3f(b * 8u) * U.grid.w, 8.0)) { atomicStore(&Q[U.more.x + atomicAdd(&Q[0], 1u)], i); }
}
@compute @workgroup_size(8, 8, 4) fn blocks(@builtin(workgroup_id) w: vec3u, @builtin(local_invocation_id) l0: vec3u) {
  let i = atomicLoad(&Q[U.more.x + w.x]); let n = U.dims.xyz / 8u; let s = vec3u(i % n.x, i / n.x % n.y, i / n.x / n.y); let l = l0 + vec3u(0, 0, 4u * w.z); let lo = U.grid.xyz + vec3f(s * 8u + l) * U.grid.w; if (!block(lo, 1.0)) { return; }
  let k = (l.z * 8u + l.y) * 8u + l.x; atomicOr(&OCC[U.dims.w + i * 16u + (k >> 5u)], 1u << (k & 31u)); atomicStore(&OCC[i], 1u); atomicAdd(&Q[4], 1u); let m = U.grid.w * 0.06; ${reads ? 'field_reads(lo - m, lo + U.grid.w + m);' : ''}
}
@compute @workgroup_size(1) fn args() {
  if (J.x == 0u) { ARGS[0] = atomicLoad(&Q[0]); ARGS[1] = 1u; ARGS[2] = 2u; return; }
  let r = J.x; let head = atomicLoad(&Q[r * 2u + 6u]); let n = min(atomicLoad(&Q[select(5u, 1u, r == 1u)]) - head, J.y); atomicStore(&Q[r * 2u + 7u], head); atomicStore(&Q[r * 2u + 6u], head + n); ARGS[4u * r] = select(n, (n + 63u) / 64u, r == 1u); ARGS[4u * r + 1u] = 1u; ARGS[4u * r + 2u] = 1u;
}
${EXACT(leaves)}
fn spot(e: u32) -> vec4u { let L = U.leaf[e >> 24u]; let c = e & 0xffffffu; return vec4u(c % L.dims.x, c / L.dims.x % L.dims.y, c / L.dims.x / L.dims.y, L.state + c); }
fn slack(d: f32, s: f32) -> f32 { return bitcast<f32>(U.room.y) * s + 0.01 * max(0.0, abs(d) - 6.0 * s); }   // how far from linear a block may be: tight near the source, looser away from it
@compute @workgroup_size(64) fn dense(@builtin(global_invocation_id) g: vec3u) { let L = U.leaf[J.x]; let n = L.dims + 1u; let i = g.x + g.y * 65536u + J.y; if (i >= J.z) { return; } CACHE[L.dense + i] = exact(J.x, L.org + vec3f(vec3u(i % n.x, i / n.x % n.y, i / n.x / n.y)) * L.size, 1e14); }
@compute @workgroup_size(64) fn test(@builtin(global_invocation_id) g: vec3u) {
  let head = atomicLoad(&Q[9]); if (g.x >= atomicLoad(&Q[8]) - head) { return; } let e = atomicLoad(&Q[U.more.y + head + g.x]); let b = spot(e); let i = e >> 24u; let L = U.leaf[i]; var bad = false;
  for (var k = 0; k < 7 && !bad; k++) { var f = vec3f(0.5); if (k > 0) { f[(k - 1) >> 1u] = f32((k - 1) & 1); } let p = L.org + (vec3f(b.xyz) + f * 0.9999 + 0.00005) * L.size; let c = cached(i, p); bad = abs(exact(i, p, abs(c) + 0.9 * L.size) - c) > slack(c, L.size); }
  if (bad) { atomicStore(&Q[U.more.z + atomicAdd(&Q[5], 1u)], e); } else { atomicStore(&STATE[b.w], 2u); }
}
var<workgroup> slot: u32;
@compute @workgroup_size(5, 5, 5) fn fill(@builtin(workgroup_id) w: vec3u, @builtin(local_invocation_id) l: vec3u, @builtin(local_invocation_index) k: u32) {
  let e = atomicLoad(&Q[U.more.z + atomicLoad(&Q[11]) + w.x]); let b = spot(e); let i = e >> 24u; let L = U.leaf[i]; let p = L.org + (vec3f(b.xyz) + vec3f(l) * 0.25) * L.size; let v = exact(i, p, abs(cached(i, clamp(p, L.org, L.org + vec3f(L.dims) * L.size * 0.999999))) + 0.9 * L.size);
  if (k == 0u) { let s = atomicAdd(&Q[3], 1u); slot = select(2u, s + 3u, s < U.room.x); } let s = workgroupUniformLoad(&slot); if (s > 2u) { CACHE[U.more.w + (s - 3u) * 125u + k] = v; } storageBarrier(); workgroupBarrier(); if (k == 0u) { atomicStore(&STATE[b.w], s); }
}
`

// --- rays
const SETTLE = (exact, long) => {
  const refine = `${exact ? `var g = dot(n, r.d) / max(length(n), 1e-20); g = select(min(g, -0.2), max(g, 0.2), g > 0.0); var fo = 0.0; var dt = 0.0; for (var j = 0; j < 3; j++) { let f = fine(r.o + r.d * t); if (j > 0 && dt != 0.0) { let q = (f - fo) / dt; if (q * g > 0.02 * abs(g)) { g = q; } } fo = f; dt = -clamp(f / g, -2.0 * voxel, 2.0 * voxel); t += dt; }
    p = r.o + r.d * t; even = true; let f0 = field_even(p); even = false; n = vec3f(0); let near = max(min(foot(t) * 0.25, voxel * 0.1), e); for (var j = 0u; j < 4u; j++) { let k = corner(j); n += k * field_even(p + k * near); }` : ''}
    n = n / max(length(n), 1e-20); out = select(n, -n, dot(n, r.d) > 0.0);`, far = 'let far = U.base.w * vec3f(0.012, 0.035, 0.09)[s];', hide = 'ao += clamp(1.0 - max(f, dot(U.plane.xyz, q) - U.plane.w) / far, 0.0, 1.0) * vec3f(0.26, 0.2, 0.14)[s];'
  // Two loops are faster to draw. But every call of the field is copied by the compiler, so long fields get one loop with one call: quicker to start, and also to draw
  return /* wgsl */`fn settle(r: Ray, h: Hit, all: bool) -> Spot {
  if (h.kind == 2u) { return Spot(r.o + r.d * h.t, U.plane.xyz, h.t, 0.0); } let voxel = U.foot.w; var t = h.t; let e = length(r.o + r.d * t) * 1e-5; let wide = max(${exact ? 'voxel * 0.35' : 'max(voxel * 0.35, foot(t) * 0.3)'}, e); var p = r.o + r.d * t; var n = vec3f(0); var ao = 0.0; var out = vec3f(0);
  ${long ? `for (var i = 0u; i < 7u; i++) {
    if (i == 4u) { ${refine} if (!all) { break; } } let s = max(i, 4u) - 4u; ${far} let k = corner(i); let q = p + select(out * far, k * wide, i < 4u); let f = field(q); if (i < 4u) { n += k * f; } else { ${hide} }
  }` : `for (var i = 0u; i < 4u; i++) { let k = corner(i); n += k * field(p + k * wide); }
  ${refine}
  if (all) { for (var s = 0; s < 3; s++) { ${far} let q = p + out * far; let f = field(q); ${hide} } }`}
  return Spot(p, n, t, ao);
}`
}
const VIEW = (leaves, colour, exact, reads, long) => /* wgsl */`
@group(0) @binding(2) var<storage, read> OCC: array<u32>;
@group(0) @binding(3) var<storage, read> STATE: array<u32>;
@group(0) @binding(4) var<storage, read> CACHE: array<f32>;
fn STATE_(i: u32) -> u32 { return STATE[i]; }
${EXACT(leaves)}
fn corner(i: u32) -> vec3f { return vec3f(vec3u((i + 3u) >> 1u, i >> 1u, i) & vec3u(1)) * 2.0 - 1.0; }   // of a tetrahedron
${exact ? EVEN(leaves, reads) : ''}
fn fine(p: vec3f) -> f32 { return ${exact ? 'field_exact' : 'field'}(p); }
struct Hit { t: f32, kind: u32, f: f32 }    // 0 nothing, 1 outside of the surface, 2 cut face, 3 inside of the surface
fn foot(t: f32) -> f32 { return U.foot.x * t + U.foot.y; }
fn trace(o: vec3f, d: vec3f) -> Hit {
  let dd = select(d, vec3f(1e-9), abs(d) < vec3f(1e-9)); let inv = 1.0 / dd; let go = vec3f(dd > vec3f(0)); let s = U.grid.w; let lo = U.grid.xyz; let hi = lo + vec3f(U.dims.xyz) * s; let a = (lo - o) * inv; let b = (hi - o) * inv; let l = min(a, b); let h = max(a, b); var t = max(max(l.x, l.y), max(l.z, 0.0)); var end = min(h.x, min(h.y, h.z)); let none = Hit(1e30, 0u, 0.0);
  let c = dot(U.plane.xyz, o) - U.plane.w; let r = dot(U.plane.xyz, d); var cut = false; if (c + r * t > 0.0) { if (r >= 0.0) { return none; } t = -c / r; cut = true; } else if (r > 0.0) { end = min(end, -c / r); }
  if (!(t < end)) { return none; } let n = U.dims.xyz; let ns = n / 8u; var left = 480; var sg = 1.0; var fp = 0.0; var tp = t; var te = t; var steep = 1.0; var step = 0u; var ta = 0.0; var tb = 0.0; var fa = 0.0; var fb = 0.0; var more = 4;
  loop {   // step: 0 the start, 1 look for the next block, 2 walk through it, 3 narrow down a hit. All of them share one call of the field, because every further call makes the shader longer and slower to compile
    if (step == 1u) {
      loop {
        if (t >= end || left <= 0) { return none; } left--; var c0 = floor((o + d * t - lo) / s); c0 += select(vec3f(0), sign(dd), (lo + (c0 + go) * s - o) * inv <= vec3f(t));   // a ray along a border must not stay in the block behind it
        let q = clamp(vec3i(c0), vec3i(0), vec3i(n) - 1); let v = vec3u(q); let sp = v >> vec3u(3); let si = (sp.z * ns.y + sp.y) * ns.x + sp.x; let eps = 2e-3 * s + 2e-7 * t;
        if (OCC[si] == 0u) { let m = (lo + (vec3f(sp) + go) * 8.0 * s - o) * inv; t = max(t, min(m.x, min(m.y, m.z))) + eps; continue; } let k = ((v.z & 7u) * 8u + (v.y & 7u)) * 8u + (v.x & 7u); let m = (lo + (vec3f(v) + go) * s - o) * inv; te = min(max(t, min(m.x, min(m.y, m.z))), end);
        if (((OCC[U.dims.w + si * 16u + (k >> 5u)] >> (k & 31u)) & 1u) != 0u) { step = 2u; break; } t = te + eps;
      }
    }
    var x = t; if (step == 3u) { x = ta + (tb - ta) * clamp(fa / (fa - fb), 0.05, 0.95); } let f = field(o + d * x) * sg;
    if (step == 0u) { if (cut && f < 0.0) { return Hit(t, 2u, f); } sg = select(1.0, -1.0, f < 0.0); fp = f * sg; step = 1u; continue; }
    if (step == 3u) { if (f < 0.0) { tb = x; fb = f; } else { ta = x; fa = f; } more--; if (more == 0) { return Hit(ta + (tb - ta) * clamp(fa / (fa - fb), 0.0, 1.0), select(3u, 1u, sg > 0.0), 0.0); } continue; }
    left--; if (f < 0.0) { ta = tp; tb = t; fa = max(fp, 1e-9); fb = f; step = 3u; continue; }
    if (t > tp) { steep = clamp(abs(f - fp) / (t - tp), 1.0, 4.0); } tp = t; fp = f; if (t >= te || left <= 0) { t = te + 2e-3 * s + 2e-7 * t; step = 1u; continue; } t = min(te, t + max(f * 0.95 / steep, max(foot(t) * 0.6, s * 0.02)));
  }
}
struct Ray { o: vec3f, d: vec3f }
fn ray(p: vec2f) -> Ray { let n = vec2f(p.x / U.view.x * 2.0 - 1.0, 1.0 - p.y / U.view.y * 2.0); let a = U.inv * vec4f(n, 0, 1); let b = U.inv * vec4f(n, 1, 1); let o = a.xyz / a.w; return Ray(o, normalize(b.xyz / b.w - o)); }
// Moves a hit onto the true surface and gives the normal there, and with "all" how much of the sky is hidden (ao)
struct Spot { p: vec3f, n: vec3f, t: f32, ao: f32 }
${SETTLE(exact, long)}
fn shade(r: Ray, h: Hit, s: Spot) -> vec3f {
  let w = foot(s.t); let own = ${colour ? 'clamp(tint(s.p), vec3f(0), vec3f(1))' : 'select(U.base.xyz, vec3f(0.9, 0.5, 0.16), h.kind == 2u)'};
  if (h.kind == 2u) { let k = U.foot.z; let x = h.f / k; let px = w / max(abs(dot(U.plane.xyz, r.d)), 0.05); let l = abs(fract(x - 0.5) - 0.5) * k; let line = smoothstep(px * 0.5, px * 1.6, l); return own * mix(vec3f(0.45, 0.35, 0.2), vec3f(1), line * 0.35 + 0.65) * mix(0.55, 1.0, smoothstep(0.0, 2.0 * px, -h.f)); }
  var n = s.n; let inside = dot(n, r.d) > 0.0; if (inside) { n = -n; } var c = own; if (inside) { c *= vec3f(0.62, 0.5, 0.4); }
  let ao = s.ao;
  let sun = normalize(U.right.xyz * -0.95 + U.up.xyz * 1.05 + U.back.xyz * 1.35); let rim = normalize(U.right.xyz * 0.9 + U.up.xyz * -0.2 + U.back.xyz * 0.25); let half = normalize(sun - r.d); let sky = 0.5 + 0.5 * dot(n, U.ground.xyz);
  return c * (mix(vec3f(0.05, 0.043, 0.04), vec3f(0.215, 0.24, 0.28), sky) * (1.0 - ao) + vec3f(0.84, 0.79, 0.73) * max(dot(n, sun), 0.0) * (1.0 - 0.45 * ao) + vec3f(0.075, 0.1, 0.14) * max(dot(n, rim), 0.0)) + vec3f(0.05) * pow(max(dot(n, half), 0.0), 28.0) * (1.0 - ao);
}
@group(1) @binding(0) var OUT: texture_storage_2d<rgba16float, write>;
@group(1) @binding(1) var DEPTH: texture_storage_2d<r32float, write>;
@group(1) @binding(2) var OLD: texture_2d<f32>;
@group(1) @binding(5) var HITS: texture_storage_2d<rg32float, write>;   // distance along the ray, and what was hit: 0, 1 or 3 as in Hit, or on a cut face the (negative) field
@group(1) @binding(6) var HIT: texture_2d<f32>;
fn pixel(g: vec2u) -> vec2u { return vec2u(g.x, g.y + J.x); }
fn beyond(g: vec2u) -> bool { return f32(g.x) >= U.view.x || f32(g.y) >= U.view.y; }
fn through(g: vec2u) -> Ray { return ray(vec2f(g) + 0.5 + U.view.zw); }
// Two passes, march and paint: each is short, and they compile side by side
@compute @workgroup_size(8, 8) fn march(@builtin(global_invocation_id) g0: vec3u) { let g = pixel(g0.xy); if (beyond(g)) { return; } let r = through(g); let h = trace(r.o, r.d); textureStore(HITS, g, vec4f(h.t, select(f32(h.kind), min(h.f, -1e-30), h.kind == 2u), 0, 0)); }
@compute @workgroup_size(8, 8) fn paint(@builtin(global_invocation_id) g0: vec3u) {
  let g = pixel(g0.xy); if (beyond(g)) { return; } let r = through(g); let v = textureLoad(HIT, g, 0).xy; let h = Hit(v.x, select(u32(max(v.y, 0.0)), 2u, v.y < 0.0), min(v.y, 0.0)); var c = vec4f(0); var z = 1.0;
  if (h.kind > 0u) { let s = settle(r, h, true); c = vec4f(shade(r, h, s), 1); let q = U.vp * vec4f(s.p, 1); z = q.z / q.w; } if (J.y == 1u) { textureStore(DEPTH, g, vec4f(z, 0, 0, 0)); } else { c = mix(textureLoad(OLD, g, 0), c, 1.0 / f32(J.y)); } textureStore(OUT, g, c);
}
@group(1) @binding(3) var<storage, read_write> RES: array<f32>;
@group(1) @binding(4) var<storage, read> PTS: array<f32>;
@compute @workgroup_size(1) fn pick() { let r = ray(vec2f(PTS[0], PTS[1])); let h = trace(r.o, r.d); let s = settle(r, h, false); RES[0] = f32(h.kind); for (var i = 0; i < 3; i++) { RES[1 + i] = s.p[i]; RES[4 + i] = s.n[i]; } RES[7] = h.f; }
@compute @workgroup_size(64) fn probe(@builtin(global_invocation_id) g: vec3u) { let i = g.x + g.y * 4194240u; if (i >= J.y) { return; } let p = vec3f(PTS[3u * i], PTS[3u * i + 1u], PTS[3u * i + 2u]); if (J.x == 1u) { RES[i] = fine(p); } else { RES[i] = field(p); } }
`

const CHUNK = 1 << 18, up = (x, k) => Math.ceil(x / k) * k

/** A field on the GPU. Create one per design, then: setDomain once, setParams when a parameter changes, frame as often as you like. */
export class FieldView {
  /** shape: from Tape.gpu(). detail: blocks along the longest side of the domain (a multiple of 8, at most 128). memory: bytes for bricks. */
  static async create(device, shape, { detail = 128, memory = 96 << 20 } = {}) { const v = new FieldView(); await v._init(device, shape, detail, Math.min(memory, device.limits.maxStorageBufferBindingSize - (20 << 20))); return v }
  async _init(device, shape, detail, memory) {
    Object.assign(this, { device, shape, detail, memory, leaves: shape.leaves, values: Float32Array.from(shape.params), stats: { active: 0, bricks: 0, pending: 0 }, ms: 0, samples: 0, version: 0, slack: .003, age: 0, again: false, fresh: true, scale: .5, sharp: false, flying: 0, todo: [], dirty: true, W: 0, H: 0 }); this.busy = true
    const np = Math.max(1, Math.ceil(this.values.length / 4)), nl = Math.max(1, this.leaves.length), ls = this.leaves, head = COMMON(np, nl) + LEAFS(ls) + shape.wgsl, C = GPUShaderStage.COMPUTE, long = shape.ops > 1200; this.np = np
    const L = (...e) => device.createBindGroupLayout({ entries: e.map(([binding, o]) => ({ binding, visibility: C, ...o })) }), buf = type => ({ buffer: { type } }), rw = buf('storage'), ro = buf('read-only-storage'), uni = buf('uniform'), job = { buffer: { type: 'uniform', hasDynamicOffset: true } }
    const build = L([0, uni], [1, ro], [2, rw], [3, rw], [4, rw], [5, rw], [7, job]), look = L([0, uni], [1, ro], [2, ro], [3, ro], [4, ro], [7, job]), out = L([0, { storageTexture: { format: 'rgba16float' } }], [1, { storageTexture: { format: 'r32float' } }], [2, { texture: { sampleType: 'unfilterable-float' } }], [6, { texture: { sampleType: 'unfilterable-float' } }]), hits = L([5, { storageTexture: { format: 'rg32float' } }]), io = L([3, rw], [4, ro]), size = L([0, rw]); this.layouts = { build, look, out, hits, io, size }
    const module = async (name, code) => { const m = device.createShaderModule({ code, label: name }), i = await m.getCompilationInfo(), e = i.messages.find(q => q.type === 'error'); if (e) throw new Error(`${name} shader, line ${e.lineNum}: ${e.message}\n${code.split('\n')[e.lineNum - 1]?.slice(Math.max(0, e.linePos - 60), e.linePos + 80)}`); return m }
    const pipe = (m, entryPoint, layouts) => device.createComputePipelineAsync({ label: entryPoint, layout: device.createPipelineLayout({ bindGroupLayouts: layouts }), compute: { module: m, entryPoint } })
    const [b, v, x] = await Promise.all([module('build', head.replace(/fn field_even\([^]*?\n}\n/, '') + BUILD(ls, shape.distances) + shape.ranges), module('view', head.replace(/fn field_even\([^]*?\n}\n/, '') + VIEW(ls, shape.colour, false, 0, long)), shape.distances ? module('exact', head + VIEW(ls, shape.colour, true, shape.reads, long)) : null]), last = x ?? v, P = this.pipes = {}
    await Promise.all([...['supers', 'blocks', 'args', ...(shape.distances ? ['dense', 'test', 'fill'] : [])].map(async n => { P[n] = await pipe(b, n, n === 'args' ? [build, size] : [build]) }), pipe(v, 'march', [look, hits]).then(p => { P.march = p }), pipe(v, 'paint', [look, out]).then(p => { P.paint = p })])
    if (!x) P.sharp = P.paint; this.ready = Promise.all([x && pipe(x, 'paint', [look, out]).then(p => { P.sharp = p; this.touch() }), pipe(last, 'pick', [look, io]).then(p => { P.pick = p }), pipe(last, 'probe', [look, io]).then(p => { P.probe = p })])   // the exact versions take longer to compile; drawing starts without them
    const S = GPUBufferUsage; this.U = this._buffer(320 + 16 * np + 48 * nl, S.UNIFORM); this.J = this._buffer(256 * 64, S.UNIFORM); this.SRC = this._buffer(shape.data.byteLength); device.queue.writeBuffer(this.SRC, 0, shape.data); this.ARGS = this._buffer(64, S.INDIRECT); this.jobs = new Uint32Array(64 * 64); this.nj = 0
    this.stamps = device.features.has('timestamp-query') ? { set: device.createQuerySet({ type: 'timestamp', count: 2 }), buf: device.createBuffer({ size: 16, usage: S.QUERY_RESOLVE | S.COPY_SRC }) } : null; this.pool = []
  }
  _buffer(size, usage = 0) { return this.device.createBuffer({ size: up(Math.max(16, size), 16), usage: usage | (usage & GPUBufferUsage.UNIFORM ? 0 : GPUBufferUsage.STORAGE) | GPUBufferUsage.COPY_DST | GPUBufferUsage.COPY_SRC }) }
  _bind(layout, o) { return this.device.createBindGroup({ layout: this.layouts[layout], entries: Object.entries(o).map(([binding, r]) => ({ binding: +binding, resource: r instanceof GPUBuffer ? { buffer: r } : r })) }) }

  /** The box that rays search, for example from Tape.boundsOver, and where each source is read in it (Tape.reach). */
  setDomain(lo, hi, reach = []) {
    const long = Math.max(...hi.map((h, i) => h - lo[i])) * 1.02, s = long / this.detail, dims = hi.map((h, i) => up((h - lo[i]) / s + .5, 8)), org = lo.map((l, i) => (l + hi[i]) / 2 - dims[i] * s / 2), old = this.leafs, S = GPUBufferUsage, ns = dims.reduce((a, d) => a * d / 8, 1); this.grid = { org, size: s, dims, supers: ns }; let dense = 0, state = 0
    this.leafs = this.leaves.map((l, i) => {
      const r = reach[i] ?? [lo, hi]; if (!l.used || l.kind === 4) return null; const grow = .5 * Math.max(...[0, 1, 2].map(k => l.box[3 + k] - l.box[k])), a = [0, 1, 2].map(k => Math.max(r[0][k], l.box[k] - grow)), b = [0, 1, 2].map((k, _, q) => Math.min(r[1][k], l.box[3 + k] + grow)), empty = a.some((x, k) => !(x < b[k])), A = empty ? l.box.slice(0, 3) : a, B = empty ? l.box.slice(3) : b
      const span = Math.max(...B.map((x, k) => x - A[k])), n = l.kind === 2 ? this.detail / 2 : this.detail, h = span * 1.03 / n, d = B.map((x, k) => Math.max(1, Math.ceil((x - A[k]) / h + .5))), o = { org: B.map((x, k) => (x + A[k]) / 2 - d[k] * h / 2), size: h, dims: d, dense, state, kind: l.kind }; dense += d.reduce((q, x) => q * (x + 1), 1); state += d.reduce((q, x) => q * x, 1); return o
    })
    const same = old && old.every((o, i) => JSON.stringify(o) === JSON.stringify(this.leafs[i])); if (!same || !this.CACHE) {
      this.age++; this.again = false; this.fresh = true; for (const k of ['STATE', 'CACHE', 'Q']) this[k]?.destroy(); this.bricks = this.shape.distances ? Math.floor(this.memory / 500) : 0; this.base = dense; this.blocks = state; this.STATE = this._buffer(state * 4); this.CACHE = this._buffer((dense + this.bricks * 125) * 4); this.Q = this._buffer((16 + 4096 + 2 * state) * 4)
      this.todo = this.leafs.flatMap((l, i) => { if (!l || !this.pipes.dense) return []; const n = l.dims.reduce((q, x) => q * (x + 1), 1), r = []; for (let a = 0; a < n; a += CHUNK) r.push([i, a, Math.min(n, a + CHUNK)]); return r })
    }
    const occ = (ns * 17) * 4; if (!this.OCC || this.OCC.size < occ) { this.OCC?.destroy(); this.OCC = this._buffer(occ) }
    const j = { buffer: this.J, size: 16 }; this.g = { build: this._bind('build', { 0: this.U, 1: this.SRC, 2: this.OCC, 3: this.STATE, 4: this.CACHE, 5: this.Q, 7: j }), size: this._bind('size', { 0: this.ARGS }), look: this._bind('look', { 0: this.U, 1: this.SRC, 2: this.OCC, 3: this.STATE, 4: this.CACHE, 7: j }) }; this.touch(true)
  }
  /** Parameter values in the order of the tape. */
  setParams(values) { if (values.some((v, i) => Math.fround(v) !== this.values[i])) { this.values.set(values); this.fresh = false; this.touch(true) } }
  /** The next frame starts a new picture. */
  touch(rebuild = false) { this.samples = 0; this.row = 0; if (rebuild) { this.dirty = this.busy = true; this.version++ } }

  _uniforms(cam, w, h, jitter) {
    const f = new Float32Array(this.U.size / 4), u = new Uint32Array(f.buffer), g = this.grid, voxel = Math.max(0, ...this.leafs.map(l => l ? l.size / 4 : 0)), far = Math.max(...g.dims) * g.size
    if (cam) { f.set(cam.inverse, 0); f.set(cam.matrix, 16); f.set([...(cam.plane ?? [0, 0, 1, 1e18])], 40); f.set([w, h, ...jitter], 44); f.set([cam.slope * 2 / h, (cam.flat ?? 0) * 2 / h, cam.iso ?? 1, voxel], 48); f.set(cam.right, 52); f.set(cam.up, 56); f.set(cam.back, 60); f.set([...(cam.color ?? [.42, .48, .54]), far], 64); f.set(cam.sky ?? [0, 0, 1], 68) }
    f.set([...g.org, g.size], 32); u.set([...g.dims, g.supers], 36); u.set([16, 16 + 4096, 16 + 4096 + this.blocks, this.base], 72); u.set([this.bricks], 76); f.set([this.slack], 77); f.set(this.values, 80); this.leafs.forEach((l, i) => { if (!l) return; const o = 80 + 4 * this.np + 12 * i; f.set([...l.org, l.size], o); u.set([...l.dims, l.dense, l.state, this.shape.data[i], 0, l.kind], o + 4) }); this.device.queue.writeBuffer(this.U, 0, f)
  }
  _job(...v) { this.jobs.set([0, 0, 0, 0], 64 * this.nj); this.jobs.set(v, 64 * this.nj); return [256 * this.nj++] }
  /** Blocks and bricks that are out of date. Everything else can already be drawn while bricks are missing. */
  _build(e) {
    const { pipes: P, g } = this, chunks = this.fast ? 16 : 4; if (this.dirty && this.todo.length <= chunks) { if (this.again) { this.again = false; this.fresh = true; this.age++; e.clearBuffer(this.STATE); this.device.queue.writeBuffer(this.Q, 0, new Uint32Array(16)) } e.clearBuffer(this.OCC); for (const o of [0, 16]) this.device.queue.writeBuffer(this.Q, o, new Uint32Array(1)) } const p = e.beginComputePass(), run = (n, j, ...d) => { p.setPipeline(P[n]); p.setBindGroup(0, g.build, j); if (n === 'args') p.setBindGroup(1, g.size); d.length === 1 && typeof d[0] === 'string' ? p.dispatchWorkgroupsIndirect(this.ARGS, +d[0]) : p.dispatchWorkgroups(...d) }
    for (let k = chunks; k-- && this.todo.length;) { const [i, a, b] = this.todo.shift(); run('dense', this._job(i, a, b), 1024, Math.ceil((b - a) / 65536)) }
    if (!this.todo.length) {
      if (this.dirty) { this.dirty = false; run('supers', this._job(), Math.ceil(this.grid.supers / 64)); run('args', this._job(0), 1); run('blocks', this._job(), '0') }
      if (P.fill) { const k = this.fast ? 1 : .125; run('args', this._job(1, 524288 * k), 1); run('test', this._job(), '16'); run('args', this._job(2, 24576 * k), 1); run('fill', this._job(), '32') }
    }
    p.end()
  }

  /** Size of the picture in pixels. */
  resize(W, H) {
    if (W === this.W && H === this.H) return; const D = this.device, T = GPUTextureUsage, t = (format, usage) => D.createTexture({ size: [W, H], format, usage }), c = T.STORAGE_BINDING | T.TEXTURE_BINDING | T.COPY_SRC; for (const x of this.tex ?? []) x.destroy(); Object.assign(this, { W, H }); const [a, b, m, da, dm] = this.tex = [t('rgba16float', c), t('rgba16float', c), t('rgba16float', c), t('r32float', c), t('r32float', c), t('rgba16float', T.TEXTURE_BINDING | T.COPY_DST | T.COPY_SRC), t('r32float', T.TEXTURE_BINDING | T.COPY_DST | T.COPY_SRC), t('rg32float', T.STORAGE_BINDING | T.TEXTURE_BINDING)]
    const g = (o, d, old) => this._bind('out', { 0: o.createView(), 1: d.createView(), 2: old.createView(), 6: this.tex[7].createView() }); this.hits = this._bind('hits', { 5: this.tex[7].createView() }); this.color = this.tex[5]; this.depth = this.tex[6]; this.outs = [g(a, da, b), g(b, da, a), g(m, dm, a)]; this.shown = [1, 1]; this.touch()
  }
  /** Is there anything left to improve while the view stands still? */
  get idle() { return !this.busy && this.samples >= 16 && !!this.pipes.sharp }
  /** Draws one frame into this.color (linear, premultiplied) and this.depth, of which the part this.shown (fractions of width and height) is in use.
   *  cam: { matrix, inverse } view-projection, column by column, with depth 0..1; right, up, back: axes of the camera; slope: tan(half field of view), or flat: half height of a parallel view;
   *  plane: [x, y, z, c] keeps what lies below; iso: spacing of the lines on a cut face; color. moving: true while the view or the design changes. Returns false when the GPU is still busy. */
  frame(cam, moving = false) {
    if (this.flying > (this.ms > 0 && this.ms < 5 ? 3 : 1) || !this.grid) return false; /* browsers report finished work a frame or two late */ const D = this.device, e = D.createCommandEncoder(), still = !moving && !this.busy, S = GPUBufferUsage; this.nj = 0; let w = this.W, h = this.H, rows = h, k = 2, done = true, P = this.pipes.paint
    if (still) { P = this.pipes.sharp ?? P; k = this.samples & 1; const per = this.bandms > 12 ? Math.max(64, up(h * 12 / this.bandms, 8)) : h; rows = Math.min(per, h - this.row); done = this.row + rows >= h } else { w = Math.max(16, Math.round(w * this.scale)); h = Math.max(16, Math.round(h * this.scale)); rows = h; this.samples = this.row = 0; if (this.sharp) P = this.pipes.sharp ?? P }
    const n = still ? this.samples + 1 : 1, q = still && n > 1 ? [halton(n, 2) - .5, halton(n, 3) - .5] : [0, 0]; this._uniforms(cam, w, h, q); const working = this.busy; if (working) this._build(e)
    const p = e.beginComputePass(this.stamps ? { timestampWrites: { querySet: this.stamps.set, beginningOfPassWriteIndex: 0, endOfPassWriteIndex: 1 } } : {}); p.setBindGroup(0, this.g.look, this._job(still ? this.row : 0, n)); for (const [pipe, group] of [[this.pipes.march, this.hits], [P, this.outs[k]]]) { p.setPipeline(pipe); p.setBindGroup(1, group); p.dispatchWorkgroups(Math.ceil(w / 8), Math.ceil(rows / 8)) } p.end()
    if (still) { this.row += rows; if (done) { this.row = 0; this.samples = n } } if (done) { e.copyTextureToTexture({ texture: this.tex[k] }, { texture: this.color }, [w, h]); if (n === 1) e.copyTextureToTexture({ texture: this.tex[still ? 3 : 4] }, { texture: this.depth }, [w, h]); this.shown = [w / this.W, h / this.H] }
    D.queue.writeBuffer(this.J, 0, this.jobs, 0, 64 * this.nj); const r = this.pool.pop() ?? D.createBuffer({ size: 64, usage: S.COPY_DST | S.MAP_READ }); e.copyBufferToBuffer(this.Q, 0, r, 0, 48); if (this.stamps) { e.resolveQuerySet(this.stamps.set, 0, 2, this.stamps.buf, 0); e.copyBufferToBuffer(this.stamps.buf, 0, r, 48, 16) } const t0 = performance.now(), part = rows / h, version = this.version, whole = !this.dirty && !this.todo.length, age = this.age; this.flying++; D.queue.submit([e.finish()])
    r.mapAsync(GPUMapMode.READ).then(() => {
      const c = new Uint32Array(r.getMappedRange().slice(0)), t = new BigUint64Array(c.buffer, 48, 2); r.unmap(); this.pool.push(r); this.flying--; let ms = this.stamps ? Number(t[1] - t[0]) / 1e6 : Math.max(.5, performance.now() - t0 - 1); if (!(ms > 0 && ms < 1e4)) ms = this.ms
      this.stats = { active: c[4], supers: c[0], bricks: Math.min(c[3], this.bricks), full: c[3] > this.bricks, pending: c[1] - c[8] + c[5] - c[10] }; this.ms = ms; this.fast = this.fast || ms < 4; if (still) this.bandms = ms / part; else { const k = ms > 13 ? .8 : ms < 5 ? 1.25 : 1; if (k > 1 && this.scale === 1) this.sharp = this.sharp || ms < 3.5; else if (k < 1 && this.sharp) this.sharp = false; else this.scale = Math.min(1, Math.max(.25, this.scale * k)) }
      if (this.stats.full && age === this.age && !this.again && (!this.fresh || this.slack < .1)) { if (this.fresh) this.slack *= 3; this.again = true; this.touch(true) }   // out of memory: drop the bricks of earlier parameters, then accept larger errors in flat places so that edges get theirs
      if (whole && version === this.version && !this.again && !this.stats.pending) this.busy = false   // whole: this picture was asked for after the last change had been taken up
    }, () => { this.flying-- }); return true
  }

  async _ask(name, points, job, count, dispatch) {
    await this.ready; const D = this.device, S = GPUBufferUsage, a = this._buffer(points.byteLength), b = this._buffer(count * 4), r = D.createBuffer({ size: up(count * 4, 16), usage: S.COPY_DST | S.MAP_READ }), e = D.createCommandEncoder(), j = this._buffer(256, S.UNIFORM); D.queue.writeBuffer(a, 0, points); D.queue.writeBuffer(j, 0, Uint32Array.of(...job, 0, 0)); const p = e.beginComputePass(); p.setPipeline(this.pipes[name]); p.setBindGroup(0, this._bind('look', { 0: this.U, 1: this.SRC, 2: this.OCC, 3: this.STATE, 4: this.CACHE, 7: { buffer: j, size: 16 } }), [0]); p.setBindGroup(1, this._bind('io', { 3: b, 4: a })); p.dispatchWorkgroups(...dispatch); p.end(); e.copyBufferToBuffer(b, 0, r, 0, r.size); D.queue.submit([e.finish()]); await r.mapAsync(GPUMapMode.READ); const o = new Float32Array(r.getMappedRange().slice(0, count * 4)); for (const x of [a, b, r, j]) x.destroy(); return o
  }
  /** What lies under a pixel of the last frame: { point, normal, cut } or null. x, y in pixels of the full picture. */
  async pick(x, y) { const r = await this._ask('pick', Float32Array.of(x * this.shown[0], y * this.shown[1]), [0, 0], 8, [1]); return r[0] ? { point: Array.from(r.subarray(1, 4)), normal: Array.from(r.subarray(4, 7)), cut: r[0] === 2 } : null }
  /** Distances at x, y, z, x, y, z ... computed on the GPU, from the exact sources or (exact: false) from the samples used for drawing. */
  async distance(points, exact = true) { if (!this.busy || !this.grid) this._uniforms(null, 0, 0, []); const n = points.length / 3; return this._ask('probe', points instanceof Float32Array ? points : Float32Array.from(points), [+exact, n], n, [Math.min(65535, Math.ceil(n / 64)), Math.ceil(n / 4194240)]) }
  destroy() { for (const x of [this.U, this.J, this.SRC, this.ARGS, this.OCC, this.STATE, this.CACHE, this.Q, ...(this.tex ?? []), ...this.pool]) x?.destroy(); this.grid = null }
}
function halton(i, b) { let f = 1, r = 0; while (i) { f /= b; r += f * (i % b); i = Math.floor(i / b) } return r }
/** Camera for frame() from a position, a target and a field of view in degrees; for use without three.js. */
export function lookAt(eye, target, fov, aspect, near, far, upward = [0, 0, 1]) {
  const sub = (a, b) => a.map((x, i) => x - b[i]), cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2], unit = a => { const l = Math.hypot(...a); return a.map(x => x / l) }, back = unit(sub(eye, target)), right = unit(cross(upward, back)), v = cross(back, right), slope = Math.tan(fov * Math.PI / 360), y = 1 / slope, x = y / aspect, a = far / (near - far), b = near * far / (near - far)
  const row = [[...right, -dot(right, eye)], [...v, -dot(v, eye)], [...back, -dot(back, eye)]], m = [row[0].map(q => q * x), row[1].map(q => q * y), row[2].map((q, i) => q * a + (i === 3 ? b : 0)), row[2].map(q => -q)], matrix = [0, 1, 2, 3].flatMap(c => m.map(r => r[c]))
  // inverse: clip (X, Y, Z, W) -> view (X / x, Y / y, -W) and 1 = (Z + a W) / b
  const inv = [0, 1, 2].map(i => [right[i] / x, v[i] / y, eye[i] / b, -back[i] + eye[i] * a / b]).concat([[0, 0, 1 / b, a / b]]); return { matrix, inverse: [0, 1, 2, 3].flatMap(c => inv.map(r => r[c])), right, up: v, back, slope }
}
