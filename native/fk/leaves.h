// Distance sources: triangle meshes, beam lattices, image stacks, and any external function (used for exact BReps).
#pragma once
#include "tape.h"
namespace fk {
struct F3 { float x, y, z; };
inline F3 operator-(F3 a, F3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; } inline F3 operator+(F3 a, F3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; } inline F3 operator*(F3 a, float s) { return {a.x * s, a.y * s, a.z * s}; }
inline float dot(F3 a, F3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; } inline F3 cross(F3 a, F3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; } inline float len(F3 a) { return std::sqrt(dot(a, a)); } inline F3 unit(F3 a) { float l = len(a); return l > 0 ? a * (1 / l) : F3{0, 0, 0}; }
inline F3 lo(F3 a, F3 b) { return {std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z)}; } inline F3 hi(F3 a, F3 b) { return {std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)}; }

// a direction as two 16-bit numbers (octahedral), read with unpack2x16snorm
inline u32 oct(F3 n) { float l = std::fabs(n.x) + std::fabs(n.y) + std::fabs(n.z); if (!(l > 0)) return 0; float x = n.x / l, y = n.y / l; if (n.z < 0) { float a = (1 - std::fabs(y)) * (x < 0 ? -1.f : 1.f), b = (1 - std::fabs(x)) * (y < 0 ? -1.f : 1.f); x = a; y = b; } return ((u32)(int32_t)std::lround(x * 32767) & 65535) | (u32)(int32_t)std::lround(y * 32767) << 16; }
inline u32 word(float f) { u32 u; memcpy(&u, &f, 4); return u; } inline void put3(std::vector<u32>& w, F3 a) { w.push_back(word(a.x)); w.push_back(word(a.y)); w.push_back(word(a.z)); }

typedef float V4 __attribute__((vector_size(16))); inline V4 all4(float a) { V4 v = {a, a, a, a}; return v; } inline V4 get4(const float* p) { V4 v; memcpy(&v, p, 16); return v; } inline V4 max4(V4 a, V4 b) { return a > b ? a : b; } inline V4 min4(V4 a, V4 b) { return a < b ? a : b; }

// Binary bounding volume hierarchy over boxes. order[] lists the items of the leaves, which start at multiples of the leaf size.
struct Bvh {
  struct N { F3 lo, hi; int l, n; };             // n > 0: leaf with items order[l, l+n); n == 0: children l and l+1
  std::vector<N> t; std::vector<int> order;
  void build(const std::vector<F3>& a, const std::vector<F3>& b, int leafSize) {
    int n = (int)a.size(); order.resize(n); t.clear(); for (int i = 0; i < n; i++) order[i] = i; std::vector<F3> c(n); for (int i = 0; i < n; i++) c[i] = (a[i] + b[i]) * .5f; t.push_back({}); struct Job { int node, s, e; }; std::vector<Job> st{{0, 0, n}}; constexpr int K = 12;
    while (!st.empty()) {
      Job j = st.back(); st.pop_back(); F3 l{INFINITY, INFINITY, INFINITY}, h{-INFINITY, -INFINITY, -INFINITY}, cl = l, ch = h; for (int i = j.s; i < j.e; i++) { int o = order[i]; l = lo(l, a[o]); h = hi(h, b[o]); cl = lo(cl, c[o]); ch = hi(ch, c[o]); } t[j.node].lo = l; t[j.node].hi = h; int m = j.e - j.s; if (m <= leafSize) { t[j.node].l = j.s; t[j.node].n = m; continue; }
      F3 d = ch - cl; int ax = d.x > d.y && d.x > d.z ? 0 : d.y > d.z ? 1 : 2; auto g = [&](F3 v) { return ax == 0 ? v.x : ax == 1 ? v.y : v.z; }; float o = g(cl), w = g(d); int mid = (j.s + j.e) / 2;
      if (w > 0) { struct B { F3 l{INFINITY, INFINITY, INFINITY}, h{-INFINITY, -INFINITY, -INFINITY}; int n = 0; } bin[K], acc; auto id = [&](int i) { return std::min(K - 1, int((g(c[i]) - o) / w * K)); }; for (int i = j.s; i < j.e; i++) { auto& q = bin[id(order[i])]; q.l = lo(q.l, a[order[i]]); q.h = hi(q.h, b[order[i]]); q.n++; } auto area = [](B& q) { F3 e = q.h - q.l; return q.n ? (e.x * e.y + e.y * e.z + e.z * e.x) * q.n : 0; }; float R[K] = {}; for (int k = K - 1; k > 0; k--) { acc.l = lo(acc.l, bin[k].l); acc.h = hi(acc.h, bin[k].h); acc.n += bin[k].n; R[k] = area(acc); } acc = B(); float best = INFINITY; int cut = -1; for (int k = 0; k < K - 1; k++) { acc.l = lo(acc.l, bin[k].l); acc.h = hi(acc.h, bin[k].h); acc.n += bin[k].n; float q = area(acc) + R[k + 1]; if (acc.n && acc.n < m && q < best) { best = q; cut = k; } } if (cut >= 0) mid = int(std::partition(order.begin() + j.s, order.begin() + j.e, [&](int i) { return id(i) <= cut; }) - order.begin()); }
      if (mid == j.s || mid == j.e) mid = (j.s + j.e) / 2; const int c0 = (mid - j.s + leafSize / 2) / leafSize * leafSize, to = j.s + std::min((m - 1) / leafSize * leafSize, std::max(leafSize, c0)); if (to != mid) { auto before = [&](int p, int q) { return g(c[p]) < g(c[q]); }; if (to < mid) std::nth_element(order.begin() + j.s, order.begin() + to, order.begin() + mid, before); else std::nth_element(order.begin() + mid, order.begin() + to, order.begin() + j.e, before); mid = to; } int k = (int)t.size(); t.push_back({}); t.push_back({}); t[j.node].l = k; t[j.node].n = 0; st.push_back({k, j.s, mid}); st.push_back({k + 1, mid, j.e});
    }
    // the same tree with four children per node, whose boxes are compared at once
    four.clear(); if (n) { std::vector<std::pair<int, int>> todo{{0, 0}}; four.push_back({}); while (!todo.empty()) {
      auto [f, i] = todo.back(); todo.pop_back(); int c[4] = {i}, m = 1; while (m < 4) { int at = -1; float big = -1; for (int k = 0; k < m; k++) if (!t[c[k]].n) { F3 e = t[c[k]].hi - t[c[k]].lo; float q = e.x * e.y + e.y * e.z + e.z * e.x; if (q > big) { big = q; at = k; } } if (at < 0) break; int l = t[c[at]].l; c[at] = l; c[m++] = l + 1; }
      for (int k = 0; k < 4; k++) { const bool on = k < m; F3 l = on ? t[c[k]].lo : F3{INFINITY, INFINITY, INFINITY}, h = on ? t[c[k]].hi : l; float v[6] = {l.x, l.y, l.z, h.x, h.y, h.z}; for (int q = 0; q < 6; q++) four[f].b[q][k] = v[q]; int to = 0; if (on) { if (t[c[k]].n) to = ~c[k]; else { to = (int)four.size(); four.push_back({}); todo.push_back({to, c[k]}); } } four[f].c[k] = to; } } }
  }
  struct Four { float b[6][4]; int c[4]; }; std::vector<Four> four;                                              // c >= 0: node of four[], otherwise ~leaf of t[]
  // visit(first, end) for leaves whose box is nearer than lim(), nearest boxes first
  template <class L, class V> void nearest4(F3 p, L lim, V visit) const {
    if (four.empty()) return; struct S { int n; float d; } st[288]; int k = 0; st[k++] = {0, 0}; const V4 x = all4(p.x), y = all4(p.y), z = all4(p.z), o = all4(0);
    while (k) {
      S s = st[--k]; const float far = lim(); if (s.d > far) continue; if (s.n < 0) { const N& q = t[~s.n]; visit(q.l, q.l + q.n); continue; } const Four& f = four[s.n];
      V4 u = max4(max4(get4(f.b[0]) - x, x - get4(f.b[3])), o), v = max4(max4(get4(f.b[1]) - y, y - get4(f.b[4])), o), w = max4(max4(get4(f.b[2]) - z, z - get4(f.b[5])), o), d = u * u + v * v + w * w; const int from = k;
      for (int i = 0; i < 4; i++) if (d[i] <= far && d[i] < INFINITY) { int j = k++; while (j > from && st[j - 1].d < d[i]) { st[j] = st[j - 1]; j--; } st[j] = {f.c[i], d[i]}; }
    }
  }
  void pack(std::vector<u32>& w) const { for (auto& q : t) { put3(w, q.lo); w.push_back((u32)q.l); put3(w, q.hi); w.push_back((u32)q.n); } }   // 8 words per node
  static float dist2(const N& q, F3 p) { float x = std::max(std::max(q.lo.x - p.x, p.x - q.hi.x), 0.f), y = std::max(std::max(q.lo.y - p.y, p.y - q.hi.y), 0.f), z = std::max(std::max(q.lo.z - p.z, p.z - q.hi.z), 0.f); return x * x + y * y + z * z; }
  // visit(position in order[]) for items whose box is nearer than lim(), nearest boxes first
  template <class L, class V> void nearest(F3 p, L lim, V visit) const { if (order.empty()) return; struct S { int n; float d; } st[96]; int k = 0; st[k++] = {0, dist2(t[0], p)}; while (k) { S s = st[--k]; if (s.d > lim()) continue; const N& q = t[s.n]; if (q.n) { for (int i = q.l; i < q.l + q.n; i++) visit(i); continue; } float a = dist2(t[q.l], p), b = dist2(t[q.l + 1], p); if (a < b) { st[k++] = {q.l + 1, b}; st[k++] = {q.l, a}; } else { st[k++] = {q.l, a}; st[k++] = {q.l + 1, b}; } } }
};

// Signed distance to one or more closed bodies that do not touch. The sign comes from angle-weighted normals of the nearest face, edge or vertex.
// Face and edge normals are prepared in double precision and only compared against, so slivers stay accurate in float.
struct MeshPart {
  struct Tri { F3 a, e0, e1, n, m0, m1, m2; float i0, i1, i2; };                // corner, edges ab and bc, unit normal, outward in-plane normals of ab bc ca, 1 / squared edge lengths
  // the same numbers, four triangles at a time: number k of triangle i is at [i / 4].f[k][i % 4]
  struct Tri4 { float f[24][4]; }; std::vector<Tri4> four; int count = 0; Tri tri(int i) const { float q[24]; for (int k = 0; k < 24; k++) q[k] = four[i / 4].f[k][i % 4]; Tri t; static_assert(sizeof t == sizeof q); memcpy(&t, q, sizeof q); return t; }
  Bvh bvh; bool sign; std::vector<F3> en, vn; std::vector<int> vi;  // all in bvh order
  struct D3 { double x, y, z; D3(double a, double b, double c) : x(a), y(b), z(c) {} D3(F3 f) : x(f.x), y(f.y), z(f.z) {} D3 operator-(D3 o) const { return {x - o.x, y - o.y, z - o.z}; } D3 cross(D3 o) const { return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x}; } double dot(D3 o) const { return x * o.x + y * o.y + z * o.z; } F3 unit() const { double l = std::sqrt(dot(*this)); return l > 0 ? F3{float(x / l), float(y / l), float(z / l)} : F3{0, 0, 0}; } };
  // T lists the triangles of this part; w maps every vertex to the first one at the same place
  MeshPart(const float* V, const std::vector<int>& w, const std::vector<u32>& T, bool s, double eps) : sign(s) {
    const int nv = (int)w.size(), nt = (int)(T.size() / 3);
    auto P = [&](u32 i) { return F3{V[3 * i], V[3 * i + 1], V[3 * i + 2]}; }; std::vector<F3> a, b; std::vector<int> id, thin; for (int i = 0; i < nt; i++) { F3 p = P(T[3 * i]), q = P(T[3 * i + 1]), r = P(T[3 * i + 2]); D3 x = D3(q) - p, y = D3(r) - p, z = D3(r) - q, c = x.cross(y); double m = std::max(x.dot(x), std::max(y.dot(y), z.dot(z))); if (!(c.dot(c) > eps * eps * m)) { if (m > 0) thin.push_back(i); continue; }   // flat to within rounding: its direction means nothing
      a.push_back(lo(p, lo(q, r))); b.push_back(hi(p, hi(q, r))); id.push_back(i); }
    bvh.build(a, b, 4); int n = count = (int)id.size(); four.assign((n + 3) / 4, {}); en.resize(3 * (size_t)n); vi.resize(3 * (size_t)n); vn.assign(nv, {0, 0, 0}); std::unordered_map<u64, F3> edge; edge.reserve(n * 3); auto key = [](int i, int j) { return i < j ? (u64)i << 32 | (u32)j : (u64)j << 32 | (u32)i; };
    for (int i = 0; i < n; i++) {
      const u32* t = &T[3 * (size_t)id[bvh.order[i]]]; D3 p[3] = {P(t[0]), P(t[1]), P(t[2])}, e[3] = {p[1] - p[0], p[2] - p[1], p[0] - p[2]}, c = e[0].cross(p[2] - p[0]); double l = std::sqrt(c.dot(c)); D3 u{c.x / l, c.y / l, c.z / l}; auto inv = [](D3 d) { double q = d.dot(d); return q > 0 ? float(1 / q) : 0.f; }; auto f = [](D3 d) { return F3{(float)d.x, (float)d.y, (float)d.z}; };
      const Tri own = {f(p[0]), f(e[0]), f(e[1]), f(u), e[0].cross(u).unit(), e[1].cross(u).unit(), e[2].cross(u).unit(), inv(e[0]), inv(e[1]), inv(e[2])}; { float q[24]; memcpy(q, &own, sizeof q); for (int k = 0; k < 24; k++) four[i / 4].f[k][i % 4] = q[k]; }
      for (int k = 0; k < 3; k++) { int v = vi[3 * i + k] = w[t[k]]; D3 q = e[k], r = p[k] - p[(k + 2) % 3]; double g = std::atan2(l, -q.dot(r)); vn[v] = vn[v] + own.n * (float)g; if (sign) { F3& h = edge.emplace(key(w[t[k]], w[t[(k + 1) % 3]]), F3{0, 0, 0}).first->second; h = h + own.n; } }
    }
    // edges joined by collapsed triangles are one edge; share their normals, and give the middle vertex the face across the long edge
    if (sign && !thin.empty()) {
      std::unordered_map<u64, u64> up; std::function<u64(u64)> root = [&](u64 k) { while (up[k] != k) k = up[k] = up[up[k]]; return k; }; for (int i : thin) { u64 k[3]; for (int j = 0; j < 3; j++) { k[j] = key(w[T[3 * i + j]], w[T[3 * i + (j + 1) % 3]]); up.emplace(k[j], k[j]); } up[root(k[1])] = root(k[0]); up[root(k[2])] = root(k[0]); }
      std::unordered_map<u64, F3> sum; for (auto& u : up) { auto e = edge.find(u.first); if (e != edge.end()) { F3& q = sum.emplace(root(u.first), F3{0, 0, 0}).first->second; q = q + e->second; } }
      for (int i : thin) { int m = 0; float best = -1; for (int j = 0; j < 3; j++) { float l = len(P(T[3 * i + j]) - P(T[3 * i + (j + 1) % 3])); if (l > best) { best = l; m = j; } } auto e = edge.find(key(w[T[3 * i + m]], w[T[3 * i + (m + 1) % 3]])); if (e != edge.end()) { F3& q = vn[w[T[3 * i + (m + 2) % 3]]]; q = q + unit(e->second) * 3.14159265f; } }
      for (auto& u : up) { auto q = sum.find(root(u.first)); auto e = edge.find(u.first); if (e != edge.end() && q != sum.end()) e->second = q->second; }
    }
    if (sign) for (int i = 0; i < n; i++) for (int k = 0; k < 3; k++) en[3 * i + k] = edge[key(vi[3 * i + k], vi[3 * i + (k + 1) % 3])];
  }
  // squared distance from p to triangle i; reg: 0 face, 1-3 edge k-1, 4-6 vertex k-4; v = p - nearest point
  float near(int i, F3 p, int& reg, F3& v) const {
    const Tri t = tri(i); F3 q[3] = {p - t.a, p - t.a - t.e0, p - t.a - t.e0 - t.e1}; if (dot(t.m0, q[0]) <= 0 && dot(t.m1, q[1]) <= 0 && dot(t.m2, q[2]) <= 0) { float h = dot(t.n, q[0]); reg = 0; v = t.n * h; return h * h; }
    F3 e[3] = {t.e0, t.e1, (t.e0 + t.e1) * -1.f}; float iv[3] = {t.i0, t.i1, t.i2}, best = INFINITY; for (int k = 0; k < 3; k++) { float s = dot(e[k], q[k]) * iv[k]; F3 u = s <= 0 ? q[k] : s >= 1 ? q[(k + 1) % 3] : q[k] - e[k] * s; float d = dot(u, u); if (d < best) { best = d; v = u; reg = s <= 0 ? 4 + k : s >= 1 ? 4 + (k + 1) % 3 : 1 + k; } } return best;
  }
  // node count, triangle count, first word of nodes, triangles and vertex normals (from the start of this part); then those. 39 words per triangle; the last three are normals for shading, averaged over neighbours within 35 degrees.
  void pack(std::vector<u32>& w) const {
    size_t o = w.size(); w.resize(o + 5); w[o] = (u32)bvh.t.size(); w[o + 1] = (u32)count; w[o + 2] = 5; bvh.pack(w); w[o + 3] = (u32)(w.size() - o); std::unordered_map<int, u32> id; std::vector<F3> used; std::vector<std::vector<std::pair<int, float>>> at(vn.size()); std::vector<Tri> tri(count); for (int i = 0; i < count; i++) tri[i] = this->tri(i); auto turn = [&](size_t i, int k) { F3 e[3] = {tri[i].e0, tri[i].e1, (tri[i].e0 + tri[i].e1) * -1.f}, a = e[k], b = e[(k + 2) % 3] * -1.f; return std::atan2(len(cross(a, b)), dot(a, b)); };
    for (size_t i = 0; i < tri.size(); i++) for (int k = 0; k < 3; k++) if (at[vi[3 * i + k]].size() < 400) at[vi[3 * i + k]].push_back({(int)i, turn(i, k)});
    for (size_t i = 0; i < tri.size(); i++) { const Tri& t = tri[i]; for (F3 f : {t.a, t.e0, t.e1, t.n, t.m0, t.m1, t.m2}) put3(w, f); for (float f : {t.i0, t.i1, t.i2}) w.push_back(word(f)); for (int k = 0; k < 3; k++) put3(w, en[3 * i + k]); for (int k = 0; k < 3; k++) { auto q = id.emplace(vi[3 * i + k], (u32)used.size()); if (q.second) used.push_back(vn[vi[3 * i + k]]); w.push_back(q.first->second); } for (int k = 0; k < 3; k++) { F3 u{0, 0, 0}; for (auto& q : at[vi[3 * i + k]]) if (dot(tri[q.first].n, t.n) > .82f) u = u + tri[q.first].n * q.second; w.push_back(oct(len(u) > 0 ? u : t.n)); } }
    w[o + 4] = (u32)(w.size() - o); for (F3 f : used) put3(w, f);
  }
  bool inside(int t, int k, F3 u) const { return dot(u, k == 0 ? F3{four[t / 4].f[9][t % 4], four[t / 4].f[10][t % 4], four[t / 4].f[11][t % 4]} : k < 4 ? en[3 * t + k - 1] : vn[vi[3 * t + k - 4]]) < 0; }
  // the same squared distance to four triangles at once, without branches
  static V4 near4(const Tri4& t, F3 p) {
    auto g = [&](int k) { return get4(t.f[k]); }; const V4 o = all4(0), one = all4(1), ax = g(3), ay = g(4), az = g(5), bx = g(6), by = g(7), bz = g(8), x0 = all4(p.x) - g(0), y0 = all4(p.y) - g(1), z0 = all4(p.z) - g(2), x1 = x0 - ax, y1 = y0 - ay, z1 = z0 - az, x2 = x1 - bx, y2 = y1 - by, z2 = z1 - bz;
    auto edge = [&](V4 x, V4 y, V4 z, V4 a, V4 b, V4 c, V4 iv) { V4 s = min4(max4((x * a + y * b + z * c) * iv, o), one), u = x - a * s, v = y - b * s, w = z - c * s; return u * u + v * v + w * w; };
    V4 d = min4(min4(edge(x0, y0, z0, ax, ay, az, g(21)), edge(x1, y1, z1, bx, by, bz, g(22))), edge(x2, y2, z2, o - ax - bx, o - ay - by, o - az - bz, g(23))), h = g(9) * x0 + g(10) * y0 + g(11) * z0, s = max4(max4(g(12) * x0 + g(13) * y0 + g(14) * z0, g(15) * x1 + g(16) * y1 + g(17) * z1), g(18) * x2 + g(19) * y2 + g(20) * z2); return s <= o ? h * h : d;
  }
  float one(F3 p, int& last) const {
    F3 v; int g, bi = last; float best = near(last, p, g, v); bool in = sign && inside(bi, g, v);
    bvh.nearest4(p, [&] { return best; }, [&](int i, int e) { V4 q = near4(four[i / 4], p); for (int k = 0; i + k < e; k++) if (q[k] <= best * 1.000002f) { const int t = i + k; if (t == last) continue; float d = near(t, p, g, v); if (d < best * .999999f) { best = d; bi = t; in = sign && inside(t, g, v); } else if (sign && !in && d <= best * 1.000001f && inside(t, g, v)) in = true; } }); last = bi; float d = std::sqrt(best); return in ? -d : d;   // at equal distance (bodies in contact) inside wins
  }
  void eval(const float* x, const float* y, const float* z, float* r, int n) const { if (!count) { for (int i = 0; i < n; i++) r[i] = INFINITY; return; } int last = 0; for (int i = 0; i < n; i++) r[i] = one({x[i], y[i], z[i]}, last); }
};

// A mesh as the union of its bodies. Bodies whose boxes touch are kept in separate parts, so one that pokes into another cannot flip its sign.
struct MeshLeaf : DistanceLeaf {
  std::vector<std::unique_ptr<MeshPart>> parts;
  Kind kind() const override { return parts[0]->sign ? MESH : SHEET; }
  bool pack(std::vector<u32>& w) const override { size_t o = w.size(); w.resize(o + 1 + parts.size()); w[o] = (u32)parts.size(); for (size_t i = 0; i < parts.size(); i++) { w[o + 1 + i] = (u32)(w.size() - o); parts[i]->pack(w); } return true; }
  bool extent(float* b) const override { F3 l{INFINITY, INFINITY, INFINITY}, h{-INFINITY, -INFINITY, -INFINITY}; for (auto& p : parts) if (p->count) { l = lo(l, p->bvh.t[0].lo); h = hi(h, p->bvh.t[0].hi); } b[0] = l.x; b[1] = l.y; b[2] = l.z; b[3] = h.x; b[4] = h.y; b[5] = h.z; return l.x <= h.x; }
  MeshLeaf(const float* V, int nv, const u32* T, int nt, bool sign) {
    std::vector<int> w(nv); { struct H { size_t operator()(const F3& f) const { u32 k[3]; memcpy(k, &f, 12); return (k[0] * 73856093ull) ^ (k[1] * 19349663ull) ^ (k[2] * 83492791ull) ^ (u64(k[0]) << 32); } }; struct E { bool operator()(const F3& a, const F3& b) const { return a.x == b.x && a.y == b.y && a.z == b.z; } }; std::unordered_map<F3, int, H, E> m; m.reserve(nv * 2); for (int i = 0; i < nv; i++) w[i] = m.emplace(F3{V[3 * i] + 0.f, V[3 * i + 1] + 0.f, V[3 * i + 2] + 0.f}, i).first->second; }
    double R = 0; for (int i = 0; i < 3 * nv; i++) R = std::max(R, (double)std::fabs(V[i])); std::vector<std::vector<u32>> layer(1);
    if (sign && nt) {
      std::vector<int> p(nv); for (int i = 0; i < nv; i++) p[i] = i; auto root = [&](int i) { while (p[i] != i) i = p[i] = p[p[i]]; return i; }; for (int t = 0; t < nt; t++) { int a = root(w[T[3 * t]]); p[root(w[T[3 * t + 1]])] = a; p[root(w[T[3 * t + 2]])] = a; }
      struct Body { F3 lo{INFINITY, INFINITY, INFINITY}, hi{-INFINITY, -INFINITY, -INFINITY}; double vol = 0, area = 0; F3 at{}; int layer = -1, of = -1; bool flat = false; }; std::vector<Body> B; std::vector<int> id(nv, -1), tb(nt);
      for (int t = 0; t < nt; t++) { int r0 = root(w[T[3 * t]]); if (id[r0] < 0) { id[r0] = (int)B.size(); B.push_back({}); } Body& b = B[tb[t] = id[r0]]; F3 q[3]; for (int k = 0; k < 3; k++) { const float* f = V + 3 * (size_t)T[3 * t + k]; q[k] = {f[0], f[1], f[2]}; b.lo = lo(b.lo, q[k]); b.hi = hi(b.hi, q[k]); } if (b.area == 0) b.at = q[0]; MeshPart::D3 x = MeshPart::D3(q[0]) - b.at, y = MeshPart::D3(q[1]) - b.at, z = MeshPart::D3(q[2]) - b.at, c = (y - x).cross(z - x); b.vol += x.dot(y.cross(z)); b.area += std::sqrt(c.dot(c)) + 1e-300; }
      // Crumbs without thickness have no inside: rounding decides which way they point, and one that points the wrong way would fill all of space.
      bool some = false; for (auto& b : B) { b.flat = std::fabs(b.vol) < 1e-6 * R * b.area; some |= !b.flat; } if (!some) for (auto& b : B) b.flat = false;
      int n = (int)B.size(); auto meet = [](const Body& a, const Body& b) { return a.lo.x <= b.hi.x && b.lo.x <= a.hi.x && a.lo.y <= b.hi.y && b.lo.y <= a.hi.y && a.lo.z <= b.hi.z && b.lo.z <= a.hi.z; }; auto holds = [](const Body& a, const Body& b) { return a.lo.x <= b.lo.x && b.hi.x <= a.hi.x && a.lo.y <= b.lo.y && b.hi.y <= a.hi.y && a.lo.z <= b.lo.z && b.hi.z <= a.hi.z; };
      if (n > 1 && n <= 20000) {
        for (auto& b : B) if (b.vol < 0 && !b.flat) for (int j = 0; j < n; j++) if (B[j].vol > 0 && !B[j].flat && holds(B[j], b) && (b.of < 0 || B[j].vol < B[b.of].vol)) b.of = j;   // a cavity belongs to the body around it
        for (int i = 0; i < n; i++) if (B[i].of < 0 && !B[i].flat) { std::vector<u8> used(layer.size() + 1, 0); for (int j = 0; j < i; j++) if (B[j].of < 0 && !B[j].flat && meet(B[i], B[j])) used[B[j].layer] = 1; int l = 0; while (used[l]) l++; B[i].layer = l; if (l == (int)layer.size()) layer.push_back({}); } for (auto& b : B) if (b.of >= 0) b.layer = B[b.of].layer;
        for (int t = 0; t < nt; t++) if (!B[tb[t]].flat) layer[B[tb[t]].layer].insert(layer[B[tb[t]].layer].end(), T + 3 * (size_t)t, T + 3 * (size_t)t + 3);
      } else layer[0].assign(T, T + 3 * (size_t)nt);
    } else layer[0].assign(T, T + 3 * (size_t)nt);
    parts.resize(layer.size()); parallel(layer.size(), [&](size_t i, int) { parts[i] = std::make_unique<MeshPart>(V, w, layer[i], sign, 1e-6 * R); });
  }
  void eval(const float* x, const float* y, const float* z, float* r, int n, int) const override {
    parts[0]->eval(x, y, z, r, n); if (parts.size() == 1) return; F3 a{INFINITY, INFINITY, INFINITY}, b{-INFINITY, -INFINITY, -INFINITY}; for (int i = 0; i < n; i++) { F3 p{x[i], y[i], z[i]}; a = lo(a, p); b = hi(b, p); } float q[BATCH];
    for (size_t k = 1; k < parts.size(); k++) { auto& t = parts[k]->bvh.t[0]; float m = r[0]; for (int i = 1; i < n; i++) m = std::max(m, r[i]); auto g = [](float l, float h, float a, float b) { return std::max(std::max(l - b, a - h), 0.f); }; float u = g(t.lo.x, t.hi.x, a.x, b.x), v = g(t.lo.y, t.hi.y, a.y, b.y), w = g(t.lo.z, t.hi.z, a.z, b.z); if (u * u + v * v + w * w > 0 && u * u + v * v + w * w >= std::max(m, 0.f) * std::max(m, 0.f)) continue; parts[k]->eval(x, y, z, q, n); for (int i = 0; i < n; i++) r[i] = std::min(r[i], q[i]); }
  }
};

// Hands scattered points over in small groups of neighbours, so that one search serves a whole group. f(x, y, z, r, n, low, high) answers for at most G points,
// or returns false to get them again in two halves; single points must be answered.
constexpr int G = 32;
template <class F> void grouped(const float* x, const float* y, const float* z, float* r, int n, F f) {
  float X[BATCH], Y[BATCH], Z[BATCH], q[G]; int id[BATCH]; struct J { int s, e; bool cut; } st[BATCH + 1]; int k = 0; for (int i = 0; i < n; i++) id[i] = i; st[k++] = {0, n, false};
  while (k) {
    J j = st[--k]; const int m = j.e - j.s; F3 a{INFINITY, INFINITY, INFINITY}, b{-INFINITY, -INFINITY, -INFINITY}; for (int i = j.s; i < j.e; i++) { F3 p{x[id[i]], y[id[i]], z[id[i]]}; a = lo(a, p); b = hi(b, p); } F3 d = b - a; const bool fine = std::isfinite(d.x + d.y + d.z);
    if (m == 1 || (m <= G && fine && !j.cut)) { for (int i = 0; i < m; i++) { X[i] = x[id[j.s + i]]; Y[i] = y[id[j.s + i]]; Z[i] = z[id[j.s + i]]; } if (f(X, Y, Z, q, m, a, b)) { for (int i = 0; i < m; i++) r[id[j.s + i]] = q[i]; continue; } }
    int mid = (j.s + j.e) / 2; if (fine) { const float* c = d.x >= d.y && d.x >= d.z ? x : d.y >= d.z ? y : z; const float o = c == x ? (a.x + b.x) * .5f : c == y ? (a.y + b.y) * .5f : (a.z + b.z) * .5f; int g = int(std::partition(id + j.s, id + j.e, [&](int i) { return c[i] <= o; }) - id); if (g > j.s && g < j.e) mid = g; }
    st[k++] = {mid, j.e, false}; st[k++] = {j.s, mid, false};
  }
}
inline float gap2(F3 a, F3 b, F3 l, F3 h) { float u = std::max(std::max(l.x - b.x, a.x - h.x), 0.f), v = std::max(std::max(l.y - b.y, a.y - h.y), 0.f), w = std::max(std::max(l.z - b.z, a.z - h.z), 0.f); return u * u + v * v + w * w; }   // between two boxes, squared

// Beams with round, hemispherical or flat ends and linearly varying radius
struct BeamLeaf : DistanceLeaf {
  Kind kind() const override { return BEAMS; }
  bool pack(std::vector<u32>& w) const override { size_t o = w.size(); w.resize(o + 2); w[o] = (u32)b.size(); bvh.pack(w); w[o + 1] = (u32)(w.size() - o); for (auto& k : b) { put3(w, k.a); put3(w, k.d); for (float f : {k.l, k.r1, k.r2, k.s, k.c}) w.push_back(word(f)); w.push_back(k.cap1 | (u32)k.cap2 << 8); } return true; }   // 12 words per beam
  bool extent(float* q) const override { if (b.empty()) return false; F3 l = bvh.t[0].lo, h = bvh.t[0].hi; q[0] = l.x; q[1] = l.y; q[2] = l.z; q[3] = h.x; q[4] = h.y; q[5] = h.z; return true; }
  Bvh bvh; struct B { F3 a, d; float l, r1, r2, s, c; u8 cap1, cap2; }; std::vector<B> b;
  BeamLeaf(const float* V, const u32* E, int n, const float* R, const u8* C) { std::vector<F3> l, h; std::vector<B> t(n); for (int i = 0; i < n; i++) { F3 p{V[3 * E[2 * i]], V[3 * E[2 * i] + 1], V[3 * E[2 * i] + 2]}, q{V[3 * E[2 * i + 1]], V[3 * E[2 * i + 1] + 1], V[3 * E[2 * i + 1] + 2]}; float r1 = R[2 * i], r2 = R[2 * i + 1], L = len(q - p); B& k = t[i]; k = {p, unit(q - p), L, r1, r2, 0, 1, C ? C[2 * i] : u8(0), C ? C[2 * i + 1] : u8(0)}; if (L > std::fabs(r1 - r2)) { k.s = (r1 - r2) / L; k.c = std::sqrt(1 - k.s * k.s); } l.push_back(lo(p + F3{-r1, -r1, -r1}, q + F3{-r2, -r2, -r2})); h.push_back(hi(p + F3{r1, r1, r1}, q + F3{r2, r2, r2})); } bvh.build(l, h, 3); b.resize(n); for (int i = 0; i < n; i++) b[i] = t[bvh.order[i]]; }
  static float dist(const B& k, F3 p) { F3 v = p - k.a; float y = dot(v, k.d), x = std::sqrt(std::max(0.f, dot(v, v) - y * y)), u = y - x * k.s / k.c, d; if (k.l <= std::fabs(k.r1 - k.r2)) return k.r1 > k.r2 ? len(v) - k.r1 : len(v - k.d * k.l) - k.r2; if (u <= 0) d = std::sqrt(x * x + y * y) - k.r1; else if (u >= k.l) d = std::sqrt(x * x + (y - k.l) * (y - k.l)) - k.r2; else d = x * k.c + y * k.s - k.r1; if (k.cap1 == 3) d = std::max(d, -y); if (k.cap2 == 3) d = std::max(d, y - k.l); return d; }
  // the same for many points and one beam, without branches; keeps the smaller of it and r
  static void distAll(const B& k, const float* X, const float* Y, const float* Z, float* r, int n) {
    if (k.l <= std::fabs(k.r1 - k.r2) || k.cap1 == 3 || k.cap2 == 3) { for (int i = 0; i < n; i++) r[i] = std::min(r[i], dist(k, {X[i], Y[i], Z[i]})); return; } const F3 a = k.a, d = k.d; const float l = k.l, r1 = k.r1, r2 = k.r2, S = k.s, C = k.c, sc = S / C;
    FK_VEC for (int i = 0; i < n; i++) { float u = X[i] - a.x, v = Y[i] - a.y, w = Z[i] - a.z, y = u * d.x + v * d.y + w * d.z, xx = u * u + v * v + w * w - y * y; xx = xx > 0 ? xx : 0.f; float x = std::sqrt(xx), t = y - x * sc, e = y - l, f = std::sqrt(xx + y * y) - r1, g = std::sqrt(xx + e * e) - r2, q = x * C + y * S - r1; q = t <= 0 ? f : q; q = t >= l ? g : q; r[i] = q < r[i] ? q : r[i]; }
  }
  float one(F3 p, int& last) const { float d = dist(b[last], p); bvh.nearest(p, [&] { return d > 0 ? d * d : 0.f; }, [&](int t) { float q = dist(b[t], p); if (q < d) { d = q; last = t; } }); return d; }
  void eval(const float* x, const float* y, const float* z, float* r, int n, int) const override {
    if (b.empty()) { for (int i = 0; i < n; i++) r[i] = INFINITY; return; } int last = 0;
    grouped(x, y, z, r, n, [&](const float* X, const float* Y, const float* Z, float* q, int m, F3 lw, F3 up) {
      if (m < 4) { for (int i = 0; i < m; i++) q[i] = one({X[i], Y[i], Z[i]}, last); return true; }
      constexpr int K = 128; int id[K], k = 0, st[96], s = 0; one((lw + up) * .5f, last); for (int i = 0; i < m; i++) q[i] = INFINITY; distAll(b[last], X, Y, Z, q, m); float lim = 0; for (int i = 0; i < m; i++) lim = std::max(lim, q[i]); lim = lim * lim * 1.00001f + 1e-30f; const int most = m > 8 ? std::min(K, 24 + 1024 / m) : K;
      st[s++] = 0; while (s) { const auto& t = bvh.t[st[--s]]; if (gap2(lw, up, t.lo, t.hi) > lim) continue; if (!t.n) { st[s++] = t.l; st[s++] = t.l + 1; continue; } for (int i = t.l; i < t.l + t.n; i++) if (i != last) { if (k == most) return false; id[k++] = i; } }
      for (int t = 0; t < k; t++) distAll(b[id[t]], X, Y, Z, q, m); return true;
    });
  }
};

// functionfromimage3d: channels 0-2 colour, 3 red, 4 green, 5 blue, 6 alpha
// Samples of an image: from PNG files as 16-bit numbers, which hold every bit depth exactly, otherwise as given
struct Texels { std::vector<float> f; std::vector<u16> q; size_t size() const { return q.empty() ? f.size() : q.size(); } float operator[](size_t i) const { return q.empty() ? f[i] : float(q[i]) * (1 / 65535.f); } };
struct ImageLeaf : Leaf {
  int w, h, d, ch; Texels v; bool nearest; int tile[3]; float off, scale;
  float at(int i, int j, int k, int c) const { return v[(((size_t)k * h + j) * w + i) * ch + c]; }
  static float wrap(float s, int m) { return m == 0 ? s - std::floor(s) : m == 1 ? 1 - std::fabs(s - 2 * std::floor(s / 2) - 1) : std::min(1.f, std::max(0.f, s)); }
  static int idx(int i, int n, int m) { if (i >= 0 && i < n) return i; if (m == 0) return (i % n + n) % n; return i < 0 ? 0 : n - 1; }
  int channel(int o) const { int c = o < 3 ? o : o - 3; if (ch < 3) return o == 6 ? (ch == 2 ? 1 : -1) : 0; return c >= ch ? -1 : c; }   // -1: always 1
  void eval(const float* x, const float* y, const float* z, float* r, int n, int o) const override {
    int c = channel(o);
    for (int i = 0; i < n; i++) { if (c < 0) { r[i] = 1; continue; } float u = wrap(x[i], tile[0]) * w - .5f, t = wrap(y[i], tile[1]) * h - .5f, s = wrap(z[i], tile[2]) * d - .5f, q; if (nearest) q = at(idx((int)std::ceil(u - .5f), w, 2), idx((int)std::ceil(t - .5f), h, 2), idx((int)std::ceil(s - .5f), d, 2), c); else { float fu = std::floor(u), ft = std::floor(t), fs = std::floor(s); int a = (int)fu, b = (int)ft, e = (int)fs; q = 0; for (int k = 0; k < 8; k++) q += (k & 1 ? u - fu : 1 - u + fu) * (k & 2 ? t - ft : 1 - t + ft) * (k & 4 ? s - fs : 1 - s + fs) * at(idx(a + (k & 1), w, tile[0]), idx(b + (k >> 1 & 1), h, tile[1]), idx(e + (k >> 2), d, tile[2]), c); } r[i] = q * scale + off; }
  }
  // Smallest and largest texel of cells of 2, 4, 8 ... texels, each pair in one word as 16-bit fractions of lo0 .. lo0 + span; level k starts at start[k].
  std::vector<u32> range; std::vector<u32> start; float lo0 = 0, span = 1;
  static int size(int n, int k) { return ((n - 1) >> k) + 1; }
  void prepare() {
    float a = INFINITY, b = -INFINITY; for (size_t i = 0; i < v.size(); i++) { float f = v[i]; a = std::min(a, f); b = std::max(b, f); } lo0 = a; span = b > a ? b - a : 1; range.clear(); start.assign(1, 0);
    auto low = [&](float f) { return (u32)std::max(0.f, std::floor((f - lo0) / span * 65535.f - .01f)); }; auto top = [&](float f) { return (u32)std::min(65535.f, std::ceil((f - lo0) / span * 65535.f + .01f)); };
    for (int k = 1; k == 1 || size(w, k - 1) > 1 || size(h, k - 1) > 1 || size(d, k - 1) > 1; k++) {
      int W = size(w, k), H = size(h, k), D = size(d, k), pw = size(w, k - 1), ph = size(h, k - 1), pd = size(d, k - 1); size_t o = range.size(), p = start.back(); start.push_back((u32)o); range.resize(o + (size_t)W * H * D * ch);
      parallel(D, [&](size_t z, int) { for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) for (int c = 0; c < ch; c++) { u32 l = 65535, m = 0; for (int q = 0; q < 8; q++) { int i = 2 * x + (q & 1), j = 2 * y + (q >> 1 & 1), e = 2 * (int)z + (q >> 2); if (i >= pw || j >= ph || e >= pd) continue; if (k == 1) { float f = at(i, j, e, c); l = std::min(l, low(f)); m = std::max(m, top(f)); } else { u32 g = range[p + (((size_t)e * ph + j) * pw + i) * ch + c]; l = std::min(l, g & 65535); m = std::max(m, g >> 16); } } range[o + (((size_t)z * H + y) * W + x) * ch + c] = l | m << 16; } });
    }
  }
  Iv bound(Iv x, Iv y, Iv z, int o) const override {
    int c = channel(o); if (c < 0) return {1, 1}; if (range.empty()) return ALL; Iv q[3] = {x, y, z}; const int n[3] = {w, h, d}; int a[3], b[3];
    for (int i = 0; i < 3; i++) { double l = q[i].lo, m = q[i].hi; if (!(l == l && m == m)) return ALL; if (tile[i] != 2 && !(l >= 0 && m <= 1)) { a[i] = 0; b[i] = n[i] - 1; continue; } l = std::min(1., std::max(0., l)) * n[i] - .5; m = std::min(1., std::max(0., m)) * n[i] - .5; if (tile[i] == 0 && (l < 0 || m > n[i] - 1)) { a[i] = 0; b[i] = n[i] - 1; continue; } a[i] = std::min(n[i] - 1, std::max(0, (int)std::floor(l - 1e-4))); b[i] = std::min(n[i] - 1, std::max(0, (int)std::floor(m + 1e-4) + 1)); }
    int k = 1; while ((b[0] >> k) - (a[0] >> k) > 1 || (b[1] >> k) - (a[1] >> k) > 1 || (b[2] >> k) - (a[2] >> k) > 1) k++; int W = size(w, k), H = size(h, k); u32 l = 65535, m = 0; for (int e = a[2] >> k; e <= b[2] >> k; e++) for (int j = a[1] >> k; j <= b[1] >> k; j++) for (int i = a[0] >> k; i <= b[0] >> k; i++) { u32 g = range[start[k] + (((size_t)e * H + j) * W + i) * ch + c]; l = std::min(l, g & 65535); m = std::max(m, g >> 16); }
    double u = (lo0 + span * (double)l / 65535) * scale + off, t = (lo0 + span * (double)m / 65535) * scale + off, e = 1e-6 * (std::fabs(u) + std::fabs(t)); return {std::min(u, t) - e, std::max(u, t) + e};
  }
  Kind kind() const override { return IMAGE; }
  // 14 numbers, then the start of each level (from the start of the image), then the texels as 16-bit fractions, two per word, then the ranges
  bool pack(std::vector<u32>& p) const override {
    u32 L = (u32)start.size(); for (u32 u : {(u32)w, (u32)h, (u32)d, (u32)ch, (u32)tile[0], (u32)tile[1], (u32)tile[2], (u32)nearest, word(off), word(scale), word(lo0), word(span), L, 14 + L}) p.push_back(u); size_t s = p.size(); p.resize(s + L); size_t nt = (v.size() + 1) / 2, r0 = 14 + L + nt; for (u32 k = 0; k < L; k++) p[s + k] = (u32)(r0 + start[k]);
    size_t q = p.size(); p.resize(q + nt); for (size_t i = 0; i < v.size(); i++) p[q + i / 2] |= (u32)std::lround((v[i] - lo0) / span * 65535.f) << (i & 1 ? 16 : 0); p.insert(p.end(), range.begin(), range.end()); return true;
  }
};

// bs_query from the exact BRep engine, or any function with the same arguments
struct BrepLeaf : DistanceLeaf {
  using Q = void (*)(void*, int64_t, const double*, double*, double*, int*, double*, int, int); Q f; void* h; BrepLeaf(Q q, void* p) : f(q), h(p) {}
  void eval(const float* x, const float* y, const float* z, float* r, int n, int) const override { double p[3 * BATCH] = {}, d[BATCH]; for (int i = 0; i < n; i++) { p[3 * i] = x[i]; p[3 * i + 1] = y[i]; p[3 * i + 2] = z[i]; } f(h, n, p, d, nullptr, nullptr, nullptr, 1, 1); for (int i = 0; i < n; i++) r[i] = (float)d[i]; }
};
// one source inside a box and another outside of it: bricks cover the neighbourhood of a part, the mesh the rest
struct BoxedLeaf : DistanceLeaf {
  std::shared_ptr<Leaf> in, out; F3 a, b;
  void eval(const float* x, const float* y, const float* z, float* r, int n, int c) const override { int id[BATCH], k = 0; float X[BATCH], Y[BATCH], Z[BATCH], q[BATCH]; for (int i = 0; i < n; i++) if (!(x[i] >= a.x && x[i] <= b.x && y[i] >= a.y && y[i] <= b.y && z[i] >= a.z && z[i] <= b.z)) { X[k] = x[i]; Y[k] = y[i]; Z[k] = z[i]; id[k++] = i; } if (k < n) in->eval(x, y, z, r, n, c); if (k) { out->eval(X, Y, Z, q, k, c); for (int i = 0; i < k; i++) r[id[i]] = q[i]; } }
};
}  // namespace fk
