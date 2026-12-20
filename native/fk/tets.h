// Fills a field with tetrahedra: isosurface stuffing (Labelle and Shewchuk 2007) on a body-centred cubic lattice.
//   * The lattice has a point at every corner (C) and in the middle (M) of every cell. A tetrahedron joins two neighbouring middles with one edge of the face between them.
//   * A lattice point close to the surface moves onto it; what is left is cut by fixed patterns. So every element comes from a finite set of shapes with bounded angles.
//   * Inside, cells merge to twice, four and eight times the size, with patterns that fit together.
//   * Moving points onto the surface can pinch it to a point or line. Points where that happens stay where they are, and the cuts keep their distance instead. In the end all points could
//     do that, and then the surface is that of marching tetrahedra, a manifold; so the search ends, and the boundary of the result is one.
//   * After that the points slide onto sharp edges and corners and into better places, but only as far as every element keeps its quality.
#pragma once
#include <chrono>
#include <map>
#include <unordered_map>
#include "cross.h"
#include "surface.h"
namespace fk {
constexpr double WARP_L = .24999, WARP_S = .41189;   // how close to a point, along long and short edges, the surface may come before the point moves
// Smallest sine among the six angles between faces; negative when the element is inside out
inline double grade(D3 a, D3 b, D3 c, D3 d) {
  const D3 ab = b - a, ac = c - a, ad = d - a, bc = c - b, bd = d - b, cd = d - c, na = cross(bc, bd), nb = cross(ad, ac), nc = cross(ab, ad), nd = cross(ac, ab); const double v = dot(ab, cross(ac, ad)), A = dot(na, na), B = dot(nb, nb), C = dot(nc, nc), D = dot(nd, nd);
  // the edge ab lies between the faces opposite c and d, and so on
  const double m = std::max({C * D / std::max(dot(ab, ab), 1e-300), B * D / std::max(dot(ac, ac), 1e-300), B * C / std::max(dot(ad, ad), 1e-300), A * D / std::max(dot(bc, bc), 1e-300), A * C / std::max(dot(bd, bd), 1e-300), A * B / std::max(dot(cd, cd), 1e-300)}); return m > 0 ? v / std::sqrt(m) : 0;
}

struct Tets {
  // T == nullptr: random signs and cuts instead of a field, for tests; with odd seeds around a solid ball
  static constexpr int S = 8, NV = 2 * S * S * S, NE = 14, KEYS = NV + S * S * S * NE;   // cells along a block, its lattice points, edges per cell, and all its points with those on edges
  enum { OUT, IN, ON };
  struct Block { int x, y, z; bool full = false; std::shared_ptr<Tape> t; std::vector<float> f, at; std::vector<u8> s, way, held, level; std::array<u64, S * S * S * NE / 64> cut{}; std::array<u16, S * S * S * NE / 64> below{}; std::vector<u16> zz; std::array<u64, KEYS / 64> use{}; std::array<u16, KEYS / 64> rank{}; u32 base = 0, count = 0; };
  const Tape* T; double a; bool sharp, coarse, quadratic; u64 seed; int nb[3], nc[3]; double org[3]; std::vector<Block> B; std::vector<int> grid;
  std::vector<D3> X; std::vector<u32> E, F, W; std::vector<u8> kind; size_t rounds = 0, held = 0, creases = 0, open = 0, corners = 0;   // points, elements, triangles of the surface, the element behind each of these times four plus the number of its corner on the other side; kind: 0 inside, 1 surface, 2 sharp edge, 3 corner

  // --- lattice
  struct P { int m, i, j, k; };   // m: 0 corner, 1 middle
  static int cell(int i, int j, int k) { return ((k & 7) * S + (j & 7)) * S + (i & 7); }
  int find(int i, int j, int k) const { return (unsigned)i < (unsigned)nc[0] && (unsigned)j < (unsigned)nc[1] && (unsigned)k < (unsigned)nc[2] ? grid[((size_t)(k >> 3) * nb[1] + (j >> 3)) * nb[0] + (i >> 3)] : -1; }
  D3 at(P p) const { double o = p.m ? .5 : 0; return {(org[0] + p.i + o) * a, (org[1] + p.j + o) * a, (org[2] + p.k + o) * a}; }
  int state(P p) const { int b = find(p.i, p.j, p.k); return b < 0 ? int(OUT) : B[b].full ? int(IN) : B[b].s[p.m * 512 + cell(p.i, p.j, p.k)]; }
  // the 14 edges at a point: 0-5 long (-x +x -y +y -z +z), 6-13 short. other: the far end; edge: the cell that owns it, its number there and whether p is its first end
  static P other(P p, int e) { if (e < 6) { int d = e & 1 ? 1 : -1; (e < 2 ? p.i : e < 4 ? p.j : p.k) += d; return p; } int q = e - 6, o = p.m ? 0 : -1; return {!p.m, p.i + (q & 1) + o, p.j + (q >> 1 & 1) + o, p.k + (q >> 2) + o}; }
  struct Edge { int i, j, k, e; bool first; };
  static Edge edge(P p, int e) { if (e < 6) { P o = e & 1 ? p : other(p, e); return {o.i, o.j, o.k, p.m * 3 + e / 2, bool(e & 1)}; } if (p.m) return {p.i, p.j, p.k, e, true}; P o = other(p, e); return {o.i, o.j, o.k, 6 + (7 - (e - 6)), false}; }
  static void ends(int i, int j, int k, int e, P& p, P& q) { if (e < 6) { p = {e / 3, i, j, k}; q = p; (e % 3 == 0 ? q.i : e % 3 == 1 ? q.j : q.k)++; } else { p = {1, i, j, k}; q = {0, i + ((e - 6) & 1), j + ((e - 6) >> 1 & 1), k + ((e - 6) >> 2)}; } }
  static bool bit(const u64* w, int i) { return w[i >> 6] >> (i & 63) & 1; }
  bool crossed(const Edge& e, double& t) const { int b = find(e.i, e.j, e.k); if (b < 0 || B[b].full) return false; int n = cell(e.i, e.j, e.k) * NE + e.e; const Block& q = B[b]; if (!bit(q.cut.data(), n)) return false; t = q.at[q.below[n >> 6] + __builtin_popcountll(q.cut[n >> 6] & ((1ull << (n & 63)) - 1))]; return true; }
  // --- points of the result, as block * KEYS + number
  u64 key(P p) const { return (u64)find(p.i, p.j, p.k) * KEYS + p.m * 512 + cell(p.i, p.j, p.k); }
  u64 key(P p, P q) const { int e = way(p, q); Edge d = edge(p, e); return (u64)find(d.i, d.j, d.k) * KEYS + NV + cell(d.i, d.j, d.k) * NE + d.e; }
  static int way(P p, P q) { if (p.m == q.m) { int d = q.i - p.i, e = q.j - p.j, f = q.k - p.k; return d ? (d > 0) : e ? 2 + (e > 0) : 4 + (f > 0); } int o = p.m ? 0 : 1; return 6 + (q.i - p.i + o) + 2 * (q.j - p.j + o) + 4 * (q.k - p.k + o); }
  D3 place(u64 k) const {
    const Block& b = B[k / KEYS]; int n = k % KEYS; if (n < NV) { P p{n >> 9, b.x * S + (n & 7), b.y * S + (n >> 3 & 7), b.z * S + (n >> 6 & 7)}; if (b.full || b.s[n] != ON) return at(p); int e = b.way[n]; double t = 0; Edge d = edge(p, e); crossed(d, t); D3 u = at(p), w = at(other(p, e)); return u + (w - u) * (d.first ? t : 1 - t); }
    n -= NV; int c = n / NE; P p, q; ends(b.x * S + (c & 7), b.y * S + (c >> 3 & 7), b.z * S + (c >> 6), n % NE, p, q); double t = b.at[b.below[n >> 6] + __builtin_popcountll(b.cut[n >> 6] & ((1ull << (n & 63)) - 1))], w = n % NE < 6 ? WARP_L : WARP_S; D3 u = at(p); return u + (at(q) - u) * std::clamp(t, w, 1 - w); }

  static u64 hash(u64 x) { x ^= x >> 31; x *= 0x7fb5d329728ea185ull; x ^= x >> 27; x *= 0x81dadef4bc2dd44dull; return x ^ x >> 33; }
  double noise(u64 k) const { return (hash(k * 0x9e3779b97f4a7c15ull + seed) >> 11) * 0x1p-53; }

  // 1. blocks that the surface may pass, each with the part of the graph that matters there; the others are all in or all out
  bool blocks(F3 blo, F3 bhi) {
    const double B0 = S * a; { double lo[3] = {blo.x, blo.y, blo.z}, hi[3] = {bhi.x, bhi.y, bhi.z}; for (int i = 0; i < 3; i++) { if (!(hi[i] > lo[i]) || !std::isfinite(hi[i] - lo[i])) return fail("the body has no finite bounds; give some with .bounded(lo, hi)"); double c = std::floor((lo[i] - 2.5 * a) / B0), n = std::ceil((hi[i] + 2.5 * a) / B0) - c; if (n > 4096) return fail("the elements are too small for the size of the body"); nb[i] = (int)n; nc[i] = nb[i] * S; org[i] = c * S; } }
    grid.assign((size_t)nb[0] * nb[1] * nb[2], -1); if (!T) { for (int z = 0, n = 0; z < nb[2]; z++) for (int y = 0; y < nb[1]; y++) for (int x = 0; x < nb[0]; x++, n++) { Block b; b.x = x; b.y = y; b.z = z; grid[n] = n; B.push_back(std::move(b)); } return true; }
    struct Region { int x, y, z, s; std::shared_ptr<Tape> t; }; int top = 1; while (top < std::max({nb[0], nb[1], nb[2]})) top *= 2; std::vector<Region> cur{{0, 0, 0, top, std::make_shared<Tape>(*T)}}, leaf; std::vector<Region> full; const float m = (float)(1.3 * a);
    while (!cur.empty()) {
      std::vector<std::vector<Region>> nx(cur.size()); std::vector<u8> keep(cur.size(), 0);
      parallel(cur.size(), [&](size_t n, int) { Region& r = cur[n]; static thread_local std::vector<Iv> v; static thread_local std::vector<u8> pk; double lo[3] = {(double)r.x, (double)r.y, (double)r.z}; Iv in[3]; double e = 0; for (int i = 0; i < 3; i++) { double p = (org[i] + lo[i] * S) * a, q = p + r.s * B0; in[i] = {(float)p - m, (float)q + m}; e += std::fabs(p) + std::fabs(q); } e *= 1e-6; intervals(*r.t, in, v, pk); Iv q = v[r.t->out[0]]; if (q.lo > e) return; if (q.hi < -e) { keep[n] = 2; return; }
        bool cut = false; for (u8 c : pk) if (c) { cut = true; break; } if (cut) { auto s = std::make_shared<Tape>(); specialize(*r.t, pk, *s); if (s->ins.size() < r.t->ins.size()) r.t = s; } if (r.s == 1) { keep[n] = 1; return; } int h = r.s / 2; for (int c = 0; c < 8; c++) { Region k{r.x + (c & 1) * h, r.y + (c >> 1 & 1) * h, r.z + (c >> 2) * h, h, r.t}; if (k.x < nb[0] && k.y < nb[1] && k.z < nb[2]) nx[n].push_back(k); } });
      std::vector<Region> next; for (size_t i = 0; i < cur.size(); i++) { if (keep[i]) (keep[i] == 1 ? leaf : full).push_back(std::move(cur[i])); for (auto& k : nx[i]) next.push_back(std::move(k)); } cur = std::move(next);
    }
    for (auto& r : leaf) { Block b; b.x = r.x; b.y = r.y; b.z = r.z; b.t = r.t; grid[((size_t)r.z * nb[1] + r.y) * nb[0] + r.x] = 0; B.push_back(std::move(b)); }
    for (auto& r : full) for (int z = r.z; z < std::min(nb[2], r.z + r.s); z++) for (int y = r.y; y < std::min(nb[1], r.y + r.s); y++) for (int x = r.x; x < std::min(nb[0], r.x + r.s); x++) { Block b; b.x = x; b.y = y; b.z = z; b.full = true; B.push_back(std::move(b)); }
    std::sort(B.begin(), B.end(), [](const Block& p, const Block& q) { return std::tie(p.z, p.y, p.x) < std::tie(q.z, q.y, q.x); }); std::fill(grid.begin(), grid.end(), -1); for (size_t i = 0; i < B.size(); i++) grid[((size_t)B[i].z * nb[1] + B[i].y) * nb[0] + B[i].x] = (int)i; return true;
  }
  // 2. values at the lattice points, and where the surface crosses the edges
  void sample() {
    std::vector<Sampler> sm(threads());
    parallel(B.size(), [&](size_t n, int w) { Block& b = B[n]; if (b.full) return; b.f.resize(NV); b.s.resize(NV); b.way.resize(NV); b.held.assign(NV, 0); if (!T) { const double mid = nc[0] * .5, R = nc[0] * .42; for (int i = 0; i < NV; i++) { b.f[i] = (float)(noise(n * KEYS + i) - .5); if (seed & 1) { D3 q{b.x * S + (i & 7) - mid, b.y * S + (i >> 3 & 7) - mid, b.z * S + (i >> 6 & 7) - mid}; double r = len(q); if (r < .8 * R) b.f[i] = -1; else if (r > R) b.f[i] = 1; } } } else { std::vector<F3> p(NV); for (int i = 0; i < NV; i++) { D3 q = at({i >> 9, b.x * S + (i & 7), b.y * S + (i >> 3 & 7), b.z * S + (i >> 6 & 7)}); p[i] = {(float)q.x, (float)q.y, (float)q.z}; } Prog g; g.build(*b.t); sm[w].at(g, p, b.f); }
      for (int i = 0; i < NV; i++) { int x = b.x * S + (i & 7), y = b.y * S + (i >> 3 & 7), z = b.z * S + (i >> 6 & 7); float& f = b.f[i]; if (!(f < 0) || x < 2 || y < 2 || z < 2 || x > nc[0] - 3 || y > nc[1] - 3 || z > nc[2] - 3) f = std::max(std::isnan(f) ? 1.f : f, (float)(1e-6 * a)); } });
    auto value = [&](P p) { int b = find(p.i, p.j, p.k); return b < 0 ? (float)a : B[b].full ? (float)-a : B[b].f[p.m * 512 + cell(p.i, p.j, p.k)]; };
    parallel(B.size(), [&](size_t n, int w) {
      Block& b = B[n]; if (b.full) return; std::vector<D3> p, d; std::vector<float> fa, fb, ta, tb, fm; std::vector<F3> q; b.cut.fill(0);
      for (int c = 0; c < 512; c++) for (int e = 0; e < NE; e++) { P u, v; ends(b.x * S + (c & 7), b.y * S + (c >> 3 & 7), b.z * S + (c >> 6), e, u, v); float f = b.f[u.m * 512 + c], g = value(v); if ((f < 0) == (g < 0)) continue; b.cut[(c * NE + e) >> 6] |= 1ull << ((c * NE + e) & 63); p.push_back(at(u)); d.push_back(at(v) - at(u)); fa.push_back(f); fb.push_back(g); }
      int r = 0; for (size_t i = 0; i < b.cut.size(); i++) b.below[i] = (u16)r, r += __builtin_popcountll(b.cut[i]); size_t m = p.size(); b.at.resize(m); if (!T) { for (size_t i = 0; i < m; i++) b.at[i] = (float)noise(~(n * KEYS + i)); return; }
      Prog g; g.build(*b.t); ta.assign(m, 0); tb.assign(m, 1); q.resize(m); std::vector<float> t(m); auto guess = [&](size_t i) { float x = fa[i] / (fa[i] - fb[i]); return !(x > .02f) ? .02f : x > .98f ? .98f : x; };
      for (int it = 0; it < 5; it++) { for (size_t i = 0; i < m; i++) { t[i] = ta[i] + (tb[i] - ta[i]) * (it == 2 ? .5f : guess(i)); D3 x = p[i] + d[i] * t[i]; q[i] = {(float)x.x, (float)x.y, (float)x.z}; } sm[w].at(g, q, fm); for (size_t i = 0; i < m; i++) if ((fm[i] < 0) == (fa[i] < 0)) ta[i] = t[i], fa[i] = fm[i]; else tb[i] = t[i], fb[i] = fm[i]; }
      for (size_t i = 0; i < m; i++) { float x = fa[i] / (fa[i] - fb[i]); if (!(x >= 0 && x <= 1)) x = .5f; b.at[i] = std::clamp(ta[i] + (tb[i] - ta[i]) * x, 0.f, 1.f); }
    });
  }
  // blocks whose surroundings do not overlap, so that threads can change them at the same time and the result stays the same
  template <class G> void apart(G&& g) { std::vector<int> l[8]; for (size_t i = 0; i < B.size(); i++) l[(B[i].x & 1) | (B[i].y & 1) << 1 | (B[i].z & 1) << 2].push_back((int)i); for (auto& q : l) parallel(q.size(), [&](size_t i, int w) { g(q[i], w); }); }
  // 3. points near the surface move onto it
  void warp() {
    parallel(B.size(), [&](size_t n, int) { Block& b = B[n]; if (!b.full) for (int i = 0; i < NV; i++) b.s[i] = b.f[i] < 0 ? IN : OUT; });
    apart([&](int n, int) { Block& b = B[n]; if (b.full) return; for (int i = 0; i < NV; i++) { if (b.held[i]) continue; P p{i >> 9, b.x * S + (i & 7), b.y * S + (i >> 3 & 7), b.z * S + (i >> 6 & 7)}; double least = 1e9; int e = -1; for (int k = 0; k < NE; k++) { Edge d = edge(p, k); double t; if (!crossed(d, t)) continue; if (!d.first) t = 1 - t; if (t >= (k < 6 ? WARP_L : WARP_S)) continue; if (state(other(p, k)) == ON) continue; t *= k < 6 ? 1 : .8660254; if (t < least) least = t, e = k; } if (e >= 0) b.s[i] = ON, b.way[i] = (u8)e; } });
  }
  // 4. how far cells merge inside: a group of 2, 4 or 8 cells may when everything that touches it may merge to half that size
  int level(int i, int j, int k) const { int b = find(i, j, k); return b < 0 || B[b].level.empty() ? 0 : B[b].level[cell(i, j, k)]; }
  void levels() {
    auto plain = [&](int i, int j, int k) { if (state({1, i, j, k}) != IN) return false; for (int c = 0; c < 8; c++) if (state({0, i + (c & 1), j + (c >> 1 & 1), k + (c >> 2)}) != IN) return false; return true; };
    parallel(B.size(), [&](size_t n, int) { Block& b = B[n]; b.level.assign(512, 0); if (!coarse) return; for (int c = 0; c < 512; c++) b.level[c] = b.full || plain(b.x * S + (c & 7), b.y * S + (c >> 3 & 7), b.z * S + (c >> 6)) ? 1 : 0; });   // for now one more than the level: 0 means that the surface is near
    if (coarse) for (int l = 1; l <= 3; l++) { std::vector<std::vector<u8>> next(B.size()); const int s = 1 << l, h = s / 2; parallel(B.size(), [&](size_t n, int) { Block& b = B[n]; auto& q = next[n]; q = b.level; for (int k = 0; k < S; k += s) for (int j = 0; j < S; j += s) for (int i = 0; i < S; i += s) { bool ok = true; for (int z = -h; ok && z < s + h; z += h) for (int y = -h; ok && y < s + h; y += h) for (int x = -h; ok && x < s + h; x += h) { int o = find(b.x * S + i + x, b.y * S + j + y, b.z * S + k + z); ok = o >= 0 && B[o].level[cell(b.x * S + i + x, b.y * S + j + y, b.z * S + k + z)] >= l; } if (ok) for (int z = 0; z < s; z++) for (int y = 0; y < s; y++) for (int x = 0; x < s; x++) q[cell(i + x, j + y, k + z)] = (u8)(l + 1); } }); for (size_t n = 0; n < B.size(); n++) B[n].level.swap(next[n]); }
    parallel(B.size(), [&](size_t n, int) { for (u8& c : B[n].level) c = c ? c - 1 : 0; });
  }
  // 5. elements. The four tetrahedra on the upper face of a cell along an axis stand on the edges k of that face
  static void step(int& i, int& j, int& k, int ax, int d) { (ax == 0 ? i : ax == 1 ? j : k) += d; }
  static P corner(int i, int j, int k, int ax, int q) { step(i, j, k, ax, 1); q &= 3; if (q == 1 || q == 2) step(i, j, k, (ax + 1) % 3, 1); if (q >= 2) step(i, j, k, (ax + 2) % 3, 1); return {0, i, j, k}; }
  bool filled(int i, int j, int k, int ax, int q) const {   // is a tetrahedron without outer points part of the body?
    P m{1, i, j, k}, o = m; step(o.i, o.j, o.k, ax, 1); int s[4] = {state(m), state(o), state(corner(i, j, k, ax, q)), state(corner(i, j, k, ax, q + 1))}; bool in = false; for (int c : s) { if (c == OUT) return false; in |= c == IN; } if (in) return true; const Block& b = B[find(i, j, k)]; return std::binary_search(b.zz.begin(), b.zz.end(), (u16)(cell(i, j, k) * 12 + ax * 4 + (q & 3))); }
  bool filled(P m, P o, P p, P q) const { int ax = m.i != o.i ? 0 : m.j != o.j ? 1 : 2; if (o.i < m.i || o.j < m.j || o.k < m.k) std::swap(m, o); for (int k = 0; k < 4; k++) { P u = corner(m.i, m.j, m.k, ax, k), v = corner(m.i, m.j, m.k, ax, k + 1); auto eq = [](P x, P y) { return x.i == y.i && x.j == y.j && x.k == y.k; }; if ((eq(u, p) && eq(v, q)) || (eq(u, q) && eq(v, p))) return filled(m.i, m.j, m.k, ax, k); } return false; }
  static D3 mid(D3 p, D3 q) { return (p + q) * .5; }
  // g(p, q, r, s): an element; t(p, q, r): a triangle of the surface, seen from outside against the clock
  template <bool RIM, class G, class H> void pieces(int n, G&& g, H&& t) const {   // RIM: only the triangles matter
    const Block& b = B[n];
    for (int c = 0; c < 512; c++) { if (RIM && b.full && (c & 7) < 7 && (c >> 3 & 7) < 7 && (c >> 6) < 7) continue; int i = b.x * S + (c & 7), j = b.y * S + (c >> 3 & 7), k = b.z * S + (c >> 6), l = b.level.empty() ? 0 : b.level[c]; if (!l) { for (int ax = 0; ax < 3; ax++) { int x = i, y = j, z = k; step(x, y, z, ax, 1); if (find(x, y, z) < 0) continue; int o = level(x, y, z); if (!o) for (int q = 0; q < 4; q++) cutUp(i, j, k, ax, q, g, t); } if (!RIM) for (int f = 0; f < 6; f++) { int x = i, y = j, z = k; step(x, y, z, f / 2, f & 1 ? 1 : -1); if (find(x, y, z) >= 0 && level(x, y, z) == 1) half(i, j, k, 1, f, g); } continue; }
      const int s = 1 << l; if ((i | j | k) & (s - 1)) continue; big(i, j, k, l, g); }
  }
  u64 lattice(int i2, int j2, int k2) const { int m = i2 & 1; return key(P{m, i2 >> 1, j2 >> 1, k2 >> 1}); }   // position in half cells
  template <class G> void put(G& g, const int* a4, const int* b4, const int* c4, const int* d4) const { long v = 0; long u[3][3]; for (int i = 0; i < 3; i++) u[0][i] = b4[i] - a4[i], u[1][i] = c4[i] - a4[i], u[2][i] = d4[i] - a4[i]; v = u[0][0] * (u[1][1] * u[2][2] - u[1][2] * u[2][1]) - u[0][1] * (u[1][0] * u[2][2] - u[1][2] * u[2][0]) + u[0][2] * (u[1][0] * u[2][1] - u[1][1] * u[2][0]); u64 q[4] = {lattice(a4[0], a4[1], a4[2]), lattice(b4[0], b4[1], b4[2]), lattice(c4[0], c4[1], c4[2]), lattice(d4[0], d4[1], d4[2])}; if (v < 0) std::swap(q[2], q[3]); g(q[0], q[1], q[2], q[3]); }
  // two elements between the middle of a small cell and its face on a larger cell; the diagonal runs through the middle of the larger face
  template <class G> void half(int i, int j, int k, int s, int f, G& g) const {
    int ax = f / 2, u = (ax + 1) % 3, w = (ax + 2) % 3, c[3] = {i, j, k}, m[3] = {2 * i + s, 2 * j + s, 2 * k + s}, p[4][3]; for (int q = 0; q < 4; q++) { for (int d = 0; d < 3; d++) p[q][d] = 2 * c[d]; if (f & 1) p[q][ax] += 2 * s; if (q == 1 || q == 2) p[q][u] += 2 * s; if (q >= 2) p[q][w] += 2 * s; } auto far = [&](int d) { return (c[d] / s) & 1; };   // is the middle of the larger face at the upper end?
    int o = far(u) == far(w) ? 0 : 1; put(g, m, p[o], p[o + 1], p[o + 2]); put(g, m, p[o], p[o + 2], p[(o + 3) & 3]); }
  template <class G> void big(int i, int j, int k, int l, G& g) const {
    const int s = 1 << l, c[3] = {i, j, k}, m[3] = {2 * i + s, 2 * j + s, 2 * k + s};
    for (int f = 0; f < 6; f++) { int ax = f / 2, u = (ax + 1) % 3, w = (ax + 2) % 3, o[3] = {i, j, k}; o[ax] += f & 1 ? s : -1; int L = level(o[0], o[1], o[2]), p[4][3], e[4][3], z[3]; for (int q = 0; q < 4; q++) { for (int d = 0; d < 3; d++) p[q][d] = 2 * c[d]; if (f & 1) p[q][ax] += 2 * s; if (q == 1 || q == 2) p[q][u] += 2 * s; if (q >= 2) p[q][w] += 2 * s; } for (int q = 0; q < 4; q++) for (int d = 0; d < 3; d++) e[q][d] = (p[q][d] + p[(q + 1) & 3][d]) / 2; for (int d = 0; d < 3; d++) z[d] = (p[0][d] + p[2][d]) / 2;
      if (L > l) { half(i, j, k, s, f, g); continue; } if (L < l) { for (int q = 0; q < 4; q++) put(g, m, z, p[q], e[q]), put(g, m, z, p[q], e[(q + 3) & 3]); continue; } if (!(f & 1)) continue;
      int n[3] = {m[0], m[1], m[2]}; n[ax] += 2 * s; for (int q = 0; q < 4; q++) { bool split = false; for (int side = 0; side < 2; side++) { int x[3] = {i, j, k}; if (side) x[ax] += s; int d = q == 0 ? -2 : q == 1 ? 1 : q == 2 ? 2 : -1; int y = std::abs(d) == 1 ? u : w; x[y] += d > 0 ? s : -1; split |= level(x[0], x[1], x[2]) < l; } if (split) put(g, m, n, p[q], e[q]), put(g, m, n, e[q], p[(q + 1) & 3]); else put(g, m, n, p[q], p[(q + 1) & 3]); } }
  }
  // one tetrahedron of the lattice where the surface may pass
  template <class G, class H> void cutUp(int i, int j, int k, int ax, int q, G& g, H& t) const {
    P v[4] = {{1, i, j, k}, {1, i, j, k}, corner(i, j, k, ax, q), corner(i, j, k, ax, q + 1)}; step(v[1].i, v[1].j, v[1].k, ax, 1); int s[4], in[4], on[4], out[4], ni = 0, nz = 0, no = 0; for (int c = 0; c < 4; c++) { s[c] = state(v[c]); (s[c] == IN ? in[ni++] : s[c] == ON ? on[nz++] : out[no++]) = c; } if (!ni && (no || !nz)) return;
    if (!no) { if (!ni && !filled(i, j, k, ax, q)) return; u64 x[4] = {key(v[0]), key(v[1]), key(v[2]), key(v[3])}; g(x[0], x[1], x[2], x[3]); if (nz < 3) return; static constexpr int FC[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};
      for (int c = 0; c < 4; c++) { bool all = true; for (int d = 0; d < 4; d++) all &= d == c || s[d] == ON; if (!all) continue; P w; bool next; if (c >= 2) { w = corner(i, j, k, ax, c == 2 ? q + 2 : q - 1); next = filled(v[0], v[1], v[5 - c], w); } else { const P m = v[1 - c]; int d[3] = {v[2].i + v[3].i - 2 * m.i - 1, v[2].j + v[3].j - 2 * m.j - 1, v[2].k + v[3].k - 2 * m.k - 1}; d[ax] = 0; w = m; w.i += d[0]; w.j += d[1]; w.k += d[2]; next = filled(m, w, v[2], v[3]); } if (!next) t(x[FC[c][0]], x[FC[c][1]], x[FC[c][2]]); }   // on the other side of a face that lies on the surface there may be material too
      return; }
    // corners 0-3 are those of the lattice, 4 + 4 i + o is the cut from i to o
    auto id = [&](int c) { return c < 4 ? key(v[c]) : key(v[(c - 4) >> 2], v[(c - 4) & 3]); }; auto solid = [&](int c) { return c < 4 && s[c] == IN; };
    auto give = [&](int p, int r, int u, int w) { int c[4] = {p, r, u, w}; double m[4][4] = {}; for (int d = 0; d < 4; d++) if (c[d] < 4) m[d][c[d]] = 2; else m[d][(c[d] - 4) >> 2] += 1, m[d][(c[d] - 4) & 3] += 1; double det = 0; for (int d = 0; d < 4; d++) { double x[3][3]; for (int y = 1; y < 4; y++) for (int z = 0, n = 0; z < 4; z++) if (z != d) x[y - 1][n++] = m[y][z]; det += (d & 1 ? -1 : 1) * m[0][d] * (x[0][0] * (x[1][1] * x[2][2] - x[1][2] * x[2][1]) - x[0][1] * (x[1][0] * x[2][2] - x[1][2] * x[2][0]) + x[0][2] * (x[1][0] * x[2][1] - x[1][1] * x[2][0])); } if (det < 0) std::swap(c[2], c[3]); u64 y[4] = {id(c[0]), id(c[1]), id(c[2]), id(c[3])}; g(y[0], y[1], y[2], y[3]); static constexpr int FC[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}}; for (auto& f : FC) if (!solid(c[f[0]]) && !solid(c[f[1]]) && !solid(c[f[2]])) t(y[f[0]], y[f[1]], y[f[2]]); };
    auto cut = [](int x, int o) { return 4 + 4 * x + o; }; auto longEdge = [](int x, int y) { return (x ^ y) == 1; };
    // the square between two inner points x, y and their cuts towards o: does its diagonal start at x? Both neighbours have to give the same answer.
    auto first = [&](int x, int y, int o) { if (longEdge(x, y)) return ((v[x].i + v[x].j + v[x].k) & 1) == 0; return !longEdge(x, o); };
    auto prism = [&](const int* p, const int* r, bool b01, bool b02, bool b12) { int o[3] = {0, 1, 2}; bool f[3][3] = {}; f[0][1] = b01; f[1][0] = !b01; f[0][2] = b02; f[2][0] = !b02; f[1][2] = b12; f[2][1] = !b12; std::sort(o, o + 3, [&](int x, int y) { return f[x][0] + f[x][1] + f[x][2] > f[y][0] + f[y][1] + f[y][2]; }); int x = o[0], y = o[1], z = o[2]; give(p[x], p[y], p[z], r[z]); give(p[x], p[y], r[y], r[z]); give(p[x], r[x], r[y], r[z]); };   // f[x][y]: a diagonal leads from p[x] to r[y]
    if (ni == 1) { int c[4] = {in[0]}; int n = 1; for (int d = 0; d < no; d++) c[n++] = cut(in[0], out[d]); for (int d = 0; d < nz; d++) c[n++] = on[d]; give(c[0], c[1], c[2], c[3]); return; }
    if (ni == 2 && no == 1) { int x = in[0], y = in[1], o = out[0]; if (!first(x, y, o)) std::swap(x, y); give(on[0], x, y, cut(y, o)); give(on[0], x, cut(y, o), cut(x, o)); return; }
    if (ni == 3) { int o = out[0], r[3] = {cut(in[0], o), cut(in[1], o), cut(in[2], o)}; prism(in, r, first(in[0], in[1], o), first(in[0], in[2], o), first(in[1], in[2], o)); return; }
    int p[3] = {in[0], cut(in[0], out[0]), cut(in[0], out[1])}, r[3] = {in[1], cut(in[1], out[0]), cut(in[1], out[1])}; bool b01 = first(in[0], in[1], out[0]), b02 = first(in[0], in[1], out[1]), b12;
    if (b01 != b02) b12 = !b01;   // the other way round the three diagonals would run in a circle
    else { D3 c[4] = {place(id(p[1])), place(id(p[2])), place(id(r[2])), place(id(r[1]))}, o = place(id(b01 ? p[0] : r[0])); auto best = [&](D3 x, D3 y, D3 z, D3 u, D3 w) { return std::min(std::fabs(grade(o, x, y, z)), std::fabs(grade(o, x, u, w))); }; b12 = best(c[0], c[1], c[2], c[2], c[3]) >= best(c[1], c[2], c[3], c[3], c[0]); }
    prism(p, r, b01, b02, b12);
  }
  static constexpr double FLAT = .15;   // no element may have an angle between faces whose sine is smaller (8.6 degrees)
  // 6. tetrahedra with all four points on the surface: the field in their middle decides whether they belong to the body. One that is too flat gives up its most distant move.
  bool flats() {
    std::vector<std::vector<u64>> back(B.size()); std::vector<Sampler> sm(threads());
    parallel(B.size(), [&](size_t n, int w) {
      Block& b = B[n]; b.zz.clear(); if (b.full) return; std::vector<F3> p; std::vector<u16> id; std::vector<float> f;
      for (int c = 0; c < 512; c++) if (b.s[512 + c] == ON) { int i = b.x * S + (c & 7), j = b.y * S + (c >> 3 & 7), k = b.z * S + (c >> 6); for (int ax = 0; ax < 3; ax++) { P o{1, i, j, k}; step(o.i, o.j, o.k, ax, 1); if (state(o) != ON) continue; for (int q = 0; q < 4; q++) { P v[4] = {{1, i, j, k}, o, corner(i, j, k, ax, q), corner(i, j, k, ax, q + 1)}; if (state(v[2]) != ON || state(v[3]) != ON) continue; D3 x[4]; double far = -1; int m = 0; for (int e = 0; e < 4; e++) { x[e] = place(key(v[e])); D3 d = x[e] - at(v[e]); if (dot(d, d) > far) far = dot(d, d), m = e; } if (grade(x[0], x[1], x[2], x[3]) < FLAT) { back[n].push_back(key(v[m])); continue; } D3 z = (x[0] + x[1] + x[2] + x[3]) * .25; p.push_back({(float)z.x, (float)z.y, (float)z.z}); id.push_back((u16)(c * 12 + ax * 4 + q)); } } }
      if (p.empty()) return; if (T) { Prog g; g.build(*b.t); sm[w].at(g, p, f); } for (size_t e = 0; e < p.size(); e++) if (T ? f[e] < 0 : noise(~(n * KEYS + 7000 + id[e])) < .5) b.zz.push_back(id[e]);
    });
    bool any = false; for (auto& l : back) for (u64 k : l) B[k / KEYS].held[k % KEYS] = 1, held++, any = true; return any;
  }
  // 7. at every point of the surface the triangles have to form one ring. Where they do not, the point stays off the surface from now on. Points on cut edges always have one: the elements around the edge.
  bool rings() {
    struct Corner { u16 p; u64 a, b; bool operator<(const Corner& o) const { return p < o.p; } }; std::vector<std::vector<std::pair<u32, Corner>>> made(B.size()); std::vector<std::atomic<u32>> size(B.size() + 1);
    parallel(B.size(), [&](size_t n, int) { pieces<true>((int)n, [](u64, u64, u64, u64) {}, [&](u64 p, u64 q, u64 r) { u64 v[3] = {p, q, r}; for (int c = 0; c < 3; c++) if (v[c] % KEYS < NV) { made[n].push_back({(u32)(v[c] / KEYS), {(u16)(v[c] % KEYS), v[(c + 1) % 3], v[(c + 2) % 3]}}); size[v[c] / KEYS]++; } }); });
    std::vector<size_t> at(B.size() + 1, 0); for (size_t n = 0; n < B.size(); n++) at[n + 1] = at[n] + size[n], size[n] = 0; std::vector<Corner> all(at.back()); parallel(B.size(), [&](size_t n, int) { for (auto& c : made[n]) all[at[c.first] + size[c.first]++] = c.second; std::vector<std::pair<u32, Corner>>().swap(made[n]); }); std::atomic<size_t> bad{0};
    parallel(B.size(), [&](size_t n, int) { std::sort(all.begin() + at[n], all.begin() + at[n + 1]); for (size_t i = at[n], j; i < at[n + 1]; i = j) { j = i; while (j < at[n + 1] && all[j].p == all[i].p) j++; u64 a = all[i].a; bool ok = true; for (size_t k = i; ok && k < j; k++) { u64 to = 0; int m = 0; for (size_t q = i; q < j; q++) if (all[q].a == a) to = all[q].b, m++; ok = m == 1 && (to == all[i].a) == (k == j - 1); a = to; } if (!ok) B[n].held[all[i].p] = 1, bad++; } });
    held += bad; return !bad;
  }
  // 8. numbers for all points in use, then the lists
  u32 number(u64 k) const { const Block& b = B[k / KEYS]; int n = k % KEYS; return b.base + b.rank[n >> 6] + __builtin_popcountll(b.use[n >> 6] & ((1ull << (n & 63)) - 1)); }
  bool enough(double tets, double most) { size_t cut = 0; for (auto& b : B) cut += !b.full; double need = tets * (quadratic ? 170 : 115) + cut * 9500. + B.size() * (double)sizeof(Block);   // measured
    if (most > 0 && need > most) return fail("this mesh would have about " + num(tets / 1e6) + " million elements and need " + num(need / 1e9) + " GB of memory; " + num(most / 1e9) + " GB may be used. Use an element size of at least " + num(std::ceil(a * std::cbrt(need / most) * 105) / 100)); return true; }
  static std::string num(double x) { char s[32]; snprintf(s, 32, "%.3g", x); return s; }
  bool lists(double most) {
    std::vector<size_t> ne(B.size() + 1, 0), nf(B.size() + 1, 0); parallel(B.size(), [&](size_t n, int) { B[n].use.fill(0); });
    parallel(B.size(), [&](size_t n, int) { size_t e = 0, f = 0; auto mark = [&](u64 k) { u64 &w = B[k / KEYS].use[k % KEYS >> 6], b = 1ull << (k % KEYS & 63); if (!(__atomic_load_n(&w, __ATOMIC_RELAXED) & b)) __atomic_fetch_or(&w, b, __ATOMIC_RELAXED); }; pieces<false>((int)n, [&](u64 p, u64 q, u64 r, u64 s) { mark(p); mark(q); mark(r); mark(s); e++; }, [&](u64, u64, u64) { f++; }); ne[n + 1] = e; nf[n + 1] = f; });
    size_t np = 0; for (size_t n = 0; n < B.size(); n++) { ne[n + 1] += ne[n]; nf[n + 1] += nf[n]; Block& b = B[n]; b.base = (u32)np; u32 r = 0; for (size_t i = 0; i < b.use.size(); i++) b.rank[i] = (u16)r, r += __builtin_popcountll(b.use[i]); b.count = r; np += r; } if (np > 0xfffffff0u || ne.back() > 0x3fffffffu) return fail("the mesh has too many elements; use larger ones"); if (!enough((double)ne.back(), most)) return false;
    X.resize(np); E.resize(4 * ne.back()); F.resize(3 * nf.back()); W.resize(nf.back()); kind.assign(np, 0);
    parallel(B.size(), [&](size_t n, int) { const Block& b = B[n]; u32 i = b.base; for (size_t w = 0; w < b.use.size(); w++) for (u64 m = b.use[w]; m; m &= m - 1) X[i++] = place(n * KEYS + w * 64 + __builtin_ctzll(m)); u32 *e = &E[4 * ne[n]], *f = F.data() + 3 * nf[n], *o = W.data() + nf[n]; pieces<false>((int)n, [&](u64 p, u64 q, u64 r, u64 s) { *e++ = number(p); *e++ = number(q); *e++ = number(r); *e++ = number(s); }, [&](u64 p, u64 q, u64 r) { u32 v[3] = {number(p), number(q), number(r)}; int c = 0; for (; c < 3; c++) if (u32 w = e[c - 4]; w != v[0] && w != v[1] && w != v[2]) break; for (u32 w : v) *f++ = w; *o++ = (u32)(e - E.data() - 4) + c; }); });
    for (u32 v : F) kind[v] = 1; return true;
  }
  // --- better places for the points
  std::vector<u32> first, of, sfirst, sof; std::vector<F3> N; std::vector<D3> X0; double dh = 0; struct Crease { u32 p; D3 a, b; }; std::vector<std::vector<Crease>> along;   // elements and triangles at each point; directions outwards; the two sides at points on sharp edges
  static void lists(const std::vector<u32>& t, int w, size_t np, std::vector<u32>& first, std::vector<u32>& of) {
    first.assign(np + 1, 0); of.resize(t.size()); size_t n = (t.size() + 65535) / 65536; parallel(n, [&](size_t c, int) { for (size_t i = c * 65536; i < std::min(t.size(), (c + 1) * 65536); i++) __atomic_fetch_add(&first[t[i]], 1u, __ATOMIC_RELAXED); }); u32 s = 0; for (u32& f : first) { u32 k = f; f = s; s += k; }
    std::vector<u32> at(first.begin(), first.end() - 1); parallel(n, [&](size_t c, int) { for (size_t i = c * 65536; i < std::min(t.size(), (c + 1) * 65536); i++) of[__atomic_fetch_add(&at[t[i]], 1u, __ATOMIC_RELAXED)] = (u32)(i / w); }); parallel((np + 4095) / 4096, [&](size_t c, int) { for (size_t i = c * 4096; i < std::min(np, (c + 1) * 4096); i++) std::sort(of.begin() + first[i], of.begin() + first[i + 1]); }); }
  double star(u32 p, D3 x) const { double m = 1e9; for (u32 k = first[p]; k < first[p + 1]; k++) { const u32* e = &E[4 * (size_t)of[k]]; m = std::min(m, grade(e[0] == p ? x : X[e[0]], e[1] == p ? x : X[e[1]], e[2] == p ? x : X[e[2]], e[3] == p ? x : X[e[3]])); } return m; }
  template <class G> void ring(u32 p, G&& g) const { for (u32 k = sfirst[p]; k < sfirst[p + 1]; k++) { const u32* t = &F[3 * (size_t)sof[k]]; g(t[0] == p ? t[1] : t[1] == p ? t[2] : t[0]); } }   // its neighbours on the surface, each once
  static D3 unit(D3 a) { double l = len(a); return l > 0 ? a * (1 / l) : a; } static D3 wide(F3 a) { return {a.x, a.y, a.z}; } static F3 slim(D3 a) { return {(float)a.x, (float)a.y, (float)a.z}; }
  struct Probe { Prog g; const Tape* t; Sampler& s; double a, dh; std::vector<F3> q, d; std::vector<float> f, f2;
    Probe(const Tape& t, Sampler& s, double a, double dh) : t(&t), s(s), a(a), dh(dh) {}
    void slope(const std::vector<D3>& x, std::vector<D3>& n, std::vector<double>& l) { if (t) g.build(*t), t = nullptr; q.resize(x.size()); for (size_t i = 0; i < x.size(); i++) q[i] = slim(x[i]); s.at(g, q, f); s.grad(g, q, (float)dh, d); n.resize(x.size()); l.resize(x.size()); for (size_t i = 0; i < x.size(); i++) { n[i] = wide(d[i]); l[i] = len(n[i]) / (2 * dh); n[i] = unit(n[i]); } }
    // moves the points along the gradient onto the surface; n: direction outwards at the start; l: distance left, infinite where the surface was not found
    void onto(std::vector<D3>& x, std::vector<D3>& n, std::vector<double>& l) {
      if (x.empty()) return; slope(x, n, l); size_t m = x.size(); std::vector<double> t0(m, 0), t1(m), f0(m); for (size_t i = 0; i < m; i++) { f0[i] = f[i]; t1[i] = l[i] > 1e-9 && std::isfinite(l[i]) ? std::clamp(-f[i] / l[i], -a, a) : 0; }
      for (int k = 0; k < 3; k++) { for (size_t i = 0; i < m; i++) q[i] = slim(x[i] + n[i] * t1[i]); s.at(g, q, f2); for (size_t i = 0; i < m; i++) { double df = f2[i] - f0[i], dt = t1[i] - t0[i], g1 = std::fabs(dt) > 1e-7 * a && std::fabs(df) > .2 * l[i] * std::fabs(dt) ? df / dt : l[i]; t0[i] = t1[i]; f0[i] = f2[i]; if (g1 > 1e-9 || g1 < -1e-9) t1[i] = std::clamp(t1[i] - f2[i] / g1, -a, a); } }
      for (size_t i = 0; i < m; i++) { x[i] = x[i] + n[i] * t1[i]; double g1 = l[i]; l[i] = g1 > 1e-9 && std::isfinite(g1) ? std::fabs(f0[i]) / g1 : INFINITY; }
    } };
  static bool two(D3 m, D3 p, D3 n, D3 q, D3 r, D3& x) { double c = dot(n, r), d = 1 - c * c, a = dot(n, p - m), b = dot(r, q - m); if (d < .06) return false; x = m + n * ((a - c * b) / d) + r * ((b - c * a) / d); return true; }   // nearest point to m on both planes
  static bool three(const D3* p, const D3* n, D3& x) { double d = dot(n[0], cross(n[1], n[2])); if (std::fabs(d) < .15) return false; x = (cross(n[1], n[2]) * dot(n[0], p[0]) + cross(n[2], n[0]) * dot(n[1], p[1]) + cross(n[0], n[1]) * dot(n[2], p[2])) * (1 / d); return true; }
  // a place on a sharp edge (two planes) or corner (three): the planes are read again on every side, a little beside it, twice, so that curved sides are met as well
  struct Goal { u32 u; int k; D3 near, p[3], n[3], x; double side; bool ok; };
  void refine(Probe& P, std::vector<Goal>& g) const {
    for (auto& c : g) c.ok = c.k == 2 ? two(c.near, c.p[0], c.n[0], c.p[1], c.n[1], c.x) : three(c.p, c.n, c.x); std::vector<D3> y, n; std::vector<double> l;
    for (int it = 0; it < 3; it++) {
      y.clear(); if (it < 2) for (auto& c : g) if (c.ok && len(c.x - c.near) < 1.2 * a) { if (c.k == 2) { double co = dot(c.n[0], c.n[1]); if (!c.side) { double s = dot(c.n[1], c.p[0] - c.x), t = dot(c.n[0], c.p[1] - c.x); c.side = (std::fabs(s) > std::fabs(t) ? s : t) > 0 ? 1 : -1; } y.push_back(c.x + unit(c.n[1] - c.n[0] * co) * (.06 * a * c.side)); y.push_back(c.x + unit(c.n[0] - c.n[1] * co) * (.06 * a * c.side)); } else { double v = dot(c.n[0], cross(c.n[1], c.n[2])); D3 e[3]; for (int i = 0; i < 3; i++) { const int j = (i + 1) % 3, k = (i + 2) % 3; e[i] = cross(c.n[j], c.n[k]) * ((dot(c.n[i], c.p[j] + c.p[k] - c.x * 2) > 0 ? .06 : -.06) * a / v); } for (int i = 0; i < 3; i++) y.push_back(c.x + e[(i + 1) % 3] + e[(i + 2) % 3]); } } else c.ok = false; else for (auto& c : g) if (c.ok) y.push_back(c.x);
      if (it == 2) { P.slope(y, n, l); size_t i = 0; for (auto& c : g) if (c.ok) c.ok = std::fabs(P.f[i++]) <= .02 * a * c.side; return; }   // rounded edges have nothing there
      P.onto(y, n, l); size_t i = 0; std::vector<double> l1; std::vector<D3> z = y, n1; P.slope(z, n1, l1); for (auto& c : g) if (c.ok) { double sl = 0; for (int k = 0; k < c.k; k++, i++) { c.ok &= l[i] < .01 * a; c.p[k] = y[i]; c.n[k] = n1[i]; sl = std::max(sl, l1[i]); } c.ok = c.ok && (c.k == 2 ? two(c.near, c.p[0], c.n[0], c.p[1], c.n[1], c.x) : three(c.p, c.n, c.x)); if (it == 1) c.side = sl; } }
  }
  std::vector<std::vector<u32>> more;   // points that came later, by block
  std::vector<u32> ids(const Block& b) const { std::vector<u32> r(b.count); for (u32 i = 0; i < b.count; i++) r[i] = b.base + i; auto& m = more[&b - B.data()]; r.insert(r.end(), m.begin(), m.end()); return r; }
  // moves of points of one block at a time; blocks next to each other never at the same time. g(block, probe) for blocks with surface
  template <class G> void sweep(G&& g) { std::vector<Sampler> sm(threads()); apart([&](int n, int w) { Block& b = B[n]; if (b.full || !b.count || !T) return; Probe P(*b.t, sm[w], a, dh); g(b, n, P); }); }
  std::vector<u8> loose;   // points that are not on the surface
  void pull(bool all) {   // back onto the surface, as far as the elements allow
    sweep([&](Block& b, int, Probe& P) { std::vector<u32> id; std::vector<D3> x, n; std::vector<double> l; for (u32 p : ids(b)) if (kind[p] == 1 && (all || loose[p])) id.push_back(p), x.push_back(X[p]); if (id.empty()) return; P.onto(x, n, l); for (size_t i = 0; i < id.size(); i++) { u32 p = id[i]; loose[p] = !(l[i] < .01 * a); if (loose[p] || len(x[i] - X[p]) < 1e-4 * a) continue; double now = star(p, X[p]); loose[p] = 1; for (double t : {1., .6, .3}) { D3 y = X[p] + (x[i] - X[p]) * t; double s = star(p, y); if (s >= FLAT || s > now) { X[p] = y; loose[p] = t < 1; break; } } } }); }
  void normals() { sweep([&](Block& b, int, Probe& P) { std::vector<u32> id; std::vector<D3> x, n; std::vector<double> l; for (u32 p : ids(b)) if (kind[p] == 1) id.push_back(p), x.push_back(X[p]); if (x.empty()) return; P.slope(x, n, l); for (size_t i = 0; i < id.size(); i++) N[id[i]] = slim(n[i]); }); }
  static constexpr double BEND = .9;   // cosine between the two sides of an edge that counts as sharp (26 degrees)
  std::vector<std::vector<Goal>> failed;   // places that would have made an element too flat
  std::vector<u8> calm; std::vector<D3> places; int repeated = 0; bool still(D3 x) const { const int b = find((int)std::floor(x.x / a - org[0]), (int)std::floor(x.y / a - org[1]), (int)std::floor(x.z / a - org[2])); return b < 0 || calm[b]; }   // blocks where elements stay as they are
  int care = 0;   // 0: points move and elements change near sharp edges; 1: points only move; 2: nothing moves
  void attach() { snap(true); if (!care) carve(); snap(false); if (!care) carve(); }
  void snap(bool peak) {   // points onto corners (peak) or sharp edges, the nearest first
    failed.assign(B.size(), {});
    sweep([&](Block& b, int nb, Probe& P) {
      std::vector<Goal> g; for (u32 p : ids(b)) if (kind[p] == 1 || (peak && kind[p] == 2)) { D3 n = wide(N[p]); if (!peak) { u32 v = 0; double best = .8 * a; ring(p, [&](u32 q) { if (kind[q] != 1) return; double c = dot(n, wide(N[q])); if (c > BEND || c < -.97) return; double d = std::fabs(dot(wide(N[q]), X[p] - X[q])) / std::sqrt(1 - c * c); if (d < best) best = d, v = q + 1; }); if (v) g.push_back({p, 2, X[p], {X[p], X[v - 1]}, {n, wide(N[v - 1])}, {}, 0, true}); continue; }
        u32 v = 0, w = 0; double c = BEND, d = .3; ring(p, [&](u32 q) { double e = dot(n, wide(N[q])); if (e < c) c = e, v = q + 1; }); if (!v) continue; D3 m = cross(n, wide(N[v - 1])); ring(p, [&](u32 q) { double e = std::fabs(dot(m, wide(N[q]))); if (e > d) d = e, w = q + 1; }); if (w) g.push_back({p, 3, X[p], {X[p], X[v - 1], X[w - 1]}, {n, wide(N[v - 1]), wide(N[w - 1])}, {}, 1, true}); }
      if (g.empty()) return; refine(P, g); std::vector<std::pair<double, int>> o; for (size_t i = 0; i < g.size(); i++) if (g[i].ok) { double d = len(g[i].x - X[g[i].u]); if (d < .9 * a) o.push_back({d, (int)i}); } std::sort(o.begin(), o.end());
      for (auto& [d, i] : o) { const Goal& c = g[i]; bool need = peak; ring(c.u, [&](u32 q) { if (peak) need &= !(kind[q] == 3 && len(X[q] - c.x) < .3 * a); else need |= kind[q] == 1 && dot(wide(N[c.u]), wide(N[q])) < BEND; }); if (!need) continue; double s = star(c.u, c.x); if (s < FLAT && s <= star(c.u, X[c.u])) { D3 d = unit(c.n[0] + c.n[1]) * -1; if (!peak && dot(c.x - X[c.u], d) > 0) for (u32 k = first[c.u]; k < first[c.u + 1]; k++) push(of[k], d); if (star(c.u, c.x) < FLAT) { failed[nb].push_back(c); continue; } } X[c.u] = c.x; kind[c.u] = peak ? 3 : 2; if (!peak) along[nb].push_back({c.u, c.n[0], c.n[1]}); }
    }); }
  u32 sides(u32 p) const { return sfirst[p + 1] - sfirst[p]; }   // triangles at a point; one may only go where more than three are
  static bool has(const u32* e, int k, u32 v) { for (int i = 0; i < k; i++) if (e[i] == v) return true; return false; }
  void compact(const std::vector<u8>& dead) { std::vector<u32> to(dead.size()); u32 m = 0; for (size_t i = 0; i < dead.size(); i++) if (!dead[i]) { to[i] = m; for (int k = 0; k < 4; k++) E[4 * (size_t)m + k] = E[4 * i + k]; m++; } E.resize(4 * (size_t)m); for (u32& w : W) w = to[w >> 2] * 4 + (w & 3); lists(E, 4, X.size(), first, of); lists(F, 3, X.size(), sfirst, sof); }
  // Taking away an element that has two sides on the surface: their common edge goes, and the two sides behind take their place. Possible where the new edge r-o is not on the surface yet and enough triangles stay at the ends of the old one.
  struct Side { size_t t1, t2; u32 a[3], b[3], w1, w2, r, o; };
  bool plan(u32 t, const std::vector<u8>& outer, u32 n, Side& g) const {
    const u32* e = &E[4 * (size_t)t]; if (__builtin_popcount(outer[t]) != 2) return false; const int c1 = __builtin_ctz(outer[t]), c2 = 31 - __builtin_clz((u32)outer[t]); const u32 r = e[c1], o = e[c2]; u32 pq[2]; for (int k = 0, m = 0; k < 4; k++) if (k != c1 && k != c2) pq[m++] = e[k]; g.r = r; g.o = o; g.t1 = g.t2 = ~0ull; g.w1 = g.w2 = ~0u;
    bool ok = sides(pq[0]) > n + 2 && sides(pq[1]) > n + 2; ring(r, [&](u32 v) { ok &= v != o; }); if (!ok) return false; for (u32 k = sfirst[pq[0]]; k < sfirst[pq[0] + 1]; k++) if (W[sof[k]] >> 2 == t) (g.t1 == ~0ull ? g.t1 : g.t2) = sof[k]; if (g.t2 == ~0ull) return false;
    for (u32 k = first[r]; k < first[r + 1]; k++) { const u32 v = of[k]; if (v == t || !has(&E[4 * (size_t)v], 4, o)) continue; if (has(&E[4 * (size_t)v], 4, pq[0])) g.w1 = v; if (has(&E[4 * (size_t)v], 4, pq[1])) g.w2 = v; } if (g.w1 == ~0u || g.w2 == ~0u) return false;
    for (int side = 0; side < 2; side++) { D3 a3 = X[r], b3 = X[pq[side]], c3 = X[o], z = X[pq[1 - side]]; bool in = dot(cross(b3 - a3, c3 - a3), z - a3) > 0; u32* f = side ? g.b : g.a; f[0] = r; f[1] = in ? pq[side] : o; f[2] = in ? o : pq[side]; } return true; }
  void take(u32 t, const Side& g, std::vector<u8>& outer, std::vector<u8>& dead) { auto across = [&](u32 e, const u32* f) { int k = 0; while (has(f, 3, E[4 * (size_t)e + k])) k++; return e * 4 + k; }; dead[t] = 1; W[g.t1] = across(g.w1, g.a); W[g.t2] = across(g.w2, g.b); outer[g.w1] |= 1 << (W[g.t1] & 3); outer[g.w2] |= 1 << (W[g.t2] & 3); for (int k = 0; k < 3; k++) F[3 * g.t1 + k] = g.a[k], F[3 * g.t2 + k] = g.b[k]; }
  // elements at triangles that cross go where that is possible
  size_t yield(const std::vector<std::pair<u32, u32>>& found) {
    std::vector<u8> busy(X.size(), 0), dead(E.size() / 4, 0), outer(E.size() / 4, 0); size_t made = 0; for (u32 w : W) outer[w >> 2] |= 1 << (w & 3); std::vector<u32> t; for (auto& q : found) t.push_back(W[q.first] >> 2), t.push_back(W[q.second] >> 2); std::sort(t.begin(), t.end()); t.erase(std::unique(t.begin(), t.end()), t.end());
    for (u32 e : t) { Side g; bool ok = true; for (int k = 0; k < 4; k++) ok &= !busy[E[4 * (size_t)e + k]]; if (!ok || !plan(e, outer, 1, g)) continue; take(e, g, outer, dead); for (int k = 0; k < 4; k++) busy[E[4 * (size_t)e + k]] = 1; made++; } if (made) compact(dead); return made; }
  // A point that cannot reach a corner or sharp edge because it would press an element flat against the surface: that element has two sides on the surface already, so it can go
  size_t carve() {
    std::vector<u8> busy(X.size(), 0), dead(E.size() / 4, 0), outer(E.size() / 4, 0); size_t made = 0; for (u32 w : W) outer[w >> 2] |= 1 << (w & 3);
    for (size_t nb = 0; nb < B.size(); nb++) for (auto& c : failed[nb]) {
      const u32 u = c.u; if (kind[u] >= c.k || calm[nb]) continue; bool ok = true; u32 bad[3]; int n = 0; for (u32 k = first[u]; ok && k < first[u + 1]; k++) { const u32 t = of[k]; const u32* e = &E[4 * (size_t)t]; D3 d[4]; for (int i = 0; i < 4; i++) d[i] = e[i] == u ? c.x : X[e[i]], ok &= !busy[e[i]]; if (ok && grade(d[0], d[1], d[2], d[3]) < FLAT) { if (n == 3) ok = false; else bad[n++] = t; } } if (!ok || !n) continue;
      Side go[3]; for (int i = 0; ok && i < n; i++) { ok = plan(bad[i], outer, n, go[i]); for (int k = 0; ok && k < i; k++) ok = !((go[k].r == go[i].r && go[k].o == go[i].o) || (go[k].r == go[i].o && go[k].o == go[i].r)); for (int k = 0; ok && k < n; k++) ok = bad[k] != go[i].w1 && bad[k] != go[i].w2; }
      if (!ok) continue; for (int i = 0; i < n; i++) take(bad[i], go[i], outer, dead);
      for (u32 k = first[u]; k < first[u + 1]; k++) for (int i = 0; i < 4; i++) busy[E[4 * (size_t)of[k] + i]] = 1; for (int i = 0; i < n; i++) for (u32 w : {go[i].w1, go[i].w2}) for (int k = 0; k < 4; k++) busy[E[4 * (size_t)w + k]] = 1; X[u] = c.x; kind[u] = (u8)c.k; if (c.k == 2) along[nb].push_back({u, c.n[0], c.n[1]}); made++; }
    if (made) compact(dead); return made; }
  // Two triangles that bridge a sharp edge although their outer points r and o lie on it: turned round, their common side runs along the edge. In a groove that takes an element away, at a ridge it adds one.
  size_t flip() {
    std::vector<u8> busy(X.size(), 0), dead(E.size() / 4, 0); size_t made = 0; auto free = [&](u32 v) { return !busy[v]; };
    for (size_t t = 0; t < W.size(); t++) for (int k = 0; k < 3; k++) {
      const u32 p = F[3 * t + k], q = F[3 * t + (k + 1) % 3], r = F[3 * t + (k + 2) % 3]; if (kind[p] != 1 || kind[q] != 1 || kind[r] < 2 || p > q || dot(N[p], N[q]) > BEND || !free(p) || !free(q) || !free(r) || sides(p) < 4 || sides(q) < 4 || still(X[p])) continue;
      size_t t2 = ~0ull; u32 o = 0; for (u32 i = sfirst[p]; i < sfirst[p + 1]; i++) { const u32* f = &F[3 * (size_t)sof[i]]; for (int j = 0; j < 3; j++) if (f[j] == q && f[(j + 1) % 3] == p) t2 = sof[i], o = f[(j + 2) % 3]; } if (t2 == ~0ull || kind[o] < 2 || !free(o)) continue; bool side = false; ring(r, [&](u32 v) { side |= v == o; }); if (side) continue;
      u32 both = ~0u, w1 = ~0u, w2 = ~0u; bool joined = false; for (u32 i = first[r]; i < first[r + 1]; i++) { const u32* e = &E[4 * (size_t)of[i]]; if (!has(e, 4, o) || dead[of[i]]) continue; joined = true; bool a1 = has(e, 4, p), b1 = has(e, 4, q); if (a1 && b1) both = of[i]; else if (a1) w1 = of[i]; else if (b1) w2 = of[i]; }
      auto across = [&](u32 e, u32 x, u32 y, u32 z) { int c = 0; while (E[4 * (size_t)e + c] == x || E[4 * (size_t)e + c] == y || E[4 * (size_t)e + c] == z) c++; return e * 4 + c; };
      if (both != ~0u) { if (W[t] >> 2 != both || W[t2] >> 2 != both || w1 == ~0u || w2 == ~0u) continue; dead[both] = 1; }
      else { if (joined) continue; double g = grade(X[p], X[q], X[r], X[o]); u32 e = (u32)(E.size() / 4); if (g < FLAT) continue; for (u32 v : {p, q, r, o}) E.push_back(v); dead.push_back(0); w1 = w2 = e; }
      W[t] = across(w1, r, p, o); W[t2] = across(w2, o, q, r); u32 a3[3] = {r, p, o}, b3[3] = {o, q, r}; for (int i = 0; i < 3; i++) F[3 * t + i] = a3[i], F[3 * t2 + i] = b3[i]; for (u32 v : {p, q, r, o}) busy[v] = 1; made++; break; }
    if (made) compact(dead); return made; }
  // Inner points of an element step aside, along d
  void push(u32 t, D3 d) { for (int k = 0; k < 4; k++) { const u32 v = E[4 * (size_t)t + k]; if (kind[v]) continue; const double least = std::max(FLAT, std::min(star(v, X[v]), .3)); for (double w : {.5, .3, .15}) { D3 y = X[v] + d * (w * a); if (star(v, y) >= least) { X[v] = y; break; } } } }
  // Where a sharp edge or corner still passes under an edge of the mesh, that gets a new point on it, and every element around it becomes two. near: points whose lists of elements are out of date after that; an edge between two of them waits for the next pass
  size_t split(bool make = true) {   // make = false: only counts such places
    std::vector<std::vector<std::pair<u32, Goal>>> found(B.size()); size_t made = 0; std::unordered_map<u32, const Crease*> on; for (auto& l : along) for (auto& c : l) on[c.p] = &c;
    sweep([&](Block& b, int nb, Probe& P) {
      std::vector<Goal> g, h; std::vector<u32> to, th; for (u32 p : ids(b)) if (kind[p] == 1) ring(p, [&](u32 q) { if (q < p || kind[q] != 1) return; double c = dot(N[p], N[q]); if (c > BEND || c < -.97) return; g.push_back({p, 2, (X[p] + X[q]) * .5, {X[p], X[q]}, {wide(N[p]), wide(N[q])}, {}, 0, true}); to.push_back(q); });
        else if (kind[p] == 2) ring(p, [&](u32 q) { if (q < p || kind[q] != 2) return; auto i = on.find(p), j = on.find(q); if (i == on.end() || j == on.end()) return; const Crease &c = *i->second, &d = *j->second; D3 u[2] = {c.a, c.b}, w[2] = {d.a, d.b}; double most = .97; int x = -1, y = 0; for (int k = 0; k < 2; k++) for (int l = 0; l < 2; l++) if (double e = dot(u[k], w[l]); e > most) most = e, x = k, y = l; if (x < 0) return; Goal o{p, 3, (X[p] + X[q]) * .5, {X[p], X[q], X[p]}, {u[1 - x], w[1 - y], u[x]}, {}, 0, true}; if (dot(o.n[0], o.n[1]) > BEND || !three(o.p, o.n, o.x) || len(o.x - o.near) > .8 * a || len(o.x - X[p]) < .15 * a || len(o.x - X[q]) < .15 * a) return; h.push_back(o); th.push_back(q); });
      if (!g.empty()) refine(P, g); for (size_t i = 0; i < g.size(); i++) if (g[i].ok && len(g[i].x - g[i].near) < .8 * a) found[nb].push_back({to[i], g[i]});
      if (!h.empty()) { std::vector<D3> x, n; std::vector<double> l; for (auto& o : h) x.push_back(o.x); P.slope(x, n, l); for (size_t i = 0; i < h.size(); i++) if (std::fabs(P.f[i]) < .01 * a) found[nb].push_back({th[i], h[i]}); } });
    if (!make) { for (auto& f : found) made += f.size(); return made; }
    std::vector<u8> busy(E.size() / 4, 0), near(X.size(), 0); for (size_t nb = 0; nb < B.size(); nb++) if (!calm[nb]) for (auto& [q, g] : found[nb]) {
      const u32 p = g.u; if (near[p] && near[q]) continue; const D3 y = g.x; u32 around[64]; int n = 0; bool ok = true; double was, now;
      for (u32 k = first[p]; ok && k < first[p + 1]; k++) { const u32 t = of[k]; if (!has(&E[4 * (size_t)t], 4, q)) continue; if (busy[t] || n == 64) ok = false; else around[n++] = t; } if (!ok || !n) continue;
      auto look = [&] { was = now = 1e9; for (int k = 0; k < n; k++) { const u32* e = &E[4 * (size_t)around[k]]; D3 c[4]; for (int i = 0; i < 4; i++) c[i] = X[e[i]]; was = std::min(was, grade(c[0], c[1], c[2], c[3])); for (u32 v : {p, q}) { D3 d[4]; for (int i = 0; i < 4; i++) d[i] = e[i] == v ? y : c[i]; now = std::min(now, grade(d[0], d[1], d[2], d[3])); } } return now >= FLAT || now > was; };
      if (!look()) { for (int k = 0; k < n; k++) push(around[k], unit(g.n[0] + g.n[1]) * -1); if (!look()) continue; }
      const u32 v = (u32)X.size(); X.push_back(y); X0.push_back(g.near); N.push_back(slim(g.n[0])); kind.push_back((u8)g.k); loose.push_back(0); near.push_back(1); more[nb].push_back(v); if (g.k == 2) along[nb].push_back({v, g.n[0], g.n[1]}); made++; std::map<u32, u32> twin;
      for (int i = 0; i < n; i++) { const u32 t = around[i], w = (u32)(E.size() / 4); twin[t] = w; busy[t] = 1; busy.push_back(1); for (int k = 0; k < 4; k++) near[E[4 * (size_t)t + k]] = 1; for (int k = 0; k < 4; k++) { u32 e = E[4 * (size_t)t + k]; E.push_back(e == p ? v : e); if (e == q) E[4 * (size_t)t + k] = v; } }
      for (u32 k = sfirst[p]; k < sfirst[p + 1]; k++) { const u32 t = sof[k]; if (!has(&F[3 * (size_t)t], 3, q)) continue; for (int i = 0; i < 3; i++) { u32 f = F[3 * (size_t)t + i]; F.push_back(f == p ? v : f); if (f == q) F[3 * (size_t)t + i] = v; } W.push_back(twin[W[t] >> 2] * 4 + (W[t] & 3)); }
      for (u32 k = sfirst[q]; k < sfirst[q + 1]; k++) { const u32 t = sof[k]; const u32* f = &F[3 * (size_t)t]; if (has(f, 3, q) && !has(f, 3, p)) if (auto w = twin.find(W[t] >> 2); w != twin.end()) W[t] = w->second * 4 + (W[t] & 3); } }   // sides across from p now belong to the new half
    if (made) { lists(E, 4, X.size(), first, of); lists(F, 3, X.size(), sfirst, sof); } return made; }
  // The place that helps the worst element at p most: towards the middle m of the neighbours, or the way that opens that element. way: 0 free, 1 across n, 2 only along n
  bool wish(u32 p, D3 m, int way, D3 n, double now, D3& to) const {
    auto bound = [&](D3 d) { return way == 1 ? d - n * dot(n, d) : way == 2 ? n * dot(n, d) : d; }; const D3 x = X[p]; double low = 1e9; const u32* w = nullptr; for (u32 k = first[p]; k < first[p + 1]; k++) { const u32* e = &E[4 * (size_t)of[k]]; double g = grade(X[e[0]], X[e[1]], X[e[2]], X[e[3]]); if (g < low) low = g, w = e; }
    auto one = [&](D3 y) { return grade(w[0] == p ? y : X[w[0]], w[1] == p ? y : X[w[1]], w[2] == p ? y : X[w[2]], w[3] == p ? y : X[w[3]]); }; const double e = 1e-4 * a; D3 g = unit(bound({one(x + D3{e, 0, 0}) - low, one(x + D3{0, e, 0}) - low, one(x + D3{0, 0, e}) - low})), d = bound(m - x); double best = now + 1e-3;
    for (double t : {1., .5, .25}) { double s = star(p, x + d * t); if (s > best) best = s, to = x + d * t; } for (double t : {.02, .06, .12, .2, .3}) { double s = star(p, x + g * (t * a)); if (s > best) best = s, to = x + g * (t * a); } return best > now + 1e-3; }
  void smooth(double want) {
    sweep([&](Block& b, int nb, Probe& P) {
      std::vector<u32> id; std::vector<D3> x, n; std::vector<double> l; std::vector<Goal> g; D3 to;
      for (u32 p : ids(b)) if (kind[p] == 1) { double s = star(p, X[p]); if (s >= want) continue; D3 m{0, 0, 0}; int k = 0; ring(p, [&](u32 q) { m = m + X[q]; k++; }); if (wish(p, m * (1. / k), 1, wide(N[p]), s, to)) id.push_back(p), x.push_back(to); }
      P.onto(x, n, l); for (size_t i = 0; i < id.size(); i++) { u32 p = id[i]; if (l[i] < 1e-3 * a && dot(n[i], wide(N[p])) > .94 && star(p, x[i]) > star(p, X[p]) + 1e-4) X[p] = x[i], N[p] = slim(n[i]), loose[p] = 0; }
      std::vector<Crease*> cr; for (auto& c : along[nb]) if (kind[c.p] == 2) { double s = star(c.p, X[c.p]); if (s >= want) continue; D3 m{0, 0, 0}, t = unit(cross(c.a, c.b)); int k = 0; ring(c.p, [&](u32 q) { if (kind[q] >= 2 && std::fabs(dot(t, unit(X[q] - X[c.p]))) > .7) m = m + X[q], k++; }); if (wish(c.p, k == 2 ? m * .5 : X[c.p], 2, t, s, to)) g.push_back({c.p, 2, to, {X[c.p], X[c.p]}, {c.a, c.b}, {}, turned(c.p, c.a, c.b), true}), cr.push_back(&c); }
      if (g.empty()) return; refine(P, g); for (size_t i = 0; i < g.size(); i++) { auto& q = g[i]; if (q.ok && len(q.x - X[q.u]) < .6 * a && star(q.u, q.x) > star(q.u, X[q.u]) + 1e-4) X[q.u] = q.x, cr[i]->a = q.n[0], cr[i]->b = q.n[1]; }
    });
    apart([&](int nb, int) { Block& b = B[nb]; D3 to; for (u32 p : ids(b)) if (!kind[p]) { double s = star(p, X[p]); if (s >= want) continue; D3 m{0, 0, 0}; int k = 0; for (u32 i = first[p]; i < first[p + 1]; i++) for (int c = 0; c < 4; c++) if (u32 q = E[4 * (size_t)of[i] + c]; q != p) m = m + X[q], k++; if (wish(p, m * (1. / k), 0, m, s, to)) X[p] = to; } });
  }
  // +1 for an inner edge, -1 for an outer one: do the neighbours lie before or behind the planes?
  double turned(u32 p, D3 n, D3 r) const { double s = 0; ring(p, [&](u32 q) { double u = dot(n, X[q] - X[p]), v = dot(r, X[q] - X[p]); double e = std::fabs(u) > std::fabs(v) ? u : v; s += e; }); return s > 0 ? 1 : -1; }
  std::vector<std::pair<const char*, double>> spent; std::chrono::steady_clock::time_point since; void done(const char* what) { auto t = std::chrono::steady_clock::now(); if (what) spent.push_back({what, std::chrono::duration<double>(t - since).count()}); since = t; }   // seconds per step
  void single() { const size_t C = 65536; parallel(X.size() / C + 1, [&](size_t c, int) { for (size_t i = c * C; i < std::min(X.size(), (c + 1) * C); i++) X[i] = wide(slim(X[i])); }); }
  bool better() {
    const size_t np = X.size(); lists(E, 4, np, first, of); lists(F, 3, np, sfirst, sof); single(); X0 = X; N.assign(np, {0, 0, 0}); along.assign(B.size(), {}); more.assign(B.size(), {}); crossings = open = 0; area = thinArea = thinnest = usual = 0; for (double& x : angles) x = 0; dh = std::max(.01 * a, 2e-5 * std::max({std::fabs(org[0]) * a, std::fabs(org[1]) * a, std::fabs(org[2]) * a, (org[0] + nc[0]) * a, (org[1] + nc[1]) * a, (org[2] + nc[2]) * a}));
    loose.assign(np, 0); done("lists"); if (T && care < 2) improve(); else if (T) normals(), walls(); judge(); done("judge"); return true;
  }
  void improve() {
    pull(true); done("pull"); normals(); done("normals"); if (sharp) { attach(); } done("snap"); for (int i = 0; i < 8; i++) { smooth(i < 4 ? .5 : .4); done("smooth"); pull(false); done("pull"); if (sharp && i < 6) { attach(); } done("snap"); }
    if (sharp && !care) for (int i = 0; i < 3; i++) { size_t n = 0; for (int k = 0; k < 4; k++) if (size_t m = flip(); m) n += m; else break; if (!(n + split())) break; done("split"); for (int k = 0; k < 3; k++) { smooth(.4); done("smooth"); pull(false); done("pull"); attach(); done("snap"); } }
    for (int i = 0; i < 3; i++) smooth(.45); done("smooth");
    normals(); if (sharp) open = split(false);
    single();
    // moved points must not push the surface through another part of it: where it does, they go back. This is decided for points in single precision, so that it also holds for an STL or 3MF of the surface
    for (int i = 0; i < 20; i++) { Crossing c{&X[0].x, F.data(), F.size() / 3, {}, {}, {}, 0}; c.run(); crossings = c.found.size(); places.clear(); for (auto& q : c.found) places.push_back(X[F[3 * (size_t)q.first]]); if (!crossings || i == 19) break; if (i && !care && yield(c.found)) continue; std::vector<u32> back; for (auto& q : c.found) for (u32 t : {q.first, q.second}) for (int k = 0; k < 3; k++) back.push_back(F[3 * (size_t)t + k]); if (i > 2) for (size_t k = 0, m = back.size(); k < m; k++) ring(back[k], [&](u32 q) { back.push_back(q); }); bool any = false; for (u32 p : back) if (len(X[p] - X0[p]) > 0) { for (double t : {.5, 1.}) { D3 y = i > 2 || t == 1 ? X0[p] : (X[p] + X0[p]) * .5; if (star(p, y) >= std::min(FLAT, star(p, X[p]))) { any = true; X[p] = wide(slim(y)); if (kind[p] > 1) kind[p] = 1; break; } } } if (!any && i > 2) break; }
    done("cross"); walls(); done("walls");
  }
  size_t crossings = 0;
  // --- what is certain: every element positive, every point of the surface with one ring of triangles. Angles between faces in degrees: smallest, largest, and those that 1 % and 0.1 % of the elements stay below
  double angles[4] = {}, volume = 0, off = 0; size_t wrong = 0, torn = 0, away = 0;
  // sides of elements that are neither shared with exactly one other element, which lies beyond, nor on the surface exactly once
  size_t gaps() const {
    const size_t C = 8192, ne = E.size() / 4; std::vector<u8> outer(ne, 0); std::atomic<size_t> bad{0}; for (u32 w : W) { if (outer[w >> 2] >> (w & 3) & 1) bad++; outer[w >> 2] |= 1 << (w & 3); } static constexpr int FC[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};
    parallel(ne / C + 1, [&](size_t c, int) { size_t n = 0; for (size_t i = c * C; i < std::min(ne, (c + 1) * C); i++) for (int k = 0; k < 4; k++) { const u32 *e = &E[4 * i], p = e[FC[k][0]], q = e[FC[k][1]], r = e[FC[k][2]]; int m = 0; bool beyond = true; for (u32 j = first[p]; j < first[p + 1]; j++) if (const u32 t = of[j]; t != i) { const u32* o = &E[4 * (size_t)t]; if (!has(o, 4, q) || !has(o, 4, r)) continue; m++; for (int d = 0; d < 4; d++) if (o[d] != p && o[d] != q && o[d] != r) beyond &= volume6(X[p], X[q], X[r], X[o[d]]) > 0; } n += m + (outer[i] >> k & 1) != 1 || !beyond; } bad += n; }); return bad; }
  size_t astray() const { size_t n = 0; for (size_t t = 0; t < W.size(); t++) { bool ok = W[t] >> 2 < E.size() / 4; const u32* e = ok ? &E[4 * (size_t)(W[t] >> 2)] : nullptr; for (u32 k = 0; ok && k < 4; k++) ok = has(&F[3 * t], 3, e[k]) == (k != (W[t] & 3)); n += !ok; } return n; }   // triangles that are not a side of the element said to be behind them
  void judge() {
    const size_t C = 16384, ne = E.size() / 4; struct R { double lo = 180, hi = 0, v = 0; size_t bad = 0; std::array<u32, 1801> h{}; }; std::vector<R> r(threads()); std::atomic<size_t> t{0};
    parallel(ne / C + 1, [&](size_t c, int w) { R& q = r[w]; for (size_t i = c * C; i < std::min(ne, (c + 1) * C); i++) { D3 p[4]; for (int k = 0; k < 4; k++) p[k] = X[E[4 * i + k]]; D3 n[4] = {unit(cross(p[2] - p[1], p[3] - p[1])), unit(cross(p[3] - p[0], p[2] - p[0])), unit(cross(p[1] - p[0], p[3] - p[0])), unit(cross(p[2] - p[0], p[1] - p[0]))}; double v = volume6(p[0], p[1], p[2], p[3]), lo = -1, hi = 1; q.v += v / 6; q.bad += !(v > 0); for (int a = 0; a < 4; a++) for (int b = 0; b < a; b++) { double d = -dot(n[a], n[b]); lo = std::max(lo, d); hi = std::min(hi, d); } double x = std::acos(std::clamp(lo, -1., 1.)) * 57.29577951308232; q.lo = std::min(q.lo, x); q.hi = std::max(q.hi, std::acos(std::clamp(hi, -1., 1.)) * 57.29577951308232); q.h[(int)(x * 10)]++; } });
    R a; for (auto& q : r) { a.lo = std::min(a.lo, q.lo); a.hi = std::max(a.hi, q.hi); a.v += q.v; a.bad += q.bad; for (int i = 0; i < 1801; i++) a.h[i] += q.h[i]; } angles[0] = a.lo; angles[1] = a.hi; volume = a.v; wrong = a.bad + astray() + gaps(); size_t s = 0; for (int i = 0; i < 1801; i++) { s += a.h[i]; if (angles[2] == 0 && s >= ne / 100.) angles[2] = i * .1; if (angles[3] == 0 && s >= ne / 1000.) angles[3] = i * .1; }
    parallel(X.size() / C + 1, [&](size_t c, int) { size_t bad = 0; for (size_t p = c * C; p < std::min(X.size(), (c + 1) * C); p++) if (kind[p]) { u32 n = sfirst[p + 1] - sfirst[p], from[64], to[64]; if (!n || n > 64) { bad++; continue; } for (u32 k = 0; k < n; k++) { const u32* f = &F[3 * (size_t)sof[sfirst[p] + k]]; int j = f[0] == p ? 0 : f[1] == p ? 1 : 2; from[k] = f[(j + 1) % 3]; to[k] = f[(j + 2) % 3]; } u32 at = from[0]; bool ok = true; for (u32 i = 0; ok && i < n; i++) { u32 next = 0; int m = 0; for (u32 k = 0; k < n; k++) if (from[k] == at) next = to[k], m++; ok = m == 1 && (next == from[0]) == (i == n - 1); at = next; } bad += !ok; } t += bad; }); torn = t; away = 0; for (u8 l : loose) away += l;
  }
  void tidy() { auto drop = [](auto& v) { std::remove_reference_t<decltype(v)>().swap(v); }; drop(first); drop(of); drop(sfirst); drop(sof); drop(N); drop(X0); drop(along); drop(loose); drop(more); drop(failed); drop(calm); drop(places); drop(B); drop(grid); }
  // --- walls with less than two elements
  double area = 0, thinArea = 0, thinnest = 0, usual = 0; D3 where{0, 0, 0};   // of the surface; of the part of it with only one element behind it; the smallest thickness there and the one below which 5 % of it lies; the place
  void walls() {
    const size_t C = 16384, ne = E.size() / 4; std::vector<u8> mark(X.size(), 0); std::vector<std::vector<float>> found(ne / C + 1); std::vector<std::pair<double, D3>> least(found.size(), {1e300, {}});
    parallel(found.size(), [&](size_t c, int) { for (size_t i = c * C; i < std::min(ne, (c + 1) * C); i++) for (int k = 0; k < 6; k++) { u32 p = E[4 * i + EDGE[k][0]], q = E[4 * i + EDGE[k][1]]; if (kind[p] != 1 || kind[q] != 1 || dot(N[p], N[q]) > -.3f) continue; D3 d = X[q] - X[p]; double l = len(d); if (std::fabs(dot(d, wide(N[p]))) < .5 * l) continue; bool near = false; ring(p, [&](u32 r) { near |= r == q; }); if (near) continue; __atomic_store_n(&mark[p], 1, __ATOMIC_RELAXED); __atomic_store_n(&mark[q], 1, __ATOMIC_RELAXED); found[c].push_back((float)l); if (l < least[c].first) least[c] = {l, (X[p] + X[q]) * .5}; } });
    std::vector<double> A(F.size() / 3 / C + 1, 0), H(A.size(), 0); parallel(A.size(), [&](size_t c, int) { for (size_t t = c * C; t < std::min(F.size() / 3, (c + 1) * C); t++) { const u32* f = &F[3 * t]; double s = .5 * len(cross(X[f[1]] - X[f[0]], X[f[2]] - X[f[0]])); A[c] += s; H[c] += s * (mark[f[0]] + mark[f[1]] + mark[f[2]]) / 3; } }); area = thinArea = 0; for (size_t c = 0; c < A.size(); c++) area += A[c], thinArea += H[c];
    std::vector<float> all; for (auto& f : found) all.insert(all.end(), f.begin(), f.end()); if (all.empty()) return; for (auto& l : least) if (l.first < 1e299 && (thinnest == 0 || l.first < thinnest)) thinnest = l.first, where = l.second; std::nth_element(all.begin(), all.begin() + all.size() / 20, all.end()); usual = all[all.size() / 20]; }
  // --- quadratic elements: a point in the middle of every edge, on the surface where the edge lies there
  static constexpr int EDGE[6][2] = {{0, 1}, {1, 2}, {2, 0}, {0, 3}, {1, 3}, {2, 3}};
  std::vector<D3> Y; std::vector<u32> G; size_t curved = 0, stiff = 0;   // midside points; six per element; edges on the surface, and those that could not bend all the way
  double least(const u32* e, const u32* g, double* size = nullptr) const {   // smallest coefficient of the element's volume change in Bernstein form, relative to the straight element: positive means valid everywhere
    static constexpr int ID[4][4] = {{-1, 0, 2, 3}, {0, -1, 1, 4}, {2, 1, -1, 5}, {3, 4, 5, -1}}; D3 b[4][4], c[3][4]; for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) b[i][j] = i == j ? X[e[i]] : Y[g[ID[i][j]]] * 2 - (X[e[i]] + X[e[j]]) * .5; for (int k = 0; k < 3; k++) for (int j = 0; j < 4; j++) c[k][j] = b[k + 1][j] - b[0][j];
    double s[64] = {}; int n[64] = {}; for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) { D3 x = cross(c[0][i], c[1][j]); for (int k = 0; k < 4; k++) { int p = i, q = j, r = k; if (p > q) std::swap(p, q); if (q > r) std::swap(q, r); if (p > q) std::swap(p, q); int m = p * 16 + q * 4 + r; s[m] += dot(x, c[2][k]); n[m]++; } } double w = 1e300, t = 0; for (int m = 0; m < 64; m++) if (n[m]) w = std::min(w, s[m] / n[m]), t += s[m] / n[m]; if (size) *size = t / 15; return 8 * w / volume6(X[e[0]], X[e[1]], X[e[2]], X[e[3]]); }   // the 20 coefficients have the same share in the volume: 8 / 6 / 20
  bool middles() {
    const size_t ne = E.size() / 4, np = X.size(), C = 16384; std::vector<u32> at(np + 1, 0), end; if (ne > 0x2aaaaaaau / 1) return fail("the mesh has too many elements for midside points; use larger ones");
    { std::vector<u32> to(6 * ne); parallel(ne / C + 1, [&](size_t c, int) { for (size_t i = c * C; i < std::min(ne, (c + 1) * C); i++) for (auto& k : EDGE) __atomic_fetch_add(&at[std::min(E[4 * i + k[0]], E[4 * i + k[1]])], 1u, __ATOMIC_RELAXED); }); u32 s = 0; for (u32& f : at) { u32 k = f; f = s; s += k; } std::vector<u32> fillAt(at.begin(), at.end() - 1), own(np + 1, 0);
      parallel(ne / C + 1, [&](size_t c, int) { for (size_t i = c * C; i < std::min(ne, (c + 1) * C); i++) for (auto& k : EDGE) { u32 p = E[4 * i + k[0]], q = E[4 * i + k[1]]; to[__atomic_fetch_add(&fillAt[std::min(p, q)], 1u, __ATOMIC_RELAXED)] = std::max(p, q); } }); parallel(np / C + 1, [&](size_t c, int) { for (size_t p = c * C; p < std::min(np, (c + 1) * C); p++) { std::sort(to.begin() + at[p], to.begin() + at[p + 1]); own[p] = (u32)(std::unique(to.begin() + at[p], to.begin() + at[p + 1]) - to.begin()) - at[p]; } });
      s = 0; for (size_t p = 0; p < np; p++) { u32 k = own[p], o = at[p]; for (u32 i = 0; i < k; i++) to[s + i] = to[o + i]; at[p] = s; s += k; } at[np] = s; to.resize(s); end = std::vector<u32>(to.begin(), to.end()); }
    auto id = [&](u32 p, u32 q) { if (p > q) std::swap(p, q); return (u32)(std::lower_bound(end.begin() + at[p], end.begin() + at[p + 1], q) - end.begin()); }; auto mid = [&](u32 p, u32 q) { return (X[p] + X[q]) * .5; };
    Y.resize(end.size()); G.resize(6 * ne); parallel(np / C + 1, [&](size_t c, int) { for (size_t p = c * C; p < std::min(np, (c + 1) * C); p++) for (u32 i = at[p]; i < at[p + 1]; i++) Y[i] = mid((u32)p, end[i]); }); parallel(ne / C + 1, [&](size_t c, int) { for (size_t i = c * C; i < std::min(ne, (c + 1) * C); i++) for (int k = 0; k < 6; k++) G[6 * i + k] = id(E[4 * i + EDGE[k][0]], E[4 * i + EDGE[k][1]]); });
    curved = F.size() / 2; if (!T) return true; std::vector<u8> less(Y.size(), 0);
    sweep([&](Block& b, int, Probe& P) { std::vector<u32> i1, i2; std::vector<D3> x, x0, n; std::vector<double> l; std::vector<Goal> g; for (u32 p : ids(b)) if (kind[p]) ring(p, [&](u32 q) { if (q < p) return; D3 m = mid(p, q); if (kind[p] >= 2 && kind[q] >= 2) { Goal c{id(p, q), 2, m, {}, {}, {}, 0, true}; int k = 0; for (u32 i = sfirst[p]; i < sfirst[p + 1] && k < 2; i++) { const u32* t = &F[3 * (size_t)sof[i]]; if (t[0] != q && t[1] != q && t[2] != q) continue; c.p[k] = (X[t[0]] + X[t[1]] + X[t[2]]) * (1. / 3); c.n[k++] = unit(cross(X[t[1]] - X[t[0]], X[t[2]] - X[t[0]])); } if (k == 2 && dot(c.n[0], c.n[1]) < BEND) { g.push_back(c); return; } } i1.push_back(id(p, q)); x.push_back(m); });
      x0 = x; if (!x.empty()) P.onto(x, n, l); for (size_t i = 0; i < x.size(); i++) if (l[i] < .01 * a && len(x[i] - x0[i]) < .3 * a) Y[i1[i]] = x[i]; if (!g.empty()) refine(P, g); for (auto& c : g) if (c.ok && len(c.x - c.near) < .3 * a) Y[c.u] = c.x; });
    for (int round = 0; round < 12; round++) { std::atomic<size_t> bad{0}; std::vector<u8> now(Y.size(), 0); parallel(ne / C + 1, [&](size_t c, int) { for (size_t i = c * C; i < std::min(ne, (c + 1) * C); i++) { const u32 *e = &E[4 * i], *g = &G[6 * i]; if ((kind[e[0]] > 0) + (kind[e[1]] > 0) + (kind[e[2]] > 0) + (kind[e[3]] > 0) < 2 || least(e, g) >= .2) continue; bad++; for (int k = 0; k < 6; k++) __atomic_store_n(&now[g[k]], 1, __ATOMIC_RELAXED); } }); if (!bad) break; parallel(np / C + 1, [&](size_t c, int) { for (size_t p = c * C; p < std::min(np, (c + 1) * C); p++) for (u32 i = at[p]; i < at[p + 1]; i++) if (now[i]) { D3 m = mid((u32)p, end[i]); Y[i] = round < 6 ? m + (Y[i] - m) * .5 : m; less[i] = 1; } }); }
    stiff = 0; for (size_t t = 0; t < W.size(); t++) for (int k = 0; k < 6; k++) { int c = W[t] & 3; if (EDGE[k][0] != c && EDGE[k][1] != c) stiff += less[G[6 * (size_t)(W[t] >> 2) + k]]; } stiff /= 2;
    std::vector<double> v(ne / C + 1, 0); parallel(v.size(), [&](size_t c, int) { for (size_t i = c * C; i < std::min(ne, (c + 1) * C); i++) { double s; least(&E[4 * i], &G[6 * i], &s); v[c] += s; } }); volume = 0; for (double s : v) volume += s; return true;
  }
  bool fill(F3 lo, F3 hi, double most) {
    done(nullptr); if (!blocks(lo, hi)) return false; done("blocks"); { size_t full = 0; for (auto& b : B) full += b.full; if (!enough((full * (coarse ? .1 : 1) + (B.size() - full) * .5) * 6144, most)) return false; } sample(); done("sample"); for (auto& b : B) b.level.clear();
    for (rounds = 1;; rounds++) { warp(); if (flats()) continue; if (rings()) break; } done("warp");
    levels();
    calm.assign(B.size(), 0);   // should a finished mesh not pass every check, then again: first with calm blocks around the faults, later with less done everywhere. Without any moves it passes by construction
    for (int again = care = 0; care < 3;) { if (!lists(most)) return false; done("fill"); if (E.empty()) return fail("nothing of the body is large enough for elements of this size"); better(); if (!T || !(wrong || torn || crossings)) break; if (care || wrong || torn || ++again > 4) { care++; continue; }
      repeated = again; for (D3 x : places) { int c[3]; const double q[3] = {x.x, x.y, x.z}; for (int k = 0; k < 3; k++) c[k] = (int)std::floor((q[k] / a - org[k]) / S); for (int z = -1; z < 2; z++) for (int y = -1; y < 2; y++) for (int w = -1; w < 2; w++) { const int i = c[0] + w, j = c[1] + y, k = c[2] + z; if ((unsigned)i < (unsigned)nb[0] && (unsigned)j < (unsigned)nb[1] && (unsigned)k < (unsigned)nb[2]) if (int o = grid[((size_t)k * nb[1] + j) * nb[0] + i]; o >= 0) calm[o] = 1; } } }
    if (quadratic && !middles()) return false; done("middles"); tidy(); return true;
  }
};

// Rows of text for a file, made on all cores in blocks and written one after the other, so that the memory does not grow with the file.
struct Column { const char* before; int kind; const void* data; int stride; u64 add; int width; };   // text before the value; 0: whole numbers + add, 1: running number + add, 2: decimals of 64 bits, 3: the same in at most 16 characters with a point, as Nastran wants them; width 0: as short as possible
inline bool rows(const char* path, u64 n, const std::vector<Column>& col, const char* after) {
  FILE* f = fopen(path, "ab"); if (!f) return fail(str("cannot write ") + path); constexpr u64 C = 16384; const size_t many = threads() * 2; std::vector<str> part(many); bool ok = true;
  for (u64 at = 0; ok && at < n; at += many * C) { const size_t k = std::min<u64>(many, (n - at + C - 1) / C); parallel(k, [&](size_t q, int) { str& o = part[q]; o.clear(); char b[64]; for (u64 i = at + q * C; i < std::min(n, at + (q + 1) * C); i++) { for (auto& c : col) { o += c.before; char* e = b; if (c.kind < 2) e = std::to_chars(b, b + 40, c.kind ? i + c.add : ((const u32*)c.data)[i * c.stride] + c.add).ptr; else { double v = ((const double*)c.data)[i * c.stride]; if (v == 0) v = 0; e = std::to_chars(b, b + 40, v, std::chars_format::general, c.kind == 3 ? 9 : 10).ptr; if (c.kind == 3 && !std::memchr(b, '.', e - b)) { char* x = (char*)std::memchr(b, 'e', e - b); if (!x) *e++ = '.'; else { std::memmove(x + 1, x, e - x); *x = '.'; e++; } } } for (int w = (int)(e - b); w < c.width; w++) o += ' '; o.append(b, e - b); } o += after; } });
    for (size_t q = 0; ok && q < k; q++) ok = fwrite(part[q].data(), 1, part[q].size(), f) == part[q].size(); }
  ok &= fclose(f) == 0; return ok || fail(str("the disk is full or ") + path + " cannot be written"); }
}  // namespace fk
