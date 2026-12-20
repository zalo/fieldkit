// Turns a field into a closed triangle mesh: sparse dual marching cubes with vertices placed on creases and corners.
#pragma once
#include <bitset>
#include "leaves.h"
namespace fk {
struct Surface { std::vector<F3> v; std::vector<u32> t; int64_t samples = 0, blocks = 0; };
// Patch of each cube edge for every corner sign pattern (8 bits) and choice on ambiguous faces (6 bits)
struct Cube {
  static constexpr int EC[12][2] = {{0, 1}, {2, 3}, {4, 5}, {6, 7}, {0, 2}, {1, 3}, {4, 6}, {5, 7}, {0, 4}, {1, 5}, {2, 6}, {3, 7}};   // corner = x + 2y + 4z; edges 0-3 along x, 4-7 y, 8-11 z
  static constexpr int FC[6][4] = {{0, 2, 6, 4}, {1, 3, 7, 5}, {0, 1, 5, 4}, {2, 3, 7, 6}, {0, 1, 3, 2}, {4, 5, 7, 6}};                  // -x +x -y +y -z +z, corners in cycle order
  u8 patch[256][64][12]; u8 count[256][64]; u8 amb[256]; u8 same[256];                                                                      // same: ambiguous faces whose two crossings lie on one patch
  static int edgeOf(int a, int b) { for (int e = 0; e < 12; e++) if ((EC[e][0] == a && EC[e][1] == b) || (EC[e][0] == b && EC[e][1] == a)) return e; return -1; }
  Cube() {
    int fe[6][4]; for (int f = 0; f < 6; f++) for (int k = 0; k < 4; k++) fe[f][k] = edgeOf(FC[f][k], FC[f][(k + 1) % 4]);
    for (int c = 0; c < 256; c++) { amb[c] = same[c] = 0; for (int f = 0; f < 6; f++) { bool s[4]; for (int k = 0; k < 4; k++) s[k] = c >> FC[f][k] & 1; if (s[0] == s[2] && s[1] == s[3] && s[0] != s[1]) amb[c] |= 1 << f; }
      for (int m = 0; m < 64; m++) { int p[12]; for (int e = 0; e < 12; e++) p[e] = e; auto root = [&](int e) { while (p[e] != e) e = p[e]; return e; }; for (int f = 0; f < 6; f++) { std::vector<int> act; for (int k = 0; k < 4; k++) if ((c >> FC[f][k] & 1) != (c >> FC[f][(k + 1) % 4] & 1)) act.push_back(k); if (act.size() == 2) p[root(fe[f][act[0]])] = root(fe[f][act[1]]); if (act.size() == 4) { bool in = m >> f & 1; for (int k = 0; k < 4; k++) if (bool(c >> FC[f][k] & 1) != in) p[root(fe[f][k])] = root(fe[f][(k + 3) % 4]); } }
        int n = 0, id[12]; for (int e = 0; e < 12; e++) id[e] = -1; for (int e = 0; e < 12; e++) { bool on = (c >> EC[e][0] & 1) != (c >> EC[e][1] & 1); if (!on) { patch[c][m][e] = 255; continue; } int r = root(e); if (id[r] < 0) id[r] = n++; patch[c][m][e] = id[r]; } count[c][m] = n; }
      for (int f = 0; f < 6; f++) if (amb[c] >> f & 1) { int a = patch[c][0][fe[f][0]]; bool all = true; for (int k = 1; k < 4; k++) all &= patch[c][0][fe[f][k]] == a; if (all) same[c] |= 1 << f; }
    }
  }
};
inline const Cube& cube() { static const Cube* c = new Cube; return *c; }
// Symmetric 3x3 eigen decomposition (Jacobi)
inline void eig3(double A[3][3], double V[3][3]) { for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) V[i][j] = i == j; for (int s = 0; s < 12; s++) { double off = std::fabs(A[0][1]) + std::fabs(A[0][2]) + std::fabs(A[1][2]); if (off < 1e-14) break; for (int p = 0; p < 2; p++) for (int q = p + 1; q < 3; q++) { if (std::fabs(A[p][q]) < 1e-300) continue; double h = (A[q][q] - A[p][p]) / (2 * A[p][q]), t = (h >= 0 ? 1 : -1) / (std::fabs(h) + std::sqrt(h * h + 1)), c = 1 / std::sqrt(t * t + 1), k = t * c; for (int i = 0; i < 3; i++) { double a = A[i][p], b = A[i][q]; A[i][p] = c * a - k * b; A[i][q] = k * a + c * b; } for (int i = 0; i < 3; i++) { double a = A[p][i], b = A[q][i]; A[p][i] = c * a - k * b; A[q][i] = k * a + c * b; } for (int i = 0; i < 3; i++) { double a = V[i][p], b = V[i][q]; V[i][p] = c * a - k * b; V[i][q] = k * a + c * b; } } } }

// Values and gradients of a program at scattered points
struct Sampler {
  std::vector<float> mem, x, y, z;
  void at(const Prog& g, const std::vector<F3>& p, std::vector<float>& r) { size_t n = p.size(); r.resize(n); x.resize(BATCH); y.resize(BATCH); z.resize(BATCH); for (size_t s = 0; s < n; s += BATCH) { int k = (int)std::min<size_t>(BATCH, n - s); for (int i = 0; i < k; i++) { x[i] = p[s + i].x; y[i] = p[s + i].y; z[i] = p[s + i].z; } const float* in[3] = {x.data(), y.data(), z.data()}; float* o = r.data() + s; g.run(in, &o, k, mem); } }
  // kink: whether an edge of the body passes between the points that a gradient is taken from, which makes it a mixture of two
  void grad(const Prog& g, const std::vector<F3>& p, float h, std::vector<F3>& r, std::vector<u8>* kink = nullptr) { std::vector<F3> q; q.reserve(p.size() * 6); for (F3 a : p) { q.push_back({a.x + h, a.y, a.z}); q.push_back({a.x - h, a.y, a.z}); q.push_back({a.x, a.y + h, a.z}); q.push_back({a.x, a.y - h, a.z}); q.push_back({a.x, a.y, a.z + h}); q.push_back({a.x, a.y, a.z - h}); } std::vector<float> f; at(g, q, f); r.resize(p.size()); if (kink) kink->assign(p.size(), 0); for (size_t i = 0; i < p.size(); i++) { const float* u = &f[6 * i]; r[i] = {u[0] - u[1], u[2] - u[3], u[4] - u[5]}; if (!kink) continue; float a = 0, b = 0; for (int k = 0; k < 6; k += 2) { a = std::max(a, std::fabs(u[k] + u[k + 1])); b = std::max(b, std::fabs(u[k] - u[k + 1])); } (*kink)[i] = a > .04f * b; } }
};

// Memory in bytes: what is free now (with what the system can take back from its file cache), and all there is. In the browser: what a phone allows.
struct Room { double free = 8e9, all = 16e9; };
inline Room room() {
  Room r;
#ifdef __wasm__
  r.free = r.all = 1e9;
#else
  if (FILE* f = fopen("/proc/meminfo", "r")) { char l[128]; double k; while (fgets(l, sizeof l, f)) { if (sscanf(l, "MemAvailable: %lf", &k) == 1) r.free = 1024 * k; if (sscanf(l, "MemTotal: %lf", &k) == 1) r.all = 1024 * k; } fclose(f); }
#endif
  return r;
}
// Refuses a mesh of so many blocks of 8 x 8 x 8 cells when it would not fit: a block takes about 12 kB while the mesh is made, and gives about 150 triangles. Small meshes always pass.
inline bool fits(double blocks, float h) {
  const double need = 12000 * blocks; if (need < 200e6) return true; const Room r = room(); const bool never = need > .7 * r.all; if (!never && need < .7 * r.free) return true;
  auto size = [](double b) { char s[40]; if (b < 1e9) snprintf(s, sizeof s, "%.0f MB", b / 1e6); else snprintf(s, sizeof s, "%.1f GB", b / 1e9); return str(s); }; const double n = 150 * blocks; char s[400], c[40]; if (n < 1e6) snprintf(c, sizeof c, "%.0f thousand", n / 1e3); else snprintf(c, sizeof c, "%.3g million", n / 1e6);
#ifdef __wasm__
  const str why = "more than the " + size(r.all) + " that a browser can spare; use larger cells";
#else
  const str why = never ? "more than this machine has (" + size(r.all) + "); use larger cells" : "but only " + size(r.free) + " are free now, because other programs use the rest; try again later, or use larger cells";
#endif
  snprintf(s, sizeof s, "a mesh with cells of %.3g mm would have about %s triangles and need about %s of memory, %s", (double)h, c, size(need).c_str(), why.c_str()); return fail(s);
}
inline bool surface(const Tape& T, F3 blo, F3 bhi, float h, bool sharp, Surface& out) {
  constexpr int S = 8, W = S + 1; static constexpr float SHIFT[3] = {.3819f, .4271f, .3463f}; const Cube& Q = cube(); int nb[3]; F3 org; const double B0 = (double)S * h;
  { double lo[3] = {blo.x, blo.y, blo.z}, hi[3] = {bhi.x, bhi.y, bhi.z}, o[3]; for (int i = 0; i < 3; i++) { if (!(hi[i] > lo[i]) || !std::isfinite(hi[i] - lo[i])) return fail("the body has no finite bounds; give some with .bounded(lo, hi)"); double a = std::floor((lo[i] - h) / B0), n = std::ceil((hi[i] + h) / B0) - a; if (n > 1024) return fail("resolution is too fine for the size of the body"); nb[i] = (int)n; o[i] = a * S; } org = {(float)o[0], (float)o[1], (float)o[2]}; }   // in cells, on a grid fixed in space so that samples repeat when only a parameter changes
  const int nc[3] = {nb[0] * S, nb[1] * S, nb[2] * S}; auto pos = [&](int i, int j, int k) { return F3{(org.x + i + SHIFT[0]) * h, (org.y + j + SHIFT[1]) * h, (org.z + k + SHIFT[2]) * h}; };
  // SHIFT: faces mostly lie at round numbers, and samples would lie in them on a grid through the origin. There the field is zero where two bodies only touch (a boss on a plate), and they would come out as two.
  float R = std::max(std::max(std::fabs(blo.x), std::fabs(bhi.x)), std::max(std::max(std::fabs(blo.y), std::fabs(bhi.y)), std::max(std::fabs(blo.z), std::fabs(bhi.z)))), dh = std::max(.01f * h, 2e-5f * R);   // dh: step for gradients; it can leave the block, so the simplified graphs must hold there too
  // 1. octree descent with interval bounds; each region carries the part of the graph that matters inside it
  // Regions sit at multiples of their size in space, not in the box, so that their bounds repeat as well.
  struct Region { int x, y, z, s; std::shared_ptr<Tape> t; }; int top = 1; while (top < std::max(nb[0], std::max(nb[1], nb[2]))) top *= 2; std::vector<Region> cur, leaf, solid; auto whole = std::make_shared<Tape>(T); auto inside = [&](const Region& r) { return r.x < nb[0] && r.y < nb[1] && r.z < nb[2] && r.x + r.s > 0 && r.y + r.s > 0 && r.z + r.s > 0; };
  { int o[3]; float g[3] = {org.x, org.y, org.z}; for (int i = 0; i < 3; i++) { int a = (int)std::lround(g[i] / S), m = a % top; o[i] = -(m < 0 ? m + top : m); } for (int c = 0; c < 8; c++) { Region r{o[0] + (c & 1) * top, o[1] + (c >> 1 & 1) * top, o[2] + (c >> 2) * top, top, whole}; if (inside(r)) cur.push_back(r); } }
  while (!cur.empty()) {
    std::vector<std::vector<Region>> nx(cur.size()); std::vector<u8> keep(cur.size(), 0);
    parallel(cur.size(), [&](size_t n, int) { Region& r = cur[n]; static thread_local std::vector<Iv> v; static thread_local std::vector<u8> pk; F3 a = pos(r.x * S, r.y * S, r.z * S), b = pos((r.x + r.s) * S, (r.y + r.s) * S, (r.z + r.s) * S); Iv in[3] = {{a.x - dh, b.x + dh}, {a.y - dh, b.y + dh}, {a.z - dh, b.z + dh}}; intervals(*r.t, in, v, pk); Iv q = v[r.t->out[0]]; double e = 1e-6 * (std::fabs(a.x) + std::fabs(a.y) + std::fabs(a.z) + std::fabs(b.x) + std::fabs(b.y) + std::fabs(b.z)); if (q.lo > e) return; if (q.hi < -e) { keep[n] = 2; return; } bool cut = false; for (u8 c : pk) if (c) { cut = true; break; } if (cut) { auto s = std::make_shared<Tape>(); specialize(*r.t, pk, *s); if (s->ins.size() < r.t->ins.size()) r.t = s; }
      if (r.s == 1) { keep[n] = 1; return; } int m = r.s / 2; for (int c = 0; c < 8; c++) { Region k{r.x + (c & 1) * m, r.y + (c >> 1 & 1) * m, r.z + (c >> 2) * m, m, r.t}; if (inside(k)) nx[n].push_back(k); } });
    std::vector<Region> next; for (size_t i = 0; i < cur.size(); i++) { if (keep[i] == 1) leaf.push_back(std::move(cur[i])); else if (keep[i]) { cur[i].t.reset(); solid.push_back(std::move(cur[i])); } for (auto& k : nx[i]) next.push_back(std::move(k)); } cur = std::move(next); if (cur.size() + leaf.size() > 20000) { double n = double(leaf.size()); for (auto& r : cur) n += (double)r.s * r.s; if (!fits(n, h)) return false; }
  }
  // 2. sample the remaining blocks and place one vertex per surface patch and cell
  struct Cell { u16 id; u8 cfg, mask; u32 v; }; struct Block { std::vector<Cell> c; std::vector<F3> v; std::vector<int16_t> at; u32 base = 0; std::bitset<W * W * W> in; }; std::vector<Block> B(leaf.size()); std::vector<int> grid((size_t)nb[0] * nb[1] * nb[2], -1); for (size_t i = 0; i < leaf.size(); i++) grid[((size_t)leaf[i].z * nb[1] + leaf[i].y) * nb[0] + leaf[i].x] = (int)i;   // -1: all outside, -2: all inside
  for (auto& r : solid) for (int z = std::max(r.z, 0); z < std::min(r.z + r.s, nb[2]); z++) for (int y = std::max(r.y, 0); y < std::min(r.y + r.s, nb[1]); y++) { const int x0 = std::max(r.x, 0), x1 = std::min(r.x + r.s, nb[0]); if (x1 > x0) std::fill_n(&grid[((size_t)z * nb[1] + y) * nb[0] + x0], x1 - x0, -2); }
  const bool remember = leaf.size() * 6000. * T.leaves.size() < (Memo::NS > 1 ? 128e6 : 32e6);   // more would not stay in the memo until the next mesh, only fill it
  std::vector<Sampler> sm(threads()); std::atomic<int64_t> count{0}; // vertices of the given cells; f holds corner values of every cell
  auto place = [&](const Prog& g, Sampler& s, const Region& r, std::vector<Cell>& cells, const std::vector<std::array<float, 8>>& f, std::vector<F3>& V) {
    // crossings are shared by up to four cells of the block, so each one is solved once
    struct E { u32 cell, at; u8 e; }; std::vector<E> es; std::vector<F3> a, d, p; std::vector<float> ta, tb, fa, fb, fm; std::vector<int> seen(3 * W * W * W, -1);
    for (size_t n = 0; n < cells.size(); n++) { int c = cells[n].id, cx = c % S, cy = c / S % S, cz = c / S / S; for (int e = 0; e < 12; e++) if (Q.patch[cells[n].cfg][cells[n].mask][e] != 255) { int i = Cube::EC[e][0], j = Cube::EC[e][1], x = cx + (i & 1), y = cy + (i >> 1 & 1), z = cz + (i >> 2); int& k = seen[((z * W + y) * W + x) * 3 + e / 4]; if (k < 0) { k = (int)a.size(); F3 u = pos(r.x * S + x, r.y * S + y, r.z * S + z), w = pos(r.x * S + cx + (j & 1), r.y * S + cy + (j >> 1 & 1), r.z * S + cz + (j >> 2)); a.push_back(u); d.push_back(w - u); ta.push_back(0); tb.push_back(1); fa.push_back(f[n][i]); fb.push_back(f[n][j]); } es.push_back({(u32)n, (u32)k, (u8)e}); } }
    size_t m = a.size(); p.resize(m); std::vector<float> t(m); auto guess = [&](size_t i) { float w = fa[i] / (fa[i] - fb[i]); return !(w > .02f) ? .02f : w > .98f ? .98f : w; }; std::vector<u32> open(m); std::vector<float> near(m); for (size_t i = 0; i < m; i++) { open[i] = (u32)i; near[i] = std::max(1e-4f * (std::fabs(fa[i]) + std::fabs(fb[i])), 1e-5f * h); } int64_t solved = 0; for (int it = 0; it < 12 && !open.empty(); it++) { p.resize(open.size()); for (size_t k = 0; k < open.size(); k++) { u32 i = open[k]; t[i] = ta[i] + (tb[i] - ta[i]) * (it > 1 && it % 2 == 0 ? .5f : guess(i)); p[k] = a[i] + d[i] * t[i]; } s.at(g, p, fm); solved += (int64_t)p.size(); size_t k1 = 0; for (size_t k = 0; k < open.size(); k++) { u32 i = open[k]; if ((fm[k] < 0) == (fa[i] < 0)) { ta[i] = t[i]; fa[i] = fm[k]; } else { tb[i] = t[i]; fb[i] = fm[k]; } if (!(std::fabs(fm[k]) <= near[i]) && tb[i] - ta[i] > .001f) open[k1++] = i; } open.resize(k1); }   // most take two or three rounds; more where the field is flat on both sides, as beside the face of another body
    p.resize(m); for (size_t i = 0; i < m; i++) { float w = fa[i] / (fa[i] - fb[i]); if (!(w >= 0 && w <= 1)) w = .5f; p[i] = a[i] + d[i] * (ta[i] + (tb[i] - ta[i]) * w); }
    std::vector<u8> kink; std::vector<F3> N; if (sharp) { /* four points instead of six would tilt the normals on edges */ s.grad(g, p, dh, N, &kink); for (F3& u : N) u = unit(u); solved += (int64_t)m * 6; } count += solved; m = es.size();
    for (size_t k = 0; k < m;) {
      u32 n = es[k].cell; Cell& c = cells[n]; size_t e = k; while (e < m && es[e].cell == n) e++; c.v = (u32)V.size(); int np = Q.count[c.cfg][c.mask]; F3 lo3 = pos(r.x * S + c.id % S, r.y * S + c.id / S % S, r.z * S + c.id / S / S);
      for (int q = 0; q < np; q++) { F3 mean{0, 0, 0}; int cnt = 0, fine = 0; if (sharp) for (size_t i = k; i < e; i++) fine += Q.patch[c.cfg][c.mask][es[i].e] == q && !kink[es[i].at]; auto of = [&](const E& u) { return Q.patch[c.cfg][c.mask][u.e] == q && (fine < 3 || !kink[u.at]); };   // the others are enough without the mixtures
        for (size_t i = k; i < e; i++) if (of(es[i])) { mean = mean + (p[es[i].at] - lo3); cnt++; } mean = mean * (1.f / cnt); F3 x = mean;
        if (sharp) { double A[3][3] = {}, b[3] = {}, U[3][3]; for (size_t i = k; i < e; i++) if (of(es[i])) { F3 u = N[es[i].at]; double w[3] = {u.x, u.y, u.z}, o = dot(u, (p[es[i].at] - lo3) - mean); for (int s1 = 0; s1 < 3; s1++) { for (int s2 = 0; s2 < 3; s2++) A[s1][s2] += w[s1] * w[s2]; b[s1] += w[s1] * o; } } eig3(A, U); double top1 = std::max(A[0][0], std::max(A[1][1], A[2][2])), y[3] = {}; for (int j = 0; j < 3; j++) if (A[j][j] > .06 * top1 && top1 > 1e-12) { double o = (U[0][j] * b[0] + U[1][j] * b[1] + U[2][j] * b[2]) / A[j][j]; for (int s1 = 0; s1 < 3; s1++) y[s1] += U[s1][j] * o; } x = mean + F3{(float)y[0], (float)y[1], (float)y[2]}; if (!std::isfinite(x.x + x.y + x.z)) x = mean; auto cl = [&](float w) { return std::min(h, std::max(0.f, w)); }; x = {cl(x.x), cl(x.y), cl(x.z)}; }
        V.push_back(lo3 + x); }
      k = e;
    }
  };
  auto cut = [&](size_t n, const Prog& g, Sampler& s, const std::vector<float>& f) {   // the cells of a block with a part of the surface, from the values at its samples
    Region& r = leaf[n];
    Block& b = B[n]; b.c.clear(); b.v.clear(); b.at.clear(); std::vector<std::array<float, 8>> fc; for (int k = 0; k < S; k++) for (int j = 0; j < S; j++) for (int l = 0; l < S; l++) { std::array<float, 8> v; int c = 0; for (int q = 0; q < 8; q++) { v[q] = f[((k + (q >> 2)) * W + j + (q >> 1 & 1)) * W + l + (q & 1)]; c |= (v[q] < 0) << q; } if (c == 0 || c == 255) continue; b.c.push_back({(u16)((k * S + j) * S + l), (u8)c, 0, 0}); fc.push_back(v); }
    bool again = false; for (auto& c : b.c) again |= Q.same[c.cfg] != 0; struct Drop { std::shared_ptr<Tape>& t; bool on; ~Drop() { if (on) t.reset(); } } drop{r.t, !again};   // step 3 needs few of the graphs
    if (b.c.empty()) return; b.c.shrink_to_fit(); b.at.assign(S * S * S, -1); for (size_t i = 0; i < b.c.size(); i++) b.at[b.c[i].id] = (int16_t)i; b.v.reserve(b.c.size() * 9 / 8 + 1); place(g, s, r, b.c, fc, b.v);
  };
  parallel(leaf.size(), [&](size_t n, int w) {
    if (n % 32 == 0) progress(double(n) / double(leaf.size())); Region& r = leaf[n]; Prog g; g.remember = remember; g.build(*r.t); Sampler& s = sm[w]; std::vector<F3> p(W * W * W); std::vector<float> f; for (int k = 0, i = 0; k < W; k++) for (int j = 0; j < W; j++) for (int l = 0; l < W; l++) p[i++] = pos(r.x * S + l, r.y * S + j, r.z * S + k); s.at(g, p, f); count += W * W * W;
    for (int k = 0, i = 0; k < W; k++) for (int j = 0; j < W; j++) for (int l = 0; l < W; l++, i++) { int x = r.x * S + l, y = r.y * S + j, z = r.z * S + k; if (x == 0 || y == 0 || z == 0 || x == nc[0] || y == nc[1] || z == nc[2]) f[i] = std::max(f[i], .001f * h); if (std::isnan(f[i])) f[i] = h; }
    for (int i = 0; i < W * W * W; i++) B[n].in[i] = f[i] < 0; cut(n, g, s, f);
  });
  // Blocks share the samples on their borders, but each works them out with its own part of the graph, and in its own order. Where the surface passes through a sample, rounding can put it on different sides,
  // which would leave a hole. So one block decides for all: one that is all inside or all outside, or else the first.
  parallel(leaf.size(), [&](size_t n, int w) {
    Region& r = leaf[n]; auto in = B[n].in; std::array<std::pair<int, int>, 26> o; int m = 0; for (int d = 0; d < 27; d++) { if (d == 13) continue; const int x = r.x + d % 3 - 1, y = r.y + d / 3 % 3 - 1, z = r.z + d / 9 - 1; if (x < 0 || y < 0 || z < 0 || x >= nb[0] || y >= nb[1] || z >= nb[2]) continue; const int i = grid[((size_t)z * nb[1] + y) * nb[0] + x]; if (i < (int)n) o[m++] = {i, d}; }
    std::sort(o.begin(), o.begin() + m, [](auto& a, auto& b) { return a.first > b.first; }); static constexpr int A0[3] = {0, 0, S}, A1[3] = {0, S, S}, OF[3] = {S, 0, -S};
    for (int q = 0; q < m; q++) { const int i = o[q].first, d = o[q].second, a = d % 3, b = d / 3 % 3, c = d / 9; for (int z = A0[c]; z <= A1[c]; z++) for (int y = A0[b]; y <= A1[b]; y++) for (int x = A0[a]; x <= A1[a]; x++) in[(z * W + y) * W + x] = i < 0 ? i == -2 : B[i].in[((z + OF[c]) * W + y + OF[b]) * W + x + OF[a]]; }
    if (in == B[n].in) return; if (!r.t) r.t = whole; Prog g; g.build(*r.t); std::vector<F3> p(W * W * W); std::vector<float> f; for (int k = 0, i = 0; k < W; k++) for (int j = 0; j < W; j++) for (int l = 0; l < W; l++) p[i++] = pos(r.x * S + l, r.y * S + j, r.z * S + k); sm[w].at(g, p, f);
    for (int i = 0; i < W * W * W; i++) { if (std::isnan(f[i])) f[i] = h; if ((f[i] < 0) != in[i]) f[i] = in[i] ? -1e-6f * h : 1e-6f * h; } cut(n, g, sm[w], f);
  });
  auto find = [&](int x, int y, int z, int& bi) -> Cell* { if (x < 0 || y < 0 || z < 0 || x >= nc[0] || y >= nc[1] || z >= nc[2]) return nullptr; bi = grid[((size_t)(z / S) * nb[1] + y / S) * nb[0] + x / S]; if (bi < 0 || B[bi].at.empty()) return nullptr; int i = B[bi].at[(z % S * S + y % S) * S + x % S]; return i < 0 ? nullptr : &B[bi].c[i]; };
  // 3. where two cells would share an edge twice, separate the patches on their common face (Wenger's manifold rule)
  parallel(leaf.size(), [&](size_t n, int w) {
    Block& b = B[n]; std::vector<Cell> fix; std::vector<size_t> idx; for (size_t i = 0; i < b.c.size(); i++) { Cell& c = b.c[i]; u8 m = 0; if (!Q.same[c.cfg]) continue; int x = leaf[n].x * S + c.id % S, y = leaf[n].y * S + c.id / S % S, z = leaf[n].z * S + c.id / S / S; for (int f = 0; f < 6; f++) if (Q.same[c.cfg] >> f & 1) { int d = f & 1 ? 1 : -1, ax = f / 2, bi; Cell* o = find(x + (ax == 0) * d, y + (ax == 1) * d, z + (ax == 2) * d, bi); if (o && (Q.same[o->cfg] >> (f ^ 1) & 1)) m |= 1 << f; } if (m) { fix.push_back({c.id, c.cfg, m, 0}); idx.push_back(i); } }
    if (fix.empty()) return; Prog g; g.remember = remember; g.build(*leaf[n].t); std::vector<F3> p; for (auto& c : fix) for (int q = 0; q < 8; q++) p.push_back(pos(leaf[n].x * S + c.id % S + (q & 1), leaf[n].y * S + c.id / S % S + (q >> 1 & 1), leaf[n].z * S + c.id / S / S + (q >> 2))); std::vector<float> f; sm[w].at(g, p, f); std::vector<std::array<float, 8>> fc(fix.size()); for (size_t i = 0; i < fix.size(); i++) for (int q = 0; q < 8; q++) { float v = f[8 * i + q]; if (std::isnan(v)) v = h; if ((v < 0) != bool(fix[i].cfg >> q & 1)) v = -v + (v < 0 ? 0 : -1e-6f * h) ; fc[i][q] = v; } std::vector<F3> V; place(g, sm[w], leaf[n], fix, fc, V); u32 o = (u32)b.v.size(); b.v.insert(b.v.end(), V.begin(), V.end()); for (size_t i = 0; i < fix.size(); i++) { b.c[idx[i]].mask = fix[i].mask; b.c[idx[i]].v = fix[i].v + o; }
  });
  // 4. one quad per crossed grid edge
  for (auto& r : leaf) r.t.reset(); size_t nv = 0; for (auto& b : B) { if (nv + b.v.size() > 0xfffffff0u) return fail("mesh is too large"); b.base = (u32)nv; nv += b.v.size(); } std::vector<std::vector<u32>> tr(leaf.size()); std::vector<F3> all(nv); parallel(B.size(), [&](size_t i, int) { if (!B[i].v.empty()) memcpy(&all[B[i].base], B[i].v.data(), B[i].v.size() * 12); std::vector<F3>().swap(B[i].v); });
  parallel(leaf.size(), [&](size_t n, int) { Block& b = B[n]; tr[n].reserve(b.c.size() * 7); for (auto& c : b.c) { int x = leaf[n].x * S + c.id % S, y = leaf[n].y * S + c.id / S % S, z = leaf[n].z * S + c.id / S / S; for (int ax = 0; ax < 3; ax++) { static constexpr int E0[3] = {0, 4, 8}, OFF[3][4][3] = {{{0, 0, 0}, {0, 1, 0}, {0, 1, 1}, {0, 0, 1}}, {{0, 0, 0}, {0, 0, 1}, {1, 0, 1}, {1, 0, 0}}, {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}}}, LE[3][4] = {{0, 1, 3, 2}, {4, 6, 7, 5}, {8, 9, 11, 10}}; if (Q.patch[c.cfg][c.mask][E0[ax]] == 255) continue; u32 q[4]; bool ok = true; for (int k = 0; k < 4 && ok; k++) { int bi; Cell* o = find(x - OFF[ax][k][0], y - OFF[ax][k][1], z - OFF[ax][k][2], bi); if (!o) { ok = false; break; } u8 pt = Q.patch[o->cfg][o->mask][LE[ax][k]]; if (pt == 255) { ok = false; break; } q[k] = B[bi].base + o->v + pt; } if (!ok) continue; if (!(c.cfg & 1)) std::swap(q[1], q[3]);
      F3 d1 = all[q[2]] - all[q[0]], d2 = all[q[3]] - all[q[1]]; auto T3 = [&](u32 i, u32 j, u32 k) { if (i != j && j != k && k != i) tr[n].insert(tr[n].end(), {i, j, k}); }; if (dot(d1, d1) <= dot(d2, d2)) { T3(q[0], q[1], q[2]); T3(q[0], q[2], q[3]); } else { T3(q[1], q[2], q[3]); T3(q[1], q[3], q[0]); } } } });
  std::vector<Block>().swap(B); std::vector<int>().swap(grid); size_t nt = 0; std::vector<size_t> o; for (auto& t : tr) { o.push_back(nt); nt += t.size(); } out.t.resize(nt); parallel(tr.size(), [&](size_t i, int) { if (!tr[i].empty()) memcpy(&out.t[o[i]], tr[i].data(), tr[i].size() * 4); std::vector<u32>().swap(tr[i]); });
  // drop vertices no triangle uses (left over from step 3)
  std::vector<u32> use(nv, 0); for (u32 t : out.t) use[t] = 1; u32 m = 0; for (size_t i = 0; i < nv; i++) if (use[i]) { all[m] = all[i]; use[i] = m++; } all.resize(m); for (u32& t : out.t) t = use[t]; out.v = std::move(all); out.samples = count; out.blocks = (int64_t)leaf.size(); return true;
}
}  // namespace fk
