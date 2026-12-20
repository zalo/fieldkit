// Fewer triangles within a tolerance: edges collapse in order of the quadric error (Garland and Heckbert 1997). Blocks of the mesh are worked on in parallel with their rims held; the blocks move from round to round.
#pragma once
#include "surface.h"
#include "weld.h"
#include <queue>
#include <unordered_map>
namespace fk {
struct Quadric {
  double a[10] = {}, w = 0;   // xx xy xz yy yz zz x y z 1, and the area behind it
  void add(const Quadric& q) { for (int i = 0; i < 10; i++) a[i] += q.a[i]; w += q.w; }
  double at(const double* p) const { const double x = p[0], y = p[1], z = p[2]; return a[0] * x * x + 2 * a[1] * x * y + 2 * a[2] * x * z + a[3] * y * y + 2 * a[4] * y * z + a[5] * z * z + 2 * (a[6] * x + a[7] * y + a[8] * z) + a[9]; }
  // the best place; directions in which the error barely changes keep the position m (they are held by a weak spring)
  void best(const double* m, double* p) const {
    const double s = 1e-5 * (a[0] + a[3] + a[5]), x = a[0] + s, y = a[3] + s, z = a[5] + s, u = -(a[0] * m[0] + a[1] * m[1] + a[2] * m[2] + a[6]), v = -(a[1] * m[0] + a[3] * m[1] + a[4] * m[2] + a[7]), w = -(a[2] * m[0] + a[4] * m[1] + a[5] * m[2] + a[8]);
    const double A = y * z - a[4] * a[4], B = a[2] * a[4] - a[1] * z, C = a[1] * a[4] - a[2] * y, D = x * z - a[2] * a[2], E = a[1] * a[2] - x * a[4], F = x * y - a[1] * a[1], det = x * A + a[1] * B + a[2] * C; for (int i = 0; i < 3; i++) p[i] = m[i];
    if (det > 0) { p[0] += (A * u + B * v + C * w) / det; p[1] += (B * u + D * v + E * w) / det; p[2] += (C * u + E * v + F * w) / det; }
  }
};
// The same with half the memory, for all points of the mesh: measured from the point itself, single precision is enough.
struct Small {
  float a[11] = {}; Small() {}
  Small(const Quadric& q, const double* p) { for (int i = 0; i < 6; i++) a[i] = (float)q.a[i]; const double* A = q.a; a[6] = float(A[0] * p[0] + A[1] * p[1] + A[2] * p[2] + A[6]); a[7] = float(A[1] * p[0] + A[3] * p[1] + A[4] * p[2] + A[7]); a[8] = float(A[2] * p[0] + A[4] * p[1] + A[5] * p[2] + A[8]); a[9] = (float)q.at(p); a[10] = (float)q.w; }
  Quadric at(const double* p) const { Quadric q; double* A = q.a; for (int i = 0; i < 6; i++) A[i] = a[i]; const double x = A[0] * p[0] + A[1] * p[1] + A[2] * p[2], y = A[1] * p[0] + A[3] * p[1] + A[4] * p[2], z = A[2] * p[0] + A[4] * p[1] + A[5] * p[2]; A[6] = a[6] - x; A[7] = a[7] - y; A[8] = a[8] - z; A[9] = a[9] - 2. * (a[6] * p[0] + a[7] * p[1] + a[8] * p[2]) + x * p[0] + y * p[1] + z * p[2]; q.w = a[10]; return q; }
};
struct Shrink {   // one block; every worker keeps one and uses its memory again
  std::vector<std::array<double, 3>> p; std::vector<std::array<int, 3>> t; std::vector<Quadric> q; std::vector<u8> held; double limit; std::vector<int> first, next; std::vector<u8> dead; std::vector<u32> stamp; std::vector<int> mark; std::vector<u32> ids; int tick = 0;
  struct Item { float c; int a, b; u32 sa, sb; bool operator<(const Item& o) const { return c > o.c; } }; std::priority_queue<Item> heap;
  static void cross(const double* a, const double* b, const double* c, double* n) { double u[3], v[3]; for (int i = 0; i < 3; i++) u[i] = b[i] - a[i], v[i] = c[i] - a[i]; n[0] = u[1] * v[2] - u[2] * v[1]; n[1] = u[2] * v[0] - u[0] * v[2]; n[2] = u[0] * v[1] - u[1] * v[0]; }
  // f(face) for the faces around a point, which are linked from corner to corner
  template <class F> void around(int v, F f) const { for (int c = first[v]; c >= 0; c = next[c]) if (!dead[c / 3]) f(c / 3); }
  // where the edge a b would go, and the error there
  double place(int a, int b, double* to) const {
    Quadric s = q[a]; s.add(q[b]); double m[3]; for (int k = 0; k < 3; k++) m[k] = (p[a][k] + p[b][k]) / 2; if (held[a] || held[b]) for (int k = 0; k < 3; k++) to[k] = p[held[a] ? a : b][k]; else { s.best(m, to); double l = 0, d = 0; for (int k = 0; k < 3; k++) l += (p[a][k] - p[b][k]) * (p[a][k] - p[b][k]), d += (to[k] - m[k]) * (to[k] - m[k]); if (d > 4 * l) for (int k = 0; k < 3; k++) to[k] = m[k]; } return std::max(0., s.at(to)) / std::max(s.w, 1e-300);
  }
  void offer(int a, int b) { if (held[a] && held[b]) return; double to[3], l = 0; const double e = place(a, b, to); if (e > limit) return; for (int k = 0; k < 3; k++) l += (p[a][k] - p[b][k]) * (p[a][k] - p[b][k]); heap.push({float(e + 1e-7 * l), a, b, stamp[a], stamp[b]}); }   // on flat ground short edges go first
  bool allowed(int a, int b, const double* to) {
    ++tick; around(a, [&](int f) { for (int v : t[f]) mark[v] = tick; }); int common = 0, faces = 0; ++tick; around(b, [&](int f) { for (int v : t[f]) if (v != a && v != b && mark[v] == tick - 1) { mark[v] = tick; common++; } }); around(a, [&](int f) { for (int v : t[f]) faces += v == b; }); if (common != faces || faces != 2) return false;   // the surface would pinch
    if (held[a] != held[b]) { const int in = held[a] ? a : b, out = held[a] ? b : a; bool rim = false; around(out, [&](int f) { for (int v : t[f]) rim |= v != in && held[v] && mark[v] != tick; }); if (rim) return false; }   // a new edge between two held points: the block next door may have the same one, and then it would be used twice
    // No face may move away by more than the tolerance (the mean error alone would let small features go), fold over or become a new sliver.
    for (int s : {a, b}) for (int j = first[s]; j >= 0; j = next[j]) { const int f = j / 3; if (dead[f]) continue; bool both = false; for (int v : t[f]) both |= v == (s == a ? b : a); const double* c[3]; double n[3], m[3]; for (int k = 0; k < 3; k++) c[k] = p[t[f][k]].data(); cross(c[0], c[1], c[2], n); { double d = 0, l = 0; for (int k = 0; k < 3; k++) d += (to[k] - c[0][k]) * n[k], l += n[k] * n[k]; if (d * d > 4 * limit * l) return false; } if (both) continue; for (int k = 0; k < 3; k++) if (t[f][k] == s) c[k] = to; cross(c[0], c[1], c[2], m); double nn = n[0] * n[0] + n[1] * n[1] + n[2] * n[2], mm = m[0] * m[0] + m[1] * m[1] + m[2] * m[2], nm = n[0] * m[0] + n[1] * m[1] + n[2] * m[2]; if (nm < .5 * std::sqrt(nn * mm) || mm <= 0) return false; double e = 0; for (int k = 0; k < 3; k++) { const double *x = c[k], *y = c[(k + 1) % 3]; e = std::max(e, (x[0] - y[0]) * (x[0] - y[0]) + (x[1] - y[1]) * (x[1] - y[1]) + (x[2] - y[2]) * (x[2] - y[2])); } if (mm < 1e-4 * e * e && mm < .25 * nn) return false; }
    return true;
  }
  void run() {
    first.assign(p.size(), -1); next.resize(3 * t.size()); dead.assign(t.size(), 0); stamp.assign(p.size(), 0); mark.assign(p.size(), 0); tick = 0; for (int c = (int)next.size() - 1; c >= 0; c--) { int& f = first[t[c / 3][c % 3]]; next[c] = f; f = c; } for (auto& f : t) for (int k = 0; k < 3; k++) if (f[k] < f[(k + 1) % 3]) offer(f[k], f[(k + 1) % 3]);
    while (!heap.empty()) {
      Item i = heap.top(); heap.pop(); const int a = i.a, b = i.b; if (stamp[a] != i.sa || stamp[b] != i.sb ) continue; double to[3]; place(a, b, to); if (!allowed(a, b, to)) continue;
      for (int k = 0; k < 3; k++) p[a][k] = to[k]; q[a].add(q[b]); held[a] |= held[b]; if (held[b]) origin[a] = origin[b];
      int head = -1, *end = &head; around(b, [&](int f) { for (int v : t[f]) if (v == a) dead[f] = 1; }); for (int s : {b, a}) for (int c = first[s], n; c >= 0; c = n) { n = next[c]; if (dead[c / 3]) continue; t[c / 3][c % 3] = a; *end = c; end = &next[c]; } *end = -1; first[a] = head; first[b] = -1; stamp[a]++; stamp[b]++; ++tick; mark[a] = tick; around(a, [&](int f) { for (int v : t[f]) if (mark[v] != tick) { mark[v] = tick; offer(a, v); } });
    }
  }
  std::vector<int> origin;   // point of the whole mesh that a held point stands for
  // what is left of a block: points, their quadrics, the point of the whole mesh for held ones (otherwise -1), and the triangles
  struct Left { std::vector<F3> v; std::vector<Small> q; std::vector<int> origin; std::vector<u32> t; };
  void left(Left& o, F3 lo) { std::vector<int>& id = mark; std::fill(id.begin(), id.end(), -1); int n = 0; size_t m = 0; for (size_t f = 0; f < t.size(); f++) if (!dead[f]) { m++; for (int c : t[f]) if (id[c] < 0) id[c] = n++; } o.v.resize(n); o.q.resize(n); o.origin.resize(n); o.t.reserve(3 * m); for (size_t i = 0; i < id.size(); i++) if (id[i] >= 0) { o.v[id[i]] = {float(p[i][0] + lo.x), float(p[i][1] + lo.y), float(p[i][2] + lo.z)}; o.q[id[i]] = Small(q[i], p[i].data()); o.origin[id[i]] = held[i] ? origin[i] : -1; } for (size_t f = 0; f < t.size(); f++) if (!dead[f]) for (int c : t[f]) o.t.push_back((u32)id[c]); }
};
inline void simplify(std::vector<F3>& v, std::vector<u32>& t, float tol, int rounds = 4) {
  if (t.empty()) return; F3 lo = v[0], hi = v[0]; for (F3 a : v) { lo = {std::min(lo.x, a.x), std::min(lo.y, a.y), std::min(lo.z, a.z)}; hi = {std::max(hi.x, a.x), std::max(hi.y, a.y), std::max(hi.z, a.z)}; } const double size = std::max(hi.x - lo.x, std::max(hi.y - lo.y, hi.z - lo.z)); const double limit = .25 * (double)tol * tol; t = weld((const float*)v.data(), t.data(), t.size() / 3, 1e-6 * size);
  std::vector<Small> Q(v.size()); for (size_t f = 0; f < t.size(); f += 3) { double c[3][3], n[3]; for (int k = 0; k < 3; k++) { F3 a = v[t[f + k]]; c[k][0] = a.x - lo.x; c[k][1] = a.y - lo.y; c[k][2] = a.z - lo.z; } Shrink::cross(c[0], c[1], c[2], n); double l = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]); if (l <= 0) continue; for (int k = 0; k < 3; k++) n[k] /= l; for (int k = 0; k < 3; k++) { float* a = Q[t[f + k]].a; int m = 0; for (int i = 0; i < 3; i++) for (int j = i; j < 3; j++) a[m++] += float(l * n[i] * n[j]); a[10] += (float)l; } }   // the point lies in the plane, so the other terms are zero
  std::vector<Shrink> work(threads()); for (int r = 0; r < rounds; r++) {
    const size_t nt = t.size() / 3; const double want = std::max(1., std::min(4096., nt / 12000.)); const bool one = nt < 16000 || (r == rounds - 1 && nt < 60000); double box = one ? 4 * size : size / std::cbrt(want) * (1 + .13 * r), off = one ? size : box * (.17 + .31 * r); const int n = one ? 1 : (int)(size / box) + 3; auto cell = [&](F3 a) { int i = (int)((a.x - lo.x + off) / box), j = (int)((a.y - lo.y + off) / box), k = (int)((a.z - lo.z + off) / box); return one ? 0 : (k * n + j) * n + i; };
    std::vector<int> of(v.size()); for (size_t i = 0; i < v.size(); i++) of[i] = cell(v[i]); std::vector<u8> rim(v.size(), 0); std::vector<int> ids; std::unordered_map<int, int> block; std::vector<std::vector<u32>> tris; std::vector<u32> rest; { std::vector<size_t> n; size_t m = 0; for (size_t f = 0; f < t.size(); f += 3) { int a = of[t[f]]; if (a != of[t[f + 1]] || a != of[t[f + 2]]) { m += 3; continue; } auto it = block.try_emplace(a, (int)n.size()); if (it.second) n.push_back(0); n[it.first->second] += 3; } tris.resize(n.size()); for (size_t i = 0; i < n.size(); i++) tris[i].reserve(n[i]); rest.reserve(m); }
    for (size_t f = 0; f < t.size(); f += 3) { int a = of[t[f]], b = of[t[f + 1]], c = of[t[f + 2]]; if (a != b || b != c) { for (int k = 0; k < 3; k++) { rim[t[f + k]] = 1; rest.push_back(t[f + k]); } continue; } auto& q = tris[block[a]]; for (int k = 0; k < 3; k++) q.push_back(t[f + k]); }
    std::vector<int>().swap(of); std::vector<Shrink::Left> s(tris.size()); parallel(tris.size(), [&](size_t i, int w) {
      progress((r + double(i) / double(tris.size())) / rounds);
      Shrink& S = work[w]; S.limit = limit; auto& T = tris[i]; std::vector<u32>& id = S.ids; id = T; std::sort(id.begin(), id.end()); id.erase(std::unique(id.begin(), id.end()), id.end()); S.p.clear(); S.q.clear(); S.held.clear(); S.origin.clear(); S.t.clear(); for (u32 g : id) { S.p.push_back({v[g].x - (double)lo.x, v[g].y - (double)lo.y, v[g].z - (double)lo.z}); S.q.push_back(Q[g].at(S.p.back().data())); S.held.push_back(rim[g]); S.origin.push_back(rim[g] ? (int)g : -1); }
      for (size_t f = 0; f < T.size(); f += 3) { std::array<int, 3> c; for (int k = 0; k < 3; k++) c[k] = int(std::lower_bound(id.begin(), id.end(), T[f + k]) - id.begin()); S.t.push_back(c); } std::vector<u32>().swap(T); S.run(); S.left(s[i], lo); });
    size_t mv = 0, mt = rest.size(); for (u8 r : rim) mv += r; for (auto& S : s) { mt += S.t.size(); for (int o : S.origin) mv += o < 0; } std::vector<F3> nv; nv.reserve(mv); std::vector<Small> nq; nq.reserve(mv); std::vector<int> to(v.size(), -1); std::vector<u32> nt2; nt2.reserve(mt); auto keep = [&](u32 g) { if (to[g] < 0) { to[g] = (int)nv.size(); nv.push_back(v[g]); nq.push_back(Q[g]); } return (u32)to[g]; }; for (u32 g : rest) nt2.push_back(keep(g));
    for (auto& S : s) { std::vector<int> id(S.v.size()); for (size_t c = 0; c < id.size(); c++) { if (S.origin[c] >= 0) { id[c] = (int)keep((u32)S.origin[c]); nq[id[c]] = S.q[c]; } else { id[c] = (int)nv.size(); nv.push_back(S.v[c]); nq.push_back(S.q[c]); } } for (u32 c : S.t) nt2.push_back((u32)id[c]); S = {}; }
    const bool done = one || nt2.size() > .97 * t.size(); v.swap(nv); Q.swap(nq); t.swap(nt2); if (done && one) break;
  }
}
}  // namespace fk
