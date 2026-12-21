// Elasticity (C = 3) and conduction (C = 1) in a body given as a field, without a volume mesh: quadratic B-splines on a plain grid that the surface cuts through.
//   * A cut cell gets up to 16 integration points inside its material. Their weights are positive and match the exact shape (volume, first and second moments, some third).
//   * Jumps of the second derivative are penalised near the surface, so functions that barely touch the material stay under control. The penalty is zero for quadratic fields.
//   * Supports act through surface points, by Nitsche's method: a soft spring plus the traction, so the result does not depend on the spring. Cells with little
//     material and all coarser levels get the spring alone, which can never make the system indefinite.
//   * Conjugate gradients in double precision, preconditioned by multigrid in single precision. Only the coarsest level is assembled.
// Cells live in blocks of 8 x 8 x 8. Cell i touches the nodes i, i + 1, i + 2 along each axis. A block works on a local copy of its nodes and three more layers.
#pragma once
#include <map>
#include "surface.h"
#pragma GCC diagnostic ignored "-Wpsabi"
namespace fk {
constexpr int LN = 8, BC = 8, BN = 512, HW = 11, SY = 12, SZ = SY * HW, LS = SZ * HW;   // lanes, cells per block side, nodes of a block, side of the local copy and its strides
template <class T> struct Lane; template <> struct Lane<float> { typedef float V __attribute__((vector_size(32))); }; 
struct D8 {   // eight doubles as two halves; compilers split a 64-byte vector badly when registers hold 32
  typedef double H __attribute__((vector_size(32))); H a{}, b{};
  D8& operator+=(const D8& o) { a += o.a; b += o.b; return *this; } D8& operator-=(const D8& o) { a -= o.a; b -= o.b; return *this; }
  friend D8 operator+(D8 x, const D8& y) { return {x.a + y.a, x.b + y.b}; } friend D8 operator-(D8 x, const D8& y) { return {x.a - y.a, x.b - y.b}; } friend D8 operator*(D8 x, const D8& y) { return {x.a * y.a, x.b * y.b}; } friend D8 operator-(D8 x) { return {-x.a, -x.b}; }
  friend D8 operator+(D8 x, double y) { return {x.a + y, x.b + y}; } friend D8 operator+(double y, D8 x) { return {x.a + y, x.b + y}; } friend D8 operator-(double y, D8 x) { return {y - x.a, y - x.b}; } friend D8 operator-(D8 x, double y) { return {x.a - y, x.b - y}; } friend D8 operator*(D8 x, double y) { return {x.a * y, x.b * y}; } friend D8 operator*(double y, D8 x) { return {x.a * y, x.b * y}; }
  D8& operator+=(double y) { a += y; b += y; return *this; }
  double& operator[](int i) { return i < 4 ? ((double*)&a)[i] : ((double*)&b)[i - 4]; }
};
template <> struct Lane<double> { typedef D8 V; };
template <class T> using LV = typename Lane<T>::V;
template <class T, class S> inline LV<T> ld(const S* p) { if constexpr (std::is_same_v<T, S>) { LV<T> v; memcpy((void*)&v, p, sizeof v); return v; } else { typedef S Q __attribute__((vector_size(4 * sizeof(S)))); Q u, w; memcpy(&u, p, sizeof u); memcpy(&w, p + 4, sizeof w); return LV<T>{__builtin_convertvector(u, D8::H), __builtin_convertvector(w, D8::H)}; } }
template <class T> inline void addTo(T* p, LV<T> v) { LV<T> a; memcpy((void*)&a, p, sizeof a); a += v; memcpy(p, (const void*)&a, sizeof a); }
template <class T> inline LV<T> all(T x) { return LV<T>{} + x; }
// The lanes of one vector, and of three at once (the fourth sum is zero)
typedef float F4 __attribute__((vector_size(16)));
template <class H> inline H sum4(H p, H q, H r) { H s{}, x = __builtin_shufflevector(p, q, 0, 4, 2, 6) + __builtin_shufflevector(p, q, 1, 5, 3, 7), y = __builtin_shufflevector(r, s, 0, 4, 2, 6) + __builtin_shufflevector(r, s, 1, 5, 3, 7); return __builtin_shufflevector(x, y, 0, 1, 4, 5) + __builtin_shufflevector(x, y, 2, 3, 6, 7); }
inline F4 half(Lane<float>::V v) { return __builtin_shufflevector(v, v, 0, 1, 2, 3) + __builtin_shufflevector(v, v, 4, 5, 6, 7); }
inline D8::H half(D8 v) { return v.a + v.b; }
template <class T> inline T sum(LV<T> v) { auto h = half(v); return h[0] + h[1] + h[2] + h[3]; }

struct Quad { float x[16], y[16], z[16], w[16]; };                                      // points in the unit cell; the weights add up to the filled share of the cell
constexpr double G0 = 0.21132486540518712, G1 = 0.78867513459481288;                    // Gauss points of a full cell
struct Batch { float x[8], y[8], z[8], w[8]; };
inline const Batch& gauss() { static const Batch b = [] { Batch r; for (int i = 0; i < 8; i++) { r.x[i] = float(i & 1 ? G1 : G0); r.y[i] = float(i & 2 ? G1 : G0); r.z[i] = float(i & 4 ? G1 : G0); r.w[i] = .125f; } return r; }(); return b; }

// Orthonormal polynomials on the unit cell: everything up to degree 2 and the mixed terms x y^2 of degree 3
constexpr int NM = 16;
inline void moments(double x, double y, double z, double* m) {
  const double a = 1.7320508075688772, b = 2.23606797749979, s = a * (2 * x - 1), t = a * (2 * y - 1), u = a * (2 * z - 1), S = b * (6 * x * x - 6 * x + 1), T = b * (6 * y * y - 6 * y + 1), U = b * (6 * z * z - 6 * z + 1);
  m[0] = 1; m[1] = s; m[2] = t; m[3] = u; m[4] = S; m[5] = T; m[6] = U; m[7] = s * t; m[8] = t * u; m[9] = u * s; m[10] = s * T; m[11] = s * U; m[12] = t * S; m[13] = t * U; m[14] = u * S; m[15] = u * T;
}
// Weights x >= 0 of n given points that match the moments b. At most NM of them are not zero (Lawson and Hanson's method).
inline void match(int n, const double (*P)[NM], const double* b, double* x) {
  double r[NM], G[NM][NM], L[NM][NM], z[NM], c[NM]; int set[NM], k = 0; std::vector<u8> in(n, 0); memcpy(r, b, sizeof r); for (int i = 0; i < n; i++) x[i] = 0;
  auto refresh = [&](int j) { for (int i = 0; i <= j; i++) { double d = 0; for (int q = 0; q < NM; q++) d += P[set[i]][q] * P[set[j]][q]; G[i][j] = G[j][i] = d; } double d = 0; for (int q = 0; q < NM; q++) d += P[set[j]][q] * b[q]; c[j] = d; };
  for (int it = 0; it < 80; it++) {
    int best = -1; double w = 1e-9 * b[0]; for (int i = 0; i < n; i++) if (!in[i]) { double d = 0; for (int q = 0; q < NM; q++) d += P[i][q] * r[q]; if (d > w) { w = d; best = i; } }
    if (best < 0 || k == NM) break;
    set[k] = best; in[best] = 1; refresh(k); k++; bool first = true;
    while (k) {
      for (int j = 0; j < k; j++) { double d = G[j][j] * (1 + 1e-12); for (int q = 0; q < j; q++) d -= L[j][q] * L[j][q]; L[j][j] = std::sqrt(std::max(d, 1e-14 * G[j][j])); for (int i = j + 1; i < k; i++) { double v = G[i][j]; for (int q = 0; q < j; q++) v -= L[i][q] * L[j][q]; L[i][j] = v / L[j][j]; } }
      for (int j = 0; j < k; j++) { double v = c[j]; for (int q = 0; q < j; q++) v -= L[j][q] * z[q]; z[j] = v / L[j][j]; } for (int j = k; j-- > 0;) { double v = z[j]; for (int q = j + 1; q < k; q++) v -= L[q][j] * z[q]; z[j] = v / L[j][j]; }
      double a = 1; for (int j = 0; j < k; j++) if (z[j] <= 0) a = std::min(a, x[set[j]] / (x[set[j]] - z[j]));
      if (first && z[k - 1] <= 0) { k--; x[set[k]] = 0; first = false; if (!k) break; continue; }   // rounding: the new point does not help; it stays marked as used
      first = false; for (int j = 0; j < k; j++) x[set[j]] += a * (z[j] - x[set[j]]); if (a == 1) break;
      int m = 0; bool cut = false; for (int j = 0; j < k; j++) { if (x[set[j]] <= 1e-13 * b[0]) { x[set[j]] = 0; in[set[j]] = 0; cut = true; } else set[m++] = set[j]; } if (!cut) break; k = m; for (int j = 0; j < k; j++) refresh(j);
    }
    double e = 0; memcpy(r, b, sizeof r); for (int j = 0; j < k; j++) for (int q = 0; q < NM; q++) r[q] -= x[set[j]] * P[set[j]][q]; for (int q = 0; q < NM; q++) e += r[q] * r[q]; if (e < 1e-14 * b[0] * b[0]) break;
  }
}
inline Quad pack(int n, const double (*p)[3], const double* w) { Quad q; int k = 0; for (int i = 0; i < 16; i++) { q.x[i] = q.y[i] = q.z[i] = .5f; q.w[i] = 0; } for (int i = 0; i < n && k < 16; i++) if (w[i] > 0) { q.x[k] = (float)p[i][0]; q.y[k] = (float)p[i][1]; q.z[k] = (float)p[i][2]; q.w[k++] = (float)w[i]; } return q; }

// The cells of a grid that hold material
struct Cell { u32 block; u16 id; u16 mat = 0; int quad = -1; float scale = 1; u8 wet = 0; };   // quad < 0: full; wet: material reaches the + side along x, y, z
struct Shape { int n[3]; bool wrap[3]; double lo[3], h[3]; std::vector<Cell> cells; std::vector<Quad> quads; double volume = 0; };

struct Clip {   // moments of the part of one cell where a field is negative, from values on 5 x 5 x 5 points
  double m[NM], mass[64], mid[64][3]; int s;
  static double vol(const double* a, const double* b, const double* c, const double* d) { double u[3], v[3], w[3]; for (int i = 0; i < 3; i++) { u[i] = b[i] - a[i]; v[i] = c[i] - a[i]; w[i] = d[i] - a[i]; } return std::fabs(u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) + u[2] * (v[0] * w[1] - v[1] * w[0])) / 6; }
  void tet(const double* a, const double* b, const double* c, const double* d, double sign = 1) {
    double V = sign * vol(a, b, c, d); if (V == 0) return; const double* p[4] = {a, b, c, d}; double q[NM]; mass[s] += V; for (int i = 0; i < 3; i++) mid[s][i] += V * (a[i] + b[i] + c[i] + d[i]) / 4;
    for (int k = 0; k < 4; k++) { double x[3]; for (int i = 0; i < 3; i++) x[i] = .1381966011250105 * (a[i] + b[i] + c[i] + d[i]) + .4472135954999579 * p[k][i]; moments(x[0], x[1], x[2], q); for (int i = 0; i < NM; i++) m[i] += V / 4 * q[i]; }
  }
  // eps, mid: a piece whose corners all lie on the surface (an edge of the part on the grid) is full or empty like the middle of its small cube
  void part(const double (*p)[3], const float* f, int a, int b, int c, int d, float eps, const float* middle) {
    if (middle && std::fabs(f[a]) <= eps && std::fabs(f[b]) <= eps && std::fabs(f[c]) <= eps && std::fabs(f[d]) <= eps) { if (*middle < 0) tet(p[a], p[b], p[c], p[d]); return; }
    int in[4], out[4], ni = 0, no = 0; for (int v : {a, b, c, d}) if (f[v] < 0) in[ni++] = v; else out[no++] = v; if (!ni) return;
    auto cross = [&](int i, int o, double* x) { double t = (double)f[i] / ((double)f[i] - f[o]); for (int k = 0; k < 3; k++) x[k] = p[i][k] + t * (p[o][k] - p[i][k]); }; double q[4][3];
    if (ni == 4) tet(p[a], p[b], p[c], p[d]);
    else if (ni == 1) { for (int k = 0; k < 3; k++) cross(in[0], out[k], q[k]); tet(p[in[0]], q[0], q[1], q[2]); }
    else if (ni == 3) { for (int k = 0; k < 3; k++) cross(in[k], out[0], q[k]); tet(p[a], p[b], p[c], p[d]); tet(p[out[0]], q[0], q[1], q[2], -1); }
    else { cross(in[0], out[0], q[0]); cross(in[0], out[1], q[1]); cross(in[1], out[0], q[2]); cross(in[1], out[1], q[3]); tet(p[in[0]], q[0], q[1], q[3]); tet(p[in[0]], q[0], q[2], q[3]); tet(p[in[0]], p[in[1]], q[2], q[3]); }
  }
  bool run(const float* f, int sy, int sz, Quad& out, double& fill, float eps, const float* middles) {
    static const int T[6][4] = {{0, 1, 3, 7}, {0, 3, 2, 7}, {0, 2, 6, 7}, {0, 6, 4, 7}, {0, 4, 5, 7}, {0, 5, 1, 7}}; memset(m, 0, sizeof m); memset(mass, 0, sizeof mass); memset(mid, 0, sizeof mid);
    for (int k = 0; k < 4; k++) for (int j = 0; j < 4; j++) for (int i = 0; i < 4; i++) { double p[8][3]; float v[8]; int c = 0; for (int q = 0; q < 8; q++) { int x = i + (q & 1), y = j + (q >> 1 & 1), z = k + (q >> 2); p[q][0] = x * .25; p[q][1] = y * .25; p[q][2] = z * .25; v[q] = f[z * sz + y * sy + x]; c += v[q] < 0; } s = (k * 4 + j) * 4 + i; if (!c && !(middles && middles[s] < 0)) continue; for (auto& t : T) part(p, v, t[0], t[1], t[2], t[3], eps, middles ? middles + s : nullptr); }
    fill = m[0]; if (fill < 1e-4) return false; double P[64][NM], c[64][3], w[64]; int n = 0; for (int i = 0; i < 64; i++) if (mass[i] > 1e-9) { for (int k = 0; k < 3; k++) c[n][k] = mid[i][k] / mass[i]; moments(c[n][0], c[n][1], c[n][2], P[n]); n++; }
    if (!n) return false; match(n, P, m, w); out = pack(n, c, w); return true;
  }
};

inline bool sampleShape(const Tape& T, Shape& S, Team& team) {
  constexpr int R = 4, F = 4, W = R * F + 1; const int nr[3] = {S.n[0] * 2, S.n[1] * 2, S.n[2] * 2}; struct Region { int x, y, z, s; std::shared_ptr<Tape> t; bool full = false; }; int top = 1; while (top < std::max(nr[0], std::max(nr[1], nr[2]))) top *= 2;
  auto only = std::make_shared<Tape>(); { Tape one = T; one.out.resize(1); prune(one, nullptr, *only); } std::vector<Region> cur{{0, 0, 0, top, only}}, leaf;   // the distance alone, without colours
  auto X = [&](int d, int i) { return S.lo[d] + i * R * S.h[d]; };
  while (!cur.empty()) {
    std::vector<std::vector<Region>> nx(cur.size()); std::vector<u8> keep(cur.size(), 0);
    team.each(cur.size(), [&](size_t n, int) { Region& r = cur[n]; if (r.x >= nr[0] || r.y >= nr[1] || r.z >= nr[2]) return; if (!r.full) { static thread_local std::vector<Iv> v; static thread_local std::vector<u8> pk; Iv in[3] = {{X(0, r.x), X(0, r.x + r.s)}, {X(1, r.y), X(1, r.y + r.s)}, {X(2, r.z), X(2, r.z + r.s)}}; intervals(*r.t, in, v, pk); Iv q = v[r.t->out[0]]; if (q.lo > 0) return; if (q.hi < 0 && !q.nan) r.full = true; else for (u8 c : pk) if (c) { auto s = std::make_shared<Tape>(); specialize(*r.t, pk, *s); r.t = s; break; } }
      if (r.s == 1) { keep[n] = 1; return; } int m = r.s / 2; for (int c = 0; c < 8; c++) nx[n].push_back({r.x + (c & 1) * m, r.y + (c >> 1 & 1) * m, r.z + (c >> 2) * m, m, r.t, r.full}); });
    std::vector<Region> next; for (size_t i = 0; i < cur.size(); i++) { if (keep[i]) leaf.push_back(std::move(cur[i])); for (auto& k : nx[i]) next.push_back(std::move(k)); } cur = std::move(next);
  }
  std::vector<std::vector<Cell>> cs(leaf.size()); std::vector<std::vector<Quad>> qs(leaf.size()); std::vector<double> vol(leaf.size(), 0); std::vector<Sampler> sm(team.n);
  team.each(leaf.size(), [&](size_t n, int w) {
    Region& r = leaf[n]; u32 block = (u32)(((size_t)(r.z / 2) * S.n[1] + r.y / 2) * S.n[0] + r.x / 2); int ox = r.x % 2 * R, oy = r.y % 2 * R, oz = r.z % 2 * R; auto id = [&](int i, int j, int k) { return (u16)(((oz + k) * BC + oy + j) * BC + ox + i); };
    if (r.full) { for (int k = 0; k < R; k++) for (int j = 0; j < R; j++) for (int i = 0; i < R; i++) cs[n].push_back({block, id(i, j, k), 0, -1, 1, 7}); vol[n] = R * R * R; return; }
    std::vector<F3> p(W * W * W); std::vector<float> f; for (int k = 0, i = 0; k < W; k++) for (int j = 0; j < W; j++) for (int l = 0; l < W; l++) p[i++] = {float(X(0, r.x) + l * S.h[0] / F), float(X(1, r.y) + j * S.h[1] / F), float(X(2, r.z) + k * S.h[2] / F)}; Prog g; g.remember = true; g.build(*r.t); sm[w].at(g, p, f); for (float& v : f) if (std::isnan(v)) v = 1;
    const float eps = 1e-4f * float(std::min(S.h[0], std::min(S.h[1], S.h[2]))); std::vector<F3> mp; std::vector<float> mf; Clip clip; for (int k = 0; k < R; k++) for (int j = 0; j < R; j++) for (int i = 0; i < R; i++) {
      const float* o = &f[((k * F) * W + j * F) * W + i * F]; int in = 0, on = 0; u8 wet = 0; for (int c = 0; c <= F; c++) for (int b = 0; b <= F; b++) for (int a = 0; a <= F; a++) if (float v = o[(c * W + b) * W + a]; on += std::fabs(v) <= eps, v < 0) { in++; if (a == F) wet |= 1; if (b == F) wet |= 2; if (c == F) wet |= 4; }
      if (!in) continue; Cell c{block, id(i, j, k), 0, -1, 1, wet}; double fill = 1; if (in < (F + 1) * (F + 1) * (F + 1)) { Quad q; if (on > 4) { mp.clear(); for (int c2 = 0; c2 < 64; c2++) mp.push_back({float(X(0, r.x) + (i * F + c2 % 4 + .5) * S.h[0] / F), float(X(1, r.y) + (j * F + c2 / 4 % 4 + .5) * S.h[1] / F), float(X(2, r.z) + (k * F + c2 / 16 + .5) * S.h[2] / F)}); sm[w].at(g, mp, mf); } if (!clip.run(o, W, W * W, q, fill, eps, on > 4 ? mf.data() : nullptr)) continue; if (fill < 1 - 1e-6) { c.quad = (int)qs[n].size(); qs[n].push_back(q); } } vol[n] += fill; cs[n].push_back(c);
    }
  });
  for (size_t n = 0; n < leaf.size(); n++) { int o = (int)S.quads.size(); for (Cell c : cs[n]) { if (c.quad >= 0) c.quad += o; S.cells.push_back(c); } S.quads.insert(S.quads.end(), qs[n].begin(), qs[n].end()); S.volume += vol[n]; }
  S.volume *= S.h[0] * S.h[1] * S.h[2]; return true;
}

// Values and slopes of the three quadratic B-splines of a cell at 8 points; slopes are per length
template <class T> struct Basis {
  using V = LV<T>; V nx[3], dx[3], ny[3], dy[3], nz[3], dz[3];
  static void one(V t, T ih, V* n, V* d) { V r = T(1) - t; n[0] = r * r * T(.5); n[2] = t * t * T(.5); n[1] = T(.5) + t * r; d[0] = -r * ih; d[1] = (T(1) - T(2) * t) * ih; d[2] = t * ih; }
  Basis() {} Basis(const float* x, const float* y, const float* z, const double* ih) { one(ld<T>(x), (T)ih[0], nx, dx); one(ld<T>(y), (T)ih[1], ny, dy); one(ld<T>(z), (T)ih[2], nz, dz); }
};
// Gradients g[c][axis] at 8 points from the local nodes of a cell
template <class T, int C> inline void grad(const T* U, const Basis<T>& b, LV<T> (*g)[3]) { using V = LV<T>; for (int c = 0; c < C; c++) { V X{}, Y{}, Z{}; for (int k = 0; k < 3; k++) { V p{}, q{}, r{}; for (int j = 0; j < 3; j++) { const T* u = U + c * LS + k * SZ + j * SY; V s = b.nx[0] * u[0] + b.nx[1] * u[1] + b.nx[2] * u[2], d = b.dx[0] * u[0] + b.dx[1] * u[1] + b.dx[2] * u[2]; p += b.ny[j] * d; q += b.dy[j] * s; r += b.ny[j] * s; } X += b.nz[k] * p; Y += b.nz[k] * q; Z += b.dz[k] * r; } g[c][0] = X; g[c][1] = Y; g[c][2] = Z; } }
template <class T, int C> inline void value(const T* U, const Basis<T>& b, LV<T>* v) { using V = LV<T>; for (int c = 0; c < C; c++) { V X{}; for (int k = 0; k < 3; k++) { V r{}; for (int j = 0; j < 3; j++) { const T* u = U + c * LS + k * SZ + j * SY; r += b.ny[j] * (b.nx[0] * u[0] + b.nx[1] * u[1] + b.nx[2] * u[2]); } X += b.nz[k] * r; } v[c] = X; } }
template <class T, int C> struct Out {   // collects the transposed operations lane by lane, summed over the lanes at the end
  LV<T> o[C * 27]; Out() { for (auto& v : o) v = LV<T>{}; }
  void grad(const Basis<T>& b, const LV<T> (*f)[3]) { using V = LV<T>; for (int c = 0; c < C; c++) for (int k = 0; k < 3; k++) { V p = b.nz[k] * f[c][0], q = b.nz[k] * f[c][1], r = b.dz[k] * f[c][2]; for (int j = 0; j < 3; j++) { V d = b.ny[j] * p, s = b.dy[j] * q + b.ny[j] * r; V* u = o + (c * 3 + k) * 9 + j * 3; for (int i = 0; i < 3; i++) u[i] += b.nx[i] * s + b.dx[i] * d; } } }
  void value(const Basis<T>& b, const LV<T>* f) { using V = LV<T>; for (int c = 0; c < C; c++) for (int k = 0; k < 3; k++) { V r = b.nz[k] * f[c]; for (int j = 0; j < 3; j++) { V s = b.ny[j] * r; V* u = o + (c * 3 + k) * 9 + j * 3; for (int i = 0; i < 3; i++) u[i] += b.nx[i] * s; } } }
  void add(T* R) const { for (int c = 0; c < C; c++) for (int k = 0; k < 3; k++) for (int j = 0; j < 3; j++) { const LV<T>* a = o + (c * 3 + k) * 9 + j * 3; T* p = R + c * LS + k * SZ + j * SY; auto v = sum4(half(a[0]), half(a[1]), half(a[2])); decltype(v) u; memcpy(&u, p, sizeof u); u += v; memcpy(p, &u, sizeof u); } }
};
// Flux from gradient. Elasticity: 6 x 6 matrix, order xx yy zz yz zx xy with full shear angles. Conduction: 3 x 3.
template <int C> constexpr int NSTR = C == 3 ? 6 : 3;
template <class V, int C> inline void strain(const V (*g)[3], V* e) { if constexpr (C == 3) { e[0] = g[0][0]; e[1] = g[1][1]; e[2] = g[2][2]; e[3] = g[1][2] + g[2][1]; e[4] = g[2][0] + g[0][2]; e[5] = g[0][1] + g[1][0]; } else { e[0] = g[0][0]; e[1] = g[0][1]; e[2] = g[0][2]; } }
template <class V, int C> inline void spread(const V* s, V (*f)[3]) { if constexpr (C == 3) { f[0][0] = s[0]; f[1][1] = s[1]; f[2][2] = s[2]; f[1][2] = f[2][1] = s[3]; f[0][2] = f[2][0] = s[4]; f[0][1] = f[1][0] = s[5]; } else { f[0][0] = s[0]; f[0][1] = s[1]; f[0][2] = s[2]; } }
template <class V, class M, int C> inline void flux(const M* D, const V* e, V w, V* s) { constexpr int N = NSTR<C>; for (int i = 0; i < N; i++) { V a = D[i * N] * e[0]; for (int j = 1; j < N; j++) a += D[i * N + j] * e[j]; s[i] = a * w; } }

// Up to 8 supported surface points of one cell. a: area times the held directions (xx yy zz yz zx xy); n: outward normal. plain: an elastic support, a is its stiffness.
// tag: number of the support. trac: share of the traction term, 0 or 1.
struct Spring { u16 id; u8 tag; bool plain; float trac; float x[8], y[8], z[8], a[6][8], n[3][8]; };
struct SurfPoint { double p[3], a[6], n[3]; bool plain; int tag; };
template <int C, class V> inline void tensor(const V* k, const V* v, V* f) { if constexpr (C == 3) { f[0] = k[0] * v[0] + k[5] * v[1] + k[4] * v[2]; f[1] = k[5] * v[0] + k[1] * v[1] + k[3] * v[2]; f[2] = k[4] * v[0] + k[3] * v[1] + k[2] * v[2]; } else f[0] = k[0] * v[0]; }

template <int C> struct Level {
  static constexpr int N = NSTR<C>, ND = C == 3 ? 6 : 1;
  int n[3], nb[3]; bool wrap[3]; double lo[3], h[3], ih[3], vol; Team* team = nullptr;
  struct Block { int x, y, z, up[8], down[8]; u32 c0 = 0, c1 = 0, s0 = 0, s1 = 0, r0 = 0, r1 = 0, q0 = 0, q1 = 0; bool ghost = false; bool idle() const { return c0 == c1 && !ghost; } }; std::vector<Block> B; std::vector<int> grid;
  std::vector<Cell> cells; std::vector<Quad> quads; std::vector<int> at; std::vector<Spring> springs; const std::vector<std::array<double, N * N>>* mats = nullptr; std::vector<double> ref;
  struct Row { u16 yz; u16 mat; bool mixed; float w[8]; u16 m[8]; }; std::vector<Row> rows; std::vector<u32> lone;      // rows with several full cells, and all other cells
  std::vector<float> ghost, dinv; std::vector<u8> live; std::vector<float> tf; std::vector<double> td; double top = 0, beta = 20; size_t active = 0; bool finest = false;
  std::vector<double> chol; std::vector<int> dof; int nd = 0;                                                      // coarsest level: dense factor
  std::vector<float> x, b, r, d;

  size_t size() const { return B.size() * C * BN; }
  double fill(const Cell& c) const { if (c.quad < 0) return 1; double f = 0; for (float w : quads[c.quad].w) f += w; return f; }
  double grip(const Cell& c) const { return beta * c.scale * ref[c.mat] / std::min(h[0], std::min(h[1], h[2])); }        // spring stiffness per area
  int blockAt(int X, int Y, int Z) const { int p[3] = {X, Y, Z}; for (int i = 0; i < 3; i++) { if (wrap[i]) p[i] = ((p[i] % n[i]) + n[i]) % n[i]; else if (p[i] < 0 || p[i] >= nb[i]) return -1; } return grid[((size_t)p[2] * nb[1] + p[1]) * nb[0] + p[0]]; }
  int cellAt(int i, int j, int k) const { int b = blockAt(i >> 3, j >> 3, k >> 3); return b < 0 ? -1 : at[(size_t)b * BN + ((k & 7) * 8 + (j & 7)) * 8 + (i & 7)]; }
  void geometry(const int* n_, const bool* wrap_, const double* lo_, const double* h_) { vol = 1; for (int i = 0; i < 3; i++) { n[i] = n_[i]; wrap[i] = wrap_[i]; nb[i] = n[i] + !wrap[i]; lo[i] = lo_[i]; h[i] = h_[i]; ih[i] = 1 / h[i]; vol *= h[i]; } }

  // Blocks from cells given in any order
  void blocks() {
    // n counts blocks of cells; nodes can reach one block further
    size_t total = (size_t)nb[0] * nb[1] * nb[2]; grid.assign(total, -1); std::vector<u8> use(total, 0); auto home = [&](u32 b) { return grid[((size_t)(b / n[0] / n[1]) * nb[1] + b / n[0] % n[1]) * nb[0] + b % n[0]]; };
    for (auto& c : cells) { int bx = c.block % n[0], by = c.block / n[0] % n[1], bz = c.block / n[0] / n[1]; int m = ((c.id & 7) >= 5) | ((c.id >> 3 & 7) >= 5) << 1 | ((c.id >> 6) >= 5) << 2; for (int o = 0; o < 8; o++) if (!(o & ~m)) { int p[3] = {bx + (o & 1), by + (o >> 1 & 1), bz + (o >> 2)}; for (int i = 0; i < 3; i++) if (p[i] >= nb[i]) p[i] = 0; use[((size_t)p[2] * nb[1] + p[1]) * nb[0] + p[0]] = 1; } }
    B.clear(); for (size_t i = 0; i < total; i++) if (use[i]) { grid[i] = (int)B.size(); Block b; b.x = int(i % nb[0]); b.y = int(i / nb[0] % nb[1]); b.z = int(i / nb[0] / nb[1]); B.push_back(b); }
    for (auto& b : B) for (int o = 0; o < 8; o++) { b.up[o] = blockAt(b.x + (o & 1), b.y + (o >> 1 & 1), b.z + (o >> 2)); b.down[o] = blockAt(b.x - (o & 1), b.y - (o >> 1 & 1), b.z - (o >> 2)); }
    std::vector<u32> cnt(B.size() + 1, 0); for (auto& c : cells) cnt[home(c.block) + 1]++; for (size_t i = 0; i < B.size(); i++) cnt[i + 1] += cnt[i]; std::vector<Cell> s(cells.size()); std::vector<u32> pos(cnt.begin(), cnt.end() - 1); for (auto& c : cells) s[pos[home(c.block)]++] = c; cells = std::move(s);
    at.assign(B.size() * BN, -1); for (size_t b = 0; b < B.size(); b++) { B[b].c0 = cnt[b]; B[b].c1 = cnt[b + 1]; std::sort(cells.begin() + cnt[b], cells.begin() + cnt[b + 1], [](const Cell& p, const Cell& q) { return p.id < q.id; }); for (u32 i = cnt[b]; i < cnt[b + 1]; i++) at[b * BN + cells[i].id] = (int)i; }
  }
  void place(std::vector<std::pair<u32, Spring>>& s) { std::sort(s.begin(), s.end(), [](auto& a, auto& b) { return a.first != b.first ? a.first < b.first : a.second.id < b.second.id; }); springs.clear(); for (auto& b : B) b.s0 = b.s1 = 0; for (size_t i = 0; i < s.size(); i++) { auto& b = B[s[i].first]; if (b.s1 == 0) b.s0 = (u32)i; b.s1 = (u32)i + 1; springs.push_back(s[i].second); } }

  // Everything that depends on stiffness: rows of full cells, penalty weights, block diagonal
  void prepare(double gamma) {
    ref.clear(); for (auto& m : *mats) { double t = 0; for (int i = 0; i < 3; i++) t += m[i * N + i] / 3; ref.push_back(t); }
    rows.clear(); lone.clear(); for (size_t b = 0; b < B.size(); b++) { auto& q = B[b]; q.r0 = (u32)rows.size(); q.q0 = (u32)lone.size(); if (q.c0 != q.c1) for (int yz = 0; yz < 64; yz++) { const int* a = &at[b * BN + yz * 8]; int full = 0; for (int i = 0; i < 8; i++) full += a[i] >= 0 && cells[a[i]].quad < 0; if (full >= 3) { Row r; r.yz = (u16)yz; r.mixed = false; r.mat = 0; bool first = true; for (int i = 0; i < 8; i++) { r.w[i] = 0; r.m[i] = 0; if (a[i] < 0) continue; const Cell& c = cells[a[i]]; if (c.quad < 0) { r.w[i] = c.scale; r.m[i] = c.mat; if (first) { r.mat = c.mat; first = false; } else if (r.mat != c.mat) r.mixed = true; } else lone.push_back(a[i]); } rows.push_back(r); } else for (int i = 0; i < 8; i++) if (a[i] >= 0) lone.push_back(a[i]); } q.r1 = (u32)rows.size(); q.q1 = (u32)lone.size(); }
    // penalty: one weight for each run of four nodes along x, y, z
    { std::vector<float> t(B.size() * 3 * LS, 0.f); team->each(B.size(), [&](size_t b, int) { auto& q = B[b]; q.ghost = false; if (q.c0 == q.c1) return; float* W = &t[b * 3 * LS]; const double m[3] = {1 / 6., 2 / 3., 1 / 6.};
        for (u32 c = q.c0; c < q.c1; c++) { const Cell& a = cells[c]; int i = a.id & 7, j = a.id >> 3 & 7, k = a.id >> 6; for (int d = 0; d < 3; d++) { int o = cellAt(q.x * 8 + i + (d == 0), q.y * 8 + j + (d == 1), q.z * 8 + k + (d == 2)); if (o < 0) continue; const Cell& e = cells[o]; if (a.quad < 0 && e.quad < 0) continue; q.ghost = true; double w = gamma * std::min(a.scale * ref[a.mat], e.scale * ref[e.mat]) * vol * ih[d] * ih[d]; int s[3] = {1, SY, SZ}, u = s[(d + 1) % 3], v = s[(d + 2) % 3], p = k * SZ + j * SY + i; for (int f = 0; f < 3; f++) for (int g = 0; g < 3; g++) W[d * LS + p + f * u + g * v] += float(w * m[f] * m[g]); } } });
      ghost.assign(B.size() * 3 * BN, 0.f); pull<3>(t, ghost.data()); for (size_t b = 0; b < B.size(); b++) if (!B[b].ghost) for (int i = 0; i < 3 * BN; i++) if (ghost[b * 3 * BN + i]) { B[b].ghost = true; break; } }
    // diagonal blocks
    std::vector<std::array<float, 27 * ND>> full(mats->size()); auto diag = [&](const double* D, const float* x, const float* y, const float* z, const float* w, double s, float* out) { using V = LV<float>; Basis<float> q(x, y, z, ih); V W = ld<float>(w) * float(s * vol); for (int c = 0; c < 3; c++) for (int j = 0; j < 3; j++) for (int i = 0; i < 3; i++) { V g[3] = {q.dx[i] * q.ny[j] * q.nz[c], q.nx[i] * q.dy[j] * q.nz[c], q.nx[i] * q.ny[j] * q.dz[c]}; float* o = out + ((c * 3 + j) * 3 + i) * ND;
        if constexpr (C == 1) { V a{}; for (int s1 = 0; s1 < 3; s1++) for (int s2 = 0; s2 < 3; s2++) a += float(D[s1 * 3 + s2]) * g[s1] * g[s2]; o[0] += sum<float>(a * W); }
        else { V Z{}; V e[3][6] = {{g[0], Z, Z, Z, g[2], g[1]}, {Z, g[1], Z, g[2], Z, g[0]}, {Z, Z, g[2], g[1], g[0], Z}}, f[3][6]; float M[36]; for (int s1 = 0; s1 < 36; s1++) M[s1] = (float)D[s1]; for (int s1 = 0; s1 < 3; s1++) flux<V, float, 3>(M, e[s1], W, f[s1]); static const int I[6][2] = {{0, 0}, {1, 1}, {2, 2}, {1, 2}, {0, 2}, {0, 1}}; for (int s1 = 0; s1 < 6; s1++) { V a{}; for (int t = 0; t < 6; t++) a += e[I[s1][0]][t] * f[I[s1][1]][t]; o[s1] += sum<float>(a); } } } };
    for (size_t m = 0; m < mats->size(); m++) { full[m].fill(0); auto& g = gauss(); diag((*mats)[m].data(), g.x, g.y, g.z, g.w, 1, full[m].data()); }
    std::vector<float> t(B.size() * ND * LS, 0.f), D(B.size() * ND * BN);
    team->each(B.size(), [&](size_t b, int) { auto& q = B[b]; float* L = &t[b * ND * LS]; auto put = [&](int id, const float* o, float s) { int p = (id >> 6) * SZ + (id >> 3 & 7) * SY + (id & 7); for (int k = 0; k < 3; k++) for (int j = 0; j < 3; j++) for (int i = 0; i < 3; i++) for (int e = 0; e < ND; e++) L[e * LS + p + k * SZ + j * SY + i] += s * o[((k * 3 + j) * 3 + i) * ND + e]; };
      for (u32 c = q.c0; c < q.c1; c++) { const Cell& a = cells[c]; if (a.quad < 0) put(a.id, full[a.mat].data(), a.scale); else { float o[27 * ND] = {}; const Quad& u = quads[a.quad]; for (int s = 0; s < 16; s += 8) diag((*mats)[a.mat].data(), u.x + s, u.y + s, u.z + s, u.w + s, a.scale, o); put(a.id, o, 1); } }
      for (u32 s = q.s0; s < q.s1; s++) { const Spring& a = springs[s]; const Cell& cell = cells[at[b * BN + a.id]]; using V = LV<float>; Basis<float> e(a.x, a.y, a.z, ih); float o[27 * ND], M[N * N]; for (int i = 0; i < N * N; i++) M[i] = float((*mats)[cell.mat][i] * cell.scale); V A[6], nn[3]; for (int i = 0; i < 6; i++) A[i] = ld<float>(a.a[i]); for (int i = 0; i < 3; i++) nn[i] = ld<float>(a.n[i]); const float bt = a.plain ? 1.f : (float)grip(cell); static const int I[6][2] = {{0, 0}, {1, 1}, {2, 2}, {1, 2}, {0, 2}, {0, 1}};
        for (int k = 0; k < 3; k++) for (int j = 0; j < 3; j++) for (int i = 0; i < 3; i++) { V v = e.nx[i] * e.ny[j] * e.nz[k], g[3] = {e.dx[i] * e.ny[j] * e.nz[k], e.nx[i] * e.dy[j] * e.nz[k], e.nx[i] * e.ny[j] * e.dz[k]}, W[C][C]; for (int c = 0; c < C; c++) { V G[C][3], E[N], F[N], T[C]; for (int c2 = 0; c2 < C; c2++) for (int d = 0; d < 3; d++) G[c2][d] = c2 == c ? g[d] : V{}; strain<V, C>(G, E); flux<V, float, C>(M, E, all<float>(1), F); spread<V, C>(F, G); for (int c2 = 0; c2 < C; c2++) T[c2] = G[c2][0] * nn[0] + G[c2][1] * nn[1] + G[c2][2] * nn[2]; tensor<C, V>(A, T, W[c]); }
          for (int c = 0; c < ND; c++) { int p = I[c][0], u = I[c][1]; V t = v * v * A[c] * bt; if (!a.plain) t -= v * a.trac * (W[p][u] + W[u][p]); o[((k * 3 + j) * 3 + i) * ND + c] = sum<float>(t); } } put(a.id, o, 1); }
      float G[3 * LS]; if (q.ghost) { local<3>(ghost.data(), b, G); const int s[3] = {1, SY, SZ}; const float w[4] = {1, 9, 9, 1}; for (int d = 0; d < 3; d++) for (int k = 0; k < 8; k++) for (int j = 0; j < 8; j++) for (int i = 0; i < 8; i++) { float g = G[d * LS + k * SZ + j * SY + i]; if (g) for (int e = 0; e < 4; e++) for (int c = 0; c < C; c++) L[c * LS + k * SZ + j * SY + i + e * s[d]] += w[e] * g; } } });
    pull<ND>(t, D.data()); dinv.assign(B.size() * ND * BN, 0.f); live.assign(B.size() * BN, 0); std::atomic<size_t> na{0};
    team->each(B.size(), [&](size_t b, int) { size_t cnt = 0; for (int i = 0; i < BN; i++) { float* q = &D[b * ND * BN + i]; float* o = &dinv[b * ND * BN + i]; if (!(q[0] > 0)) continue; live[b * BN + i] = 1; cnt++; if constexpr (C == 1) o[0] = 1 / q[0]; else { double a = q[0], d = q[BN], f = q[2 * BN], e = q[3 * BN], c = q[4 * BN], g = q[5 * BN]; double A = d * f - e * e, G = c * e - g * f, H = g * e - c * d, k = 1 / (a * A + g * G + c * H); o[0] = float(A * k); o[BN] = float((a * f - c * c) * k); o[2 * BN] = float((a * d - g * g) * k); o[3 * BN] = float((g * c - a * e) * k); o[4 * BN] = float(H * k); o[5 * BN] = float(G * k); } } na += cnt; }); active = na;
  }

  // Local copy of a block and three layers of its neighbours, and the sum of what the blocks produced
  template <int K, class T> void local(const T* u, size_t b, T* L) const { for (int o = 0; o < 8; o++) { int s = B[b].up[o]; int X = o & 1 ? 8 : 0, Y = o & 2 ? 8 : 0, Z = o & 4 ? 8 : 0, nx = o & 1 ? 3 : 8, ny = o & 2 ? 3 : 8, nz = o & 4 ? 3 : 8; for (int c = 0; c < K; c++) for (int k = 0; k < nz; k++) for (int j = 0; j < ny; j++) { T* d = L + c * LS + (Z + k) * SZ + (Y + j) * SY + X; if (s < 0) for (int i = 0; i < nx; i++) d[i] = 0; else { const T* a = u + ((size_t)s * K + c) * BN + (k * 8 + j) * 8; for (int i = 0; i < nx; i++) d[i] = a[i]; } } } }
  template <int K, class T> void gather(const T* t, size_t b, T* o) const { for (int i = 0; i < K * BN; i++) o[i] = 0; for (int q = 0; q < 8; q++) { int s = B[b].down[q]; if (s < 0 || B[s].idle()) continue; int X = q & 1 ? 8 : 0, Y = q & 2 ? 8 : 0, Z = q & 4 ? 8 : 0, nx = q & 1 ? 3 : 8, ny = q & 2 ? 3 : 8, nz = q & 4 ? 3 : 8; for (int c = 0; c < K; c++) for (int k = 0; k < nz; k++) for (int j = 0; j < ny; j++) { const T* a = t + ((size_t)s * K + c) * LS + (Z + k) * SZ + (Y + j) * SY + X; T* d = o + c * BN + (k * 8 + j) * 8; for (int i = 0; i < nx; i++) d[i] += a[i]; } } }
  template <int K, class T> void pull(const std::vector<T>& t, T* o) const { team->each(B.size(), [&](size_t b, int) { gather<K>(t.data(), b, o + b * K * BN); }); }

  // --- the operator
  template <class T> static void rowKernel(const T* U, T* R, const LV<T>& w, const LV<T>* D, const T (*nn)[3], const T (*dd)[2][3]) {
    using V = LV<T>; V g[3][3][8];
    for (int c = 0; c < C; c++) { V s[2][3][3], d[2][3][3]; for (int k = 0; k < 3; k++) for (int j = 0; j < 3; j++) { const T* u = U + c * LS + k * SZ + j * SY; V a = ld<T>(u), b = ld<T>(u + 1), e = ld<T>(u + 2); for (int p = 0; p < 2; p++) { s[p][k][j] = nn[p][0] * a + nn[p][1] * b + nn[p][2] * e; d[p][k][j] = dd[0][p][0] * a + dd[0][p][1] * b + dd[0][p][2] * e; } }
      for (int p = 0; p < 2; p++) for (int q = 0; q < 2; q++) { V X[3], Y[3], Z[3]; for (int k = 0; k < 3; k++) { X[k] = nn[q][0] * d[p][k][0] + nn[q][1] * d[p][k][1] + nn[q][2] * d[p][k][2]; Y[k] = dd[1][q][0] * s[p][k][0] + dd[1][q][1] * s[p][k][1] + dd[1][q][2] * s[p][k][2]; Z[k] = nn[q][0] * s[p][k][0] + nn[q][1] * s[p][k][1] + nn[q][2] * s[p][k][2]; }
        for (int r = 0; r < 2; r++) { int i = p + 2 * q + 4 * r; g[c][0][i] = nn[r][0] * X[0] + nn[r][1] * X[1] + nn[r][2] * X[2]; g[c][1][i] = nn[r][0] * Y[0] + nn[r][1] * Y[1] + nn[r][2] * Y[2]; g[c][2][i] = dd[2][r][0] * Z[0] + dd[2][r][1] * Z[1] + dd[2][r][2] * Z[2]; } } }
    for (int i = 0; i < 8; i++) { V a[C][3], e[N], s[N]; for (int c = 0; c < C; c++) for (int k = 0; k < 3; k++) a[c][k] = g[c][k][i]; strain<V, C>(a, e); flux<V, V, C>(D, e, w, s); spread<V, C>(s, a); for (int c = 0; c < C; c++) for (int k = 0; k < 3; k++) g[c][k][i] = a[c][k]; }
    for (int c = 0; c < C; c++) { V s[2][3][3] = {}, d[2][3][3] = {};
      for (int p = 0; p < 2; p++) for (int q = 0; q < 2; q++) { int i = p + 2 * q; for (int k = 0; k < 3; k++) { V X = nn[0][k] * g[c][0][i] + nn[1][k] * g[c][0][i + 4], Y = nn[0][k] * g[c][1][i] + nn[1][k] * g[c][1][i + 4], Z = dd[2][0][k] * g[c][2][i] + dd[2][1][k] * g[c][2][i + 4]; for (int j = 0; j < 3; j++) { d[p][k][j] += nn[q][j] * X; s[p][k][j] += dd[1][q][j] * Y + nn[q][j] * Z; } } }
      for (int k = 0; k < 3; k++) for (int j = 0; j < 3; j++) { T* r = R + c * LS + k * SZ + j * SY; for (int i = 0; i < 3; i++) addTo<T>(r + i, nn[0][i] * s[0][k][j] + nn[1][i] * s[1][k][j] + dd[0][0][i] * d[0][k][j] + dd[0][1][i] * d[1][k][j]); } }
  }
  template <class T> void cellApply(const Cell& c, const T* M, const T* U, T* R) const {
    using V = LV<T>; Out<T, C> out; const T s = T(c.scale * vol); auto points = [&](const float* x, const float* y, const float* z, const float* w) { Basis<T> a(x, y, z, ih); V g[C][3], e[N], f[N]; grad<T, C>(U, a, g); strain<V, C>(g, e); flux<V, T, C>(M, e, ld<T>(w) * s, f); spread<V, C>(f, g); out.grad(a, g); };
    if (c.quad < 0) { auto& g = gauss(); points(g.x, g.y, g.z, g.w); } else { const Quad& p = quads[c.quad]; points(p.x, p.y, p.z, p.w); if (p.w[8] > 0) points(p.x + 8, p.y + 8, p.z + 8, p.w + 8); } out.add(R);
  }
  template <class T> void springApply(const Spring& s, const Cell& c, const T* U, T* R) const {
    using V = LV<T>; Basis<T> a(s.x, s.y, s.z, ih); V v[C], f[C], A[6]; for (int e = 0; e < 6; e++) A[e] = ld<T>(s.a[e]); value<T, C>(U, a, v); Out<T, C> out;
    if (s.plain) { tensor<C, V>(A, v, f); out.value(a, f); } else { T M[N * N]; V n[3], g[C][3], e[N], t[N], T1[C], w[C], z[C]; for (int k = 0; k < 3; k++) n[k] = ld<T>(s.n[k]); for (int k = 0; k < N * N; k++) M[k] = T((*mats)[c.mat][k] * c.scale); grad<T, C>(U, a, g); strain<V, C>(g, e); flux<V, T, C>(M, e, all<T>(1), t); spread<V, C>(t, g); for (int k = 0; k < C; k++) T1[k] = g[k][0] * n[0] + g[k][1] * n[1] + g[k][2] * n[2]; tensor<C, V>(A, v, w); tensor<C, V>(A, T1, z); const T bt = (T)grip(c), th = (T)s.trac; for (int k = 0; k < C; k++) { f[k] = bt * w[k] - th * z[k]; for (int d = 0; d < 3; d++) g[k][d] = w[k] * n[d]; } out.value(a, f); strain<V, C>(g, e); flux<V, T, C>(M, e, all<T>(-th), t); spread<V, C>(t, g); out.grad(a, g); }
    out.add(R);
  }
  template <class T> void blockApply(size_t b, const T* u, T* R) const {
    using V = LV<T>; const Block& q = B[b]; alignas(64) T U[C * LS]; local<C>(u, b, U); memset(R, 0, C * LS * sizeof(T)); T M[N * N]; int cur = -1; V VM[N * N];
    if (q.r0 != q.r1) {
      T nn[2][3], dd[3][2][3]; const double g[2] = {G0, G1}; for (int p = 0; p < 2; p++) { double t = g[p], r = 1 - t; nn[p][0] = T(r * r / 2); nn[p][1] = T(.5 + t * r); nn[p][2] = T(t * t / 2); for (int a = 0; a < 3; a++) { dd[a][p][0] = T(-r * ih[a]); dd[a][p][1] = T((1 - 2 * t) * ih[a]); dd[a][p][2] = T(t * ih[a]); } }
      for (u32 i = q.r0; i < q.r1; i++) { const Row& r = rows[i]; if (r.mixed) { for (int e = 0; e < N * N; e++) for (int l = 0; l < 8; l++) VM[e][l] = (T)(*mats)[r.m[l]][e]; cur = -1; } else if (cur != r.mat) { cur = r.mat; for (int e = 0; e < N * N; e++) VM[e] = all<T>((T)(*mats)[cur][e]); } int o = (r.yz >> 3) * SZ + (r.yz & 7) * SY; rowKernel<T>(U + o, R + o, ld<T>(r.w) * T(vol / 8), VM, nn, dd); }
    }
    cur = -1; for (u32 i = q.q0; i < q.q1; i++) { const Cell& c = cells[lone[i]]; if (cur != c.mat) { cur = c.mat; for (int e = 0; e < N * N; e++) M[e] = (T)(*mats)[cur][e]; } int o = (c.id >> 6) * SZ + (c.id >> 3 & 7) * SY + (c.id & 7); cellApply<T>(c, M, U + o, R + o); }
    for (u32 i = q.s0; i < q.s1; i++) { const Spring& s = springs[i]; int o = (s.id >> 6) * SZ + (s.id >> 3 & 7) * SY + (s.id & 7); springApply<T>(s, cells[at[b * BN + s.id]], U + o, R + o); }
    if (q.ghost) { const float* W = &ghost[b * 3 * BN]; const int st[3] = {1, SY, SZ}; for (int d = 0; d < 3; d++) for (int k = 0; k < 8; k++) for (int j = 0; j < 8; j++) { V w = ld<T>(W + d * BN + (k * 8 + j) * 8); int p = k * SZ + j * SY, s = st[d]; for (int c = 0; c < C; c++) { const T* a = U + c * LS + p; T* r = R + c * LS + p; V f = w * (ld<T>(a + 3 * s) - ld<T>(a) + T(3) * (ld<T>(a + s) - ld<T>(a + 2 * s))); addTo<T>(r, -f); addTo<T>(r + s, T(3) * f); addTo<T>(r + 2 * s, T(-3) * f); addTo<T>(r + 3 * s, f); } } }
  }
  template <class T> std::vector<T>& scratch() { if constexpr (std::is_same_v<T, float>) return tf; else return td; }
  // r = A u, then after(block, r of the block)
  template <class T, class F> void apply(const T* u, F&& after) { auto& t = scratch<T>(); t.resize(B.size() * C * LS); team->each(B.size(), [&](size_t b, int) { if (!B[b].idle()) blockApply<T>(b, u, &t[b * C * LS]); }); team->each(B.size(), [&](size_t b, int) { alignas(64) T o[C * BN]; gather<C>(t.data(), b, o); after(b, o); }, 2); }
  void precond(size_t b, const float* r, float* z) const { const float* D = &dinv[b * ND * BN]; if constexpr (C == 1) for (int i = 0; i < BN; i++) z[i] = D[i] * r[i]; else for (int i = 0; i < BN; i++) { float x = r[i], y = r[BN + i], w = r[2 * BN + i]; z[i] = D[i] * x + D[5 * BN + i] * y + D[4 * BN + i] * w; z[BN + i] = D[5 * BN + i] * x + D[BN + i] * y + D[3 * BN + i] * w; z[2 * BN + i] = D[4 * BN + i] * x + D[3 * BN + i] * y + D[2 * BN + i] * w; } }
  double dots(const std::vector<float>& a, const std::vector<float>& c) const { std::vector<double> s(B.size()); team->each(B.size(), [&](size_t b, int) { double t = 0; const float *p = &a[b * C * BN], *q = &c[b * C * BN]; for (int i = 0; i < C * BN; i++) t += (double)p[i] * q[i]; s[b] = t; }, 8); double t = 0; for (double v : s) t += v; return t; }
  // Largest eigenvalue of D^-1 A, by power iteration
  void spectrum(int its = 18) {
    x.assign(size(), 0.f); d.assign(size(), 0.f); r.assign(size(), 0.f); b.assign(size(), 0.f); u32 s = 1; for (size_t i = 0; i < x.size(); i++) { s = s * 1664525u + 1013904223u; if (live[i / (C * BN) * BN + i % BN]) x[i] = float(s >> 8) / 8388608.f - 1; } double v = 1;
    for (int k = 0; k < its; k++) { apply<float>(x.data(), [&](size_t q, const float* o) { precond(q, o, &d[q * C * BN]); }); double a = dots(d, d), c = dots(x, x); v = std::sqrt(a / std::max(c, 1e-300)); float f = float(1 / std::sqrt(std::max(a, 1e-300))); team->each(B.size(), [&](size_t q, int) { for (size_t i = q * C * BN; i < (q + 1) * C * BN; i++) x[i] = d[i] * f; }, 8); } top = v * 1.12;
  }
  // Chebyshev smoothing with m steps. With `zero` the start is x = 0, which saves one product.
  void smooth(int m, bool zero) {
    const double hi = top, lo = top / 30, th = (hi + lo) / 2, de = (hi - lo) / 2, sg = th / de; double rho = 1 / sg; const size_t K = C * BN; const float a0 = float(1 / th);
    if (zero) team->each(B.size(), [&](size_t q, int) { float z[C * BN]; precond(q, &b[q * K], z); for (size_t i = 0; i < K; i++) { r[q * K + i] = b[q * K + i]; d[q * K + i] = z[i] * a0; x[q * K + i] = d[q * K + i]; } }, 4);
    else { apply<float>(x.data(), [&](size_t q, const float* o) { float z[C * BN]; for (size_t i = 0; i < K; i++) r[q * K + i] = b[q * K + i] - o[i]; precond(q, &r[q * K], z); for (size_t i = 0; i < K; i++) d[q * K + i] = z[i] * a0; }); team->each(B.size(), [&](size_t q, int) { for (size_t i = q * K; i < (q + 1) * K; i++) x[i] += d[i]; }, 8); }
    for (int k = 1; k < m; k++) { double rn = 1 / (2 * sg - rho); const float a = float(rn * rho), c = float(2 * rn / de); rho = rn; apply<float>(d.data(), [&](size_t q, const float* o) { float z[C * BN]; for (size_t i = 0; i < K; i++) r[q * K + i] -= o[i]; precond(q, &r[q * K], z); for (size_t i = 0; i < K; i++) next[q * K + i] = a * d[q * K + i] + c * z[i]; }); d.swap(next); team->each(B.size(), [&](size_t q, int) { for (size_t i = q * K; i < (q + 1) * K; i++) x[i] += d[i]; }, 8); }
  }
  std::vector<float> next;

  // --- coarsest level
  bool factor() {
    dof.assign(size(), -1); nd = 0; for (size_t b = 0; b < B.size(); b++) for (int c = 0; c < C; c++) for (int i = 0; i < BN; i++) if (live[b * BN + i]) dof[(b * C + c) * BN + i] = nd++;
    chol.assign((size_t)nd * nd, 0.); double mx = 0; auto dofs = [&](size_t b, int x, int y, int z, int* o) { int q = B[b].up[(x > 7) + 2 * (y > 7) + 4 * (z > 7)]; for (int c = 0; c < C; c++) o[c] = q < 0 ? -1 : dof[((size_t)q * C + c) * BN + ((z & 7) * 8 + (y & 7)) * 8 + (x & 7)]; };
    std::vector<double> U(C * LS, 0.), R(C * LS); auto element = [&](size_t b, int id, auto&& f) { int d[27][C], at[27]; for (int n = 0; n < 27; n++) { int i = n % 3, j = n / 3 % 3, k = n / 9; dofs(b, (id & 7) + i, (id >> 3 & 7) + j, (id >> 6) + k, d[n]); at[n] = k * SZ + j * SY + i; } for (int n = 0; n < 27; n++) for (int c = 0; c < C; c++) { if (d[n][c] < 0) continue; for (int q = 0; q < C; q++) for (int m = 0; m < 27; m++) R[q * LS + at[m]] = 0; U[c * LS + at[n]] = 1; f(U.data(), R.data()); U[c * LS + at[n]] = 0; for (int m = 0; m < 27; m++) for (int q = 0; q < C; q++) if (d[m][q] >= 0) chol[(size_t)d[m][q] * nd + d[n][c]] += R[q * LS + at[m]]; } };
    for (size_t b = 0; b < B.size(); b++) { for (u32 i = B[b].c0; i < B[b].c1; i++) { double M[N * N]; for (int e = 0; e < N * N; e++) M[e] = (*mats)[cells[i].mat][e]; element(b, cells[i].id, [&](const double* u, double* r) { cellApply<double>(cells[i], M, u, r); }); } for (u32 i = B[b].s0; i < B[b].s1; i++) element(b, springs[i].id, [&](const double* u, double* r) { springApply<double>(springs[i], cells[at[b * BN + springs[i].id]], u, r); });
      if (B[b].ghost) for (int d = 0; d < 3; d++) for (int i = 0; i < BN; i++) { double w = ghost[(b * 3 + d) * BN + i]; if (!(w > 0)) continue; static const double k[4] = {-1, 3, -3, 1}; int e[4][C]; for (int q = 0; q < 4; q++) dofs(b, (i & 7) + (d == 0) * q, (i >> 3 & 7) + (d == 1) * q, (i >> 6) + (d == 2) * q, e[q]); for (int q = 0; q < 4; q++) for (int t = 0; t < 4; t++) for (int c = 0; c < C; c++) if (e[q][c] >= 0 && e[t][c] >= 0) chol[(size_t)e[q][c] * nd + e[t][c]] += w * k[q] * k[t]; } }
    for (int i = 0; i < nd; i++) mx = std::max(mx, chol[(size_t)i * nd + i]); for (int i = 0; i < nd; i++) chol[(size_t)i * nd + i] += (wrap[0] && wrap[1] && wrap[2] ? 1e-6 : 1e-9) * mx;      // keeps free rigid motions finite
    constexpr int K = 48; for (int s = 0; s < nd; s += K) { int e = std::min(nd, s + K); for (int j = s; j < e; j++) { double* a = &chol[(size_t)j * nd]; for (int i = j; i < nd; i++) { double* c = &chol[(size_t)i * nd]; double v = c[j]; for (int q = s; q < j; q++) v -= c[q] * a[q]; if (i == j) { if (!(v > 0)) return false; a[j] = std::sqrt(v); } else c[j] = v / a[j]; } }
      team->each(nd - e, [&](size_t r, int) { int i = e + (int)r; double* c = &chol[(size_t)i * nd]; for (int j = e; j <= i; j++) { const double* a = &chol[(size_t)j * nd]; double v = 0; for (int q = s; q < e; q++) v += c[q] * a[q]; c[j] -= v; } }, 16); }
    return true;
  }
  void direct() {
    std::vector<double> y(nd); if (wrap[0] && wrap[1] && wrap[2]) for (int c = 0; c < C; c++) { double t = 0; for (size_t q = 0; q < B.size(); q++) for (int i = 0; i < BN; i++) t += b[(q * C + c) * BN + i]; const float m = float(t / active); for (size_t q = 0; q < B.size(); q++) for (int i = 0; i < BN; i++) if (live[q * BN + i]) b[(q * C + c) * BN + i] -= m; }   // a periodic cell can move freely
    for (size_t i = 0; i < dof.size(); i++) if (dof[i] >= 0) y[dof[i]] = b[i]; for (int i = 0; i < nd; i++) { const double* c = &chol[(size_t)i * nd]; double v = y[i]; for (int j = 0; j < i; j++) v -= c[j] * y[j]; y[i] = v / c[i]; } for (int i = nd; i-- > 0;) { const double* c = &chol[(size_t)i * nd]; double v = y[i] / c[i]; y[i] = v; for (int j = 0; j < i; j++) y[j] -= c[j] * v; } for (size_t i = 0; i < dof.size(); i++) x[i] = dof[i] >= 0 ? (float)y[dof[i]] : 0.f; }
};

// --- between levels
inline bool unpack(const Spring& s, int q, SurfPoint& a) { a.plain = s.plain; a.tag = s.tag; a.p[0] = s.x[q]; a.p[1] = s.y[q]; a.p[2] = s.z[q]; double t = 0; for (int e = 0; e < 6; e++) { a.a[e] = s.a[e][q]; t += std::fabs(a.a[e]); } for (int e = 0; e < 3; e++) a.n[e] = s.n[e][q]; return t > 0; }
template <int C> void attach(Level<C>& L, std::vector<std::pair<std::array<int, 3>, SurfPoint>>& p);
template <int C> bool coarsen(const Level<C>& f, Level<C>& c) {
  int n[3]; double h[3]; for (int i = 0; i < 3; i++) { if (f.wrap[i] && f.n[i] % 2) return false; n[i] = (f.n[i] + 1) / 2; h[i] = 2 * f.h[i]; } c.geometry(n, f.wrap, f.lo, h); c.team = f.team; c.mats = f.mats; std::vector<std::vector<Cell>> cs(f.B.size() ? (size_t)n[0] * n[1] * n[2] : 0); std::vector<std::vector<Quad>> qs(cs.size());
  std::vector<u32> todo; { std::vector<u8> s(cs.size(), 0); for (auto& b : f.B) if (b.c0 != b.c1) s[((size_t)(b.z / 2) * n[1] + b.y / 2) * n[0] + b.x / 2] = 1; for (size_t i = 0; i < s.size(); i++) if (s[i]) todo.push_back((u32)i); }
  f.team->each(todo.size(), [&](size_t t, int) {
    u32 b = todo[t]; int X = b % n[0] * 8, Y = b / n[0] % n[1] * 8, Z = b / n[0] / n[1] * 8; std::vector<std::array<double, NM>> P(128); std::vector<std::array<double, 3>> p(128); std::vector<double> w(128);
    for (int k = 0; k < 8; k++) for (int j = 0; j < 8; j++) for (int i = 0; i < 8; i++) {
      const Cell* ch[8]; int have = 0; bool full = true, same = true; double mass = 0, stiff = 0; const Cell* first = nullptr; for (int q = 0; q < 8; q++) { int a = (2 * (X + i) + (q & 1)) >> 3, d = (2 * (Y + j) + (q >> 1 & 1)) >> 3, e = (2 * (Z + k) + (q >> 2)) >> 3; int o = a < f.n[0] && d < f.n[1] && e < f.n[2] ? f.cellAt(2 * (X + i) + (q & 1), 2 * (Y + j) + (q >> 1 & 1), 2 * (Z + k) + (q >> 2)) : -1; ch[q] = o < 0 ? nullptr : &f.cells[o]; if (!ch[q]) { full = same = false; continue; } have++; if (!first) first = ch[q]; if (ch[q]->quad >= 0) full = false; if (ch[q]->mat != first->mat || ch[q]->scale != first->scale) same = false; }
      if (!have) continue; Cell c0{b, (u16)((k * 8 + j) * 8 + i)}; c0.mat = first->mat; if (full && same) { c0.scale = first->scale; cs[b].push_back(c0); continue; }
      Quad Q; if (full) { double w8[8], m = 0; for (int q = 0; q < 8; q++) { w8[q] = ch[q]->scale * f.ref[ch[q]->mat] / f.ref[c0.mat] / 8; m += w8[q]; } for (int q = 0; q < 16; q++) { Q.x[q] = Q.y[q] = Q.z[q] = .5f; Q.w[q] = 0; } auto& g = gauss(); for (int q = 0; q < 8; q++) { Q.x[q] = g.x[q]; Q.y[q] = g.y[q]; Q.z[q] = g.z[q]; Q.w[q] = float(w8[q] / m); } c0.scale = (float)m; }
      else { int np = 0; double M[NM] = {}; for (int q = 0; q < 8; q++) if (ch[q]) { double s = ch[q]->scale * f.ref[ch[q]->mat] / f.ref[c0.mat] / 8; auto add = [&](double x, double y, double z, double v) { if (!(v > 0)) return; auto& r = p[np]; r = {(x + (q & 1)) / 2, (y + (q >> 1 & 1)) / 2, (z + (q >> 2)) / 2}; moments(r[0], r[1], r[2], P[np].data()); mass += v / 8; stiff += v * s; for (int e = 0; e < NM; e++) M[e] += v * s * P[np][e]; np++; }; if (ch[q]->quad < 0) { auto& g = gauss(); for (int e = 0; e < 8; e++) add(g.x[e], g.y[e], g.z[e], g.w[e]); } else { const Quad& g = f.quads[ch[q]->quad]; for (int e = 0; e < 16; e++) add(g.x[e], g.y[e], g.z[e], g.w[e]); } }
        double s = stiff / mass; for (double& v : M) v /= s; match(np, (const double (*)[NM])P.data(), M, w.data()); Q = pack(np, (const double (*)[3])p.data(), w.data()); c0.scale = (float)s; }
      c0.quad = (int)qs[b].size(); qs[b].push_back(Q); cs[b].push_back(c0);
    }
  });
  for (u32 b : todo) { int o = (int)c.quads.size(); for (Cell q : cs[b]) { if (q.quad >= 0) q.quad += o; c.cells.push_back(q); } c.quads.insert(c.quads.end(), qs[b].begin(), qs[b].end()); } c.blocks();
  std::vector<std::pair<std::array<int, 3>, SurfPoint>> sp; for (auto& b : f.B) for (u32 i = b.s0; i < b.s1; i++) { const Spring& s = f.springs[i]; int X = b.x * 8 + (s.id & 7), Y = b.y * 8 + (s.id >> 3 & 7), Z = b.z * 8 + (s.id >> 6); for (int q = 0; q < 8; q++) { SurfPoint a; if (!unpack(s, q, a)) continue; a.p[0] = ((X & 1) + s.x[q]) / 2; a.p[1] = ((Y & 1) + s.y[q]) / 2; a.p[2] = ((Z & 1) + s.z[q]) / 2; sp.push_back({{X >> 1, Y >> 1, Z >> 1}, a}); } }
  attach(c, sp); return true;
}
// Springs of a level from points (cell, position in the cell, stiffness): at most one per eighth of a cell
inline double THIN = .6;
template <int C> void attach(Level<C>& L, std::vector<std::pair<std::array<int, 3>, SurfPoint>>& p) {
  using Acc = std::array<std::array<double, 13>, 8>; std::map<std::array<int, 5>, Acc> m; for (auto& [c, s] : p) { auto& o = m.try_emplace({c[0], c[1], c[2], s.plain, s.tag}, Acc{}).first->second[(s.p[0] >= .5) + 2 * (s.p[1] >= .5) + 4 * (s.p[2] >= .5)]; double t = s.a[0] + s.a[1] + s.a[2]; o[0] += t; for (int i = 0; i < 3; i++) { o[1 + i] += t * s.p[i]; o[10 + i] += t * s.n[i]; } for (int i = 0; i < 6; i++) o[4 + i] += s.a[i]; }
  std::vector<std::pair<u32, Spring>> r; for (auto& [c, o] : m) { int b = L.blockAt(c[0] >> 3, c[1] >> 3, c[2] >> 3); if (b < 0) continue; Spring s; s.plain = c[3] != 0; s.tag = (u8)c[4]; s.id = u16(((c[2] & 7) * 8 + (c[1] & 7)) * 8 + (c[0] & 7)); { int e = L.at[(size_t)b * BN + s.id]; if (e < 0) continue; s.trac = L.finest && L.fill(L.cells[e]) >= THIN ? 1.f : 0.f; } for (int q = 0; q < 8; q++) { double t = o[q][0]; s.x[q] = t > 0 ? float(o[q][1] / t) : .5f; s.y[q] = t > 0 ? float(o[q][2] / t) : .5f; s.z[q] = t > 0 ? float(o[q][3] / t) : .5f; for (int e = 0; e < 6; e++) s.a[e][q] = float(o[q][4 + e]); for (int e = 0; e < 3; e++) s.n[e][q] = t > 0 ? float(o[q][10 + e] / t) : 0.f; } r.push_back({(u32)b, s}); } L.place(r);
}
// Coarse nodes in terms of fine ones: 1/4 3/4 3/4 1/4 along each axis
template <int C> void prolong(Level<C>& c, Level<C>& f) {
  c.team->each(c.B.size(), [&](size_t b, int) { float U[C * LS]; bool got = false; for (int q = 0; q < 8; q++) { int X = c.B[b].x * 2 + (q & 1), Y = c.B[b].y * 2 + (q >> 1 & 1), Z = c.B[b].z * 2 + (q >> 2); if (X >= f.nb[0] || Y >= f.nb[1] || Z >= f.nb[2]) continue; int o = f.blockAt(X, Y, Z); if (o < 0) continue; if (!got) { c.template local<C>(c.x.data(), b, U); got = true; } int off = (q & 1 ? 4 : 0) + (q & 2 ? 4 * SY : 0) + (q & 4 ? 4 * SZ : 0); const u8* live = &f.live[(size_t)o * BN];
      for (int e = 0; e < C; e++) { const float* u = U + e * LS + off; float a[5][5][8], g[5][8][8]; for (int k = 0; k < 5; k++) for (int j = 0; j < 5; j++) for (int i = 0; i < 4; i++) { float p = u[k * SZ + j * SY + i], w = u[k * SZ + j * SY + i + 1]; a[k][j][2 * i] = .75f * p + .25f * w; a[k][j][2 * i + 1] = .25f * p + .75f * w; } for (int k = 0; k < 5; k++) for (int j = 0; j < 4; j++) for (int i = 0; i < 8; i++) { g[k][2 * j][i] = .75f * a[k][j][i] + .25f * a[k][j + 1][i]; g[k][2 * j + 1][i] = .25f * a[k][j][i] + .75f * a[k][j + 1][i]; } float* x = &f.x[((size_t)o * C + e) * BN]; for (int k = 0; k < 4; k++) for (int j = 0; j < 8; j++) for (int i = 0; i < 8; i++) { int s = (2 * k * 8 + j) * 8 + i; if (live[s]) x[s] += .75f * g[k][j][i] + .25f * g[k + 1][j][i]; if (live[s + 64]) x[s + 64] += .25f * g[k][j][i] + .75f * g[k + 1][j][i]; } } } });
}
template <int C> void restrictTo(Level<C>& f, const std::vector<float>& r, Level<C>& c) {
  c.tf.resize(c.B.size() * C * LS); c.team->each(c.B.size(), [&](size_t b, int) { float* R = &c.tf[b * C * LS]; memset(R, 0, C * LS * 4); for (int q = 0; q < 8; q++) { int X = c.B[b].x * 2 + (q & 1), Y = c.B[b].y * 2 + (q >> 1 & 1), Z = c.B[b].z * 2 + (q >> 2); if (X >= f.nb[0] || Y >= f.nb[1] || Z >= f.nb[2]) continue; int o = f.blockAt(X, Y, Z); if (o < 0) continue; int off = (q & 1 ? 4 : 0) + (q & 2 ? 4 * SY : 0) + (q & 4 ? 4 * SZ : 0);
      for (int e = 0; e < C; e++) { const float* x = &r[((size_t)o * C + e) * BN]; float g[5][8][8] = {}, a[5][5][8] = {}; for (int k = 0; k < 4; k++) for (int j = 0; j < 8; j++) for (int i = 0; i < 8; i++) { int s = (2 * k * 8 + j) * 8 + i; g[k][j][i] += .75f * x[s] + .25f * x[s + 64]; g[k + 1][j][i] += .25f * x[s] + .75f * x[s + 64]; } for (int k = 0; k < 5; k++) for (int j = 0; j < 4; j++) for (int i = 0; i < 8; i++) { a[k][j][i] += .75f * g[k][2 * j][i] + .25f * g[k][2 * j + 1][i]; a[k][j + 1][i] += .25f * g[k][2 * j][i] + .75f * g[k][2 * j + 1][i]; } float* u = R + e * LS + off; for (int k = 0; k < 5; k++) for (int j = 0; j < 5; j++) for (int i = 0; i < 4; i++) { u[k * SZ + j * SY + i] += .75f * a[k][j][2 * i] + .25f * a[k][j][2 * i + 1]; u[k * SZ + j * SY + i + 1] += .25f * a[k][j][2 * i] + .75f * a[k][j][2 * i + 1]; } } } });
  // every coarse block can receive from a neighbour, also one without cells of its own, so no block is skipped here
  c.team->each(c.B.size(), [&](size_t b, int) { float* o = &c.b[b * C * BN]; memset(o, 0, C * BN * 4); for (int q = 0; q < 8; q++) { int s = c.B[b].down[q]; if (s < 0) continue; int X = q & 1 ? 8 : 0, Y = q & 2 ? 8 : 0, Z = q & 4 ? 8 : 0, nx = q & 1 ? 3 : 8, ny = q & 2 ? 3 : 8, nz = q & 4 ? 3 : 8; for (int e = 0; e < C; e++) for (int k = 0; k < nz; k++) for (int j = 0; j < ny; j++) { const float* a = &c.tf[((size_t)s * C + e) * LS + (Z + k) * SZ + (Y + j) * SY + X]; float* d = o + e * BN + (k * 8 + j) * 8; for (int i = 0; i < nx; i++) d[i] += a[i]; } } for (int e = 0; e < C; e++) for (int i = 0; i < BN; i++) if (!c.live[b * BN + i]) o[e * BN + i] = 0; });
}

template <int C> struct Fem {
  static constexpr int N = NSTR<C>; Team team; std::vector<std::unique_ptr<Level<C>>> L; std::vector<std::array<double, N * N>> mats; double gamma = 5e-4, beta = 25, volume = 0; int steps = 2, dropped = 0; double lost = 0; std::vector<std::vector<double>> sol; std::vector<double> rhs; std::vector<std::array<float, N>> still; double gross = 0;   // still: strain without stress, per cell
    // gross: squares of all load contributions, to tell a load that cancels from a small one
  std::vector<float> scaleKeep;
  struct Stats { int its = 0; double error = 0; int levels = 0; } st;
  Fem(int threads) : team(threads) {}
  Level<C>& fine() { return *L[0]; }
  // The active cell that holds a point, or the nearest one within a cell's width; t: position in it (can lie slightly outside)
  int locate(const double* p, double* t, int* at = nullptr) { auto& l = fine(); int c[3]; double g[3]; for (int i = 0; i < 3; i++) { g[i] = (p[i] - l.lo[i]) * l.ih[i]; c[i] = (int)std::floor(g[i]); if (!l.wrap[i]) c[i] = std::clamp(c[i], 0, l.n[i] * 8 - 1); } int o = l.cellAt(c[0], c[1], c[2]); int b[3] = {c[0], c[1], c[2]}; if (o < 0) { double best = 1e30; for (int k = -1; k <= 1; k++) for (int j = -1; j <= 1; j++) for (int i = -1; i <= 1; i++) { int q[3] = {c[0] + i, c[1] + j, c[2] + k}; bool ok = true; for (int a = 0; a < 3; a++) if (!l.wrap[a] && (q[a] < 0 || q[a] >= l.n[a] * 8)) ok = false; if (!ok) continue; int e = l.cellAt(q[0], q[1], q[2]); if (e < 0) continue; double d = 0; for (int a = 0; a < 3; a++) { double v = std::max({q[a] - g[a], g[a] - q[a] - 1, 0.}); d += v * v; } if (d < best) { best = d; o = e; memcpy(b, q, sizeof b); } } } if (o >= 0) for (int i = 0; i < 3; i++) t[i] = g[i] - b[i]; if (at) memcpy(at, b, 12); return o; }

  void start(Shape& s) { L.clear(); L.push_back(std::make_unique<Level<C>>()); auto& l = fine(); l.finest = true; l.team = &team; l.geometry(s.n, s.wrap, s.lo, s.h); l.cells = std::move(s.cells); l.quads = std::move(s.quads); l.mats = &mats; volume = s.volume; l.blocks(); }
  void spring(size_t n, const double* p, const double* a, const double* normal, bool plain, int tag) { std::vector<std::pair<std::array<int, 3>, SurfPoint>> v; for (size_t i = 0; i < n; i++) { SurfPoint s; std::array<int, 3> c; if (locate(p + 3 * i, s.p, c.data()) < 0) continue; for (int a = 0; a < 3; a++) if (fine().wrap[a]) c[a] = ((c[a] % (8 * fine().n[a])) + 8 * fine().n[a]) % (8 * fine().n[a]); memcpy(s.a, a + 6 * i, 48); memcpy(s.n, normal + 3 * i, 24); s.plain = plain; s.tag = tag; v.push_back({c, s}); } for (auto& b : fine().B) for (u32 i = b.s0; i < b.s1; i++) { const Spring& s = fine().springs[i]; for (int q = 0; q < 8; q++) { SurfPoint e; if (unpack(s, q, e)) v.push_back({{b.x * 8 + (s.id & 7), b.y * 8 + (s.id >> 3 & 7), b.z * 8 + (s.id >> 6)}, e}); } } attach(fine(), v); }
  // Leaves out pieces that no support holds. Two cells belong together when material crosses their common face.
  void anchor() {
    auto& l = fine(); std::vector<int> p(l.cells.size()); for (size_t i = 0; i < p.size(); i++) p[i] = (int)i; auto root = [&](int i) { while (p[i] != i) i = p[i] = p[p[i]]; return i; };
    for (auto& b : l.B) for (u32 i = b.c0; i < b.c1; i++) { const Cell& c = l.cells[i]; int x = b.x * 8 + (c.id & 7), y = b.y * 8 + (c.id >> 3 & 7), z = b.z * 8 + (c.id >> 6); for (int d = 0; d < 3; d++) if (c.wet >> d & 1) { int o = l.cellAt(x + (d == 0), y + (d == 1), z + (d == 2)); if (o >= 0) { int a = root((int)i), e = root(o); if (a != e) p[a] = e; } } }
    std::vector<u8> held(p.size(), 0); std::vector<std::pair<std::array<int, 3>, SurfPoint>> sp; for (size_t b = 0; b < l.B.size(); b++) for (u32 i = l.B[b].s0; i < l.B[b].s1; i++) held[root(l.at[b * BN + l.springs[i].id])] = 1;
    dropped = 0; lost = 0; std::vector<u8> seen(p.size(), 0); std::vector<Cell> keep; for (size_t i = 0; i < p.size(); i++) { int r = root((int)i); if (held[r]) keep.push_back(l.cells[i]); else { if (!seen[r]) { seen[r] = 1; dropped++; } const Cell& c = l.cells[i]; double f = 1; if (c.quad >= 0) { f = 0; for (float w : l.quads[c.quad].w) f += w; } lost += f * l.vol; } }
    if (!dropped) return; for (auto& b : l.B) for (u32 i = b.s0; i < b.s1; i++) { const Spring& s = l.springs[i]; for (int q = 0; q < 8; q++) { SurfPoint a; if (unpack(s, q, a)) sp.push_back({{b.x * 8 + (s.id & 7), b.y * 8 + (s.id >> 3 & 7), b.z * 8 + (s.id >> 6)}, a}); } }
    l.cells = std::move(keep); l.blocks(); attach(l, sp);
  }
  bool build() {
    L.resize(1); fine().beta = beta; fine().prepare(gamma); if (!fine().active) return fail("there is no material to compute"); while (L.back()->active > 350) { auto c = std::make_unique<Level<C>>(); if (!coarsen(*L.back(), *c)) break; c->beta = beta; c->prepare(gamma); L.push_back(std::move(c)); } st.levels = (int)L.size();
    for (auto& l : L) { l->next.assign(l->size(), 0.f); if (l == L.back()) { l->x.assign(l->size(), 0.f); l->b = l->r = l->d = l->x; } else l->spectrum(); } if (L.back()->active > 2500) return fail("the grid cannot be coarsened far enough"); if (!L.back()->factor()) return fail("the stiffness is not positive; the part is not held"); return true;
  }
  void cycle(size_t i) { auto& l = *L[i]; if (i + 1 == L.size()) { l.direct(); return; } const size_t K = C * BN; l.smooth(steps, true); auto& c = *L[i + 1]; l.template apply<float>(l.x.data(), [&](size_t q, const float* o) { for (size_t e = 0; e < K; e++) l.r[q * K + e] = l.b[q * K + e] - o[e]; }); restrictTo(l, l.r, c); cycle(i + 1); prolong(c, l); l.smooth(steps, false); }

  // Solves for the current right side. tol: error relative to the solution, in the energy of the difference.
  bool solve(double tol, int most, std::vector<double>& x) {
    fitOf = nullptr;
    auto& l = fine(); const size_t K = C * BN, nb = l.B.size(); if (x.size() != l.size()) x.assign(l.size(), 0.); std::vector<double> r(l.size()), p(l.size(), 0.), q(l.size()); std::vector<double> part(nb); auto total = [&] { double t = 0; for (double v : part) t += v; return t; };
    l.template apply<double>(x.data(), [&](size_t b, const double* o) { for (size_t i = 0; i < K; i++) r[b * K + i] = l.live[b * BN + i % BN] ? rhs[b * K + i] - o[i] : 0; }); { double t = 0; for (double v : r) t += v * v; if (t <= 1e-22 * gross) return true; } double rz = 0, energy = 0; std::vector<double> gain; st.its = 0; st.error = 0; double x0 = 0, first = 0; for (size_t i = 0; i < x.size(); i++) x0 += x[i] * rhs[i]; energy = std::max(0., x0);
    for (int it = 0; it < most; it++) {
      team.each(nb, [&](size_t b, int) { for (size_t i = b * K; i < (b + 1) * K; i++) l.b[i] = (float)r[i]; }, 8); cycle(0); team.each(nb, [&](size_t b, int) { double t = 0; for (size_t i = b * K; i < (b + 1) * K; i++) t += r[i] * l.x[i]; part[b] = t; }, 8); double n = total(); if (!(n > 0)) { if (n == 0) return true; return fail("the solver broke down: the preconditioner is not positive"); } double be = it ? n / rz : 0; rz = n; first = std::max(first, rz);
      team.each(nb, [&](size_t b, int) { for (size_t i = b * K; i < (b + 1) * K; i++) p[i] = l.x[i] + be * p[i]; }, 8); l.template apply<double>(p.data(), [&](size_t b, const double* o) { double t = 0; for (size_t i = 0; i < K; i++) { q[b * K + i] = o[i]; t += o[i] * p[b * K + i]; } part[b] = t; }); double pq = total(); if (!(pq > 0)) return fail("the solver broke down: the part is not held"); double a = rz / pq;
      team.each(nb, [&](size_t b, int) { for (size_t i = b * K; i < (b + 1) * K; i++) { x[i] += a * p[i]; r[i] -= a * q[i]; } }, 8); gain.push_back(a * rz); energy += a * rz; st.its = it + 1; int d = std::min<int>(5, (int)gain.size()); double tail = 0; for (int i = 0; i < d; i++) tail += gain[gain.size() - 1 - i]; st.error = std::sqrt(tail / std::max(energy, 1e-300)); if (d == 5 && st.error < tol && rz < tol * tol * std::max(first, energy)) return true; if (rz * a < 1e-24 * energy) return true;
    }
    return true;
  }
  // What is left to do on x: r . M r, about the square of its error in energy. work: x . rhs
  double left(const std::vector<double>& x, double& work) {
    auto& l = fine(); const size_t K = C * BN, nb = l.B.size(); std::vector<double> r(l.size()), part(nb); l.template apply<double>(x.data(), [&](size_t b, const double* o) { for (size_t i = 0; i < K; i++) { const size_t k = b * K + i; r[k] = l.live[b * BN + i % BN] ? rhs[k] - o[i] : 0; l.b[k] = (float)r[k]; } }); cycle(0); double e = 0; work = 0; for (size_t i = 0; i < r.size(); i++) { e += r[i] * l.x[i]; work += x[i] * rhs[i]; } return std::abs(e);
  }
  template <class F> void eachPoints(const Cell& c, F&& f) { if (c.quad < 0) { auto& g = gauss(); f(g.x, g.y, g.z, g.w); } else { const Quad& p = fine().quads[c.quad]; f(p.x, p.y, p.z, p.w); if (p.w[8] > 0) f(p.x + 8, p.y + 8, p.z + 8, p.w + 8); } }
  // right side: forces at points
  void pointLoad(size_t n, const double* p, const double* f) { auto& l = fine(); rhs.resize(l.size(), 0.); for (size_t i = 0; i < n; i++) { double t[3]; int c[3]; if (locate(p + 3 * i, t, c) < 0) continue; double w[3][3]; for (int a = 0; a < 3; a++) { double r = 1 - t[a]; w[a][0] = r * r / 2; w[a][1] = .5 + t[a] * r; w[a][2] = t[a] * t[a] / 2; } for (int k = 0; k < 3; k++) for (int j = 0; j < 3; j++) for (int e = 0; e < 3; e++) { int X = c[0] + e, Y = c[1] + j, Z = c[2] + k, b = l.blockAt(X >> 3, Y >> 3, Z >> 3); if (b < 0) continue; for (int q = 0; q < C; q++) rhs[((size_t)b * C + q) * BN + ((Z & 7) * 8 + (Y & 7)) * 8 + (X & 7)] += w[0][e] * w[1][j] * w[2][k] * f[C * i + q]; } for (int q = 0; q < C; q++) gross += .01 * f[C * i + q] * f[C * i + q]; } }
  // Supports with prescribed values, linear in space (C x 4: constant, x, y, z), and the force each one passes on to the part. Both use the points of the operator itself.
  template <class F> void eachSpring(int tag, F&& f) { auto& l = fine(); for (size_t b = 0; b < l.B.size(); b++) for (u32 i = l.B[b].s0; i < l.B[b].s1; i++) { const Spring& s = l.springs[i]; if (tag >= 0 && s.tag != tag) continue; const Cell& c = l.cells[l.at[b * BN + s.id]]; const int at[3] = {l.B[b].x * 8 + (s.id & 7), l.B[b].y * 8 + (s.id >> 3 & 7), l.B[b].z * 8 + (s.id >> 6)}; for (int q = 0; q < 8; q++) { SurfPoint a; if (!unpack(s, q, a)) continue; double x[3], w[3][3], d[3][3]; for (int k = 0; k < 3; k++) { x[k] = l.lo[k] + (at[k] + a.p[k]) * l.h[k]; const double t = a.p[k], r = 1 - t; w[k][0] = r * r / 2; w[k][1] = .5 + t * r; w[k][2] = t * t / 2; d[k][0] = -r * l.ih[k]; d[k][1] = (1 - 2 * t) * l.ih[k]; d[k][2] = t * l.ih[k]; } f(s, a, c, at, x, w, d); } } }
  template <class F> void eachNode(const int* at, const double w[3][3], const double d[3][3], F&& f) { auto& l = fine(); for (int k = 0; k < 3; k++) for (int j = 0; j < 3; j++) for (int i = 0; i < 3; i++) { int X = at[0] + i, Y = at[1] + j, Z = at[2] + k, b = l.blockAt(X >> 3, Y >> 3, Z >> 3); if (b < 0) continue; const double g[3] = {d[0][i] * w[1][j] * w[2][k], w[0][i] * d[1][j] * w[2][k], w[0][i] * w[1][j] * d[2][k]}; f((size_t)b * C * BN + ((Z & 7) * 8 + (Y & 7)) * 8 + (X & 7), w[0][i] * w[1][j] * w[2][k], g); } }
  void supportLoad(int tag, const double* G) {
    auto& l = fine(); rhs.resize(l.size(), 0.); eachSpring(tag, [&](const Spring& s, const SurfPoint& a, const Cell& c, const int* at, const double* x, const double (*w)[3], const double (*d)[3]) { double g[C], v[C], q[C][3], e[N], f[N]; for (int k = 0; k < C; k++) g[k] = G[4 * k] + G[4 * k + 1] * x[0] + G[4 * k + 2] * x[1] + G[4 * k + 3] * x[2]; tensor<C, double>(a.a, g, v); for (int k = 0; k < C; k++) for (int j = 0; j < 3; j++) q[k][j] = v[k] * a.n[j]; strain<double, C>(q, e); flux<double, double, C>(mats[c.mat].data(), e, s.plain ? 0. : -(double)c.scale * s.trac, f); spread<double, C>(f, q); const double bt = s.plain ? 1 : l.grip(c);
      eachNode(at, w, d, [&](size_t i, double n, const double* D) { for (int k = 0; k < C; k++) { double z = bt * v[k] * n + q[k][0] * D[0] + q[k][1] * D[1] + q[k][2] * D[2]; rhs[i + k * BN] += z; gross += z * z; } }); });
  }
  // sum of the forces (C) and, for elasticity, of their moments about the origin (3)
  void reaction(const std::vector<double>& u, int tag, const double* G, double* out) {
    auto& l = fine(); for (int i = 0; i < 2 * C; i++) out[i] = 0; eachSpring(tag, [&](const Spring& s, const SurfPoint& a, const Cell& c, const int* at, const double* x, const double (*w)[3], const double (*d)[3]) { double v[C] = {}, q[C][3] = {}, e[N], f[N], t[C], r[C]; eachNode(at, w, d, [&](size_t i, double n, const double* D) { for (int k = 0; k < C; k++) { double z = u[i + k * BN]; v[k] += z * n; for (int j = 0; j < 3; j++) q[k][j] += z * D[j]; } });
      strain<double, C>(q, e); if (still.size() == l.cells.size()) for (int k = 0; k < N; k++) e[k] -= still[&c - l.cells.data()][k]; flux<double, double, C>(mats[c.mat].data(), e, s.plain ? 0. : (double)c.scale * s.trac, f); spread<double, C>(f, q); const double bt = s.plain ? 1 : l.grip(c); for (int k = 0; k < C; k++) { double g = G ? G[4 * k] + G[4 * k + 1] * x[0] + G[4 * k + 2] * x[1] + G[4 * k + 3] * x[2] : 0; t[k] = q[k][0] * a.n[0] + q[k][1] * a.n[1] + q[k][2] * a.n[2] - bt * (v[k] - g); } tensor<C, double>(a.a, t, r); for (int k = 0; k < C; k++) out[k] += r[k]; if constexpr (C == 3) { out[3] += x[1] * r[2] - x[2] * r[1]; out[4] += x[2] * r[0] - x[0] * r[2]; out[5] += x[0] * r[1] - x[1] * r[0]; } });
  }
  // What the solution leaves over of the right side, at every node: position (3) and force (C). Little in energy, but supports are so stiff that their forces notice
  size_t rest(const std::vector<double>& u, double* pos, double* out) {
    auto& l = fine(); if (!out) return l.B.size() * BN; const size_t K = C * BN; l.template apply<double>(u.data(), [&](size_t b, const double* o) { for (int i = 0; i < BN; i++) { const int at[3] = {l.B[b].x * 8 + (i & 7), l.B[b].y * 8 + (i >> 3 & 7), l.B[b].z * 8 + (i >> 6)}; for (int k = 0; k < 3; k++) pos[(b * BN + i) * 3 + k] = l.lo[k] + (at[k] - .5) * l.h[k]; for (int k = 0; k < C; k++) out[(b * BN + i) * C + k] = l.live[b * BN + i] ? rhs[b * K + k * BN + i] - o[k * BN + i] : 0; } }); return l.B.size() * BN;
  }
  // right side from the volume: a force per volume that is linear in space (C x 4: constant, x, y, z), and a stress-free strain e times a value per cell. byMass: per material density
  void volumeLoad(const double* force, const double* eigen, const float* amount, const double* density) {
    auto& l = fine(); rhs.resize(l.size(), 0.); std::vector<double> t(l.B.size() * C * LS, 0.); using V = LV<double>;
    team.each(l.B.size(), [&](size_t b, int) { auto& q = l.B[b]; double* R = &t[b * C * LS]; for (u32 i = q.c0; i < q.c1; i++) { const Cell& c = l.cells[i]; int o = (c.id >> 6) * SZ + (c.id >> 3 & 7) * SY + (c.id & 7); Out<double, C> out; const double org[3] = {l.lo[0] + (q.x * 8 + (c.id & 7)) * l.h[0], l.lo[1] + (q.y * 8 + (c.id >> 3 & 7)) * l.h[1], l.lo[2] + (q.z * 8 + (c.id >> 6)) * l.h[2]};
        eachPoints(c, [&](const float* x, const float* y, const float* z, const float* w) { Basis<double> a(x, y, z, l.ih); V W = ld<double>(w) * l.vol; if (force) { V f[C]; for (int k = 0; k < C; k++) f[k] = W * (density ? density[c.mat] * c.scale : 1.) * (force[4 * k] + force[4 * k + 1] * (org[0] + ld<double>(x) * l.h[0]) + force[4 * k + 2] * (org[1] + ld<double>(y) * l.h[1]) + force[4 * k + 3] * (org[2] + ld<double>(z) * l.h[2])); out.value(a, f); }
          if (eigen) { V e[N], s[N], g[C][3]; for (int k = 0; k < N; k++) e[k] = all<double>(eigen[k] * (amount ? amount[i] : 1.f)); flux<V, double, C>(mats[c.mat].data(), e, W * c.scale, s); spread<V, C>(s, g); out.grad(a, g); } }); out.add(R + o); } });
    if (eigen) { if (still.size() != l.cells.size()) still.assign(l.cells.size(), {}); for (size_t i = 0; i < still.size(); i++) for (int k = 0; k < N; k++) still[i][k] += float(eigen[k] * (amount ? amount[i] : 1.f)); std::array<double, N> e; for (int k = 0; k < N; k++) e[k] = eigen[k];
      eachSpring(-1, [&](const Spring& s, const SurfPoint& a, const Cell& c, const int* at, const double*, const double (*w)[3], const double (*d)[3]) { if (s.plain || s.trac == 0) return; double x[N], f[N], q[C][3], t[C], v[C]; const double m = (amount ? amount[&c - l.cells.data()] : 1.f) * (double)c.scale; for (int k = 0; k < N; k++) x[k] = e[k]; flux<double, double, C>(mats[c.mat].data(), x, m, f); spread<double, C>(f, q); for (int k = 0; k < C; k++) t[k] = q[k][0] * a.n[0] + q[k][1] * a.n[1] + q[k][2] * a.n[2]; tensor<C, double>(a.a, t, v); eachNode(at, w, d, [&](size_t i, double n, const double*) { for (int k = 0; k < C; k++) rhs[i + k * BN] -= v[k] * n; }); }); }
    std::vector<double> o(l.size()); l.template pull<C>(t, o.data()); for (size_t i = 0; i < o.size(); i++) rhs[i] += o[i]; for (double v : t) gross += v * v;
  }
  // values, and gradients [component][axis], at points; NaN where there is no material near
  void eval(const std::vector<double>& u, size_t n, const double* p, double* v, double* g) {
    auto& l = fine(); team.each((n + 255) / 256, [&](size_t s, int) { for (size_t i = s * 256; i < std::min(n, (s + 1) * 256); i++) { double t[3]; int c[3]; if (locate(p + 3 * i, t, c) < 0) { for (int q = 0; q < C; q++) { v[C * i + q] = NAN; if (g) for (int a = 0; a < 3; a++) g[(C * i + q) * 3 + a] = NAN; } continue; } double w[3][3], d[3][3]; for (int a = 0; a < 3; a++) { double r = 1 - t[a]; w[a][0] = r * r / 2; w[a][1] = .5 + t[a] * r; w[a][2] = t[a] * t[a] / 2; d[a][0] = -r * l.ih[a]; d[a][1] = (1 - 2 * t[a]) * l.ih[a]; d[a][2] = t[a] * l.ih[a]; }
        for (int q = 0; q < C; q++) { double S = 0, X = 0, Y = 0, Z = 0; for (int k = 0; k < 3; k++) for (int j = 0; j < 3; j++) for (int e = 0; e < 3; e++) { int x = c[0] + e, y = c[1] + j, z = c[2] + k, b = l.blockAt(x >> 3, y >> 3, z >> 3); if (b < 0) continue; double a = u[((size_t)b * C + q) * BN + ((z & 7) * 8 + (y & 7)) * 8 + (x & 7)]; S += a * w[0][e] * w[1][j] * w[2][k]; X += a * d[0][e] * w[1][j] * w[2][k]; Y += a * w[0][e] * d[1][j] * w[2][k]; Z += a * w[0][e] * w[1][j] * d[2][k]; } v[C * i + q] = S; if (g) { g[(C * i + q) * 3] = X; g[(C * i + q) * 3 + 1] = Y; g[(C * i + q) * 3 + 2] = Z; } } } });
  }
  // Strains (or temperature gradients) for output. A cell with little material determines its own strain badly, so every node fits a linear field to all material within its reach,
  // and a point blends the fits of its 27 nodes, weighted by how much material stands behind each. A linear strain is reproduced exactly. What the first fit misses is fitted once more
  // and added, which gives peaks back that a single fit would flatten.
  std::vector<float> fit; const void* fitOf = nullptr;   // per node: N values at its centre, 3 N slopes, material
  void blend(const int* c, const double* t, double* o) const {
    auto& l = *L[0]; constexpr int K = 4 * N + 1; double w[3][3], all = 0; for (int v = 0; v < N; v++) o[v] = 0; for (int a = 0; a < 3; a++) { double q = std::clamp(t[a], 0., 1.), r1 = 1 - q; w[a][0] = r1 * r1 / 2; w[a][1] = .5 + q * r1; w[a][2] = q * q / 2; }
    for (int k = 0; k < 3; k++) for (int j = 0; j < 3; j++) for (int e = 0; e < 3; e++) { int x = c[0] + e, y = c[1] + j, z = c[2] + k, b = l.blockAt(x >> 3, y >> 3, z >> 3); if (b < 0) continue; const float* f = &fit[((size_t)b * BN + ((z & 7) * 8 + (y & 7)) * 8 + (x & 7)) * K]; const double m = w[0][e] * w[1][j] * w[2][k] * f[4 * N]; if (!(m > 0)) continue; all += m; const double q[3] = {t[0] - e + .5, t[1] - j + .5, t[2] - k + .5}; for (int v = 0; v < N; v++) o[v] += m * (f[v] + f[N + 3 * v] * q[0] + f[N + 3 * v + 1] * q[1] + f[N + 3 * v + 2] * q[2]); } for (int v = 0; v < N; v++) o[v] /= all;
  }
  void recover(const std::vector<double>& u) {
    auto& l = fine(); constexpr int K = 4 * N + 1; std::vector<std::array<float, 16 * N>> E(l.cells.size()); using V = LV<double>;
    team.each(l.B.size(), [&](size_t n, int) { auto& q = l.B[n]; if (q.c0 == q.c1) return; std::vector<double> U(C * LS); l.template local<C>(u.data(), n, U.data()); for (u32 i = q.c0; i < q.c1; i++) { const Cell& c = l.cells[i]; int o = (c.id >> 6) * SZ + (c.id >> 3 & 7) * SY + (c.id & 7), at = 0; E[i].fill(0); eachPoints(c, [&](const float* x, const float* y, const float* z, const float*) { Basis<double> k(x, y, z, l.ih); V g[C][3], e[N]; grad<double, C>(U.data() + o, k, g); strain<V, C>(g, e); for (int j = 0; j < N; j++) for (int p = 0; p < 8; p++) E[i][(at + p) * N + j] = (float)e[j][p]; at += 8; }); } });
    fit.assign(l.B.size() * BN * K, 0.f); std::vector<float> sum; for (int pass = 0; pass < 2; pass++) {
    if (pass) { team.each(l.B.size(), [&](size_t n, int) { auto& q = l.B[n]; for (u32 i = q.c0; i < q.c1; i++) { const Cell& c = l.cells[i]; const int at[3] = {q.x * 8 + (c.id & 7), q.y * 8 + (c.id >> 3 & 7), q.z * 8 + (c.id >> 6)}; int o = 0; eachPoints(c, [&](const float* x, const float* y, const float* z, const float* w) { for (int p = 0; p < 8; p++) if (w[p] > 0) { const double t[3] = {x[p], y[p], z[p]}; double e[N]; blend(at, t, e); for (int v = 0; v < N; v++) E[i][(o + p) * N + v] -= (float)e[v]; } o += 8; }); } }); sum = fit; std::fill(fit.begin(), fit.end(), 0.f); }
    team.each(l.B.size(), [&](size_t n, int) { auto& B = l.B[n]; std::vector<double> A(BN * (10 + 4 * N), 0.); constexpr int KA = 10 + 4 * N;
      for (int k = -2; k < 8; k++) for (int j = -2; j < 8; j++) for (int i = -2; i < 8; i++) { int ci = l.cellAt(B.x * 8 + i, B.y * 8 + j, B.z * 8 + k); if (ci < 0) continue; const Cell& c = l.cells[ci]; int at = 0; eachPoints(c, [&](const float* x, const float* y, const float* z, const float* w) { for (int p = 0; p < 8; p++) { if (!(w[p] > 0)) continue; const float* e = &E[ci][(at + p) * N]; const double t[3] = {x[p], y[p], z[p]}; double f[3][3]; for (int a = 0; a < 3; a++) { double r1 = 1 - t[a]; f[a][0] = r1 * r1 / 2; f[a][1] = .5 + t[a] * r1; f[a][2] = t[a] * t[a] / 2; }
            for (int kk = std::max(0, -k); kk < 3 && k + kk < 8; kk++) for (int jj = std::max(0, -j); jj < 3 && j + jj < 8; jj++) for (int ii = std::max(0, -i); ii < 3 && i + ii < 8; ii++) { double* a = &A[(((k + kk) * 8 + j + jj) * 8 + i + ii) * KA]; const double m = w[p] * f[0][ii] * f[1][jj] * f[2][kk], q[3] = {t[0] - ii + .5, t[1] - jj + .5, t[2] - kk + .5}; a[0] += m; for (int v = 0; v < 3; v++) a[1 + v] += m * q[v]; a[4] += m * q[0] * q[0]; a[5] += m * q[1] * q[1]; a[6] += m * q[2] * q[2]; a[7] += m * q[1] * q[2]; a[8] += m * q[0] * q[2]; a[9] += m * q[0] * q[1]; for (int v = 0; v < N; v++) { const double z1 = m * e[v]; a[10 + v] += z1; for (int d = 0; d < 3; d++) a[10 + N + 3 * v + d] += z1 * q[d]; } } } at += 8; }); }
      for (int i = 0; i < BN; i++) { double* a = &A[i * KA]; if (!(a[0] > 0)) continue; float* o = &fit[(n * BN + i) * K]; const double m = a[0], x = a[1] / m, y = a[2] / m, z = a[3] / m, R = 2e-3; double p = a[4] / m - x * x + R, q = a[5] / m - y * y + R, r2 = a[6] / m - z * z + R, e = a[7] / m - y * z, f = a[8] / m - x * z, g = a[9] / m - x * y; double X = q * r2 - e * e, Y = f * e - g * r2, Z = g * e - f * q, D = 1 / (p * X + g * Y + f * Z), YY = p * r2 - f * f, YZ = g * f - p * e, ZZ = p * q - g * g; o[4 * N] = (float)m;
        for (int v = 0; v < N; v++) { const double s = a[10 + v] / m, bx = a[10 + N + 3 * v] / m - s * x, by = a[11 + N + 3 * v] / m - s * y, bz = a[12 + N + 3 * v] / m - s * z, cx = (X * bx + Y * by + Z * bz) * D, cy = (Y * bx + YY * by + YZ * bz) * D, cz = (Z * bx + YZ * by + ZZ * bz) * D; o[v] = float(s - cx * x - cy * y - cz * z); o[N + 3 * v] = (float)cx; o[N + 3 * v + 1] = (float)cy; o[N + 3 * v + 2] = (float)cz; } } }); }
    for (size_t i = 0; i < fit.size(); i++) if (i % K != 4 * N) fit[i] += sum[i];
    fitOf = &u;
  }
  void strains(const std::vector<double>& u, size_t n, const double* p, double* out) {
    if (fitOf != &u) recover(u); team.each((n + 255) / 256, [&](size_t s, int) { for (size_t i = s * 256; i < std::min(n, (s + 1) * 256); i++) { double t[3]; int c[3]; if (locate(p + 3 * i, t, c) < 0) for (int v = 0; v < N; v++) out[N * i + v] = NAN; else blend(c, t, out + N * i); } });
  }
  // twice the energy between two solutions, cell by cell, each with an added uniform strain
  void energy(const std::vector<double>& a, const double* ea, const std::vector<double>& b, const double* eb, double* out) {
    auto& l = fine(); using V = LV<double>; team.each(l.B.size(), [&](size_t n, int) { auto& q = l.B[n]; if (q.c0 == q.c1) return; std::vector<double> U(C * LS), W(C * LS); l.template local<C>(a.data(), n, U.data()); l.template local<C>(b.data(), n, W.data()); for (u32 i = q.c0; i < q.c1; i++) { const Cell& c = l.cells[i]; int o = (c.id >> 6) * SZ + (c.id >> 3 & 7) * SY + (c.id & 7); double s = 0; eachPoints(c, [&](const float* x, const float* y, const float* z, const float* w) { Basis<double> k(x, y, z, l.ih); V g[C][3], e[N], f[N], t[N]; grad<double, C>(U.data() + o, k, g); strain<V, C>(g, e); if (ea) for (int j = 0; j < N; j++) e[j] += ea[j]; grad<double, C>(W.data() + o, k, g); strain<V, C>(g, f); if (eb) for (int j = 0; j < N; j++) f[j] += eb[j]; flux<V, double, C>(mats[c.mat].data(), e, ld<double>(w) * l.vol * (double)c.scale, t); V r{}; for (int j = 0; j < N; j++) r += t[j] * f[j]; s += sum<double>(r); }); out[i] = s; } });
  }
};
}  // namespace fk
