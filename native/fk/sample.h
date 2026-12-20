// Fields sampled on a box of voxels, to be stored as image stacks: coordinates that follow a CAD face, and values given at scattered points.
#pragma once
#include "util.h"
namespace fk {
// Inverse of P(s, t, w) = A(s, t) + w D(s, t), with A and D given on n x m nodes (3 doubles each, s runs fastest) and bicubic in between. s and t count nodes.
// For the centre of each voxel, 9 floats: s, t, w, the lengths of their gradients, and the cosines between the gradients of s t, s w and t w. known: 1 where an
// inverse exists with w in [w0, w1]. Where there are several, the one nearest to the cells in [in0, in1] (s, t) and 0 <= w <= 1 is taken.
struct Conform {
  int n, m; bool cs, ct; const double *A, *D;
  void node(int i, int j, double* o) const {   // beyond an open end the surface goes on straight
    if (cs) i = (i % n + n) % n; if (ct) j = (j % m + m) % m;
    if (i < 0 || i >= n) { double a[6], b[6]; int e = i < 0 ? 0 : n - 1, q = i < 0 ? 1 : n - 2; node(e, j, a); node(q, j, b); for (int k = 0; k < 6; k++) o[k] = 2 * a[k] - b[k]; return; }
    if (j < 0 || j >= m) { double a[6], b[6]; int e = j < 0 ? 0 : m - 1, q = j < 0 ? 1 : m - 2; node(i, e, a); node(i, q, b); for (int k = 0; k < 6; k++) o[k] = 2 * a[k] - b[k]; return; }
    size_t p = 3 * ((size_t)j * n + i); for (int k = 0; k < 3; k++) { o[k] = A[p + k]; o[3 + k] = D[p + k]; }
  }
  struct Cell { double c[16][6], lo[3], hi[3], mid[6]; };
  static void basis(double x, double* b, double* d) { double y = x * x, z = y * x; b[0] = .5 * (-z + 2 * y - x); b[1] = .5 * (3 * z - 5 * y + 2); b[2] = .5 * (-3 * z + 4 * y + x); b[3] = .5 * (z - y); d[0] = .5 * (-3 * y + 4 * x - 1); d[1] = .5 * (9 * y - 10 * x); d[2] = .5 * (-9 * y + 8 * x + 1); d[3] = .5 * (3 * y - 2 * x); }
  static void eval(const Cell& C, double x, double y, double* v, double* vx, double* vy) {
    double bx[4], dx[4], by[4], dy[4]; basis(x, bx, dx); basis(y, by, dy); for (int k = 0; k < 6; k++) v[k] = vx[k] = vy[k] = 0;
    for (int j = 0; j < 4; j++) for (int i = 0; i < 4; i++) { double a = bx[i] * by[j], b = dx[i] * by[j], c = bx[i] * dy[j]; const double* q = C.c[4 * j + i]; for (int k = 0; k < 6; k++) { v[k] += a * q[k]; vx[k] += b * q[k]; vy[k] += c * q[k]; } }
  }
  u64 run(const double* box, const int* dims, double w0, double w1, const double* in, float* out, u8* known) const {
    int nc = cs ? n : n - 1, mc = ct ? m : m - 1; std::vector<Cell> cells((size_t)nc * mc);
    parallel(mc, [&](size_t j, int) { for (int i = 0; i < nc; i++) { Cell& C = cells[j * nc + i]; for (int b = 0; b < 4; b++) for (int a = 0; a < 4; a++) node(i + a - 1, (int)j + b - 1, C.c[4 * b + a]); for (int k = 0; k < 3; k++) { C.lo[k] = INFINITY; C.hi[k] = -INFINITY; }
      for (int b = 0; b < 3; b++) for (int a = 0; a < 3; a++) { double v[6], x[6], y[6]; eval(C, a * .5, b * .5, v, x, y); if (a == 1 && b == 1) memcpy(C.mid, v, sizeof v); for (double w : {w0, w1}) for (int k = 0; k < 3; k++) { double q = v[k] + w * v[3 + k]; C.lo[k] = std::min(C.lo[k], q); C.hi[k] = std::max(C.hi[k], q); } }
      for (int k = 0; k < 3; k++) { double e = .1 * (C.hi[k] - C.lo[k]); C.lo[k] -= e; C.hi[k] += e; } } });
    double h[3]; for (int k = 0; k < 3; k++) h[k] = (box[3 + k] - box[k]) / dims[k]; std::atomic<u64> total{0}; size_t W = dims[0], H = dims[1]; memset(known, 0, W * H * dims[2]);
    parallel(dims[2], [&](size_t z, int) {
      std::vector<float> best(W * H, INFINITY); double p[3]; p[2] = box[2] + (z + .5) * h[2]; float* O = out + 9 * W * H * z; u8* K = known + W * H * z;
      for (size_t c = 0; c < cells.size(); c++) {
        const Cell& C = cells[c]; if (!(p[2] >= C.lo[2] && p[2] <= C.hi[2])) continue; int a[2], b[2]; for (int k = 0; k < 2; k++) { a[k] = std::max(0, (int)std::ceil((C.lo[k] - box[k]) / h[k] - .5)); b[k] = std::min(dims[k] - 1, (int)std::floor((C.hi[k] - box[k]) / h[k] - .5)); }
        double dd = C.mid[3] * C.mid[3] + C.mid[4] * C.mid[4] + C.mid[5] * C.mid[5]; int ci = (int)(c % nc), cj = (int)(c / nc);
        for (int y = a[1]; y <= b[1]; y++) for (int x = a[0]; x <= b[0]; x++) {
          p[0] = box[0] + (x + .5) * h[0]; p[1] = box[1] + (y + .5) * h[1]; double s = .5, t = .5, w = 0; for (int k = 0; k < 3; k++) w += (p[k] - C.mid[k]) * C.mid[3 + k]; w = dd > 0 ? w / dd : 0; w = std::min(w1, std::max(w0, w)); double I[3][3]; bool ok = false;
          for (int it = 0; it < 12; it++) {
            double v[6], vs[6], vt[6], J[3][3], r[3]; eval(C, s, t, v, vs, vt); for (int k = 0; k < 3; k++) { J[k][0] = vs[k] + w * vs[3 + k]; J[k][1] = vt[k] + w * vt[3 + k]; J[k][2] = v[3 + k]; r[k] = p[k] - v[k] - w * v[3 + k]; }
            double q[3]; for (int k = 0; k < 3; k++) { int e = (k + 1) % 3, f = (k + 2) % 3; for (int l = 0; l < 3; l++) { int g = (l + 1) % 3, o = (l + 2) % 3; I[k][l] = J[g][e] * J[o][f] - J[o][e] * J[g][f]; } } double det = J[0][0] * I[0][0] + J[1][0] * I[0][1] + J[2][0] * I[0][2]; if (!(std::fabs(det) > 1e-30)) break;
            for (int k = 0; k < 3; k++) { q[k] = 0; for (int l = 0; l < 3; l++) { I[k][l] /= det; q[k] += I[k][l] * r[l]; } } if (it && std::fabs(q[0]) + std::fabs(q[1]) + std::fabs(q[2]) < 1e-9) { ok = true; break; }
            s += std::min(1.5, std::max(-1.5, q[0])); t += std::min(1.5, std::max(-1.5, q[1])); w += q[2]; if (!(std::fabs(s - .5) < 2.5 && std::fabs(t - .5) < 2.5 && w > w0 - 1 - (w1 - w0) && w < w1 + 1 + (w1 - w0))) break;
          }
          const double e = 1e-5; if (!ok || s < -e || s > 1 + e || t < -e || t > 1 + e || w < w0 || w > w1) continue; double S = ci + s, T = cj + t; auto far = [](double v, double a, double b) { return std::max(0., std::max(a - v, v - b)); };
          float cost = (float)(far(S, in[0], in[1]) / std::max(1., in[1] - in[0]) + far(T, in[2], in[3]) / std::max(1., in[3] - in[2]) + far(w, 0, 1) + 1e-3 * std::fabs(w)); size_t i = (size_t)y * W + x; if (cost >= best[i]) continue; best[i] = cost; K[i] = 1;
          float* o = O + 9 * i; double g[3]; for (int k = 0; k < 3; k++) g[k] = std::sqrt(I[k][0] * I[k][0] + I[k][1] * I[k][1] + I[k][2] * I[k][2]); auto cs = [&](int a, int b) { return (float)((I[a][0] * I[b][0] + I[a][1] * I[b][1] + I[a][2] * I[b][2]) / (g[a] * g[b])); };
          o[0] = (float)S; o[1] = (float)T; o[2] = (float)w; for (int k = 0; k < 3; k++) o[3 + k] = (float)g[k]; o[6] = cs(0, 1); o[7] = cs(0, 2); o[8] = cs(1, 2);
        }
      }
      u64 k = 0; for (size_t i = 0; i < W * H; i++) k += K[i]; total += k;
    });
    return total;
  }
};
// Spreads known voxels into the others, layer by layer, so that nothing jumps at the border of what is known.
inline void fill(const int* dims, int ch, float* v, u8* known) {
  size_t W = dims[0], H = dims[1], D = dims[2], N = W * H * D; std::vector<u32> front, next; const long st[6] = {1, -1, (long)W, -(long)W, (long)(W * H), -(long)(W * H)};
  auto side = [&](size_t i, int k) { size_t x = i % W, y = i / W % H, z = i / (W * H); return k == 0 ? x + 1 < W : k == 1 ? x > 0 : k == 2 ? y + 1 < H : k == 3 ? y > 0 : k == 4 ? z + 1 < D : z > 0; };
  for (size_t i = 0; i < N; i++) if (known[i] == 1) for (int k = 0; k < 6; k++) if (side(i, k) && !known[i + st[k]]) { known[i + st[k]] = 2; front.push_back((u32)(i + st[k])); }
  while (!front.empty()) {   // 0 unknown, 1 known, 2 in the current layer
    for (u32 i : front) { int c = 0; float* o = v + (size_t)i * ch; for (int q = 0; q < ch; q++) o[q] = 0; for (int k = 0; k < 6; k++) if (side(i, k) && known[i + st[k]] == 1) { const float* a = v + (i + st[k]) * ch; for (int q = 0; q < ch; q++) o[q] += a[q]; c++; } for (int q = 0; q < ch; q++) o[q] /= (float)c; }
    for (u32 i : front) known[i] = 1; next.clear(); for (u32 i : front) for (int k = 0; k < 6; k++) if (side(i, k) && !known[i + st[k]]) { known[i + st[k]] = 2; next.push_back((u32)(i + st[k])); } front.swap(next);
  }
}
// Values at scattered points, resampled at the centres of voxels.
struct Scatter {
  struct Node { double split; int axis; u32 lo, hi; }; const double* P; const double* F; int ch; u32 n; std::vector<u32> id; std::vector<Node> t;   // a balanced tree; node k has the children 2k+1 and 2k+2
  static constexpr u32 LEAF_ = 8;
  Scatter(const double* p, const double* f, int c, u64 count) : P(p), F(f), ch(c), n((u32)count), id(count) { for (u32 i = 0; i < n; i++) id[i] = i; build(0, 0, n); }
  void build(size_t k, u32 a, u32 b) {
    if (t.size() <= k) t.resize(k + 1); double lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY}; for (u32 i = a; i < b; i++) for (int q = 0; q < 3; q++) { double x = P[3 * (size_t)id[i] + q]; lo[q] = std::min(lo[q], x); hi[q] = std::max(hi[q], x); }
    int x = 0; for (int q = 1; q < 3; q++) if (hi[q] - lo[q] > hi[x] - lo[x]) x = q; if (b - a <= LEAF_) { t[k] = {0, -1, a, b}; return; }
    u32 m = (a + b) / 2; std::nth_element(id.begin() + a, id.begin() + m, id.begin() + b, [&](u32 i, u32 j) { return P[3 * (size_t)i + x] < P[3 * (size_t)j + x]; }); t[k] = {P[3 * (size_t)id[m] + x], x, a, b}; build(2 * k + 1, a, m); build(2 * k + 2, m, b);
  }
  using Hit = std::pair<double, u32>;
  void search(size_t k, const double* q, size_t want, std::vector<Hit>& h) const {
    const Node& N = t[k]; if (N.axis < 0) { for (u32 i = N.lo; i < N.hi; i++) { const double* p = P + 3 * (size_t)id[i]; double d = 0; for (int a = 0; a < 3; a++) d += (p[a] - q[a]) * (p[a] - q[a]); if (h.size() < want) { h.push_back({d, id[i]}); std::push_heap(h.begin(), h.end()); } else if (d < h[0].first) { std::pop_heap(h.begin(), h.end()); h.back() = {d, id[i]}; std::push_heap(h.begin(), h.end()); } } return; }
    double d = q[N.axis] - N.split; search(2 * k + (d < 0 ? 1 : 2), q, want, h); if (h.size() < want || d * d < h[0].first) search(2 * k + (d < 0 ? 2 : 1), q, want, h);
  }
  // method 0: value of the nearest point; 1: average of the `near` nearest, weighted by distance; 2: plane fitted to them. smooth: distance below which points are treated alike (0: pass through every value)
  void at(const double* q, int method, int near, double smooth, std::vector<Hit>& h, float* o) const {
    h.clear(); size_t want = method == 0 ? 1 : std::min<size_t>(n, near + 1); search(0, q, want, h); if (method == 0) { for (int c = 0; c < ch; c++) o[c] = (float)F[(size_t)h[0].second * ch + c]; return; }
    double R = std::sqrt(h[0].first); if (n < (u32)near + 1) R *= 1.5; double e = smooth * smooth + 1e-12 * R * R + 1e-300, M[4][4] = {}, b[4][4] = {}, lo[4], hi[4]; for (int c = 0; c < ch; c++) { lo[c] = INFINITY; hi[c] = -INFINITY; }
    if (R <= 0) R = 1; double sum = 0;
    for (auto& [d2, i] : h) {   // the weight falls to zero at the farthest point, so the result does not jump when the neighbours change
      double d = std::sqrt(d2), g = std::max(0., 1 - d / R), w = g * g / (d2 + e); if (w <= 0) continue; sum += w; double x[4] = {1, 0, 0, 0}; for (int a = 0; a < 3; a++) x[a + 1] = (P[3 * (size_t)i + a] - q[a]) / R;
      for (int a = 0; a < 4; a++) { for (int c = 0; c <= a; c++) M[a][c] += w * x[a] * x[c]; for (int c = 0; c < ch; c++) b[a][c] += w * x[a] * F[(size_t)i * ch + c]; } for (int c = 0; c < ch; c++) { double f = F[(size_t)i * ch + c]; lo[c] = std::min(lo[c], f); hi[c] = std::max(hi[c], f); }
    }
    if (!(sum > 0)) { for (int c = 0; c < ch; c++) { double s = 0; for (auto& x : h) s += F[(size_t)x.second * ch + c]; o[c] = (float)(s / (double)h.size()); } return; }
    if (method == 1) { for (int c = 0; c < ch; c++) o[c] = (float)(b[0][c] / sum); return; }
    // slopes are fitted around the mean; a small penalty keeps them finite when the points lie in one plane or line
    double m[3], C[3][3], g[3]; for (int a = 0; a < 3; a++) m[a] = M[a + 1][0] / sum; double tr = 0; for (int a = 0; a < 3; a++) { for (int c = 0; c <= a; c++) C[a][c] = M[a + 1][c + 1] / sum - m[a] * m[c]; tr += C[a][a]; } for (int a = 0; a < 3; a++) C[a][a] += 1e-6 * tr + 1e-300;
    double L[3][3] = {}; for (int a = 0; a < 3; a++) for (int c = 0; c <= a; c++) { double s = C[a][c]; for (int k = 0; k < c; k++) s -= L[a][k] * L[c][k]; L[a][c] = a == c ? std::sqrt(std::max(s, 1e-300)) : s / L[c][c]; }
    for (int c = 0; c < ch; c++) { double f = b[0][c] / sum; for (int a = 0; a < 3; a++) { g[a] = b[a + 1][c] / sum - m[a] * f; for (int k = 0; k < a; k++) g[a] -= L[a][k] * g[k]; g[a] /= L[a][a]; } for (int a = 2; a >= 0; a--) { for (int k = a + 1; k < 3; k++) g[a] -= L[k][a] * g[k]; g[a] /= L[a][a]; } double r = f - (g[0] * m[0] + g[1] * m[1] + g[2] * m[2]); double e2 = .5 * (hi[c] - lo[c]); o[c] = (float)std::min(hi[c] + e2, std::max(lo[c] - e2, r)); }   // never far beyond the values around
  }
  void run(const double* box, const int* dims, int method, int near, double smooth, float* out) const {
    size_t W = dims[0], H = dims[1]; parallel((size_t)H * dims[2], [&](size_t r, int) { std::vector<Hit> h; double q[3]; q[1] = box[1] + ((double)(r % H) + .5) * (box[4] - box[1]) / dims[1]; q[2] = box[2] + ((double)(r / H) + .5) * (box[5] - box[2]) / dims[2]; for (size_t x = 0; x < W; x++) { q[0] = box[0] + (x + .5) * (box[3] - box[0]) / dims[0]; at(q, method, near, smooth, h, out + (r * W + x) * ch); } });
  }
};
}  // namespace fk
