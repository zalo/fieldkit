// Relaxes a surface, given as samples u = tanh(distance / width), towards a minimal surface by descending the integral of the squared mean curvature. That is zero for every minimal
// surface, stable or not. Plain curvature flow would close most of the necks instead.
// Samples outside the mask take no part, so the surface meets the border of the mask at right angles. Axes can wrap around.
#pragma once
#include "solve.h"
namespace fk {
struct Relax {
  mutable Team team{std::max(1, threads() / 2)};
  int n[3]; bool wrap[3]; const float* m; size_t N; std::vector<float> one; std::vector<std::array<int, 2>> span; std::vector<u32> first;   // stretches of the rows that hold samples in the mask, and where those of a row start
  Relax(const int* dims, const int* w, const float* mask) : m(mask) { for (int i = 0; i < 3; i++) { n[i] = dims[i]; wrap[i] = w[i] != 0; } N = (size_t)n[0] * n[1] * n[2]; if (!m) { one.assign(N, 1.f); m = one.data(); }
    first.push_back(0); for (size_t r = 0; r < (size_t)n[1] * n[2]; r++) { const float* M = m + r * n[0]; for (int x = 0, end = -99; x < n[0]; x++) if (M[x] > 0) { if (x - end > 16) span.push_back({x, x + 1}); else span.back()[1] = x + 1; end = x; } first.push_back((u32)span.size()); } }
  template <class F> void each(size_t r, F&& f) const { for (u32 i = first[r]; i < first[r + 1]; i++) f(span[i][0], span[i][1]); }
  template <class F> void rows(F&& f) const { team.each((size_t)n[2] * n[1] / 16 + 1, [&](size_t t, int) { for (size_t r = t * 16; r < std::min((t + 1) * 16, (size_t)n[1] * n[2]); r++) f(int(r % n[1]), int(r / n[1])); }); }
  int next(int i, int a, int d) const { i += d; if (i < 0) return wrap[a] ? n[a] - 1 : 0; if (i >= n[a]) return wrap[a] ? 0 : n[a] - 1; return i; }
  // r = g(i, u, laplacian of u) within the mask
  template <class G> void step(const float* u, float* r, G&& g) const {
    const int X = n[0]; rows([&](int y, int z) {
      const size_t o = ((size_t)z * n[1] + y) * X; const size_t q[4] = {((size_t)z * n[1] + next(y, 1, -1)) * X, ((size_t)z * n[1] + next(y, 1, 1)) * X, ((size_t)next(z, 2, -1) * n[1] + y) * X, ((size_t)next(z, 2, 1) * n[1] + y) * X};
      const float *c = u + o, *M = m + o, *a = u + q[0], *b = u + q[1], *d = u + q[2], *e = u + q[3], *A = m + q[0], *B = m + q[1], *D = m + q[2], *E = m + q[3]; float* w = r + o;
      auto at = [&](int x, int l, int h) { const float v = c[x], L = M[l] * (c[l] - v) + M[h] * (c[h] - v) + A[x] * (a[x] - v) + B[x] * (b[x] - v) + D[x] * (d[x] - v) + E[x] * (e[x] - v); w[x] = M[x] > 0 ? g(o + x, v, L) : v; };
      each((size_t)z * n[1] + y, [&](int l, int h) { if (l == 0) at(0, next(0, 0, -1), next(0, 0, 1)); for (int x = std::max(l, 1); x < std::min(h, X - 1); x++) at(x, x - 1, x + 1); if (h == X && X > 1) at(X - 1, next(X - 1, 0, -1), next(X - 1, 0, 1)); }); });
  }
  void run(float* u, double width, int steps) const {
    std::vector<float> t(N), q(N); const float a = float(2 / (width * width));
    // Descent with momentum, which speeds up the long waves; it starts anew whenever the momentum points uphill.
    const float kk = 12 + 2 * a, ds = 1.9f / (kk * kk); float keep = 0; std::vector<float> v(N, 0.f); std::vector<double> part(n[2]);
    for (int i = 0; i < steps; i++) {
      step(u, q.data(), [&](size_t, float x, float L) { return a * (x * x * x - x) - L; }); step(q.data(), t.data(), [&](size_t j, float p, float L) { return L - a * (3 * u[j] * u[j] - 1) * p; });
      team.each(n[2], [&](size_t z, int) { double d = 0; for (size_t r = z * n[1]; r < (z + 1) * n[1]; r++) each(r, [&](int l, int h) { for (size_t j = r * n[0] + l; j < r * n[0] + h; j++) d += m[j] > 0 ? (double)v[j] * t[j] : 0.; }); part[z] = d; }); double up = 0; for (double x : part) up += x; keep = up < 0 ? 0.f : std::min(.98f, keep + .02f);
      team.each(n[2], [&](size_t z, int) { for (size_t r = z * n[1]; r < (z + 1) * n[1]; r++) each(r, [&](int l, int h) { for (size_t j = r * n[0] + l; j < r * n[0] + h; j++) { const float g = m[j] > 0 ? t[j] : 0.f; v[j] = keep * v[j] + ds * g; u[j] += v[j]; } }); });
    }
  }
};
// Evens out ripples of a mesh a few edges long, without shrinking it (Taubin 1995)
inline void fair(float* v, size_t nv, const u32* t, size_t nt, int rounds) {
  std::vector<u32> at(nv + 1, 0); for (size_t i = 0; i < nt * 3; i++) at[t[i] + 1]++; for (size_t i = 0; i < nv; i++) at[i + 1] += at[i]; std::vector<u32> to(nt * 3), k(at.begin(), at.end() - 1); for (size_t i = 0; i < nt; i++) for (int c = 0; c < 3; c++) to[k[t[3 * i + c]]++] = t[3 * i + (c + 1) % 3];   // on a closed mesh every neighbour is the next corner of one triangle
  std::vector<float> w(3 * nv); float *a = v, *b = w.data(); const size_t G = 4096;
  for (int r = 0; r < 2 * rounds; r++) { const float f = r & 1 ? -.52f : .5f; parallel((nv + G - 1) / G, [&](size_t g, int) { for (size_t i = g * G; i < std::min(nv, (g + 1) * G); i++) { float x = 0, y = 0, z = 0; const float* q = a + 3 * i; for (u32 j = at[i]; j < at[i + 1]; j++) { const float* o = a + 3 * (size_t)to[j]; x += o[0] - q[0]; y += o[1] - q[1]; z += o[2] - q[2]; } const float m = at[i + 1] > at[i] ? f / (at[i + 1] - at[i]) : 0.f; b[3 * i] = q[0] + m * x; b[3 * i + 1] = q[1] + m * y; b[3 * i + 2] = q[2] + m * z; } }); std::swap(a, b); }
}
}  // namespace fk
