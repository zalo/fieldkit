// Finds places for the corners of even cells on a surface, along given directions (after Jakob et al. 2015, "Instant field-aligned meshes"). Every point p, with normal n, direction q and cell size h,
// holds one corner o of a square grid through its tangent plane; points are visited in turn, and each moves its grid to agree with those of its neighbours.
#pragma once
#include <cmath>
#include <cstdint>
#include <vector>
namespace fk {
struct Cells {
  struct V { double x, y, z; V operator+(V b) const { return {x + b.x, y + b.y, z + b.z}; } V operator-(V b) const { return {x - b.x, y - b.y, z - b.z}; } V operator*(double s) const { return {x * s, y * s, z * s}; } double dot(V b) const { return x * b.x + y * b.y + z * b.z; } V cross(V b) const { return {y * b.z - z * b.y, z * b.x - x * b.z, x * b.y - y * b.x}; } };
  size_t n; const V *p, *m, *q; const double* h; const V *across, *stay; const uint32_t *at, *to, *order;   // across: held on a line with this direction across it; stay: held in this place; both NaN where free
  V middle(size_t i, size_t j) const { V a = p[i], b = p[j]; double c = m[i].dot(m[j]), d = 1 / (1 - c * c + 1e-4), x = m[i].dot(b - a), y = m[j].dot(a - b); return (a + b) * .5 - (m[i] * (x - c * y) + m[j] * (y - c * x)) * (d / 2); }
  void corners(size_t i, V o, V c, V* r) const { V t = m[i].cross(q[i]), d = c - o; double a = std::floor(d.dot(q[i]) / h[i]), b = std::floor(d.dot(t) / h[i]); for (int k = 0; k < 4; k++) r[k] = o + (q[i] * (a + (k >> 1)) + t * (b + (k & 1))) * h[i]; }
  void run(V* o, int rounds) const {
    for (int r = 0; r < rounds; r++) for (size_t k = 0; k < n; k++) {
      const size_t i = order[r & 1 ? n - 1 - k : k]; if (!std::isnan(stay[i].x)) { o[i] = stay[i]; continue; }
      V s = o[i]; double w = 0;
      for (uint32_t e = at[i]; e < at[i + 1]; e++) {
        const size_t j = to[e]; V A[4], B[4], c = middle(i, j); corners(i, s, c, A); corners(j, o[j], c, B); double best = 1e300; int u = 0, v = 0;
        for (int x = 0; x < 4; x++) for (int y = 0; y < 4; y++) { V d = A[x] - B[y]; double l = d.dot(d); if (l < best) { best = l; u = x; v = y; } }
        s = (A[u] * w + B[v]) * (1 / (w + 1)); s = s - m[i] * (s - p[i]).dot(m[i]); w++;
      }
      V d = p[i] - s, t = m[i].cross(q[i]); s = s + (q[i] * std::rint(d.dot(q[i]) / h[i]) + t * std::rint(d.dot(t) / h[i])) * h[i]; if (!std::isnan(across[i].x)) s = s - across[i] * (s - p[i]).dot(across[i]); o[i] = s;
    }
  }
};
}  // namespace fk
