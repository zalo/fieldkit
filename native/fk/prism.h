// Lattice coordinates across several faces: every triangle of the faces, moved along its three vertex directions, sweeps a prism of space.
#pragma once
#include "util.h"
#include <atomic>
#include <cmath>
#include <cstring>
#include <vector>
namespace fk {
struct Prisms {
  size_t n; const double *P, *D; const u32* tri; const double* uv;   // P, D: 3 per vertex; uv: 3 x 2 per triangle, counted in cells
  // out: u v w and their gradients, 12 per voxel
  void run(const double* box, const int* dims, double w0, double w1, float* out, u8* known) const {
    double h[3]; for (int k = 0; k < 3; k++) h[k] = (box[3 + k] - box[k]) / dims[k]; size_t W = dims[0], H = dims[1], Z = dims[2]; memset(known, 0, W * H * Z); struct Box { int a[3], b[3]; }; std::vector<Box> B(n); std::vector<std::vector<u32>> rows(Z);
    parallel((int)((n + 1023) / 1024), [&](size_t c, int) { for (size_t i = c * 1024; i < std::min(n, (c + 1) * 1024); i++) for (int k = 0; k < 3; k++) { double lo = INFINITY, hi = -INFINITY; for (int v = 0; v < 3; v++) for (double w : {w0, w1}) { double q = P[3 * tri[3 * i + v] + k] + w * D[3 * tri[3 * i + v] + k]; lo = std::min(lo, q); hi = std::max(hi, q); } B[i].a[k] = std::max(0, (int)std::ceil((lo - box[k]) / h[k] - .5 - 1e-6)); B[i].b[k] = std::min(dims[k] - 1, (int)std::floor((hi - box[k]) / h[k] - .5 + 1e-6)); } });
    for (size_t i = 0; i < n; i++) for (int z = B[i].a[2]; z <= B[i].b[2]; z++) rows[z].push_back((u32)i);
    parallel((int)Z, [&](size_t z, int) {
      std::vector<float> best(W * H, INFINITY); float* O = out + 12 * W * H * z; u8* K = known + W * H * z; double p[3]; p[2] = box[2] + (z + .5) * h[2];
      for (u32 i : rows[z]) {
        const double *A[3], *N[3], *q = uv + 6 * (size_t)i; for (int v = 0; v < 3; v++) { A[v] = P + 3 * (size_t)tri[3 * (size_t)i + v]; N[v] = D + 3 * (size_t)tri[3 * (size_t)i + v]; }
        for (int y = B[i].a[1]; y <= B[i].b[1]; y++) for (int x = B[i].a[0]; x <= B[i].b[0]; x++) {
          p[0] = box[0] + (x + .5) * h[0]; p[1] = box[1] + (y + .5) * h[1]; double s = 1 / 3., t = 1 / 3., w = .5 * (w0 + w1), I[3][3]; bool ok = false;
          for (int it = 0; it < 15; it++) {
            double J[3][3], r[3], g[3], big = 0; for (int k = 0; k < 3; k++) { double a = A[1][k] - A[0][k], b = A[2][k] - A[0][k], c = N[1][k] - N[0][k], d = N[2][k] - N[0][k]; J[k][0] = a + w * c; J[k][1] = b + w * d; J[k][2] = N[0][k] + s * c + t * d; r[k] = p[k] - A[0][k] - s * a - t * b - w * J[k][2]; }
            for (int k = 0; k < 3; k++) { int e = (k + 1) % 3, f = (k + 2) % 3; for (int l = 0; l < 3; l++) { int m = (l + 1) % 3, o = (l + 2) % 3; I[k][l] = J[m][e] * J[o][f] - J[o][e] * J[m][f]; } } double det = J[0][0] * I[0][0] + J[1][0] * I[0][1] + J[2][0] * I[0][2]; if (!(std::fabs(det) > 1e-30)) break;
            for (int k = 0; k < 3; k++) { g[k] = 0; for (int l = 0; l < 3; l++) { I[k][l] /= det; g[k] += I[k][l] * r[l]; } big += std::fabs(g[k]); } s += g[0]; t += g[1]; w += g[2]; if (big < 1e-9) { ok = true; break; } if (!(std::fabs(s) < 50 && std::fabs(t) < 50 && std::fabs(w) < 50)) break;
          }
          const double e = 1e-6; if (!ok || s < -e || t < -e || s + t > 1 + e || w < w0 || w > w1) continue; float cost = (float)(std::max(0., std::max(-w, w - 1)) + 1e-3 * std::fabs(w)); size_t c = (size_t)y * W + x; if (cost >= best[c]) continue; best[c] = cost; K[c] = 1; float* o = O + 12 * c;
          for (int k = 0; k < 2; k++) { double a = q[2 + k] - q[k], b = q[4 + k] - q[k]; o[k] = (float)(q[k] + s * a + t * b); for (int l = 0; l < 3; l++) o[3 + 3 * k + l] = (float)(a * I[0][l] + b * I[1][l]); } o[2] = (float)w; for (int l = 0; l < 3; l++) o[9 + l] = (float)I[2][l];
        }
      }
    });
  }
};
// For points of the plane: the triangle around each and the barycentric coordinates; outside, those of the nearest border edge's triangle, which then go beyond 0..1.
// Returns how many triangles were found more than once around a point, which means that the plane is covered twice there.
inline u64 locate(size_t n, const double* uv, size_t nb, const u32* border, size_t m, const double* q, u32* which, double* bary) {
  double lo[2] = {INFINITY, INFINITY}, hi[2] = {-INFINITY, -INFINITY}; for (size_t i = 0; i < 3 * n; i++) for (int k = 0; k < 2; k++) { lo[k] = std::min(lo[k], uv[2 * i + k]); hi[k] = std::max(hi[k], uv[2 * i + k]); }
  int g[2]; double h[2], area = std::max(1e-30, (hi[0] - lo[0]) * (hi[1] - lo[1])), e = std::sqrt(area / std::max<size_t>(n, 1)); for (int k = 0; k < 2; k++) { g[k] = std::min(4000, std::max(1, (int)((hi[k] - lo[k]) / e))); h[k] = std::max(1e-30, (hi[k] - lo[k]) / g[k]); } std::vector<u32> start((size_t)g[0] * g[1] + 1), item;
  auto at = [&](double v, int k) { return std::min(g[k] - 1, std::max(0, (int)((v - lo[k]) / h[k]))); };
  for (int pass = 0; pass < 2; pass++) { for (size_t i = 0; i < n; i++) { const double* t = uv + 6 * i; int a[2], b[2]; for (int k = 0; k < 2; k++) { a[k] = at(std::min({t[k], t[2 + k], t[4 + k]}) - 1e-9, k); b[k] = at(std::max({t[k], t[2 + k], t[4 + k]}) + 1e-9, k); } for (int y = a[1]; y <= b[1]; y++) for (int x = a[0]; x <= b[0]; x++) { size_t c = (size_t)y * g[0] + x; if (!pass) start[c]++; else item[--start[c]] = (u32)i; } } if (!pass) { u32 s = 0; for (auto& c : start) c = s += c; item.resize(s); } }
  std::atomic<u64> twice{0}; auto weights = [&](size_t i, double x, double y, double* o) { const double* t = uv + 6 * i; double a = t[2] - t[0], b = t[4] - t[0], c = t[3] - t[1], d = t[5] - t[1], D = a * d - b * c; x -= t[0]; y -= t[1]; o[1] = (x * d - y * b) / D; o[2] = (a * y - c * x) / D; o[0] = 1 - o[1] - o[2]; };
  parallel((int)((m + 255) / 256), [&](size_t c, int) { u64 dup = 0; for (size_t j = c * 256; j < std::min(m, (c + 1) * 256); j++) {
    double x = q[2 * j], y = q[2 * j + 1], w[3]; int inner = 0; double best = -1e-9; bool ok = false;
    if (x >= lo[0] - 1e-9 && x <= hi[0] + 1e-9 && y >= lo[1] - 1e-9 && y <= hi[1] + 1e-9) { size_t k = (size_t)at(y, 1) * g[0] + at(x, 0); for (u32 l = start[k]; l < start[k + 1]; l++) { weights(item[l], x, y, w); double s = std::min({w[0], w[1], w[2]}); inner += s > 1e-4; if (s > best) { best = s; which[j] = item[l]; memcpy(bary + 3 * j, w, sizeof w); ok = true; } } } dup += inner > 1;
    if (!ok) { double d = INFINITY; for (size_t b = 0; b < nb; b++) { const double* t = uv + 6 * (size_t)border[2 * b]; int s = border[2 * b + 1]; const double *u = t + 2 * s, *v = t + 2 * ((s + 1) % 3); double ex = v[0] - u[0], ey = v[1] - u[1], f = ((x - u[0]) * ex + (y - u[1]) * ey) / std::max(1e-30, ex * ex + ey * ey); f = std::min(1., std::max(0., f)); double dx = u[0] + f * ex - x, dy = u[1] + f * ey - y, r = dx * dx + dy * dy; if (r < d) { d = r; which[j] = border[2 * b]; } } weights(which[j], x, y, bary + 3 * j); }
  } twice += dup; }); return twice;
}
}
