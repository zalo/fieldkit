// Waves that follow a field of directions: a sum of small oscillating kernels (phasor noise, Tricard et al. 2019), with the filter of Tricard et al. 2020 that keeps only what agrees with the wanted wave at each point.
#pragma once
#include "util.h"
#include <cmath>
#include <vector>
namespace fk {
struct Phasor {
  size_t n; const float *p, *k, *z, *b;   // kernels: position, waves per mm along each axis, complex value at the centre, bandwidth
  // want: waves per mm at each voxel; soft: 0..1, how much of the filter acts there; a: bandwidth of the filter relative to b. out: complex
  void run(const double* box, const int* dims, const float* want, const float* soft, double a, float* out) const {
    double h[3]; for (int i = 0; i < 3; i++) h[i] = (box[3 + i] - box[i]) / dims[i]; const size_t W = dims[0], H = dims[1], Z = dims[2]; const float share = float(a / (1 + a)), rest = float(1 / (1 + a)); std::vector<std::vector<u32>> at(Z);
    std::vector<float> reach(n); for (size_t j = 0; j < n; j++) { reach[j] = std::sqrt(4.2f / (share * b[j])); int lo = std::max(0, (int)std::ceil((p[3 * j + 2] - reach[j] - box[2]) / h[2] - .5)), hi = std::min((int)Z - 1, (int)std::floor((p[3 * j + 2] + reach[j] - box[2]) / h[2] - .5)); for (int s = lo; s <= hi; s++) at[s].push_back((u32)j); }
    constexpr float PI2 = 6.283185307f, PP = 9.869604401f;
    parallel(Z, [&](size_t s, int) {
      float* O = out + 2 * W * H * s; for (size_t i = 0; i < 2 * W * H; i++) O[i] = 0; const float z0 = float(box[2] + (s + .5) * h[2]);
      for (u32 j : at[s]) {
        const float *c = p + 3 * j, *f = k + 3 * j, R2 = reach[j] * reach[j], dz = z0 - c[2], B = b[j], E = share * B, F = PP / ((1 + (float)a) * B); int y0 = std::max(0, (int)std::ceil((c[1] - reach[j] - box[1]) / h[1] - .5)), y1 = std::min((int)H - 1, (int)std::floor((c[1] + reach[j] - box[1]) / h[1] - .5));
        for (int y = y0; y <= y1; y++) { const float dy = float(box[1] + (y + .5) * h[1]) - c[1], q = dy * dy + dz * dz; if (q > R2) continue; const float half = std::sqrt(R2 - q); int x0 = std::max(0, (int)std::ceil((c[0] - half - box[0]) / h[0] - .5)), x1 = std::min((int)W - 1, (int)std::floor((c[0] + half - box[0]) / h[0] - .5));
          for (int x = x0; x <= x1; x++) { const size_t v = (s * H + y) * W + x; const float dx = float(box[0] + (x + .5) * h[0]) - c[0], *w = want + 3 * v, m = soft[v], ax = m * (f[0] - w[0]), ay = m * (f[1] - w[1]), az = m * (f[2] - w[2]), e = E * (dx * dx + q) + F * (ax * ax + ay * ay + az * az); if (e > 12) continue;
            const float g = std::exp(-e), t = PI2 * ((f[0] - rest * ax) * dx + (f[1] - rest * ay) * dy + (f[2] - rest * az) * dz), C = g * std::cos(t), S = g * std::sin(t); float* o = O + 2 * ((size_t)y * W + x); o[0] += C * z[2 * j] - S * z[2 * j + 1]; o[1] += C * z[2 * j + 1] + S * z[2 * j]; } }
      }
    });
  }
};
}
