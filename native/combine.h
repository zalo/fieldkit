// Combine rules for smooth channels. Ported 1:1 to TSL in web/src/sdf.js; keep them in sync.
// c = cosines between channel normals (01, 02, 12), constant per brick.
#pragma once
#include <cmath>
#include <algorithm>
// Distance to the intersection of two half-spaces: exact outside the edge, max() elsewhere.
static inline float isect2(float a, float b, float c) {
  float m = std::max(a, b), s = 1 - c * c; if (s < 0.01f || a <= b * c || b <= a * c) return m; float e = (a * a + b * b - 2 * a * b * c) / s; return m > 0 ? std::sqrt(e) : m;
}
static inline float isect3(float a, float b, float d, const float* c) {
  float m = std::max({isect2(a, b, c[0]), isect2(a, d, c[1]), isect2(b, d, c[2])}); if (std::max({a, b, d}) <= 0) return m;
  float g = 1 + 2 * c[0] * c[1] * c[2] - c[0] * c[0] - c[1] * c[1] - c[2] * c[2]; if (g < 0.01f) return m;  // Gram determinant
  float x = a * (1 - c[2] * c[2]) + b * (c[1] * c[2] - c[0]) + d * (c[0] * c[2] - c[1]), y = a * (c[1] * c[2] - c[0]) + b * (1 - c[1] * c[1]) + d * (c[0] * c[1] - c[2]), z = a * (c[0] * c[2] - c[1]) + b * (c[0] * c[1] - c[2]) + d * (1 - c[0] * c[0]);
  return x > 0 && y > 0 && z > 0 ? std::sqrt(std::max(0.f, (a * x + b * y + d * z) / g)) : m;  // nearest feature is the vertex
}
// a & (b | c): outside it is the union of two convex edges, inside it is bounded by the concave edge of b and c.
static inline float mixed3(float a, float b, float d, const float* c) {
  float o = std::min(isect2(a, b, c[0]), isect2(a, d, c[1])); return o > 0 ? o : std::max(a, -isect2(-b, -d, c[2]));
}
// op 0 single channel | 1 a&b | 2 a|b | 3 a&b&c | 4 a|b|c | 5 a&(b|c) | 6 a|(b&c). Even ops are the complement of the odd ones.
// 7 max | 8 min: nearest of up to three faces around the medial axis (unused channels repeat channel 0).
// r > 0 rounds the edge or corner: erode the channels by r, take the exact outside distance, dilate back. This is a true constant-radius fillet.
static inline float combine(int op, const float* v, const float* c, float r) {
  if (op == 0) return v[0]; if (op == 7) return std::max({v[0], v[1], v[2]}); if (op == 8) return std::min({v[0], v[1], v[2]});  // medial axis, no surface inside
  float s = op & 1 ? 1.f : -1.f, a = v[0] * s + r, b = v[1] * s + r, d = v[2] * s + r;
  return s * ((op <= 2 ? isect2(a, b, c[0]) : op <= 4 ? isect3(a, b, d, c) : mixed3(a, b, d, c)) - r);
}
// Closed-form signed distance to an untrimmed analytic face. 12 floats: type, sign, p1, p2 | origin, 0 | axis, 0
struct Prim { float t, s, p1, p2, o[3], _0, a[3], _1; };
static inline float prim(const Prim& q, double x, double y, double z) {
  x -= q.o[0]; y -= q.o[1]; z -= q.o[2]; double h = x * q.a[0] + y * q.a[1] + z * q.a[2]; if (q.t == 0) return (float)h;
  if (q.t == 3) return (float)((std::sqrt(x * x + y * y + z * z) - q.p1) * q.s);
  double ex = x - h * q.a[0], ey = y - h * q.a[1], ez = z - h * q.a[2], e = std::sqrt(ex * ex + ey * ey + ez * ez);
  if (q.t == 1) return (float)((e - q.p1) * q.s);
  if (q.t == 2) return (float)(((e - q.p1) * std::cos((double)q.p2) - h * std::sin((double)q.p2)) * q.s);
  double m = e - q.p1; return (float)((std::sqrt(m * m + h * h) - q.p2) * q.s);
}
