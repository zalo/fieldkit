// Which triangles of a mesh touch or cross each other although they are no neighbours there? A bounding tree finds candidates, exact signs decide, so the answer does not depend on rounding.
#pragma once
#include "util.h"
namespace fk {
// Signs of determinants of doubles: a quick estimate with its error bound, and the exact sum of all products when that cannot tell (Shewchuk 1997).
struct Exact {
  double e[128]; int n = 0;
  void add(double b) { int m = 0; for (int i = 0; i < n; i++) { double s = b + e[i], v = s - b, r = (b - (s - v)) + (e[i] - v); if (r != 0) e[m++] = r; b = s; } if (b != 0 || !m) e[m++] = b; n = m; }
  static double mul(double a, double b) { volatile double p = a * b; return p; }   // rounded for itself: a compiler may not fuse it with the next sum
  void add(double a, double b) { double p = mul(a, b); add(std::fma(a, b, -p)); add(p); }
  void add(double a, double b, double c) { double p = mul(a, b), r = std::fma(a, b, -p); add(r, c); add(p, c); }
  int sign() const { double t = n ? e[n - 1] : 0; return t > 0 ? 1 : t < 0 ? -1 : 0; }
};
struct D3 { double x, y, z; double operator[](int i) const { return i == 0 ? x : i == 1 ? y : z; } };
inline D3 operator-(D3 a, D3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; } inline D3 operator+(D3 a, D3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; } inline D3 operator*(D3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline double dot(D3 a, D3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; } inline D3 cross(D3 a, D3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; } inline double len(D3 a) { return std::sqrt(dot(a, a)); }
inline double volume6(D3 a, D3 b, D3 c, D3 d) { return dot(b - a, cross(c - a, d - a)); }
inline int orient(D3 a, D3 b, D3 c, D3 d) {   // sign of the volume of a tetrahedron
  D3 p = b - a, q = c - a, r = d - a; double x1 = q.y * r.z, x2 = q.z * r.y, y1 = q.z * r.x, y2 = q.x * r.z, z1 = q.x * r.y, z2 = q.y * r.x, det = p.x * (x1 - x2) + p.y * (y1 - y2) + p.z * (z1 - z2);
  double most = std::fabs(p.x) * (std::fabs(x1) + std::fabs(x2)) + std::fabs(p.y) * (std::fabs(y1) + std::fabs(y2)) + std::fabs(p.z) * (std::fabs(z1) + std::fabs(z2)); if (std::fabs(det) > 8e-16 * most) return det > 0 ? 1 : -1; if (most == 0 && !(det != 0)) { if ((p.x == 0 && p.y == 0 && p.z == 0) || (q.x == 0 && q.y == 0 && q.z == 0) || (r.x == 0 && r.y == 0 && r.z == 0)) return 0; }
  Exact s; const D3 v[4] = {a, b, c, d}; static constexpr int F[4][3] = {{1, 2, 3}, {0, 2, 3}, {0, 1, 3}, {0, 1, 2}}; for (int i = 0; i < 4; i++) { const D3 &u = v[F[i][0]], &w = v[F[i][1]], &t = v[F[i][2]]; double g = i & 1 ? -1 : 1; s.add(g * u.x, w.y, t.z); s.add(-g * u.x, w.z, t.y); s.add(g * u.y, w.z, t.x); s.add(-g * u.y, w.x, t.z); s.add(g * u.z, w.x, t.y); s.add(-g * u.z, w.y, t.x); } return s.sign();
}
inline int orient2(D3 a, D3 b, D3 c, int i, int j) { double p = (b[i] - a[i]) * (c[j] - a[j]), q = (b[j] - a[j]) * (c[i] - a[i]), d = p - q; if (std::fabs(d) > 4e-16 * (std::fabs(p) + std::fabs(q))) return d > 0 ? 1 : -1; Exact s; s.add(a[i], b[j]); s.add(-a[j], b[i]); s.add(b[i], c[j]); s.add(-b[j], c[i]); s.add(c[i], a[j]); s.add(-c[j], a[i]); return s.sign(); }

struct Crossing {
  const double* v; const u32* t; size_t nt; std::vector<u32> order; std::vector<float> box; std::vector<std::pair<u32, u32>> found; size_t flat = 0;
  static constexpr int LEAF = 4;
  D3 at(u32 i) const { return {v[3 * (size_t)i], v[3 * (size_t)i + 1], v[3 * (size_t)i + 2]}; }
  static bool in(D3 p, const D3* T, int i, int j) { int a = orient2(T[0], T[1], p, i, j), b = orient2(T[1], T[2], p, i, j), c = orient2(T[2], T[0], p, i, j); return (a >= 0 && b >= 0 && c >= 0) || (a <= 0 && b <= 0 && c <= 0); }
  static bool cut2(D3 p, D3 q, D3 a, D3 b, int i, int j) { int s = orient2(p, q, a, i, j), t = orient2(p, q, b, i, j), u = orient2(a, b, p, i, j), w = orient2(a, b, q, i, j); if (!s && !t && !u && !w) { int k = p[i] != q[i] ? i : j; double l = std::max(std::min(p[k], q[k]), std::min(a[k], b[k])), h = std::min(std::max(p[k], q[k]), std::max(a[k], b[k])); return l <= h; } return s * t <= 0 && u * w <= 0; }
  static void plane(const D3* T, int& i, int& j) { D3 m = cross(T[1] - T[0], T[2] - T[0]); double x = std::fabs(m.x), y = std::fabs(m.y), z = std::fabs(m.z); i = x >= y && x >= z ? 1 : 0; j = z > x && z > y ? 1 : 2; }   // the two axes along which the triangle is widest
  static bool hit(D3 p, D3 q, const D3* T) {   // does the segment pq meet the triangle?
    int i, j, a = orient(T[0], T[1], T[2], p), b = orient(T[0], T[1], T[2], q); if (a * b > 0) return false; if (!a && !b) { plane(T, i, j); if (in(p, T, i, j) || in(q, T, i, j)) return true; for (int k = 0; k < 3; k++) if (cut2(p, q, T[k], T[(k + 1) % 3], i, j)) return true; return false; }
    int c = orient(p, q, T[0], T[1]), d = orient(p, q, T[1], T[2]), e = orient(p, q, T[2], T[0]); return (c >= 0 && d >= 0 && e >= 0) || (c <= 0 && d <= 0 && e <= 0); }
  bool pair(u32 A, u32 B) const {
    const u32 *a = t + 3 * (size_t)A, *b = t + 3 * (size_t)B; int sa[3], sb[3], n = 0; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) if (a[i] == b[j]) { if (n < 3) sa[n] = i, sb[n] = j; n++; } if (n >= 3) return true;
    D3 P[3] = {at(a[0]), at(a[1]), at(a[2])}, Q[3] = {at(b[0]), at(b[1]), at(b[2])};
    if (n == 2) { int c = 3 - sa[0] - sa[1], d = 3 - sb[0] - sb[1]; if (orient(P[0], P[1], P[2], Q[d])) return false; int i, j; plane(P, i, j); return orient2(P[sa[0]], P[sa[1]], P[c], i, j) == orient2(P[sa[0]], P[sa[1]], Q[d], i, j); }   // folded back onto its neighbour
    if (n == 1) return hit(P[(sa[0] + 1) % 3], P[(sa[0] + 2) % 3], Q) || hit(Q[(sb[0] + 1) % 3], Q[(sb[0] + 2) % 3], P);
    for (int k = 0; k < 3; k++) if (hit(P[k], P[(k + 1) % 3], Q) || hit(Q[k], Q[(k + 1) % 3], P)) return true; return false; }
  void run() {
    if (!nt) return; double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300}; for (size_t k = 0; k < 3 * nt; k++) for (int i = 0; i < 3; i++) { double x = v[3 * (size_t)t[k] + i]; lo[i] = std::min(lo[i], x); hi[i] = std::max(hi[i], x); } double s = std::max({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2], 1e-300});
    std::vector<std::pair<u64, u32>> key(nt); auto spread = [](u64 x) { x &= 0x1fffff; x = (x | x << 32) & 0x1f00000000ffffull; x = (x | x << 16) & 0x1f0000ff0000ffull; x = (x | x << 8) & 0x100f00f00f00f00full; x = (x | x << 4) & 0x10c30c30c30c30c3ull; return (x | x << 2) & 0x1249249249249249ull; }; std::atomic<size_t> thin{0};
    parallel((nt + 65535) / 65536, [&](size_t c, int) { for (size_t k = c * 65536; k < std::min(nt, (c + 1) * 65536); k++) { u64 m = 0; for (int i = 0; i < 3; i++) { double x = 0; for (int q = 0; q < 3; q++) x += v[3 * (size_t)t[3 * k + q] + i]; m |= spread((u64)std::clamp((x / 3 - lo[i]) / s * 2097151., 0., 2097151.)) << i; } key[k] = {m, (u32)k}; } });
    std::sort(key.begin(), key.end()); order.resize(nt); for (size_t k = 0; k < nt; k++) order[k] = key[k].second; std::vector<std::pair<u64, u32>>().swap(key);
    size_t leaves = 1; while (leaves * LEAF < nt) leaves *= 2; box.assign(leaves * 2 * 6, 0); auto edge = [&](double x, bool up) { float f = (float)x; return up ? std::nextafter(f, INFINITY) : std::nextafter(f, -INFINITY); }; std::vector<float> tb(nt * 6);
    parallel((leaves + 4095) / 4096, [&](size_t c, int) { for (size_t l = c * 4096; l < std::min(leaves, (c + 1) * 4096); l++) { float* b = &box[(leaves + l) * 6]; for (int i = 0; i < 3; i++) b[i] = INFINITY, b[3 + i] = -INFINITY; for (size_t k = l * LEAF; k < std::min(nt, (l + 1) * LEAF); k++) { float* q = &tb[k * 6]; for (int i = 0; i < 3; i++) { double x = 1e300, y = -1e300; for (int w = 0; w < 3; w++) { double z = v[3 * (size_t)t[3 * (size_t)order[k] + w] + i]; x = std::min(x, z); y = std::max(y, z); } q[i] = edge(x, false); q[3 + i] = edge(y, true); b[i] = std::min(b[i], q[i]); b[3 + i] = std::max(b[3 + i], q[3 + i]); } } } });
    for (size_t n = leaves - 1; n > 0; n--) for (int i = 0; i < 3; i++) { box[n * 6 + i] = std::min(box[2 * n * 6 + i], box[(2 * n + 1) * 6 + i]); box[n * 6 + 3 + i] = std::max(box[2 * n * 6 + 3 + i], box[(2 * n + 1) * 6 + 3 + i]); }
    std::vector<u8> none(nt, 0); parallel((nt + 65535) / 65536, [&](size_t c, int) { size_t m = 0; for (size_t k = c * 65536; k < std::min(nt, (c + 1) * 65536); k++) { D3 a = at(t[3 * k]), b = at(t[3 * k + 1]), d = at(t[3 * k + 2]); if (!orient2(a, b, d, 0, 1) && !orient2(a, b, d, 1, 2) && !orient2(a, b, d, 0, 2)) none[k] = 1, m++; } thin += m; }); flat = thin;   // triangles without area are counted, not tested
    std::vector<std::vector<std::pair<u32, u32>>> out((nt + 1023) / 1024); auto apart = [](const float* a, const float* b) { return a[0] > b[3] || b[0] > a[3] || a[1] > b[4] || b[1] > a[4] || a[2] > b[5] || b[2] > a[5]; };
    parallel(out.size(), [&](size_t c, int) { size_t stack[128]; for (size_t k = c * 1024; k < std::min(nt, (c + 1) * 1024); k++) { u32 A = order[k]; if (none[A]) continue; const float* q = &tb[k * 6]; int n = 0; stack[n++] = 1; while (n) { size_t i = stack[--n]; if (apart(q, &box[i * 6])) continue; if (i < leaves) { size_t w = i; while (w < leaves) w = 2 * w + 1; if ((w - leaves + 1) * LEAF <= k + 1) continue; stack[n++] = 2 * i; stack[n++] = 2 * i + 1; continue; } for (size_t m = std::max((i - leaves) * LEAF, k + 1); m < std::min(nt, (i - leaves + 1) * LEAF); m++) if (!apart(q, &tb[m * 6]) && !none[order[m]] && pair(A, order[m])) out[c].push_back({std::min(A, order[m]), std::max(A, order[m])}); } } });
    for (auto& o : out) found.insert(found.end(), o.begin(), o.end()); std::sort(found.begin(), found.end());
  }
};
}  // namespace fk
