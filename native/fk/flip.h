// Better triangles for the same points: an edge between two triangles of one face is swapped for the other diagonal until no triangle has another one's corner in its circle.
#pragma once
#include "util.h"
#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <vector>
namespace fk {
// tri: 3 per triangle, uv: 3 x 2 per triangle (travel with the corners), face: edges between different faces stay, as do those where uv differs
inline u64 flips(const double* V, u32* tri, double* uv, const int* face, size_t nt) {
  std::vector<int> nb(3 * nt, -1); { std::unordered_map<u64, u32> open; open.reserve(3 * nt); for (size_t i = 0; i < 3 * nt; i++) { u32 a = tri[i], b = tri[i % 3 == 2 ? i - 2 : i + 1]; auto it = open.find((u64)b << 32 | a); if (it != open.end()) { nb[i] = (int)it->second; nb[it->second] = (int)i; open.erase(it); } else open[(u64)a << 32 | b] = (u32)i; } }
  auto next = [](int i) { return i % 3 == 2 ? i - 2 : i + 1; }; auto prev = [](int i) { return i % 3 == 0 ? i + 2 : i - 1; };
  auto sub = [&](u32 a, u32 b, double* o) { for (int k = 0; k < 3; k++) o[k] = V[3 * (size_t)a + k] - V[3 * (size_t)b + k]; }; auto dot = [](const double* a, const double* b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
  auto normal = [&](u32 a, u32 b, u32 c, double* n) { double x[3], y[3]; sub(b, a, x); sub(c, a, y); n[0] = x[1] * y[2] - x[2] * y[1]; n[1] = x[2] * y[0] - x[0] * y[2]; n[2] = x[0] * y[1] - x[1] * y[0]; return std::sqrt(dot(n, n)); };
  std::vector<int> todo; todo.reserve(3 * nt); for (int i = 0; i < (int)(3 * nt); i++) if (nb[i] > i) todo.push_back(i); u64 done = 0, most = 40 * (u64)nt;
  while (!todo.empty() && done < most) {
    int i = todo.back(); todo.pop_back(); int j = nb[i]; if (j < 0 || face[i / 3] != face[j / 3]) continue; int i1 = next(i), i2 = prev(i), j1 = next(j), j2 = prev(j); u32 a = tri[i], b = tri[i1], c = tri[i2], d = tri[j2]; if (c == d) continue;
    double scale = std::fabs(uv[2 * i]) + std::fabs(uv[2 * i + 1]) + 1; if (std::fabs(uv[2 * i] - uv[2 * j1]) + std::fabs(uv[2 * i + 1] - uv[2 * j1 + 1]) + std::fabs(uv[2 * i1] - uv[2 * j]) + std::fabs(uv[2 * i1 + 1] - uv[2 * j + 1]) > 1e-9 * scale) continue;
    double x[3], y[3], n1[3], n2[3], m1[3], m2[3]; double A1 = normal(a, b, c, n1), A2 = normal(b, a, d, n2); sub(a, c, x); sub(b, c, y); double c1 = dot(x, y); sub(a, d, x); sub(b, d, y); double c2 = dot(x, y), size = A1 * A2; if (!(c1 * A2 + c2 * A1 < -1e-7 * size)) continue;   // angles opposite of the edge add up to more than half a turn
    double B1 = normal(a, d, c, m1), B2 = normal(d, b, c, m2), big = std::max(A1, A2); double avg[3]; for (int k = 0; k < 3; k++) avg[k] = n1[k] + n2[k]; double L = std::sqrt(dot(avg, avg)); if (!(B1 > 1e-6 * big && B2 > 1e-6 * big && dot(m1, avg) > .9998 * B1 * L && dot(m2, avg) > .9998 * B2 * L && dot(n1, n2) > .9998 * size)) continue;   // only in flat places: the surface must not change
    double uc[2] = {uv[2 * i2], uv[2 * i2 + 1]}, ud[2] = {uv[2 * j2], uv[2 * j2 + 1]}; int bc = nb[i1], ad = nb[j1]; tri[i1] = d; uv[2 * i1] = ud[0]; uv[2 * i1 + 1] = ud[1]; tri[j1] = c; uv[2 * j1] = uc[0]; uv[2 * j1 + 1] = uc[1];   // (a b c)(b a d) -> (a d c)(b c d)
    nb[i] = ad; if (ad >= 0) nb[ad] = i; nb[j] = bc; if (bc >= 0) nb[bc] = j; nb[i1] = j1; nb[j1] = i1; done++; for (int k : {i, i2, j, j2}) if (nb[k] >= 0) todo.push_back(std::min(k, nb[k]));
  }
  return done;
}
}
