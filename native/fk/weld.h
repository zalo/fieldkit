// Neighbouring points of a mesh that share a place become one, and the triangles without area between them go. A surface that runs exactly through the corners of the grid leaves such points.
#pragma once
#include "util.h"
#include <algorithm>
#include <map>
#include <unordered_map>
#include <vector>
namespace fk {
// v: points, t: nt triangles, least: distance below which two points at the ends of an edge count as one. Points keep their numbers.
inline std::vector<u32> weld(const float* v, const u32* t, size_t nt, double least) {
  auto next = [](int e) { return e % 3 == 2 ? e - 2 : e + 1; }; std::vector<u32> tri(t, t + 3 * nt); std::unordered_map<u32, u32> up; auto root = [&](u32 v) { for (auto it = up.find(v); it->second != v; it = up.find(v)) v = it->second; return v; };
  for (size_t e = 0; e < 3 * nt; e++) { u32 a = tri[e], b = tri[next((int)e)]; const float *p = v + 3 * (size_t)a, *q = v + 3 * (size_t)b; double x = p[0] - q[0], y = p[1] - q[1], z = p[2] - q[2]; if (a < b && x * x + y * y + z * z < least * least) { up.try_emplace(a, a); up.try_emplace(b, b); a = root(a), b = root(b); if (a != b) up[std::max(a, b)] = std::min(a, b); } } if (up.empty()) return tri;
  std::vector<u32> old = tri, touched; for (size_t i = 0; i < nt; i++) if (up.count(old[3 * i]) || up.count(old[3 * i + 1]) || up.count(old[3 * i + 2])) touched.push_back((u32)i); std::unordered_map<u32, u8> apart; std::vector<u8> gone(nt, 0);
  for (int round = 0; round < 8; round++) {   // merge all groups, and take back those around which the triangles do not close to one ring
    std::map<std::array<u32, 3>, std::vector<u32>> same; std::unordered_map<u32, std::vector<u32>> at;
    for (u32 t : touched) { u32* q = &tri[3 * t]; for (int c = 0; c < 3; c++) { u32 o = old[3 * t + c]; q[c] = up.count(o) && !apart.count(root(o)) ? root(o) : o; } gone[t] = q[0] == q[1] || q[1] == q[2] || q[2] == q[0]; if (gone[t]) continue; std::array<u32, 3> k{q[0], q[1], q[2]}; std::sort(k.begin(), k.end()); same[k].push_back(t); }
    for (auto& g : same) { auto turn = [&](u32 t) { const u32* q = &tri[3 * t]; int i = q[0] == g.first[0] ? 0 : q[1] == g.first[0] ? 1 : 2; return q[(i + 1) % 3] == g.first[1]; }; auto& l = g.second; for (size_t i = 0; i < l.size(); i++) for (size_t j = i + 1; j < l.size() && !gone[l[i]]; j++) if (!gone[l[j]] && turn(l[i]) != turn(l[j])) gone[l[i]] = gone[l[j]] = 1; }   // two triangles back to back enclose nothing
    for (u32 t : touched) if (!gone[t]) for (int c = 0; c < 3; c++) if (u32 o = tri[3 * t + c]; up.count(o) && !apart.count(root(o))) at[o].push_back(3 * t + c);
    bool good = true; for (auto& [r, l] : at) { std::unordered_map<u32, u32> go; bool ok = true; for (u32 e : l) ok &= go.emplace(tri[next((int)e)], tri[next(next((int)e))]).second; size_t n = 0; u32 first = tri[next((int)l[0])], o = first; while (ok) { auto it = go.find(o); if (it == go.end() || ++n > l.size()) { ok = false; break; } o = it->second; if (o == first) break; } if (!ok || n != l.size()) apart[r] = 1, good = false; }
    if (good) break; }
  size_t k = 0; for (size_t i = 0; i < nt; i++) if (!gone[i]) { for (int c = 0; c < 3; c++) tri[3 * k + c] = tri[3 * i + c]; k++; } tri.resize(3 * k); return tri;
}
}
