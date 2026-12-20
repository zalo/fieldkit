// Contours of a field on many parallel planes, straight from the field: two-dimensional dual contouring, so that corners stay sharp, then thinned out within a tolerance.
#pragma once
#include "surface.h"
namespace fk {
struct Layer { std::vector<float> v; std::vector<u32> start{0}; };   // points x, y of closed loops, outlines counter-clockwise and holes clockwise; start: first point of each loop
struct Slicer {
  const Tape& T; double lo[2], h; int n[2]; const float* z; float tol; static constexpr int S = 8, W = S + 1;
  struct Tile { int x, y, k; std::shared_ptr<Tape> t; };
  struct Dot { F3 p; u64 in, out; };   // point of a cell, the grid edges where the contour enters and leaves the cell
  Slicer(const Tape& t, const double* l, const double* u, const float* zs, double cell, float tolerance) : T(t), h(cell), z(zs), tol(tolerance) { for (int i = 0; i < 2; i++) { lo[i] = l[i] - 1.5 * h; n[i] = (int)std::ceil((u[i] + 1.5 * h - lo[i]) / h / S) * S; } }
  float X(int i) const { return float(lo[0] + i * h); } float Y(int j) const { return float(lo[1] + j * h); }
  // tiles of the planes a to b that may hold a contour
  void find(int a, int b, std::vector<Tile>& r) const {
    struct Box { int x, y, s, a, b; std::shared_ptr<Tape> t; }; int top = S; while (top < std::max(n[0], n[1])) top *= 2; std::vector<Box> todo{{0, 0, top, a, b, std::make_shared<Tape>(T)}}; std::vector<Iv> v; std::vector<u8> pk;
    while (!todo.empty()) {
      Box q = std::move(todo.back()); todo.pop_back(); if (q.x >= n[0] || q.y >= n[1]) continue; const double e = .01 * h; Iv in[3] = {{X(q.x) - e, X(q.x + q.s) + e}, {Y(q.y) - e, Y(q.y + q.s) + e}, {z[q.a], z[q.b - 1]}}; intervals(*q.t, in, v, pk); Iv f = v[q.t->out[0]]; if (!f.nan && (f.lo > 0 || f.hi < 0)) continue;
      for (u8 c : pk) if (c) { auto s = std::make_shared<Tape>(); specialize(*q.t, pk, *s); q.t = s; break; }
      if (q.s == S && q.b - q.a == 1) { r.push_back({q.x, q.y, q.a, q.t}); continue; }
      int m = (q.a + q.b) / 2; bool deep = q.b - q.a > 1 && (q.s == S || z[q.b - 1] - z[q.a] > q.s * h * .5); int s = q.s == S || (deep && z[q.b - 1] - z[q.a] > q.s * h * 2) ? q.s : q.s / 2;
      for (int i = 0; i < (s < q.s ? 4 : 1); i++) for (int j = 0; j < (deep ? 2 : 1); j++) todo.push_back({q.x + (i & 1) * s, q.y + (i >> 1) * s, s, deep && j ? m : q.a, deep && !j ? m : q.b, q.t});
    }
  }
  void trace(const std::vector<Tile>& tiles, Layer& L, Sampler& sm) const {
    std::vector<Dot> dots; std::vector<F3> p, g; std::vector<float> f, w; struct Cut { u64 id; int a, b; F3 p, n; float fa, fb, t; }; std::vector<Cut> cuts;
    for (const Tile& q : tiles) {
      Prog P; P.build(*q.t); const float zz = z[q.k]; p.resize(W * W); for (int j = 0, i = 0; j < W; j++) for (int l = 0; l < W; l++) p[i++] = {X(q.x + l), Y(q.y + j), zz}; sm.at(P, p, f); for (float& v : f) if (std::isnan(v)) v = 1;
      cuts.clear(); int hx[W][S], vy[S][W]; auto cut = [&](u64 id, int a, int b) { if ((f[a] < 0) == (f[b] < 0)) return -1; cuts.push_back({id, a, b, {}, {}, f[a], f[b], 0}); return (int)cuts.size() - 1; }; const u64 row = (u64)n[0] + 1;
      for (int j = 0; j < W; j++) for (int l = 0; l < S; l++) hx[j][l] = cut(2 * ((q.y + j) * row + q.x + l), j * W + l, j * W + l + 1); for (int j = 0; j < S; j++) for (int l = 0; l < W; l++) vy[j][l] = cut(2 * ((q.y + j) * row + q.x + l) + 1, j * W + l, (j + 1) * W + l);
      if (cuts.empty()) continue;
      std::vector<float> s0(cuts.size(), 0.f), s1(cuts.size(), 1.f); for (int it = 0; it < 4; it++) { p.resize(cuts.size()); for (size_t i = 0; i < cuts.size(); i++) { Cut& c = cuts[i]; float a = c.fa, b = c.fb, t = it == 3 && false ? .5f : a / (a - b); c.t = s0[i] + (s1[i] - s0[i]) * (t > .02f ? t < .98f ? t : .98f : .02f); F3 A{X(q.x + c.a % W), Y(q.y + c.a / W), zz}, B{X(q.x + c.b % W), Y(q.y + c.b / W), zz}; p[i] = c.p = A + (B - A) * c.t; } if (it == 3) break; std::vector<float> v; sm.at(P, p, v); for (size_t i = 0; i < cuts.size(); i++) { Cut& c = cuts[i]; if ((v[i] < 0) == (c.fa < 0)) { s0[i] = c.t; c.fa = v[i]; c.fb *= it ? .5f : 1; } else { s1[i] = c.t; c.fb = v[i]; c.fa *= it ? .5f : 1; } } }
      const float e = float(std::max(.01 * h, 2e-6 * (std::fabs(lo[0]) + std::fabs(lo[1]) + n[0] * h))); p.clear(); for (Cut& c : cuts) for (int k = 0; k < 4; k++) p.push_back({c.p.x + (k == 0 ? e : k == 1 ? -e : 0), c.p.y + (k == 2 ? e : k == 3 ? -e : 0), zz}); sm.at(P, p, w); for (size_t i = 0; i < cuts.size(); i++) { F3 g{w[4 * i] - w[4 * i + 1], w[4 * i + 2] - w[4 * i + 3], 0}; float l = std::sqrt(g.x * g.x + g.y * g.y); cuts[i].n = l > 0 ? g * (1 / l) : F3{0, 0, 0}; }
      std::vector<int> amb; std::vector<F3> mid; auto join = [&](int in, int out, int x, int y) {   // the contour runs from cut `in` to cut `out` through cell x, y
        const Cut &a = cuts[in], &b = cuts[out]; float det = a.n.x * b.n.y - a.n.y * b.n.x; F3 m = (a.p + b.p) * .5f, r = m; if (std::fabs(det) > .1f) { float da = a.n.x * a.p.x + a.n.y * a.p.y, db = b.n.x * b.p.x + b.n.y * b.p.y; r.x = (da * b.n.y - db * a.n.y) / det; r.y = (a.n.x * db - b.n.x * da) / det; float x0 = X(q.x + x), y0 = Y(q.y + y), g = float(h) * .02f; if (!(r.x > x0 - g && r.x < x0 + h + g && r.y > y0 - g && r.y < y0 + h + g)) r = m; }
        dots.push_back({r, a.id, b.id}); };
      for (int y = 0; y < S; y++) for (int x = 0; x < S; x++) {
        const bool c[4] = {f[y * W + x] < 0, f[y * W + x + 1] < 0, f[(y + 1) * W + x + 1] < 0, f[(y + 1) * W + x] < 0}; const int e[4] = {hx[y][x], vy[y][x + 1], hx[y + 1][x], vy[y][x]}; int k = c[0] + c[1] + c[2] + c[3]; if (k == 0 || k == 4) continue;
        // Walking round the cell counter-clockwise, the contour (solid on its left) enters where the solid starts and leaves where it ends: side i lies between corners i and i + 1.
        int in[2], out[2], a = 0, b = 0; for (int i = 0; i < 4; i++) { if (!c[i] && c[(i + 1) % 4]) out[a++] = i; if (c[i] && !c[(i + 1) % 4]) in[b++] = i; } if (a == 1) { join(e[in[0]], e[out[0]], x, y); continue; }
        std::vector<F3> o{{X(q.x + x) + float(h) / 2, Y(q.y + y) + float(h) / 2, zz}}; std::vector<float> v; sm.at(P, o, v); bool solid = v[0] < 0;   // two contours: does the solid or the empty part connect through the middle?
        for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) if (solid ? out[j] == (in[i] + 1) % 4 : out[j] == (in[i] + 3) % 4) join(e[in[i]], e[out[j]], x, y);
      }
    }
    std::vector<std::pair<u64, u32>> by(dots.size()); for (size_t i = 0; i < dots.size(); i++) by[i] = {dots[i].in, (u32)i}; std::sort(by.begin(), by.end()); std::vector<u8> used(dots.size(), 0); std::vector<F3> loop;
    auto next = [&](u64 id) { auto it = std::lower_bound(by.begin(), by.end(), std::make_pair(id, 0u)); for (; it != by.end() && it->first == id; ++it) if (!used[it->second]) return (int)it->second; return -1; };
    for (size_t s = 0; s < dots.size(); s++) if (!used[s]) {
      loop.clear(); int i = (int)s; while (i >= 0) { used[i] = 1; loop.push_back(dots[i].p); u64 o = dots[i].out; i = o == dots[s].in ? -1 : next(o); } thin(loop, L);
    }
  }
  // Ramer, Douglas and Peucker on a closed loop
  void thin(const std::vector<F3>& q, Layer& L) const {
    const int m = (int)q.size(); if (m < 3) return; int a = 0, b = 0; double far = -1; for (int i = 0; i < m; i++) if (q[i].x < q[a].x) a = i; for (int i = 0; i < m; i++) { double d = std::hypot(q[i].x - q[a].x, q[i].y - q[a].y); if (d > far) far = d, b = i; }
    std::vector<u8> keep(m, 0); keep[a] = keep[b] = 1; std::vector<std::pair<int, int>> todo{{a, b < a ? b + m : b}, {b, a <= b ? a + m : a}};
    while (!todo.empty()) { auto [s, e] = todo.back(); todo.pop_back(); if (e - s < 2) continue; F3 A = q[s % m], B = q[e % m]; double dx = B.x - A.x, dy = B.y - A.y, l = dx * dx + dy * dy, w = -1; int k = s; for (int i = s + 1; i < e; i++) { F3 p = q[i % m]; double t = l > 0 ? std::min(1., std::max(0., ((p.x - A.x) * dx + (p.y - A.y) * dy) / l)) : 0, d = std::hypot(p.x - A.x - t * dx, p.y - A.y - t * dy); if (d > w) w = d, k = i; } if (w > tol) { keep[k % m] = 1; todo.push_back({s, k}); todo.push_back({k, e}); } }
    double area = 0; int c = 0, first = -1, last = -1; for (int i = 0; i < m; i++) if (keep[i]) { if (last >= 0) area += (double)q[last].x * q[i].y - (double)q[i].x * q[last].y; else first = i; last = i; c++; } area += (double)q[last].x * q[first].y - (double)q[first].x * q[last].y; if (c < 3 || std::fabs(area) < 2 * tol * tol) return;
    for (int i = 0; i < m; i++) if (keep[i]) { L.v.push_back(q[i].x); L.v.push_back(q[i].y); } L.start.push_back((u32)L.v.size() / 2);
  }
  void run(int layers, std::vector<Layer>& out) const {
    out.assign(layers, {}); constexpr int K = 16; std::vector<Sampler> sm(threads());
    parallel((layers + K - 1) / K, [&](size_t c, int w) { int a = (int)c * K, b = std::min(layers, a + K); std::vector<Tile> t; find(a, b, t); std::stable_sort(t.begin(), t.end(), [](const Tile& x, const Tile& y) { return x.k < y.k; }); for (size_t i = 0; i < t.size();) { size_t j = i; while (j < t.size() && t[j].k == t[i].k) j++; trace({t.begin() + i, t.begin() + j}, out[t[i].k], sm[w]); i = j; } });
  }
};
// Share of each pixel that lies inside closed loops: rows of 0 to 255. Holes run the other way round, so signed areas add up.
inline void raster(const float* v, const u32* start, size_t loops, double x0, double y0, double px, int w, int h, u8* out) {
  std::vector<float> acc((size_t)w + 2); std::vector<std::vector<std::array<float, 4>>> rows(h);
  for (size_t l = 0; l < loops; l++) for (u32 i = start[l], n = start[l + 1]; i < n; i++) { u32 j = i + 1 < n ? i + 1 : start[l]; double ax = (v[2 * i] - x0) / px, ay = (v[2 * i + 1] - y0) / px, bx = (v[2 * j] - x0) / px, by = (v[2 * j + 1] - y0) / px; if (ay == by) continue; double sgn = 1; if (ay > by) { std::swap(ax, bx); std::swap(ay, by); sgn = -1; } for (int r = std::max(0, (int)std::floor(ay)); r < std::min((double)h, by); r++) { double s = std::max(ay, (double)r), e = std::min(by, r + 1.); if (e <= s) continue; double k = (bx - ax) / (by - ay); rows[r].push_back({float(ax + (s - ay) * k), float(ax + (e - ay) * k), float(sgn * (e - s)), 0}); } }
  for (int r = 0; r < h; r++) {   // every piece of an edge covers what lies to its right; acc holds differences from pixel to pixel
    std::fill(acc.begin(), acc.end(), 0.f);
    for (auto& q : rows[r]) { double a = std::min(q[0], q[1]), b = std::max(q[0], q[1]), dy = -q[2]; a = std::clamp(a, 0., (double)w); b = std::clamp(b, 0., (double)w); int i = (int)a, j = (int)b; if (i == j || b - a < 1e-9) { double m = (a + b) / 2 - i; acc[i] += float(dy * (1 - m)); acc[i + 1] += float(dy * m); } else { double s = dy / (b - a), before = 0; for (int k = i; k <= j; k++) { double l = std::max(a, (double)k), u = std::min(b, k + 1.), part = u > l ? s * (u - l) * (1 - ((l + u) / 2 - k)) : 0, full = u > l ? s * (u - l) : 0; acc[k] += float(part + before); before = full - part; } acc[j + 1] += float(before); } }
    double c = 0; for (int x = 0; x < w; x++) { c += acc[x]; out[(size_t)r * w + x] = (u8)std::lround(255 * std::clamp(c, 0., 1.)); }
  }
}
// The slices of a 3MF slice stack as text; z of the layer tops and points relative to an origin, with four decimals
inline void sliceXml(const float* v, const u32* start, const u32* first, int layers, double x0, double y0, double layer, std::vector<u8>& out) {
  std::vector<str> part(layers); parallel(layers, [&](size_t k, int) {
    str& s = part[k]; auto num = [&](double d, int digits = 4) { long long scale = digits == 4 ? 10000 : 1000000, q = std::llround(d * scale); if (q < 0) { s += '-'; q = -q; } s += std::to_string(q / scale); q %= scale; if (q) { char b[8]; int n = 0; for (long long m = scale / 10; m && q; m /= 10) { b[n++] = char('0' + q / m); q %= m; } s += '.'; s.append(b, n); } };
    s += "<s:slice ztop=\""; num(layer * (k + 1), 6); s += "\">"; const u32 a = first[k], b = first[k + 1]; if (b > a) {
      s += "<s:vertices>"; for (u32 i = start[a]; i < start[b]; i++) { s += "<s:vertex x=\""; num(v[2 * i] - x0); s += "\" y=\""; num(v[2 * i + 1] - y0); s += "\"/>"; } s += "</s:vertices>";
      for (u32 l = a; l < b; l++) { u32 o = start[l] - start[a], n = start[l + 1] - start[l]; s += "<s:polygon startv=\"" + std::to_string(o) + "\">"; for (u32 i = 1; i <= n; i++) { s += "<s:segment v2=\""; s += std::to_string(o + i % n); s += "\"/>"; } s += "</s:polygon>"; } }
    s += "</s:slice>"; });
  for (auto& q : part) out.insert(out.end(), q.begin(), q.end());
}
}  // namespace fk
