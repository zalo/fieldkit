// Exact signed distance to a flattened BRep. A triangle BVH finds the candidate region; the distance itself is
// computed on the true surface (closed form or Newton) or on the true edge curve.
#pragma once
#include <cmath>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <limits>
#include "threads.h"

struct V3 { double x, y, z; };
static inline V3 operator+(V3 a, V3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
static inline V3 operator-(V3 a, V3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
static inline V3 operator*(V3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
static inline double dot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline V3 cross(V3 a, V3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
static inline double len2(V3 a) { return dot(a, a); }
static inline double len(V3 a) { return std::sqrt(dot(a, a)); }
static inline V3 unit(V3 a) { double l = len(a); return l > 0 ? a * (1 / l) : V3{0, 0, 1}; }
static inline V3 rd(const double* d) { return {d[0], d[1], d[2]}; }
static inline double clampd(double v, double a, double b) { return v < a ? a : v > b ? b : v; }

enum { LINE, CIRCLE, ELLIPSE, BSPL };
enum { PLANE, CYL, CONE, SPHERE, TORUS, NURBS, EXTR, REVOL };

// ---- B-spline basis with first two derivatives ------------------------------------------------------------------
static inline int findSpan(const double* U, int n, int p, double u) {
  if (u >= U[n]) { int s = n - 1; while (s > p && U[s] >= U[n]) s--; return s; }
  if (u <= U[p]) { int s = p; while (s < n - 1 && U[s + 1] <= U[p]) s++; return s; }
  int lo = p, hi = n;
  while (hi - lo > 1) { int m = (lo + hi) / 2; (u < U[m] ? hi : lo) = m; }
  return lo;
}
static const int MAXD = 26;
static inline void basisD2(const double* U, int i, int p, double u, double N[3][MAXD]) {
  double nd[MAXD][MAXD], L[MAXD], R[MAXD]; nd[0][0] = 1;
  for (int j = 1; j <= p; j++) {
    L[j] = u - U[i + 1 - j]; R[j] = U[i + j] - u; double s = 0;
    for (int r = 0; r < j; r++) { nd[j][r] = R[r + 1] + L[j - r]; double t = nd[r][j - 1] / nd[j][r]; nd[r][j] = s + R[r + 1] * t; s = L[j - r] * t; }
    nd[j][j] = s;
  }
  for (int j = 0; j <= p; j++) { N[0][j] = nd[j][p]; N[1][j] = N[2][j] = 0; }
  for (int r = 0; r <= p; r++) {
    double a[2][MAXD]; int s1 = 0, s2 = 1; a[0][0] = 1;
    for (int k = 1; k <= 2 && k <= p; k++) {
      double d = 0; int rk = r - k, pk = p - k;
      if (r >= k) { a[s2][0] = a[s1][0] / nd[pk + 1][rk]; d = a[s2][0] * nd[rk][pk]; }
      int j1 = rk >= -1 ? 1 : -rk, j2 = r - 1 <= pk ? k - 1 : p - r;
      for (int j = j1; j <= j2; j++) { a[s2][j] = (a[s1][j] - a[s1][j - 1]) / nd[pk + 1][rk + j]; d += a[s2][j] * nd[rk + j][pk]; }
      if (r <= pk) { a[s2][k] = -a[s1][k - 1] / nd[pk + 1][r]; d += a[s2][k] * nd[r][pk]; }
      N[k][r] = d; std::swap(s1, s2);
    }
  }
  double f = p; for (int k = 1; k <= 2 && k <= p; k++) { for (int j = 0; j <= p; j++) N[k][j] *= f; f *= p - k; }
}

struct Curve {
  int type; const double* d;
  void range(double& a, double& b) const {
    if (type == BSPL) { int p = (int)d[0], n = (int)d[1]; a = d[3 + p]; b = d[3 + n]; } else { a = -1e300; b = 1e300; }
  }
  void eval(double t, V3& C, V3& D1, V3& D2) const {
    if (type == LINE) { D1 = rd(d + 3); C = rd(d) + D1 * t; D2 = {0, 0, 0}; return; }
    if (type == CIRCLE || type == ELLIPSE) {
      double a = d[9], b = type == CIRCLE ? a : d[10], c = std::cos(t), s = std::sin(t); V3 X = rd(d + 3), Y = rd(d + 6);
      V3 r = X * (a * c) + Y * (b * s); C = rd(d) + r; D1 = X * (-a * s) + Y * (b * c); D2 = r * -1.0; return;
    }
    int p = (int)d[0], n = (int)d[1]; const double *U = d + 3, *P = U + n + p + 1; double N[3][MAXD], h[3][4] = {};
    int s = findSpan(U, n, p, t); basisD2(U, s, p, t, N);
    for (int j = 0; j <= p; j++) { const double* q = P + 4 * (s - p + j); for (int k = 0; k < 3; k++) for (int c = 0; c < 4; c++) h[k][c] += N[k][j] * q[c]; }
    double w = 1 / h[0][3]; C = rd(h[0]) * w; D1 = (rd(h[1]) - C * h[1][3]) * w; D2 = (rd(h[2]) - D1 * (2 * h[1][3]) - C * h[2][3]) * w;
  }
};

struct Surf {
  int type; const double* d;
  void eval(double u, double v, V3& S, V3& Su, V3& Sv, V3& Suu, V3& Suv, V3& Svv) const {
    V3 O = rd(d), X = rd(d + 3), Y = rd(d + 6), z0 = {0, 0, 0};
    switch (type) {
      case PLANE: S = O + X * u + Y * v; Su = X; Sv = Y; Suu = Suv = Svv = z0; return;
      case CYL: case CONE: case SPHERE: case TORUS: {
        V3 Z = rd(d + 9); double c = std::cos(u), s = std::sin(u); V3 e = X * c + Y * s, eu = Y * c - X * s; double r, rv, rvv, h, hv, hvv;
        if (type == CYL) { r = d[12]; rv = rvv = 0; h = v; hv = 1; hvv = 0; }
        else if (type == CONE) { double sa = std::sin(d[13]), ca = std::cos(d[13]); r = d[12] + v * sa; rv = sa; rvv = 0; h = v * ca; hv = ca; hvv = 0; }
        else { double a = type == TORUS ? d[12] : 0, b = type == TORUS ? d[13] : d[12], cv = std::cos(v), sv = std::sin(v); r = a + b * cv; rv = -b * sv; rvv = -b * cv; h = b * sv; hv = b * cv; hvv = -b * sv; }
        S = O + e * r + Z * h; Su = eu * r; Sv = e * rv + Z * hv; Suu = e * -r; Suv = eu * rv; Svv = e * rvv + Z * hvv; return;
      }
      case EXTR: { Curve c{(int)d[3], d + 4}; V3 D = rd(d); c.eval(u, S, Su, Suu); S = S + D * v; Sv = D; Suv = Svv = z0; return; }
      case REVOL: {
        Curve c{(int)d[6], d + 7}; V3 A = rd(d + 3), C, C1, C2; c.eval(v, C, C1, C2); double cu = std::cos(u), su = std::sin(u);
        auto rot = [&](V3 q) { V3 a = A * dot(A, q); return a + (q - a) * cu + cross(A, q) * su; };
        V3 q = rot(C - O); S = O + q; Su = cross(A, q); Suu = cross(A, Su); Sv = rot(C1); Suv = cross(A, Sv); Svv = rot(C2); return;
      }
    }
    int p = (int)d[0], q = (int)d[1], n = (int)d[2], m = (int)d[3]; const double *U = d + 5, *V = U + n + p + 1, *P = V + m + q + 1;
    double Nu[3][MAXD], Nv[3][MAXD]; int su = findSpan(U, n, p, u), sv = findSpan(V, m, q, v); basisD2(U, su, p, u, Nu); basisD2(V, sv, q, v, Nv);
    double h[6][4] = {};
    for (int i = 0; i <= p; i++) {
      double t[3][4] = {}; const double* row = P + 4 * ((su - p + i) * m + sv - q);
      for (int j = 0; j <= q; j++) for (int k = 0; k < 3; k++) for (int c = 0; c < 4; c++) t[k][c] += Nv[k][j] * row[4 * j + c];
      for (int c = 0; c < 4; c++) { h[0][c] += Nu[0][i] * t[0][c]; h[1][c] += Nu[1][i] * t[0][c]; h[2][c] += Nu[0][i] * t[1][c]; h[3][c] += Nu[2][i] * t[0][c]; h[4][c] += Nu[1][i] * t[1][c]; h[5][c] += Nu[0][i] * t[2][c]; }
    }
    double w = 1 / h[0][3]; S = rd(h[0]) * w; Su = (rd(h[1]) - S * h[1][3]) * w; Sv = (rd(h[2]) - S * h[2][3]) * w;
    Suu = (rd(h[3]) - Su * (2 * h[1][3]) - S * h[3][3]) * w; Suv = (rd(h[4]) - Su * h[2][3] - Sv * h[1][3] - S * h[4][3]) * w; Svv = (rd(h[5]) - Sv * (2 * h[2][3]) - S * h[5][3]) * w;
  }
};

struct Hit { double d = 1e300; V3 q{}, n{}; int face = -1; bool edge = false;  // nearest exact point, and per solid which side of its own nearest surface p is on
    struct { int s; double d; int side; double lim; } sb[24]; int ns = 0;                     // side: -1 inside, 1 outside, 0 an edge (undecided)
    void solid(int s, double d, int side, double lim = 0) { int k = 0; while (k < ns && sb[k].s != s) k++; if (k == ns) { if (ns == 24) return; sb[ns++] = {s, 1e300, 0, 0}; } if (d < sb[k].d) { sb[k].d = d; sb[k].side = side; sb[k].lim = lim; } } };
struct Cand { int face, tri; double d2; V3 q; double b[3]; };

struct Node { float lo[3], hi[3]; int32_t left, count; };  // count>0: leaf [left,left+count)

struct Brep {
  std::vector<Surf> S; std::vector<int> orient, solid; std::vector<double> sdata, cdata, uvb, crng, V, tuv, tct, vct; std::vector<Curve> C;
  std::vector<int> T, TF, TC, vco, vcc, order, TN; std::vector<Node> nodes; std::vector<V3> tn, en, vn; std::vector<double> tp; double delta = 0, diag = 1; std::vector<double> fdelta; std::vector<int> fbo, fbe; std::vector<std::vector<int>> smoothAdj; std::vector<char> smooth;  // per half-edge: tangent-continuous
 
  int nf, nt;

  V3 vert(int i) const { return rd(&V[3 * i]); }

  // --- closest point refinement on exact geometry ---
  bool project(int f, V3 p, V3 seed, double& u, double& v, V3& q, V3& n) const {
    const Surf& s = S[f]; const double* d = s.d; V3 O = rd(d);
    if (s.type == PLANE) { n = cross(rd(d + 3), rd(d + 6)); q = p - n * dot(p - O, n); n = n * orient[f]; u = dot(q - O, rd(d + 3)); v = dot(q - O, rd(d + 6)); return true; }
    if (s.type >= CYL && s.type <= TORUS) {
      V3 X = rd(d + 3), Y = rd(d + 6), Z = rd(d + 9), w = p - O; double z = dot(w, Z); V3 e = w - Z * z; double r = len(e);
      if (r < 1e-12 * diag) { V3 g = seed - O; e = g - Z * dot(g, Z); r = 0; if (len(e) == 0) return false; }
      e = unit(e); double hand = dot(cross(X, Y), Z) > 0 ? 1 : -1; V3 o; double nu = std::atan2(dot(e, Y), dot(e, X)); u = nu + 2 * M_PI * std::round((u - nu) / (2 * M_PI));
      if (s.type == CYL) { o = e; q = O + Z * z + e * d[12]; v = z; }
      else if (s.type == CONE) {
        double sa = std::sin(d[13]), ca = std::cos(d[13]), t = (r - d[12]) * sa + z * ca; if (d[12] + t * sa < 0) return false;
        q = O + e * (d[12] + t * sa) + Z * (t * ca); o = e * ca - Z * sa; v = t;
      } else if (s.type == SPHERE) { double l = len(w); o = l > 1e-12 * diag ? w * (1 / l) : unit(seed - O); q = O + o * d[12]; v = std::asin(clampd(dot(o, Z), -1, 1)); }
      else { V3 c = O + e * d[12], g = p - c; double l = len(g); o = l > 1e-12 * diag ? g * (1 / l) : unit(seed - c); q = c + o * d[13]; double nv = std::atan2(dot(o, Z), dot(o, e)); v = nv + 2 * M_PI * std::round((v - nv) / (2 * M_PI)); }
      n = o * (orient[f] * hand); return true;
    }
    double ub[4]; memcpy(ub, &uvb[4 * f], 32);
    if (s.type == NURBS) { int pu = (int)d[0], pv = (int)d[1], nu = (int)d[2], nv = (int)d[3]; const double *U = d + 5, *W = U + nu + pu + 1; ub[0] = std::max(ub[0], U[pu]); ub[1] = std::min(ub[1], U[nu]); ub[2] = std::max(ub[2], W[pv]); ub[3] = std::min(ub[3], W[nv]); }
    V3 P, a, b, aa, ab, bb; u = clampd(u, ub[0], ub[1]); v = clampd(v, ub[2], ub[3]); s.eval(u, v, P, a, b, aa, ab, bb); double best = len2(P - p);
    for (int it = 0; it < 14; it++) {
      V3 g = P - p; double g1 = dot(g, a), g2 = dot(g, b), E = len2(a), F = dot(a, b), G = len2(b);
      if (g1 * g1 <= 1e-22 * E * (best + 1e-20 * diag * diag) && g2 * g2 <= 1e-22 * G * (best + 1e-20 * diag * diag)) break;
      double H11 = E + dot(g, aa), H12 = F + dot(g, ab), H22 = G + dot(g, bb), D = H11 * H22 - H12 * H12;
      if (!(H11 > 0.05 * E && D > 1e-3 * E * G)) { H11 = E * (1 + 1e-9); H12 = F; H22 = G * (1 + 1e-9); D = H11 * H22 - H12 * H12; }
      double du = 0, dv = 0; bool fu = (u <= ub[0] && g1 > 0) || (u >= ub[1] && g1 < 0), fv = (v <= ub[2] && g2 > 0) || (v >= ub[3] && g2 < 0);
      if (fu && fv) break; if (fu) dv = H22 > 0 ? -g2 / H22 : 0; else if (fv) du = H11 > 0 ? -g1 / H11 : 0;
      else if (D > 0) { du = -(H22 * g1 - H12 * g2) / D; dv = -(H11 * g2 - H12 * g1) / D; } else break;
      double st = 1; bool ok = false;
      for (int k = 0; k < 8; k++, st *= 0.4) {
        double nu = clampd(u + st * du, ub[0], ub[1]), nv = clampd(v + st * dv, ub[2], ub[3]); V3 P2, a2, b2, c1, c2, c3; s.eval(nu, nv, P2, a2, b2, c1, c2, c3); double e2 = len2(P2 - p);
        if (e2 < best) { ok = best - e2 > 1e-15 * best; u = nu; v = nv; P = P2; a = a2; b = b2; aa = c1; ab = c2; bb = c3; best = e2; break; }
      }
      if (!ok) break;
    }
    q = P; n = cross(a, b); double l = len(n); if (l < 1e-14 * (len2(a) + len2(b)) + 1e-300) { double l2 = std::sqrt(best); n = l2 > 0 ? (p - P) * (1 / l2) : V3{0, 0, 1}; return true; }
    n = n * (orient[f] / l); return true;
  }
  void projectCurve(int c, V3 p, double t, V3& q, V3& tan) const {
    double a = crng[2 * c], b = crng[2 * c + 1]; const Curve& k = C[c]; V3 P, D1, D2; t = clampd(t, a, b); k.eval(t, P, D1, D2); double best = len2(P - p);
    for (int it = 0; it < 12; it++) {
      V3 g = P - p; double g1 = dot(g, D1), E = len2(D1), H = E + dot(g, D2); if (g1 * g1 <= 1e-22 * E * (best + 1e-20 * diag * diag)) break; if (H < 0.05 * E) H = E; if (E == 0) break;
      double dt = -g1 / H, st = 1; bool ok = false;
      for (int j = 0; j < 8; j++, st *= 0.4) { double nt = clampd(t + st * dt, a, b); V3 P2, a2, b2; k.eval(nt, P2, a2, b2); double e = len2(P2 - p); if (e < best) { ok = best - e > 1e-15 * best; best = e; t = nt; P = P2; D1 = a2; D2 = b2; break; } }
      if (!ok) break;
    }
    q = P; tan = unit(D1);
  }
  V3 faceNormalAt(int tri, const double b[3]) const { V3 n = tn[tri]; const Surf& s = S[TF[tri]]; double u = 0, v = 0; for (int k = 0; k < 3; k++) { u += b[k] * tuv[6 * tri + 2 * k]; v += b[k] * tuv[6 * tri + 2 * k + 1]; } V3 P, a, c, x, y, z; s.eval(u, v, P, a, c, x, y, z); V3 m = cross(a, c); double l = len(m); return l > 0 ? m * (orient[TF[tri]] / l) : n; }

  // Walk the face's uv triangulation from tri towards (u,v). Returns -1 if (u,v) is inside the trimmed face, -2 if the walk got stuck, else the half-edge it left through.
  int walk(int& tri, double u, double v, int* steps = nullptr) const {
    int f = TF[tri], came = -1;
    for (int it = 0; it < 256; it++) {
      if (steps) *steps = it;
      const double* a = &tuv[6 * tri]; double A = (a[2] - a[0]) * (a[5] - a[1]) - (a[3] - a[1]) * (a[4] - a[0]); double wm = 0; int k = -1; if (A == 0) return -2;
      for (int e = 0; e < 3; e++) { if (3 * tri + e == came) continue; const double *p0 = a + 2 * e, *p1 = a + 2 * ((e + 1) % 3); double w = ((p1[0] - p0[0]) * (v - p0[1]) - (p1[1] - p0[1]) * (u - p0[0])) / A; if (w < wm) { wm = w; k = e; } }
      if (k < 0 || wm > -1e-9) return -1;
      int he = 3 * tri + k, nb = TN[he]; if (nb < 0) return TC[he] >= 0 ? he : -2; int nt = nb / 3; if (TF[nt] != f) return he;
      const double *s0 = a + 2 * k, *s1 = &tuv[6 * nt + 2 * ((nb % 3 + 1) % 3)]; u += s1[0] - s0[0]; v += s1[1] - s0[1]; tri = nt; came = nb;
    }
    return -2;
  }
  // Nearest triangle of one face, or -1 beyond lim.
  int nearestTri(V3 p, int f, double lim) const {
    int st[128], sp = 0, bt = -1; double b2 = lim * lim; st[sp++] = 0;
    while (sp) { const Node& n = nodes[st[--sp]]; double r = 0, c[3] = {p.x, p.y, p.z}; for (int k = 0; k < 3; k++) { double m = std::max(std::max(n.lo[k] - c[k], c[k] - n.hi[k]), 0.); r += m * m; } if (r * (1 - 1e-6) > b2) continue;
      if (!n.count) { st[sp++] = n.left; st[sp++] = n.left + 1; continue; }
      for (int i = n.left; i < n.left + n.count; i++) if (TF[order[i]] == f) { const double* t = &tp[9 * i]; V3 q; double w[3], d2 = triDist(p, rd(t), rd(t + 3), rd(t + 6), q, w); if (d2 <= b2) { b2 = d2; bt = order[i]; } } }
    return bt;
  }
  void refine(const Cand& c, V3 p, Hit& h) const {
    double dm = std::sqrt(c.d2), dl = 2 * fdelta[c.face] + 1e-9 * diag; const double* uv = &tuv[6 * c.tri]; double u = 0, v = 0;
    for (int k = 0; k < 3; k++) { u += c.b[k] * uv[2 * k]; v += c.b[k] * uv[2 * k + 1]; }
    int nz = (c.b[0] > 0) + (c.b[1] > 0) + (c.b[2] > 0); bool boundary = false; V3 q, t, n; double de = 1e300; V3 qe{}, te{};
    auto tryc = [&](int cv, double tt) { projectCurve(cv, p, tt, q, t); double d = len(p - q); if (d < de) { de = d; qe = q; te = t; } };
    if (nz == 2) {
      int e = c.b[2] == 0 ? 0 : c.b[0] == 0 ? 1 : 2, a = e, b = (e + 1) % 3;
      if (TC[3 * c.tri + e] >= 0) { boundary = true; const double* tt = &tct[6 * c.tri + 2 * e]; tryc(TC[3 * c.tri + e], c.b[a] * tt[0] + c.b[b] * tt[1]); }
    } else if (nz == 1) {
      int k = c.b[0] > 0 ? 0 : c.b[1] > 0 ? 1 : 2, vi = T[3 * c.tri + k];
      for (int i = vco[vi]; i < vco[vi + 1]; i++) { boundary = true; tryc(vcc[i], vct[i]); }
    }
    bool surf = true;
    if (boundary) {
      // first-order test: does the face continue towards p from the edge point?
      V3 cen = (vert(T[3 * c.tri]) + vert(T[3 * c.tri + 1]) + vert(T[3 * c.tri + 2])) * (1.0 / 3) - qe, fn = faceNormalAt(c.tri, c.b); V3 in = cen - te * dot(cen, te); in = in - fn * dot(in, fn); double li = len(in);
      surf = li > 0 && dot(p - qe, in) > 1e-9 * li * diag;
      if (de < h.d) { h.d = de; h.q = qe; h.face = c.face; h.edge = true; } h.solid(solid[c.face], de, 0);
    }
    if (surf) {
      double u0 = u, v0 = v; bool ok = project(c.face, p, c.q, u, v, q, n); double d = ok ? len(p - q) : 1e300;
      if (ok) {
        // Trim test. Chords stand in for the boundary except within the sagitta, where the exact curve decides the side.
        int last = c.tri, steps = 0, he = walk(last, u, v, &steps);
        // Near a centre of curvature the projection can land far from the seed triangle, and the walk there may leave through an unrelated edge.
        // Then locate the landing point in the face directly; if it is trimmed away, the minimum is on the face's boundary.
        auto rescue = [&]() {
          bool in = nearestTri(q, c.face, dl) >= 0;
          if (in) { double bd = 1e300; for (int i = fbo[c.face]; i < fbo[c.face + 1]; i++) { int e = fbe[i]; V3 a = vert(T[e]), r = vert(T[3 * (e / 3) + (e + 1) % 3]) - a, x, g; double s = clampd(dot(q - a, r) / len2(r), 0, 1); if (len(q - a - r * s) > 2 * dl) continue; const double* tt = &tct[2 * e]; projectCurve(TC[e], q, tt[0] + s * (tt[1] - tt[0]), x, g); double w = len(q - x); if (w > bd + 1e-12 * diag) continue; if (dot(g, r) < 0) g = g * -1.0; bool side = dot(q - x, cross(n, g)) >= 0; in = w < bd - 1e-12 * diag ? side : in && side; bd = std::min(bd, w); } }
          if (!in) {
            double lim = dm + dl; for (int i = fbo[c.face]; i < fbo[c.face + 1]; i++) { int e = fbe[i]; V3 a = vert(T[e]), r = vert(T[3 * (e / 3) + (e + 1) % 3]) - a, x, g; double s = clampd(dot(p - a, r) / len2(r), 0, 1); if (len(p - a - r * s) > lim) continue; const double* tt = &tct[2 * e]; projectCurve(TC[e], p, tt[0] + s * (tt[1] - tt[0]), x, g); double de = len(p - x); if (de < h.d) { h.d = de; h.q = x; h.face = c.face; h.edge = true; } h.solid(solid[c.face], de, 0); }
            if (h.d <= dm + dl) return; V3 a, b, x, y, z; S[c.face].eval(u0, v0, q, a, b, x, y, z); n = faceNormalAt(c.tri, c.b); d = len(p - q);
          }
          h.solid(solid[c.face], d, dot(p - q, n) < 0 ? -1 : 1, 2 * fdelta[c.face]); if (d < h.d) { h.d = d; h.q = q; h.n = n; h.face = c.face; h.edge = false; } return;
        };
        if (steps > 5 || he == -2) { rescue(); return; }
        auto outside = [&](int e, bool exited) {
          int b = 3 * (e / 3) + (e + 1) % 3, cv = TC[e]; V3 a = vert(T[e]), r = vert(T[b]) - a; double s = clampd(dot(q - a, r) / len2(r), 0, 1);
          bool line = C[cv].type == LINE; if (!exited && (line || len(q - a - r * s) > dl)) return false;
          const double* tt = &tct[2 * e]; V3 x, g; projectCurve(cv, q, tt[0] + s * (tt[1] - tt[0]), x, g); if (dot(g, r) < 0) g = g * -1.0;
          if (!(exited && line) && dot(q - x, cross(n, g)) >= 0) return false;
          projectCurve(cv, p, tt[0] + s * (tt[1] - tt[0]), x, g); double de = len(p - x); if (de < h.d) { h.d = de; h.q = x; h.face = c.face; h.edge = true; } h.solid(solid[c.face], de, 0); return true;
        };
        if (he >= 0) { Hit h0 = h; h.d = 1e300; bool out = outside(he, true); double de = h.d; if (out && (de > dm + dl || S[c.face].type != PLANE)) { h = h0; rescue(); return; } if (h0.d <= h.d) h = h0; if (out) return; }
        else for (int e = 0; e < 3; e++) if (TC[3 * last + e] >= 0 && outside(3 * last + e, false)) return;
      }
      u = u0; v = v0;
      if (!ok || d < dm - dl || d > dm + dl) { V3 a, b, x, y, z; S[c.face].eval(u, v, q, a, b, x, y, z); n = faceNormalAt(c.tri, c.b); d = len(p - q); if (boundary) return; }
      h.solid(solid[c.face], d, dot(p - q, n) < 0 ? -1 : 1, 2 * fdelta[c.face]);
      if (d < h.d || (boundary && d <= h.d)) { h.d = d; h.q = q; h.n = n; h.face = c.face; h.edge = false; }
    }
  }

  static double triDist(V3 p, V3 a, V3 b, V3 c, V3& q, double w[3]) {
    V3 ab = b - a, ac = c - a, ap = p - a; double d1 = dot(ab, ap), d2 = dot(ac, ap); auto R = [&](double x, double y, double z) { w[0] = x; w[1] = y; w[2] = z; q = a * x + b * y + c * z; return len2(p - q); };
    if (d1 <= 0 && d2 <= 0) return R(1, 0, 0);
    V3 bp = p - b; double d3 = dot(ab, bp), d4 = dot(ac, bp); if (d3 >= 0 && d4 <= d3) return R(0, 1, 0);
    double vc = d1 * d4 - d3 * d2; if (vc <= 0 && d1 >= 0 && d3 <= 0) { double v = d1 / (d1 - d3); return v >= 1 ? R(0, 1, 0) : v <= 0 ? R(1, 0, 0) : R(1 - v, v, 0); }
    V3 cp = p - c; double d5 = dot(ab, cp), d6 = dot(ac, cp); if (d6 >= 0 && d5 <= d6) return R(0, 0, 1);
    double vb = d5 * d2 - d1 * d6; if (vb <= 0 && d2 >= 0 && d6 <= 0) { double v = d2 / (d2 - d6); return v >= 1 ? R(0, 0, 1) : v <= 0 ? R(1, 0, 0) : R(1 - v, 0, v); }
    double va = d3 * d6 - d5 * d4; if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) { double v = (d4 - d3) / ((d4 - d3) + (d5 - d6)); return v >= 1 ? R(0, 0, 1) : v <= 0 ? R(0, 1, 0) : R(0, 1 - v, v); }
    double s = 1 / (va + vb + vc); return R(1 - vb * s - vc * s, vb * s, vc * s);
  }

  // Returns signed distance. grad = d(phi)/dp. bound: known upper bound on |distance|.
  double query(V3 p, double bound, bool exact, V3* grad, int* face, V3* cp = nullptr, const int* grp = nullptr, int ng = 0, double* trimmed = nullptr) const {
    constexpr int NC = 40; Cand cand[NC]; int nc = 0; double marg = exact ? 2 * delta : 1e-7 * diag, best = bound < 1e200 ? bound + marg : 1e150, thr = (best + marg) * (best + marg);
    struct SE { int n; double d; } st[128]; int sp = 0; float pf[3] = {(float)p.x, (float)p.y, (float)p.z};
    auto box = [&](const Node& n) { double r = 0; for (int k = 0; k < 3; k++) { float a = n.lo[k] - pf[k], b = pf[k] - n.hi[k], m = std::max(std::max(a, b), 0.f); r += (double)m * m; } return r * (1 - 1e-6); };
    st[sp++] = {0, box(nodes[0])};
    while (sp) {
      SE e = st[--sp]; if (e.d > thr) continue; const Node& n = nodes[e.n];
      if (n.count) {
        for (int i = n.left; i < n.left + n.count; i++) {
          const double* t = &tp[9 * i]; V3 q; double w[3], d2 = triDist(p, rd(t), rd(t + 3), rd(t + 6), q, w); if (d2 > thr) continue;
          int tri = order[i], f = TF[tri]; if (ng) { int g = 0; while (g < ng && grp[g] != f) g++; if (g == ng) continue; } double d = std::sqrt(d2); if (d < best) { best = d; thr = (d + marg) * (d + marg); }
          // up to 4 well separated candidates per face: a curved face can have several local minima
          int j = -1, cnt = 0, far = -1; for (int k = 0; k < nc; k++) if (cand[k].face == f) { cnt++; if (len2(cand[k].q - q) < .0225 * d2) { j = k; break; } if (far < 0 || cand[k].d2 > cand[far].d2) far = k; }
          if (j < 0 && cnt == (!exact || S[f].type == PLANE ? 1 : S[f].type <= TORUS ? 2 : 4)) { if (cand[far].d2 <= d2) continue; j = far; }
          if (j < 0) { if (nc == NC) { for (int l = 0; l < nc; l++) if (cand[l].d2 > thr) cand[l] = cand[--nc], l--; if (nc == NC) { int k = 0; for (int l = 1; l < nc; l++) if (cand[l].d2 > cand[k].d2) k = l; if (cand[k].d2 < d2) continue; j = k; } else j = nc++; } else j = nc++; cand[j].d2 = 1e300; }
          if (d2 < cand[j].d2) { cand[j].face = f; cand[j].tri = tri; cand[j].d2 = d2; cand[j].q = q; cand[j].b[0] = w[0]; cand[j].b[1] = w[1]; cand[j].b[2] = w[2]; }
        }
      } else {
        const Node &a = nodes[n.left], &b = nodes[n.left + 1]; double da = box(a), db = box(b);
        if (da < db) { if (db <= thr) st[sp++] = {n.left + 1, db}; if (da <= thr) st[sp++] = {n.left, da}; } else { if (da <= thr) st[sp++] = {n.left, da}; if (db <= thr) st[sp++] = {n.left + 1, db}; }
      }
    }
    if (ng) {  // signed distance to one smooth face group, continued past its boundary by the tangent plane there
      if (!nc) return 1e300; double bm = 1e300; const Cand* bc = cand; for (int i = 0; i < nc; i++) if (cand[i].d2 < bm) { bm = cand[i].d2; bc = &cand[i]; }
      Hit h; double lim = std::sqrt(bm) + marg; lim *= lim; for (int i = 0; i < nc; i++) if (cand[i].d2 <= lim) refine(cand[i], p, h); if (grad) *grad = h.n; if (trimmed) *trimmed = h.d;
      if (!h.edge) return dot(p - h.q, h.n) < 0 ? -h.d : h.d;
      for (int i = 0; i < nc; i++) if (cand[i].face == h.face) bc = &cand[i]; double u = 0, v = 0; for (int k = 0; k < 3; k++) { u += bc->b[k] * tuv[6 * bc->tri + 2 * k]; v += bc->b[k] * tuv[6 * bc->tri + 2 * k + 1]; }
      V3 q2, n; if (!project(h.face, h.q, h.q, u, v, q2, n) || len(q2 - h.q) > 4 * delta) n = faceNormalAt(bc->tri, bc->b); if (grad) *grad = n; return dot(p - h.q, n);
    }
    // Sign: p is inside if it is inside any solid, judged at that solid's own nearest triangle (kept whenever it is within the margin).
    double bm = 1e300; for (int i = 0; i < nc; i++) bm = std::min(bm, cand[i].d2); const Cand* bc = nullptr; int ms[24], sd[24], ns = 0; double md[24];
    { double lim = std::sqrt(bm) + marg; lim *= lim; for (int i = 0; i < nc; i++) if (cand[i].d2 <= lim) {
      const Cand& c = cand[i]; if (!bc || c.d2 < bc->d2) bc = &c; int so = solid[c.face], k = 0; while (k < ns && ms[k] != so) k++; if (k == ns) { ms[ns] = so; md[ns++] = 1e300; } if (c.d2 >= md[k]) continue; md[k] = c.d2;
      int nz = (c.b[0] > 0) + (c.b[1] > 0) + (c.b[2] > 0); V3 n = tn[c.tri];
      if (nz == 2) n = en[3 * c.tri + (c.b[2] == 0 ? 0 : c.b[0] == 0 ? 1 : 2)]; else if (nz == 1) n = vn[T[3 * c.tri + (c.b[0] > 0 ? 0 : c.b[1] > 0 ? 1 : 2)]];
      sd[k] = dot(p - c.q, n) < 0 ? -1 : 1;
    } }
    int sgn = 1; for (int k = 0; k < ns; k++) if (sd[k] < 0) sgn = -1;
    if (!bc) return 1e300;
    if (!exact) { double d = std::sqrt(bc->d2); if (face) *face = bc->face; if (cp) *cp = bc->q; if (grad) *grad = d > 1e-9 * diag ? (p - bc->q) * (sgn / d) : tn[bc->tri]; return sgn * d; }
    Hit h; double lim = (std::sqrt(bm) + marg); lim *= lim; for (int i = 0; i < nc; i++) if (cand[i].d2 <= lim) refine(cand[i], p, h);
    // this close to a surface the mesh cannot be trusted: use the side of the exact surface where a solid's nearest point lies on one
    { sgn = 1; for (int k = 0; k < ns; k++) { int side = sd[k]; for (int j = 0; j < h.ns; j++) if (h.sb[j].s == ms[k] && h.sb[j].side && h.sb[j].d <= h.sb[j].lim) side = h.sb[j].side; if (side < 0) sgn = -1; } }
    if (face) *face = h.face; if (cp) *cp = h.q; if (grad) *grad = h.d > 1e-9 * diag ? (p - h.q) * (sgn / h.d) : (h.edge ? tn[bc->tri] : h.n);
    return sgn * h.d;
  }

  static bool triBox(V3 c, double r, V3 a, V3 b, V3 d) {  // SAT, cube half-size r
    a = a - c; b = b - c; d = d - c; V3 e[3] = {b - a, d - b, a - d};
    auto sep = [&](V3 ax) { double p0 = dot(a, ax), p1 = dot(b, ax), p2 = dot(d, ax), R = r * (std::fabs(ax.x) + std::fabs(ax.y) + std::fabs(ax.z)); return std::min({p0, p1, p2}) > R || std::max({p0, p1, p2}) < -R; };
    if (sep({1, 0, 0}) || sep({0, 1, 0}) || sep({0, 0, 1}) || sep(cross(e[0], e[1]))) return false;
    for (auto& f : e) if (sep({0, -f.z, f.y}) || sep({f.z, 0, -f.x}) || sep({-f.y, f.x, 0})) return false; return true;
  }
  // Faces crossing a cube (at most cap, returns -1 on overflow).
  int facesIn(V3 c, double r, int* fs, int cap) const {
    int n = 0, st[128], sp = 0; st[sp++] = 0;
    while (sp) { const Node& nd = nodes[st[--sp]]; if (nd.lo[0] > c.x + r || nd.hi[0] < c.x - r || nd.lo[1] > c.y + r || nd.hi[1] < c.y - r || nd.lo[2] > c.z + r || nd.hi[2] < c.z - r) continue;
      if (!nd.count) { st[sp++] = nd.left; st[sp++] = nd.left + 1; continue; }
      for (int i = nd.left; i < nd.left + nd.count; i++) { int f = TF[order[i]], j = 0; while (j < n && fs[j] != f) j++; if (j < n) continue; const double* t = &tp[9 * i]; if (!triBox(c, r, rd(t), rd(t + 3), rd(t + 6))) continue; if (n == cap) return -1; fs[n++] = f; } }
    return n;
  }
  // Smooth face groups crossing a cube. Returns number of groups, or -1 if more than maxG groups or 32 faces.
  int groups(V3 c, double r, int maxG, std::vector<int>* out) const {
    int fs[32], n = 0, up[32]; auto root = [&](int i) { while (up[i] != i) i = up[i]; return i; }; int st[128], sp = 0; st[sp++] = 0; static thread_local std::vector<int> tl; tl.clear();
    while (sp) { const Node& nd = nodes[st[--sp]]; if (nd.lo[0] > c.x + r || nd.hi[0] < c.x - r || nd.lo[1] > c.y + r || nd.hi[1] < c.y - r || nd.lo[2] > c.z + r || nd.hi[2] < c.z - r) continue;
      if (!nd.count) { st[sp++] = nd.left; st[sp++] = nd.left + 1; continue; }
      for (int i = nd.left; i < nd.left + nd.count; i++) { const double* t = &tp[9 * i]; if (!triBox(c, r, rd(t), rd(t + 3), rd(t + 6))) continue; int tr = order[i], f = TF[tr], j = 0; tl.push_back(tr); while (j < n && fs[j] != f) j++; if (j == n) { if (n == 32) return -1; fs[n] = f; up[n] = n; n++; } } }
    for (int tr : tl) for (int k = 0; k < 3; k++) { int e = 3 * tr + k; if (TC[e] < 0 || !smooth[e]) continue; int f = TF[tr], g = TF[TN[e] / 3], a = -1, b = -1; if (f == g) continue; for (int j = 0; j < n; j++) { if (fs[j] == f) a = j; if (fs[j] == g) b = j; } if (a >= 0 && b >= 0) up[root(a)] = root(b); }
    int G = 0, id[32]; for (int j = 0; j < n; j++) if (up[j] == j) { if (G == maxG) return -1; id[j] = G; out[G++].clear(); } for (int j = 0; j < n; j++) out[id[root(j)]].push_back(fs[j]); return G;
  }

  void build() {
    nt = (int)T.size() / 3; tn.resize(nt); en.assign(3 * nt, V3{0, 0, 0}); TN.assign(3 * nt, -1); vn.assign(V.size() / 3, V3{0, 0, 0}); std::vector<std::pair<uint64_t, int>> he(3 * nt);
    for (int i = 0; i < nt; i++) {
      V3 a = vert(T[3 * i]), b = vert(T[3 * i + 1]), c = vert(T[3 * i + 2]); V3 cr = cross(b - a, c - a); static const double W3[3] = {1. / 3, 1. / 3, 1. / 3}; tn[i] = len(cr) > 1e-4 * std::max({len2(b - a), len2(c - a), len2(c - b)}) ? unit(cr) : faceNormalAt(i, W3);  // slivers have no usable normal of their own
      V3 P[3] = {a, b, c};
      for (int k = 0; k < 3; k++) { V3 x = unit(P[(k + 1) % 3] - P[k]), y = unit(P[(k + 2) % 3] - P[k]); vn[T[3 * i + k]] = vn[T[3 * i + k]] + tn[i] * std::acos(clampd(dot(x, y), -1, 1)); uint64_t u = T[3 * i + k], v = T[3 * i + (k + 1) % 3]; he[3 * i + k] = {std::min(u, v) << 32 | std::max(u, v), 3 * i + k}; }
    }
    std::sort(he.begin(), he.end());
    for (size_t i = 0; i < he.size();) { size_t j = i; V3 n = {0, 0, 0}; while (j < he.size() && he[j].first == he[i].first) n = n + tn[he[j++].second / 3]; for (size_t k = i; k < j; k++) en[he[k].second] = n; if (j - i == 2) { TN[he[i].second] = he[i + 1].second; TN[he[i + 1].second] = he[i].second; } i = j; }
    // boundary half-edges of every face
    // (a periodic face's seam is a BRep edge too, but not a boundary)
    { auto bd = [&](int e) { return TC[e] >= 0 && !(TN[e] >= 0 && TF[TN[e] / 3] == TF[e / 3]); }; fbo.assign(nf + 1, 0); for (int e = 0; e < 3 * nt; e++) if (bd(e)) fbo[TF[e / 3] + 1]++; for (int f = 0; f < nf; f++) fbo[f + 1] += fbo[f];
      std::vector<int> at(fbo.begin(), fbo.end() - 1); fbe.resize(fbo[nf]); for (int e = 0; e < 3 * nt; e++) if (bd(e)) fbe[at[TF[e / 3]]++] = e; }
    // measured chordal deviation per face
    fdelta.assign(nf, 0);
    for (int i = 0; i < nt; i++) { static const double W[4][3] = {{1. / 3, 1. / 3, 1. / 3}, {.5, .5, 0}, {0, .5, .5}, {.5, 0, .5}}; V3 P[3] = {vert(T[3 * i]), vert(T[3 * i + 1]), vert(T[3 * i + 2])};
      if (S[TF[i]].type == PLANE) { continue; }
      for (auto& w : W) { double u = 0, v = 0; V3 m = {0, 0, 0}; for (int k = 0; k < 3; k++) { u += w[k] * tuv[6 * i + 2 * k]; v += w[k] * tuv[6 * i + 2 * k + 1]; m = m + P[k] * w[k]; } V3 q, a, b, x, y, z; S[TF[i]].eval(u, v, q, a, b, x, y, z); double d = std::fabs(dot(q - m, tn[i])); fdelta[TF[i]] = std::max(fdelta[TF[i]], 1.5 * d); } }
    // tangent-continuity per BRep edge, judged by its worst mesh edge
    { std::vector<double> ca(C.size(), 1); static const double H[3][3] = {{.5, .5, 0}, {0, .5, .5}, {.5, 0, .5}}; smooth.assign(3 * nt, 0);
      for (int e = 0; e < 3 * nt; e++) if (TC[e] >= 0 && TN[e] > e) ca[TC[e]] = std::min(ca[TC[e]], dot(faceNormalAt(e / 3, H[e % 3]), faceNormalAt(TN[e] / 3, H[TN[e] % 3])));
      for (int e = 0; e < 3 * nt; e++) smooth[e] = TC[e] < 0 ? 1 : TN[e] >= 0 && ca[TC[e]] > 0.9994;  // 2 degrees
      smoothAdj.assign(nf, {}); for (int e = 0; e < 3 * nt; e++) if (TC[e] >= 0 && smooth[e]) { int f = TF[e / 3], g = TF[TN[e] / 3]; if (f != g && std::find(smoothAdj[f].begin(), smoothAdj[f].end(), g) == smoothAdj[f].end()) smoothAdj[f].push_back(g); } }
    // planes bounded by curved edges deviate by the edge sagitta
    double mx = 0; for (double d : fdelta) mx = std::max(mx, d); for (int f = 0; f < nf; f++) { if (S[f].type == PLANE) fdelta[f] = mx; } delta = std::max(mx, 1e-9 * diag);
    order.resize(nt); std::vector<V3> cen(nt); std::vector<float> bb(6 * nt);
    for (int i = 0; i < nt; i++) { order[i] = i; V3 a = vert(T[3 * i]), b = vert(T[3 * i + 1]), c = vert(T[3 * i + 2]); cen[i] = (a + b + c) * (1. / 3); double lo[3] = {std::min({a.x, b.x, c.x}), std::min({a.y, b.y, c.y}), std::min({a.z, b.z, c.z})}, hi[3] = {std::max({a.x, b.x, c.x}), std::max({a.y, b.y, c.y}), std::max({a.z, b.z, c.z})}; for (int k = 0; k < 3; k++) { bb[6 * i + k] = std::nextafter((float)lo[k], -INFINITY); bb[6 * i + 3 + k] = std::nextafter((float)hi[k], INFINITY); } }
    nodes.reserve(2 * nt); nodes.push_back({}); struct J { int n, a, b; }; std::vector<J> st{{0, 0, nt}};
    while (!st.empty()) {
      J j = st.back(); st.pop_back(); Node nd; for (int k = 0; k < 3; k++) { nd.lo[k] = INFINITY; nd.hi[k] = -INFINITY; } double cl[3] = {1e300, 1e300, 1e300}, ch[3] = {-1e300, -1e300, -1e300};
      for (int i = j.a; i < j.b; i++) { int t = order[i]; double c[3] = {cen[t].x, cen[t].y, cen[t].z}; for (int k = 0; k < 3; k++) { nd.lo[k] = std::min(nd.lo[k], bb[6 * t + k]); nd.hi[k] = std::max(nd.hi[k], bb[6 * t + 3 + k]); cl[k] = std::min(cl[k], c[k]); ch[k] = std::max(ch[k], c[k]); } }
      int cnt = j.b - j.a, ax = -1, sb = 0; double bc = 1e300; const int B = 16;
      if (cnt > 3) for (int k = 0; k < 3; k++) { if (!(ch[k] > cl[k])) continue; int n[B] = {}; float b[B][6]; for (auto& r : b) for (int q = 0; q < 6; q++) r[q] = q < 3 ? INFINITY : -INFINITY; double sc = B / (ch[k] - cl[k]);
          for (int i = j.a; i < j.b; i++) { int t = order[i]; double c = k == 0 ? cen[t].x : k == 1 ? cen[t].y : cen[t].z; int q = std::min(B - 1, (int)((c - cl[k]) * sc)); n[q]++; for (int m = 0; m < 3; m++) { b[q][m] = std::min(b[q][m], bb[6 * t + m]); b[q][3 + m] = std::max(b[q][3 + m], bb[6 * t + 3 + m]); } }
          auto area = [](const float* r) { double x = r[3] - r[0], y = r[4] - r[1], z = r[5] - r[2]; return x < 0 ? 0 : x * y + y * z + z * x; }; double ra[B]; int rn[B]; float r[6] = {INFINITY, INFINITY, INFINITY, -INFINITY, -INFINITY, -INFINITY}; int c = 0;
          auto mrg = [](float* r, const float* s) { for (int m = 0; m < 3; m++) { r[m] = std::min(r[m], s[m]); r[3 + m] = std::max(r[3 + m], s[3 + m]); } };
          for (int q = B - 1; q > 0; q--) { mrg(r, b[q]); c += n[q]; ra[q] = area(r); rn[q] = c; } float l[6] = {INFINITY, INFINITY, INFINITY, -INFINITY, -INFINITY, -INFINITY}; c = 0;
          for (int q = 0; q < B - 1; q++) { mrg(l, b[q]); c += n[q]; double cost = area(l) * c + ra[q + 1] * rn[q + 1]; if (c && rn[q + 1] && cost < bc) { bc = cost; ax = k; sb = q; } } }
      if (ax < 0) { nd.left = j.a; nd.count = cnt; nodes[j.n] = nd; continue; }
      double sc = B / (ch[ax] - cl[ax]); auto mid = std::partition(order.begin() + j.a, order.begin() + j.b, [&](int t) { double c = ax == 0 ? cen[t].x : ax == 1 ? cen[t].y : cen[t].z; return std::min(B - 1, (int)((c - cl[ax]) * sc)) <= sb; }) - order.begin();
      nd.left = (int)nodes.size(); nd.count = 0; nodes[j.n] = nd; nodes.push_back({}); nodes.push_back({}); st.push_back({nd.left, j.a, (int)mid}); st.push_back({nd.left + 1, (int)mid, j.b});
    }
    tp.resize(9 * nt); for (int i = 0; i < nt; i++) for (int k = 0; k < 3; k++) { V3 a = vert(T[3 * order[i] + k]); tp[9 * i + 3 * k] = a.x; tp[9 * i + 3 * k + 1] = a.y; tp[9 * i + 3 * k + 2] = a.z; }
  }
};
