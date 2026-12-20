// Error-controlled adaptive brickmap of an exact BRep SDF, plus reconstruction/evaluation helpers.
#include "brep.h"
#include <atomic>
#include <memory>
typedef std::vector<float> VF;
struct NodeB { int level, i, j, k, parent, oct; };
struct Map { double org[3], h0; int nb[3], L; std::vector<NodeB> nodes; VF val; double evals = 0; };
static const int S = 9, S3 = 729;

// Evaluate a 9^3 lattice. Every query is bounded by a neighbour's distance plus the spacing, which prunes the BVH to a few nodes.
static void lattice(const Brep& b, V3 o, double h, float* out, bool exact, bool skipEven, const float* known) {
  double prevz = 1e300;
  for (int k = 0; k < S; k++) { double prevy = prevz;
    for (int j = 0; j < S; j++) { double prev = prevy;
      for (int i = 0; i < S; i++) {
        double d; if (skipEven && !((i | j | k) & 1)) d = known[k * 81 + j * 9 + i]; else d = b.query({o.x + i * h, o.y + j * h, o.z + k * h}, std::fabs(prev) + h * 1.0001, exact, nullptr, nullptr);
        out[k * 81 + j * 9 + i] = (float)d; prev = d; if (i == 0) prevy = d; if (i == 0 && j == 0) prevz = d;
      } } }
}
// Trilinear prediction of octant o's child lattice from the parent lattice.
static inline void upsample(const float* p, int oct, float* c) {
  int ox = (oct & 1) * 4, oy = (oct >> 1 & 1) * 4, oz = (oct >> 2 & 1) * 4; float t[S * S * S];
  for (int k = 0; k < S; k++) for (int j = 0; j < S; j++) for (int i = 0; i < S; i++) {
    int x = ox + i / 2, y = oy + j / 2, z = oz + k / 2, X = x + (i & 1), Y = y + (j & 1), Z = z + (k & 1);
#define P(a, b, c) p[(c) * 81 + (b) * 9 + (a)]
    t[k * 81 + j * 9 + i] = 0.125f * (P(x, y, z) + P(X, y, z) + P(x, Y, z) + P(X, Y, z) + P(x, y, Z) + P(X, y, Z) + P(x, Y, Z) + P(X, Y, Z));
#undef P
  }
  memcpy(c, t, sizeof t);
}
extern "C" {
// mode 0: refine where |phi - trilinear(parent)| > tol + alpha*|phi|.  mode 1: refine every brick crossed by the surface (uniform narrow band).
void* bm_build(void* hb, const double* org, double h0, const int* nb, int L, double tol, double alpha, int mode, int exact) {
  const Brep& b = *(Brep*)hb; Map* m = new Map; memcpy(m->org, org, 24); m->h0 = h0; memcpy(m->nb, nb, 12); m->L = L; int n0 = nb[0] * nb[1] * nb[2];
  m->nodes.resize(n0); m->val.resize((size_t)n0 * S3);
  par_for(n0, 1, 0, [&](int64_t from_, int64_t to_) { for (int n = (int)from_; n < to_; n++) { int i = n % nb[0], j = n / nb[0] % nb[1], k = n / nb[0] / nb[1]; m->nodes[n] = {0, i, j, k, -1, 0}; lattice(b, {org[0] + 8 * i * h0, org[1] + 8 * j * h0, org[2] + 8 * k * h0}, h0, &m->val[(size_t)n * S3], exact, false, nullptr); } });
  m->evals = (double)n0 * S3; int a = 0, e = n0;
  for (int l = 0; l < L; l++) {
    double h = h0 / (1 << (l + 1)); int cnt = e - a; std::vector<std::unique_ptr<float[]>> out(8 * (size_t)cnt); std::atomic<long> ev{0};
    par_for(8 * cnt, 4, 0, [&](int64_t from_, int64_t to_) { for (int q = (int)from_; q < to_; q++) {
      int n = a + q / 8, oc = q & 7; const NodeB nd = m->nodes[n]; const float* pv = &m->val[(size_t)n * S3]; float pr[S3], ch[S3]; upsample(pv, oc, pr);
      int I = nd.i * 2 + (oc & 1), J = nd.j * 2 + (oc >> 1 & 1), K = nd.k * 2 + (oc >> 2 & 1); double mn = 1e300; for (float v : pr) mn = std::min(mn, (double)std::fabs(v));
      if (mode == 1 && mn > 2 * h * 8) continue;  // cannot contain the surface
      lattice(b, {org[0] + 8 * I * h, org[1] + 8 * J * h, org[2] + 8 * K * h}, h, ch, exact, true, pr); ev += 604; bool need = false;
      if (mode == 1) { bool neg = false, pos = false; for (float v : ch) { neg |= v < 0; pos |= v >= 0; } need = neg && pos; }
      else for (int i = 0; i < S3 && !need; i++) need = std::fabs(ch[i] - pr[i]) > tol + alpha * std::fabs(ch[i]);
      if (need) { out[q].reset(new float[S3]); memcpy(out[q].get(), ch, sizeof ch); }
    } });
    m->evals += ev;
    for (int q = 0; q < 8 * cnt; q++) if (out[q]) { int n = a + q / 8, oc = q & 7; NodeB nd = m->nodes[n]; m->nodes.push_back({l + 1, nd.i * 2 + (oc & 1), nd.j * 2 + (oc >> 1 & 1), nd.k * 2 + (oc >> 2 & 1), n, oc}); m->val.insert(m->val.end(), out[q].get(), out[q].get() + S3); }
    a = e; e = (int)m->nodes.size(); if (a == e) break;
  }
  return m;
}
int bm_count(void* h) { return (int)((Map*)h)->nodes.size(); }
double bm_evals(void* h) { return ((Map*)h)->evals; }
void bm_get(void* h, int* nodes, float* val) { Map* m = (Map*)h; memcpy(nodes, m->nodes.data(), m->nodes.size() * sizeof(NodeB)); memcpy(val, m->val.data(), m->val.size() * 4); }
void bm_free(void* h) { delete (Map*)h; }
// Dense finest-level indirection: deepest node covering each finest brick.
void bm_index(const int* nb, int L, int n, const int* nodes, int* idx) {
  int64_t X = (int64_t)nb[0] << L, Y = (int64_t)nb[1] << L, Z = (int64_t)nb[2] << L; std::fill(idx, idx + X * Y * Z, -1); const NodeB* N = (const NodeB*)nodes;
  for (int q = 0; q < n; q++) { int s = L - N[q].level, w = 1 << s; for (int64_t k = (int64_t)N[q].k << s, kk = k + w; k < kk; k++) for (int64_t j = (int64_t)N[q].j << s, jj = j + w; j < jj; j++) std::fill_n(idx + (k * Y + j) * X + ((int64_t)N[q].i << s), w, q); }
}
// Trilinear reconstruction (value + gradient) at points, exactly what the shader does.
void bm_sample(const double* org, double h0, const int* nb, int L, const int* nodes, const float* val, const int* idx, int64_t n, const double* P, double* d, double* g) {
  const NodeB* N = (const NodeB*)nodes; int64_t X = (int64_t)nb[0] << L, Y = (int64_t)nb[1] << L, Z = (int64_t)nb[2] << L; double hb = 8 * h0 / (1 << L);
  par_for(n, 0, 0, [&](int64_t from_, int64_t to_) { for (int64_t q = (int64_t)from_; q < to_; q++) {
    double p[3]; for (int k = 0; k < 3; k++) p[k] = P[3 * q + k] - org[k]; int64_t c[3]; int64_t D[3] = {X, Y, Z}; for (int k = 0; k < 3; k++) c[k] = std::min(D[k] - 1, std::max<int64_t>(0, (int64_t)std::floor(p[k] / hb)));
    int t = idx[(c[2] * Y + c[1]) * X + c[0]]; if (t < 0) { d[q] = NAN; if (g) g[3 * q] = g[3 * q + 1] = g[3 * q + 2] = NAN; continue; }
    double h = h0 / (1 << N[t].level); int b[3] = {N[t].i, N[t].j, N[t].k}, i[3]; double f[3]; for (int k = 0; k < 3; k++) { double u = p[k] / h - 8.0 * b[k]; i[k] = std::min(7, std::max(0, (int)std::floor(u))); f[k] = u - i[k]; }
    const float* v = val + (size_t)t * S3 + i[2] * 81 + i[1] * 9 + i[0]; double a[8] = {v[0], v[1], v[9], v[10], v[81], v[82], v[90], v[91]}, x = f[0], y = f[1], z = f[2];
    double c00 = a[0] + (a[1] - a[0]) * x, c10 = a[2] + (a[3] - a[2]) * x, c01 = a[4] + (a[5] - a[4]) * x, c11 = a[6] + (a[7] - a[6]) * x, c0 = c00 + (c10 - c00) * y, c1 = c01 + (c11 - c01) * y; d[q] = c0 + (c1 - c0) * z;
    if (g) { g[3 * q] = (((a[1] - a[0]) * (1 - y) + (a[3] - a[2]) * y) * (1 - z) + ((a[5] - a[4]) * (1 - y) + (a[7] - a[6]) * y) * z) / h; g[3 * q + 1] = ((c10 - c00) * (1 - z) + (c11 - c01) * z) / h; g[3 * q + 2] = (c1 - c0) / h; }
  } });
}
void bm_upsample(int n, const float* parents, const int* pidx, const int* oct, float* out) {
  par_for(n, 0, 0, [&](int64_t from_, int64_t to_) { for (int i = (int)from_; i < to_; i++) upsample(parents + (size_t)pidx[i] * S3, oct[i], out + (size_t)i * S3); });
}
}
