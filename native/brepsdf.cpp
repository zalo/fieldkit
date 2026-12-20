#include "brep.h"
#include <random>
extern "C" {
void* bs_create(int nf, const int* st, const int64_t* so, const double* sd, const int* orient, const double* uv, const int* solid, int nc, const int* ct, const int64_t* co, const double* cd, const double* cr,
                int nv, const double* V, int nt, const int* T, const int* TF, const double* tuv, const int* TC, const double* tct, const int* vco, const int* vcc, const double* vct, double diag) {
  Brep* b = new Brep; b->nf = nf; b->diag = diag; b->sdata.assign(sd, sd + so[nf]); b->orient.assign(orient, orient + nf); b->solid.assign(solid, solid + nf); b->uvb.assign(uv, uv + 4 * nf); b->cdata.assign(cd, cd + co[nc]); b->crng.assign(cr, cr + 2 * nc);
  for (int i = 0; i < nf; i++) b->S.push_back({st[i], b->sdata.data() + so[i]}); for (int i = 0; i < nc; i++) b->C.push_back({ct[i], b->cdata.data() + co[i]});
  b->V.assign(V, V + 3 * nv); b->T.assign(T, T + 3 * nt); b->TF.assign(TF, TF + nt); b->tuv.assign(tuv, tuv + 6 * nt); b->TC.assign(TC, TC + 3 * nt); b->tct.assign(tct, tct + 6 * nt); b->vco.assign(vco, vco + nv + 1); b->vcc.assign(vcc, vcc + vco[nv]); b->vct.assign(vct, vct + vco[nv]); b->build(); return b;
}
void bs_free(void* h) { delete (Brep*)h; }
double bs_delta(void* h) { return ((Brep*)h)->delta; }
void bs_query(void* h, int64_t n, const double* p, double* d, double* g, int* f, double* q, int exact, int threads) {
  const Brep& b = *(Brep*)h;
  par_for(n, 256, threads, [&](int64_t from_, int64_t to_) { for (int64_t i = (int64_t)from_; i < to_; i++) { V3 gr, cp; int fc; d[i] = b.query(rd(p + 3 * i), 1e300, exact, &gr, &fc, &cp); if (g) memcpy(g + 3 * i, &gr, 24); if (f) f[i] = fc; if (q) memcpy(q + 3 * i, &cp, 24); } });
}
// Area-weighted points on the exact surface, with exact outward normals.
void bs_sample(void* h, int64_t n, uint64_t seed, double* P, double* N, int* F) {
  const Brep& b = *(Brep*)h; std::vector<double> cdf(b.nt); double s = 0; for (int i = 0; i < b.nt; i++) { V3 a = b.vert(b.T[3 * i]); s += len(cross(b.vert(b.T[3 * i + 1]) - a, b.vert(b.T[3 * i + 2]) - a)); cdf[i] = s; }
  std::mt19937_64 r(seed); std::uniform_real_distribution<double> U(0, 1);
  for (int64_t i = 0; i < n; i++) { int t = std::min<int>(b.nt - 1, std::lower_bound(cdf.begin(), cdf.end(), U(r) * s) - cdf.begin()); double x = std::sqrt(U(r)), y = U(r), w[3] = {1 - x, x * (1 - y), x * y}, u = 0, v = 0; for (int k = 0; k < 3; k++) { u += w[k] * b.tuv[6 * t + 2 * k]; v += w[k] * b.tuv[6 * t + 2 * k + 1]; }
    V3 q, a, c, xx, yy, zz; b.S[b.TF[t]].eval(u, v, q, a, c, xx, yy, zz); V3 nn = b.faceNormalAt(t, w); memcpy(P + 3 * i, &q, 24); memcpy(N + 3 * i, &nn, 24); if (F) F[i] = b.TF[t]; }
}
// Max distance between seed-mesh nodes and the exact surface at their uv: sanity check of the flattening.
double bs_check(void* h) { const Brep& b = *(Brep*)h; double m = 0; for (int i = 0; i < b.nt; i++) for (int k = 0; k < 3; k++) { V3 q, a, c, x, y, z; b.S[b.TF[i]].eval(b.tuv[6 * i + 2 * k], b.tuv[6 * i + 2 * k + 1], q, a, c, x, y, z); m = std::max(m, len(q - b.vert(b.T[3 * i + k]))); } return m; }
}
