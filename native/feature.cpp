// Feature-aware adaptive brickmap. Each brick holds 1..3 smooth channels and a combine rule, so sharp edges, corners and thin
// walls are reproduced exactly instead of being chased with ever finer voxels. Channels are 9^3 samples or, if linear, a plane.
#include "brep.h"
#include "combine.h"
#include <atomic>
#include <memory>
enum { S3 = 729 };
struct FNode { int level, i, j, k, parent, oct, op, ref[3]; float c[3], r; };  // ref >= 0: voxel channel, < 0: ~primitive index
struct FMap { std::vector<FNode> nodes; std::vector<float> vox; std::vector<Prim> prims; double evals = 0; };
struct Work { FNode n; float v[S3]; };
static inline double tri8(const float* v, double x, double y, double z) {
  int i = std::min(7, std::max(0, (int)x)), j = std::min(7, std::max(0, (int)y)), k = std::min(7, std::max(0, (int)z)); x -= i; y -= j; z -= k; const float* a = v + k * 81 + j * 9 + i;
  double c0 = (a[0] + (a[1] - a[0]) * x) * (1 - y) + (a[9] + (a[10] - a[9]) * x) * y, c1 = (a[81] + (a[82] - a[81]) * x) * (1 - y) + (a[90] + (a[91] - a[90]) * x) * y; return c0 + (c1 - c0) * z;
}
// Least-squares plane over the lattice (coordinates in cells from the brick centre). Returns max deviation.
static double fitPlane(const float* v, float* pl) {
  double s[4] = {}; int n = 0; for (int k = -4; k <= 4; k++) for (int j = -4; j <= 4; j++) for (int i = -4; i <= 4; i++, n++) { s[0] += i * (double)v[n]; s[1] += j * (double)v[n]; s[2] += k * (double)v[n]; s[3] += v[n]; }
  double g = 1.0 / (60 * 81), m = 0; for (int a = 0; a < 3; a++) pl[a] = (float)(s[a] * g); pl[3] = (float)(s[3] / S3); n = 0;
  for (int k = -4; k <= 4; k++) for (int j = -4; j <= 4; j++) for (int i = -4; i <= 4; i++, n++) m = std::max(m, std::fabs(pl[0] * i + pl[1] * j + pl[2] * k + pl[3] - (double)v[n])); return m;
}
extern "C" {
void* fb_build(void* hb, const double* org, double h0, const int* nb, int L, double tol, double alpha, int features) {
  const Brep& b = *(Brep*)hb; FMap* m = new FMap; int n0 = nb[0] * nb[1] * nb[2]; std::vector<std::unique_ptr<Work>> cur(n0), next; std::atomic<long> ev{0};
  auto origin = [&](const FNode& n, double h) { return V3{org[0] + 8 * h * n.i, org[1] + 8 * h * n.j, org[2] + 8 * h * n.k}; };
  par_for(n0, 1, 0, [&](int64_t from_, int64_t to_) { for (int q = (int)from_; q < to_; q++) { cur[q].reset(new Work); FNode& n = cur[q]->n; n = {0, q % nb[0], q / nb[0] % nb[1], q / nb[0] / nb[1], -1, 0, 0, {0, 0, 0}, {0, 0, 0}, 0}; V3 o = origin(n, h0); double pr = 1e300; for (int s = 0; s < S3; s++) { V3 p = {o.x + s % 9 * h0, o.y + s / 9 % 9 * h0, o.z + s / 81 * h0}; pr = b.query(p, s % 9 ? std::fabs(pr) + h0 * 1.001 : 1e300, true, nullptr, nullptr); cur[q]->v[s] = (float)pr; } } });
  ev += (long)n0 * S3; m->prims.resize(b.nf); std::vector<float> frad(b.nf, 0);  // blend radius if the face can be a fillet
  for (int f = 0; f < b.nf; f++) { const Surf& s = b.S[f]; const double* d = s.d; Prim& q = m->prims[f]; memset(&q, 0, sizeof q); q.t = -1; if (s.type > TORUS) continue; q.t = (float)s.type; V3 X = rd(d + 3), Y = rd(d + 6), n = cross(X, Y); double sg = b.orient[f]; for (int k = 0; k < 3; k++) q.o[k] = (float)(d[k] - org[k]);
    if (s.type == PLANE) { q.a[0] = (float)(n.x * sg); q.a[1] = (float)(n.y * sg); q.a[2] = (float)(n.z * sg); q.s = 1; continue; } if (dot(n, rd(d + 9)) < 0) sg = -sg; for (int k = 0; k < 3; k++) q.a[k] = (float)d[9 + k]; q.s = (float)sg; q.p1 = (float)d[12]; q.p2 = s.type >= TORUS || s.type == CONE ? (float)d[13] : 0;
    if (s.type != CONE && b.smoothAdj[f].size() >= 2) frad[f] = s.type == TORUS ? q.p2 : q.p1; }
  for (int l = 0; l <= L && !cur.empty(); l++) {
    double h = h0 / (1 << l), hh = h / 2; int cnt = (int)cur.size(), base = (int)m->nodes.size();
    struct Out { int prim[3] = {-1, -1, -1}; int K = 0; std::vector<float> ch; std::unique_ptr<Work> kid[8]; float pl[3][4]; bool isp[3]; }; std::vector<Out> out(cnt);
    par_for(cnt, 1, 0, [&](int64_t from_, int64_t to_) { for (int q = (int)from_; q < to_; q++) {
      Work& w = *cur[q]; Out& o = out[q]; V3 O = origin(w.n, h); static thread_local std::vector<float> F(17 * 17 * 17); static thread_local std::vector<int> FI(17 * 17 * 17); auto at = [&](int i, int j, int k) -> float& { return F[(k * 17 + j) * 17 + i]; };
      auto finish = [&](int K) { o.K = K; for (int c = 0; c < K; c++) o.isp[c] = o.prim[c] < 0 && fitPlane(&o.ch[c * S3], o.pl[c]) <= tol * 0.1; };
      int c0 = 4 * 81 + 4 * 9 + 4; bool near = std::fabs(w.v[c0]) <= 7.1 * h; std::vector<int> G[3]; int ng = features && near ? b.groups(O + V3{4 * h, 4 * h, 4 * h}, 4.0 * h * 1.0001, 3, G) : 0;  // -1: too many
      if (l == L && !features) { o.ch.assign(w.v, w.v + S3); finish(1); continue; }
      for (int k = 0; k < 17; k++) for (int j = 0; j < 17; j++) for (int i = 0; i < 17; i++) if (!((i | j | k) & 1)) at(i, j, k) = w.v[(k / 2) * 81 + (j / 2) * 9 + i / 2];
      long ne = 0; for (int k = 0; k < 17; k++) for (int j = 0; j < 17; j++) for (int i = 0; i < 17; i++) if ((i | j | k) & 1) { double bd = std::fabs(at(i & ~1, j & ~1, k & ~1)) + hh * ((i & 1) + (j & 1) + (k & 1)) * 1.001; if (i & 1 ? false : i > 0) bd = std::min(bd, std::fabs((double)at(i - 1, j, k)) + hh * 1.001); at(i, j, k) = (float)b.query({O.x + i * hh, O.y + j * hh, O.z + k * hh}, bd, true, nullptr, &FI[(k * 17 + j) * 17 + i]); ne++; }
      bool bad[8] = {}; int nbad = 0; double worst = 0;
      for (int k = 0; k < 17; k++) for (int j = 0; j < 17; j++) for (int i = 0; i < 17; i++) if ((i | j | k) & 1) { double f = at(i, j, k), e = std::fabs(tri8(w.v, i * .5, j * .5, k * .5) - f); worst = std::max(worst, e); if (e > tol + alpha * std::fabs(f)) for (int z = 0; z < 8; z++) if ((z & 1 ? i >= 8 : i <= 8) && (z & 2 ? j >= 8 : j <= 8) && (z & 4 ? k >= 8 : k <= 8)) bad[z] = true; }
      int fs[24], nf = near ? b.facesIn(O + V3{4 * h, 4 * h, 4 * h}, 4.0 * h * 1.0001, fs, 24) : 0; bool many = nf < 0; int nseen = nf < 0 ? 0 : nf;
      if (features && !many) for (int k = 0; k < 17 && !many; k++) for (int j = 0; j < 17 && !many; j++) for (int i = 0; i < 17; i++) if ((i | j | k) & 1) { int f = FI[(k * 17 + j) * 17 + i], a = 0; while (a < nseen && fs[a] != f) a++; if (a < nseen) continue; if (nseen == 24) { many = true; break; } fs[nseen++] = f; }
      // a face that crosses the brick but is nearest to no sample is a detail the lattice cannot see: keep refining towards it
      if (near && l < L) { bool un = nf < 0; if (!un) { char seen[24] = {}; for (int q2 = 0; q2 < 4913; q2++) { int k = q2 / 289, j = q2 / 17 % 17, i = q2 % 17; if (!((i | j | k) & 1)) continue; for (int a = 0; a < nf; a++) if (fs[a] == FI[q2]) seen[a] = 1; } for (int a = 0; a < nf; a++) if (!seen[a]) { un = true; for (int z = 0; z < 8; z++) { int g[24], n = b.facesIn(O + V3{(z & 1 ? 6 : 2) * h, (z & 2 ? 6 : 2) * h, (z & 4 ? 6 : 2) * h}, 2.0 * h * 1.0001, g, 24); for (int y = 0; y < n; y++) if (g[y] == fs[a]) bad[z] = true; } } }
        else for (int z = 0; z < 8; z++) { int g[24]; if (b.facesIn(O + V3{(z & 1 ? 6 : 2) * h, (z & 2 ? 6 : 2) * h, (z & 4 ? 6 : 2) * h}, 2.0 * h * 1.0001, g, 6) < 0) bad[z] = true; } }
      for (bool x : bad) nbad += x;
      if (nbad && features && !many && nseen <= 12) {
        // Exact local CSG: every face involved is analytic, constant-radius blends fold into the rule.
        bool all = true; for (int a = 0; a < nseen; a++) all &= m->prims[fs[a]].t >= 0; int Pf[3], K = 0; float rad = 0; bool done = false;
        auto tryset = [&](float r) {
          static thread_local std::vector<float> cm(3 * 4913); V3 nr[3]; double bv = 1e300; int bq = 0;
          for (int c = 0; c < K; c++) for (int q2 = 0; q2 < 4913; q2++) cm[c * 4913 + q2] = prim(m->prims[Pf[c]], O.x - org[0] + q2 % 17 * hh, O.y - org[1] + q2 / 17 % 17 * hh, O.z - org[2] + q2 / 289 * hh);
          for (int q2 = 0; q2 < 4913; q2++) { double x = 0; for (int c = 0; c < K; c++) x = std::max(x, (double)std::fabs(cm[c * 4913 + q2])); if (x < bv) { bv = x; bq = q2; } }
          V3 P0 = {O.x - org[0] + bq % 17 * hh, O.y - org[1] + bq / 17 % 17 * hh, O.z - org[2] + bq / 289 * hh}; double E = h * 0.25;
          for (int c = 0; c < K; c++) { const Prim& q = m->prims[Pf[c]]; nr[c] = unit(V3{(double)prim(q, P0.x + E, P0.y, P0.z) - prim(q, P0.x - E, P0.y, P0.z), (double)prim(q, P0.x, P0.y + E, P0.z) - prim(q, P0.x, P0.y - E, P0.z), (double)prim(q, P0.x, P0.y, P0.z + E) - prim(q, P0.x, P0.y, P0.z - E)}); }
          static const int PR[3][3] = {{0, 1, 2}, {1, 0, 2}, {2, 0, 1}};
          for (int op = K == 1 ? 0 : K == 2 ? 1 : 3; op <= (K == 1 ? 0 : K == 2 ? 2 : 6); op++) for (int p = 0; p < (op >= 5 ? 3 : 1); p++) {
            const int* P = PR[p]; auto cs = [&](int a, int b2) { return a >= K || b2 >= K ? 0.f : (float)dot(nr[P[a]], nr[P[b2]]); }; float c[3] = {cs(0, 1), cs(0, 2), cs(1, 2)}; bool ok = true;
            for (int q2 = 0; q2 < 4913 && ok; q2++) { float v[3]; for (int a = 0; a < 3; a++) v[a] = cm[(a < K ? P[a] : P[0]) * 4913 + q2]; double f = F[q2]; ok = std::fabs(combine(op, v, c, r) - f) <= tol * 0.5 + alpha * std::fabs(f); }
            if (ok) { w.n.op = op; memcpy(w.n.c, c, 12); w.n.r = r; o.K = K; for (int a = 0; a < K; a++) { o.prim[a] = Pf[P[a]]; o.isp[a] = false; } return true; } }
          return false; };
        if (all && nseen <= 3) { K = nseen; for (int a = 0; a < K; a++) Pf[a] = fs[a]; done = tryset(0); }
        if (!done) {  // remove blends, add the faces they are tangent to
          int pr[16], np = 0; bool ok = true, any = false; auto add = [&](int f) { for (int a = 0; a < np; a++) if (pr[a] == f) return; if (np < 16) pr[np++] = f; };
          for (int a = 0; a < nseen && ok; a++) { int f = fs[a]; float r = frad[f]; if (m->prims[f].t < 0) { ok = false; break; }
            bool bl = r > 0 && (!any || std::fabs(r - rad) < 1e-4f * rad); int prim_nb = 0; if (bl) for (int g : b.smoothAdj[f]) prim_nb += m->prims[g].t >= 0 && !(frad[g] > 0 && std::fabs(frad[g] - r) < 1e-4f * r); if (bl && m->prims[f].t == 3) prim_nb = 3;
            if (bl && prim_nb >= 2) { rad = r; any = true; if (m->prims[f].t != 3) for (int g : b.smoothAdj[f]) { if (!(frad[g] > 0 && std::fabs(frad[g] - r) < 1e-4f * r)) add(g); } else for (int g : b.smoothAdj[f]) for (int g2 : b.smoothAdj[g]) if (!(frad[g2] > 0 && std::fabs(frad[g2] - r) < 1e-4f * r)) add(g2); } else add(f); }
          if (ok && any && np <= 3) { for (int a = 0; a < np; a++) ok &= m->prims[pr[a]].t >= 0; if (ok) { K = np; for (int a = 0; a < K; a++) Pf[a] = pr[a]; done = tryset(rad); } }
        }
        if (done) { ev += ne; continue; }
      }
      if (nbad && features && ng >= 0) {
        // Channels: smooth groups crossing the brick (signed, tangent-extended), then the outside faces that are nearest somewhere
        // in the brick (one-signed). Tangent-connected outside faces share a channel.
        std::vector<float> ch(3 * S3); std::vector<int> set[3]; int K = 0; bool fail = false, done = false; bool ext[3] = {};
        auto eval = [&](int c) {
          static thread_local double tr[S3]; float* o2 = &ch[c * S3];
          for (int s = 0; s < S3; s++) { double bd = s % 9 ? tr[s - 1] : s % 81 ? tr[s - 9] : s ? tr[s - 81] : 1e300; double d = b.query({O.x + s % 9 * h, O.y + s / 9 % 9 * h, O.z + s / 81 * h}, bd + h * 1.001, true, nullptr, nullptr, nullptr, set[c].data(), (int)set[c].size(), &tr[s]); if (std::fabs(d) > 1e200) return false; o2[s] = (float)(ext[c] ? tr[s] : d); }
          ne += S3; return true; };
        for (int c = 0; c < ng && !fail; c++) { set[c] = G[c]; fail = !eval(c); } K = ng; static thread_local std::vector<float> cm(3 * 4913);
        auto mids = [&](int c) { for (int k = 0; k < 17; k++) for (int j = 0; j < 17; j++) for (int i = 0; i < 17; i++) cm[c * 4913 + (k * 17 + j) * 17 + i] = (float)tri8(&ch[c * S3], i * .5, j * .5, k * .5); };
        for (int c = 0; c < K && !fail; c++) mids(c);
        static const int PR[3][3] = {{0, 1, 2}, {1, 0, 2}, {2, 0, 1}}; double be = 1e300; int bop = -1, bp = 0; float bc[3] = {};
        auto fit = [&]() {  // try every rule for K channels
          V3 nr[3]; int bs = 0; double bv = 1e300; be = 1e300; bop = -1;
          for (int s = 0; s < S3; s++) { double x = 0; for (int c = 0; c < std::max(ng, 1); c++) x = std::max(x, (double)std::fabs(ch[c * S3 + s])); if (x < bv) { bv = x; bs = s; } }
          int bi = std::min(7, std::max(1, bs % 9)), bj = std::min(7, std::max(1, bs / 9 % 9)), bk = std::min(7, std::max(1, bs / 81)); for (int c = 0; c < K; c++) { const float* v = &ch[c * S3 + bk * 81 + bj * 9 + bi]; nr[c] = unit(V3{(double)v[1] - v[-1], (double)v[9] - v[-9], (double)v[81] - v[-81]}); }
          int o0 = K == 1 ? 0 : K == 2 ? 1 : 3, o1 = K == 1 ? 0 : K == 2 ? 2 : 6; if (ng == 0 && K > 1) o0 = o1 = w.v[0] < 0 ? 7 : 8;
          for (int op = o0; op <= o1; op++) for (int p = 0; p < (op == 5 || op == 6 ? 3 : 1); p++) {
            const int* P = PR[p]; auto cs = [&](int a, int b2) { return a >= K || b2 >= K || ext[P[a]] || ext[P[b2]] ? -1.f : (float)dot(nr[P[a]], nr[P[b2]]); }; float c[3] = {cs(0, 1), cs(0, 2), cs(1, 2)}; double e = 0, relax = alpha;
            for (int q2 = 0; q2 < 4913 && e < be; q2++) { float v[3]; for (int a = 0; a < 3; a++) v[a] = cm[(a < K ? P[a] : P[0]) * 4913 + q2]; double f = F[q2]; e = std::max(e, std::fabs(combine(op, v, c, 0) - f) - relax * std::fabs(f)); }
            if (e < be) { be = e; bop = op; bp = p; memcpy(bc, c, 12); } }
          return be <= tol; };
        auto absErr = [&]() { double e = 0; for (int q2 = 0; q2 < 4913; q2++) { float v[3]; for (int a = 0; a < 3; a++) v[a] = cm[(a < K ? PR[bp][a] : PR[bp][0]) * 4913 + q2]; e = std::max(e, (double)std::fabs(combine(bop, v, bc, 0) - F[q2])); } return e; };  // never worse than plain voxels
        if (!fail && K >= 2) done = fit();
        for (int round = 0; round < 6 && !fail && !done; round++) {  // add the outside face that is nearest at most of the badly explained samples
          int id[24], ct[24], n = 0; float sgs[24];
          for (int q2 = 0; q2 < 4913; q2++) { int k = q2 / 289, j = q2 / 17 % 17, i = q2 % 17; if (!((i | j | k) & 1)) continue; double f = std::fabs(F[q2]), m = 1e300; for (int c = 0; c < K; c++) m = std::min(m, (double)std::fabs(cm[c * 4913 + q2])); if (m <= f + tol + alpha * f) continue; bool in = false; for (int c = 0; c < K; c++) for (int x : set[c]) in |= x == FI[q2]; if (in) continue;
            int a = 0; while (a < n && id[a] != FI[q2]) a++; if (a == n) { if (n == 24) continue; id[n] = FI[q2]; sgs[n] = F[q2] < 0 ? -1.f : 1.f; ct[n++] = 0; } ct[a]++; }
          if (!n) break; int a = std::max_element(ct, ct + n) - ct, f = id[a], c = -1;
          for (int x = ng; x < K && c < 0; x++) for (int y : set[x]) if (std::find(b.smoothAdj[y].begin(), b.smoothAdj[y].end(), f) != b.smoothAdj[y].end()) { c = x; break; }
          if (c < 0) { if (K == 3) break; c = K++; ext[c] = true; } set[c].push_back(f); if (!eval(c)) { fail = true; break; }
          for (int s = 0; s < S3; s++) ch[c * S3 + s] *= sgs[a]; mids(c); if (K >= 2 || ng == 0) done = fit();
        }
        if (!fail && bop >= 0 && (done || (l == L && K >= 2 && absErr() < worst))) { w.n.op = bop; memcpy(w.n.c, bc, 12); o.ch.resize(K * S3); for (int a = 0; a < K; a++) { int c = PR[bp][a]; memcpy(&o.ch[a * S3], &ch[c * S3], S3 * 4); if (set[c].size() == 1 && m->prims[set[c][0]].t >= 0) { double e = 0; const Prim& q3 = m->prims[set[c][0]]; for (int s = 0; s < S3 && e <= tol * 0.1; s++) e = std::max(e, std::fabs((double)prim(q3, O.x - org[0] + s % 9 * h, O.y - org[1] + s / 9 % 9 * h, O.z - org[2] + s / 81 * h) - ch[c * S3 + s])); if (e <= tol * 0.1) o.prim[a] = set[c][0]; } } finish(K); ev += ne; continue; }
      }
      ev += ne; w.n.op = 0; w.n.c[0] = w.n.c[1] = w.n.c[2] = 0; o.ch.assign(w.v, w.v + S3); finish(1);
      if (l < L && nbad) for (int z = 0; z < 8; z++) if (bad[z]) { auto& kd = o.kid[z]; kd.reset(new Work); kd->n = {l + 1, w.n.i * 2 + (z & 1), w.n.j * 2 + (z >> 1 & 1), w.n.k * 2 + (z >> 2 & 1), base + q, z, 0, {0, 0, 0}, {0, 0, 0}, 0}; int a = (z & 1) * 8, bb = (z >> 1 & 1) * 8, c = (z >> 2 & 1) * 8; for (int s = 0; s < S3; s++) kd->v[s] = at(a + s % 9, bb + s / 9 % 9, c + s / 81); }
    } });
    next.clear();
    for (int q = 0; q < cnt; q++) { FNode n = cur[q]->n; Out& o = out[q]; for (int c = 0; c < 3; c++) n.ref[c] = INT32_MIN; for (int c = 0; c < o.K; c++) {
        if (o.prim[c] >= 0) n.ref[c] = ~o.prim[c];
        else if (o.isp[c]) { const float* p = o.pl[c]; Prim q; memset(&q, 0, sizeof q); q.s = 1; double g[3] = {p[0] / h, p[1] / h, p[2] / h}, cc[3] = {8 * h * n.i + 4 * h, 8 * h * n.j + 4 * h, 8 * h * n.k + 4 * h}, l2 = g[0] * g[0] + g[1] * g[1] + g[2] * g[2]; for (int k = 0; k < 3; k++) { q.a[k] = (float)g[k]; q.o[k] = (float)(cc[k] - (l2 > 0 ? p[3] * g[k] / l2 : 0)); } n.ref[c] = ~(int)m->prims.size(); m->prims.push_back(q); }
        else { n.ref[c] = (int)(m->vox.size() / S3); m->vox.insert(m->vox.end(), &o.ch[c * S3], &o.ch[c * S3] + S3); } }
      m->nodes.push_back(n); for (auto& k : o.kid) if (k) next.push_back(std::move(k)); }
    cur.swap(next);
  }
  m->evals = ev; return m;
}
void fb_size(void* h, int64_t* s) { FMap* m = (FMap*)h; s[0] = m->nodes.size(); s[1] = m->vox.size() / S3; s[2] = m->prims.size(); s[3] = (int64_t)m->evals; }
void fb_get(void* h, void* n, float* v, float* p) { FMap* m = (FMap*)h; memcpy(n, m->nodes.data(), m->nodes.size() * sizeof(FNode)); if (m->vox.size()) memcpy(v, m->vox.data(), m->vox.size() * 4); memcpy(p, m->prims.data(), m->prims.size() * sizeof(Prim)); }
void fb_free(void* h) { delete (FMap*)h; }
void fb_index(const int* nb, int L, int n, const FNode* N, int* idx) {
  int64_t X = (int64_t)nb[0] << L, Y = (int64_t)nb[1] << L;
  for (int q = 0; q < n; q++) { int s = L - N[q].level, w = 1 << s; for (int64_t k = (int64_t)N[q].k << s, kk = k + w; k < kk; k++) for (int64_t j = (int64_t)N[q].j << s, jj = j + w; j < jj; j++) std::fill_n(idx + (k * Y + j) * X + ((int64_t)N[q].i << s), w, q); }
}
void fb_sample(const double* org, double h0, const int* nb, int L, const FNode* N, const float* vox, const Prim* pl, const int* idx, int64_t n, const double* P, double* d, double* g) {
  int64_t D[3] = {(int64_t)nb[0] << L, (int64_t)nb[1] << L, (int64_t)nb[2] << L}; double hb = 8 * h0 / (1 << L);
  par_for(n, 2048, 0, [&](int64_t from_, int64_t to_) { for (int64_t q = (int64_t)from_; q < to_; q++) {
    double p[3]; int64_t c[3]; for (int k = 0; k < 3; k++) { p[k] = P[3 * q + k] - org[k]; c[k] = std::min(D[k] - 1, std::max<int64_t>(0, (int64_t)std::floor(p[k] / hb))); }
    const FNode& t = N[idx[(c[2] * D[1] + c[1]) * D[0] + c[0]]]; double h = h0 / (1 << t.level), u[3] = {p[0] / h - 8.0 * t.i, p[1] / h - 8.0 * t.j, p[2] / h - 8.0 * t.k};
    auto f = [&](const double* u) { float v[3] = {0, 0, 0}; for (int a = 0; a < 3; a++) { int r = t.ref[a]; if (r == INT32_MIN) { v[a] = v[0]; continue; } if (r >= 0) v[a] = (float)tri8(vox + (size_t)r * S3, u[0], u[1], u[2]); else v[a] = prim(pl[~r], u[0] * h + 8 * h * t.i, u[1] * h + 8 * h * t.j, u[2] * h + 8 * h * t.k); } return (double)combine(t.op, v, t.c, t.r); };
    d[q] = f(u); if (g) for (int k = 0; k < 3; k++) { double e = 0.02, a[3] = {u[0], u[1], u[2]}, b[3] = {u[0], u[1], u[2]}; a[k] += e; b[k] -= e; g[3 * q + k] = (f(a) - f(b)) / (2 * e * h); }
  } });
}
}
extern "C" int bs_groups(void* hb, const double* c, double r) { std::vector<int> G[8]; return ((Brep*)hb)->groups(rd(c), r, 8, G); }
extern "C" void fb_combine(int64_t n, const int* op, const float* v, const float* c, float* o) {
  par_for(n, 0, 0, [&](int64_t from_, int64_t to_) { for (int64_t i = (int64_t)from_; i < to_; i++) o[i] = combine(op[i], v + 3 * i, c + 4 * i, c[4 * i + 3]); });
}
extern "C" void fb_prim(int64_t n, const Prim* P, const int* id, const FNode* N, double h0, float* o) {
  par_for(n, 0, 0, [&](int64_t from_, int64_t to_) { for (int64_t q = (int64_t)from_; q < to_; q++) { double h = h0 / (1 << N[q].level); for (int s = 0; s < S3; s++) o[q * S3 + s] = prim(P[id[q]], (8 * N[q].i + s % 9) * h, (8 * N[q].j + s / 9 % 9) * h, (8 * N[q].k + s / 81) * h); } });
}
// Value of given nodes at given positions (relative to the map origin).
extern "C" void fb_eval(int64_t n, const FNode* N, const float* vox, const Prim* pl, double h0, const int* node, const double* P, float* o) {
  par_for(n, 0, 0, [&](int64_t from_, int64_t to_) { for (int64_t q = (int64_t)from_; q < to_; q++) {
    const FNode& t = N[node[q]]; double h = h0 / (1 << t.level); const double* p = P + 3 * q; float v[3] = {0, 0, 0};
    for (int a = 0; a < 3; a++) { int r = t.ref[a]; v[a] = r == INT32_MIN ? v[0] : r >= 0 ? (float)tri8(vox + (size_t)r * S3, p[0] / h - 8.0 * t.i, p[1] / h - 8.0 * t.j, p[2] / h - 8.0 * t.k) : prim(pl[~r], p[0], p[1], p[2]); }
    o[q] = combine(t.op, v, t.c, t.r);
  } });
}

// the same signature as bs_query, for evaluators that take a distance function
struct FView { double org[3], h0; int nb[3], L; const FNode* N; const float* vox; const Prim* pl; const int* idx; };
extern "C" void fb_query(void* h, int64_t n, const double* P, double* d, double*, int*, double*, int, int) { auto& v = *(FView*)h; fb_sample(v.org, v.h0, v.nb, v.L, v.N, v.vox, v.pl, v.idx, n, P, d, nullptr); }
