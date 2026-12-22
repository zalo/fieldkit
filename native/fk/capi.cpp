// C API shared by the Python binding (ctypes) and the web build (WASM).
#include "tmf.h"
#include "sample.h"
#include "solve.h"
#include "relax.h"
#include "prism.h"
#include "flip.h"
#include "slice.h"
#include "simplify.h"
#include "step.h"
#include "flow.h"
#include "phasor.h"
#include "cells.h"
using namespace fk;
#ifdef __wasm__
extern "C" int __cxa_thread_atexit(void (*)(void*), void*, void*) { return 0; }   // one thread that never ends
#define API extern "C" __attribute__((visibility("default"), used))
#else
#define API extern "C" __attribute__((visibility("default")))
#endif
#ifndef FIELDKIT_CORE   // both come from python/fieldkit/_version.py, see native/make.py
#define FIELDKIT_CORE 0
#define FIELDKIT_VERSION "unknown"
#endif
API int fk_core() { return FIELDKIT_CORE; }
API const char* fk_version() { return FIELDKIT_VERSION; }
struct Blob { std::vector<u8> d; };
API const char* fk_error() { static thread_local str last; last = err(); err().clear(); return last.c_str(); }
API void* fk_alloc(size_t n) { return malloc(n ? n : 1); }
API void fk_dealloc(void* p) { free(p); }

// 3MF bytes -> document
API Doc* fk_read(const u8* d, u64 n) { err().clear(); auto* D = new Doc; ZipReader z; Reader r{*D, z}; if (!z.open(d, n) || !r.package()) { fail(""); delete D; return nullptr; } D->j.dump(D->text); D->j = Json(); return D; }
API const char* fk_doc_json(Doc* D, u64* n) { *n = D->text.size(); return D->text.data(); }
API int fk_doc_buffers(Doc* D) { return (int)D->bufs.size(); }
API const u8* fk_doc_buffer(Doc* D, int i, u64* n, int* type) { *n = D->bufs[i].d.size(); *type = D->bufs[i].type; return D->bufs[i].d.data(); }
API void fk_doc_free(Doc* D) { delete D; }

// document -> 3MF bytes
API Blob* fk_write(const char* j, u64 n, int nb, const u8* const* p, const u64* len, int level) {
  err().clear(); Json J; if (!Json::parse(sv(j, n), J)) return nullptr; std::vector<BufView> b; for (int i = 0; i < nb; i++) b.push_back({p[i], len[i]}); ZipWriter z(level); Writer w{J, b, {}, {}}; if (!w.package(z)) { fail(""); return nullptr; } return new Blob{std::move(z.out)};
}
API const u8* fk_blob(Blob* b, u64* n) { *n = b->d.size(); return b->d.data(); }
API void fk_blob_free(Blob* b) { delete b; }
// SHA-256 of some byte ranges in a row, as 64 hexadecimal characters
API void fk_sha256(int nb, const u8* const* p, const u64* len, char* out) { std::vector<std::pair<const u8*, size_t>> v; for (int i = 0; i < nb; i++) v.push_back({p[i], (size_t)len[i]}); str s = sha256(v); memcpy(out, s.data(), 64); }
API int fk_threads() { return threads(); }

// --- evaluation
#include "graph.h"
#include "gpu.h"
#include "render.h"
API Leaves* fk_leaves_new() { return new Leaves; }
API void fk_leaves_free(Leaves* l) { delete l; }
API int fk_leaves_has(Leaves* L, const char* part, int key) { return L->own.count({part, key}); }
API void fk_leaves_drop(Leaves* L) { L->own.clear(); L->box.clear(); }
// standalone sources, so that one imported part can serve many documents: kind 0 mesh, 1 unsigned mesh
using Shared = std::shared_ptr<Leaf>;
API Shared* fk_leaf_mesh(const float* V, int nv, const u32* T, int nt, int sign) { return new Shared(std::make_shared<MeshLeaf>(V, nv, T, nt, sign)); }
API Shared* fk_leaf_beams(const float* V, const u32* E, int n, const float* R, const u8* caps) { return new Shared(std::make_shared<BeamLeaf>(V, E, n, R, caps)); }
API Shared* fk_leaf_query(void* query, void* handle) { return new Shared(std::make_shared<BrepLeaf>((BrepLeaf::Q)query, handle)); }
API Shared* fk_leaf_boxed(Shared* in, Shared* out, const float* box) { auto l = std::make_shared<BoxedLeaf>(); l->in = *in; l->out = *out; l->a = {box[0], box[1], box[2]}; l->b = {box[3], box[4], box[5]}; return new Shared(l); }
API void fk_leaf_eval(Shared* s, u64 n, const float* p, float* r) { parallel((n + BATCH - 1) / BATCH, [&](size_t c, int) { float x[BATCH], y[BATCH], z[BATCH]; u64 o = c * BATCH; int k = (int)std::min<u64>(BATCH, n - o); for (int i = 0; i < k; i++) { x[i] = p[3 * (o + i)]; y[i] = p[3 * (o + i) + 1]; z[i] = p[3 * (o + i) + 2]; } (*s)->eval(x, y, z, r + o, k, 0); }); }
API void fk_leaf_free(Shared* s) { delete s; }
API void fk_leaves_put(Leaves* L, const char* part, int key, Shared* s) { L->own[{part, key}] = *s; }
static void setBox(Leaves* L, const char* part, int id, const float* V, int nv) { F3 a{INFINITY, INFINITY, INFINITY}, b{-INFINITY, -INFINITY, -INFINITY}; for (int i = 0; i < nv; i++) { F3 p{V[3 * i], V[3 * i + 1], V[3 * i + 2]}; a = lo(a, p); b = hi(b, p); } if (nv) L->box[{part, id}] = {a, b}; }
API void fk_leaves_mesh(Leaves* L, const char* part, int id, const float* V, int nv, const u32* T, int nt, int kinds) { setBox(L, part, id, V, nv); if (kinds & 1 && nt) L->own[{part, id * 4}] = std::make_shared<MeshLeaf>(V, nv, T, nt, true); if (kinds & 2 && nt) L->own[{part, id * 4 + 1}] = std::make_shared<MeshLeaf>(V, nv, T, nt, false); }
API void fk_leaves_beams(Leaves* L, const char* part, int id, const float* V, int nv, const u32* E, int n, const float* R, const u8* caps) { if (!L->box.count({part, id})) setBox(L, part, id, V, nv); L->own[{part, id * 4 + 2}] = std::make_shared<BeamLeaf>(V, E, n, R, caps); }
API void fk_leaves_image(Leaves* L, const char* part, int id, int w, int h, int d, int ch, const float* v, int nearest, int tu, int tv, int tw, double offset, double scale) { auto p = std::make_shared<ImageLeaf>(); p->w = w; p->h = h; p->d = d; p->ch = ch; p->v.f.assign(v, v + (size_t)w * h * d * ch); p->nearest = nearest; p->tile[0] = tu; p->tile[1] = tv; p->tile[2] = tw; p->off = (float)offset; p->scale = (float)scale; p->prepare(); L->own[{part, id * 4 + 3}] = std::move(p); }

// doc, p, len: the document and its buffers; what: see Compiler::compile. The leaves must outlive the tape.
API Tape* fk_compile(const char* doc, u64 n, const char* what, u64 m, Leaves* L, int nb, const u8* const* p, const u64* len) { err().clear(); Json D, W; if (!Json::parse(sv(doc, n), D) || !Json::parse(sv(what, m), W)) return nullptr; std::vector<View> b; for (int i = 0; i < nb; i++) b.push_back({p[i], len[i]}); Compiler c(D, *L, b); auto* t = new Tape; if (!c.compile(W, *t)) { fail(""); delete t; return nullptr; } return t; }
API void fk_tape_free(Tape* t) { delete t; }
API Blob* fk_tape_info(Tape* t) { Json j = Json::obj(), p = Json::arr(); for (auto& q : t->params) { Json k = Json::obj(); k.set("name", q.name); k.set("tag", q.tag); k.set("value", q.value); k.set("used", q.ins >= 0); p.push(std::move(k)); } j.set("params", std::move(p)); j.set("inputs", t->inputs); j.set("outputs", t->out.size()); j.set("ops", t->ins.size()); j.set("leaves", t->leaves.size()); str s; j.dump(s); return new Blob{std::vector<u8>(s.begin(), s.end())}; }
API void fk_tape_param(Tape* t, int i, double v) { auto& p = t->params[i]; p.value = v; if (p.ins >= 0) t->ins[p.ins].k = v; }
API Blob* fk_tape_wgsl(Tape* t, const char* name) { str s = wgsl(*t, name); return new Blob{std::vector<u8>(s.begin(), s.end())}; }
// in: n rows of t->inputs values; out: n rows of the outputs
API void fk_tape_eval(Tape* t, u64 n, const float* in, float* out) {
  Prog g; g.build(*t); int ni = t->inputs, no = (int)t->out.size(); std::vector<std::vector<float>> mem(threads()), buf(threads()); const u64 K = 4096;
  parallel((n + K - 1) / K, [&](size_t c, int w) { auto& b = buf[w]; b.resize((ni + no) * BATCH); std::vector<const float*> I(ni); std::vector<float*> O(no); for (int i = 0; i < ni; i++) I[i] = &b[i * BATCH]; for (int i = 0; i < no; i++) O[i] = &b[(ni + i) * BATCH]; for (u64 s = c * K, e = std::min(n, s + K); s < e; s += BATCH) { int k = (int)std::min<u64>(BATCH, e - s); for (int j = 0; j < k; j++) for (int i = 0; i < ni; i++) b[i * BATCH + j] = in[(s + j) * ni + i]; g.run(I.data(), O.data(), k, mem[w]); for (int j = 0; j < k; j++) for (int i = 0; i < no; i++) out[(s + j) * no + i] = O[i][j]; } });
}
// Shrinks box (lo, hi) to the region where the field can be negative, never cutting into it. 0 when it is empty.
// Each side is searched separately, always splitting the outermost box that interval bounds cannot rule out.
static int bounds(const Tape* t, float* box, float tol, int budget) {
  struct R { double b[6]; std::shared_ptr<Tape> t; }; auto full = std::make_shared<Tape>(*t); std::atomic<bool> empty{false}; double res[6];
  parallel(6, [&](size_t side, int) {
    int ax = side % 3; double sg = side < 3 ? 1 : -1; auto key = [&](const R& r) { return sg * r.b[side]; }; auto cmp = [&](const R& a, const R& b) { return key(a) > key(b); }; std::vector<R> q(1); for (int i = 0; i < 6; i++) q[0].b[i] = box[i]; q[0].t = full; std::vector<Iv> v; std::vector<u8> pk; res[side] = box[side];
    for (int n = 0;; n++) {
      if (q.empty()) { empty = true; return; } std::pop_heap(q.begin(), q.end(), cmp); R r = std::move(q.back()); q.pop_back(); res[side] = r.b[side]; if (n >= budget) return;
      Iv in[3] = {{r.b[0], r.b[3]}, {r.b[1], r.b[4]}, {r.b[2], r.b[5]}}; intervals(*r.t, in, v, pk); if (v[r.t->out[0]].lo > 0) continue; int w = 0; double e[3]; for (int k = 0; k < 3; k++) { e[k] = r.b[k + 3] - r.b[k]; if (e[k] > e[w] * 1.0001) w = k; } if (e[ax] > tol && e[ax] >= e[w] * .5) w = ax; if (e[ax] <= tol && e[w] <= tol) return;
      for (u8 c : pk) if (c) { auto s = std::make_shared<Tape>(); specialize(*r.t, pk, *s); r.t = s; break; } double m = (r.b[w] + r.b[w + 3]) / 2; R o = r; r.b[w + 3] = m; o.b[w] = m; q.push_back(std::move(r)); std::push_heap(q.begin(), q.end(), cmp); q.push_back(std::move(o)); std::push_heap(q.begin(), q.end(), cmp);
    }
  });
  if (empty) return 0; for (int i = 0; i < 6; i++) box[i] = (float)res[i]; return 1;
}
API int fk_tape_bounds(Tape* t, float* box, float tol, int budget) { return bounds(t, box, tol, budget); }
// The same for every value of the parameters between lo[i] and hi[i], in the order of fk_tape_info
static Tape ranged(const Tape* t, const double* lo, const double* hi) { Tape r = *t; r.ranged = true; for (size_t i = 0; i < r.params.size(); i++) { r.params[i].lo = std::min(lo[i], hi[i]); r.params[i].hi = std::max(lo[i], hi[i]); } return r; }
API int fk_tape_bounds_over(Tape* t, const double* lo, const double* hi, float* box, float tol, int budget) { Tape r = ranged(t, lo, hi); return bounds(&r, box, tol, budget); }
// For WebGPU: shader code and a description of the sources as JSON; the sources as 32-bit words that start with the offset of each; and the box
// at which each source is evaluated when the field is evaluated within `box` (6 numbers per source, low corner above high corner when unused)
API Blob* fk_tape_gpu(Tape* t) { err().clear(); Json j; if (!gpu(*t, j)) return nullptr; str s; j.dump(s); return new Blob{std::vector<u8>(s.begin(), s.end())}; }
API Blob* fk_tape_sources(Tape* t) { std::vector<u32> w(t->leaves.size() + 1); for (size_t i = 0; i < t->leaves.size(); i++) { w[i] = (u32)w.size(); if (!t->leaves[i]->pack(w)) { fail("this source cannot be evaluated on the GPU"); return nullptr; } } auto* b = new Blob; b->d.resize(w.size() * 4); memcpy(b->d.data(), w.data(), b->d.size()); return b; }
API void fk_tape_reach(Tape* t, const double* lo, const double* hi, const float* box, float* out) {
  Tape r = ranged(t, lo, hi); for (size_t i = 0; i < r.leaves.size(); i++) for (int k = 0; k < 6; k++) out[6 * i + k] = k < 3 ? INFINITY : -INFINITY; std::vector<Iv> v; std::vector<u8> pk; Iv in[3] = {{box[0], box[3]}, {box[1], box[4]}, {box[2], box[5]}}; intervals(r, in, v, pk);
  for (auto& q : r.ins) if (q.op == LEAF) { float* o = out + 6 * (size_t)q.k; int a[3] = {q.a, q.b, q.c}; for (int k = 0; k < 3; k++) { o[k] = std::min(o[k], (float)v[a[k]].lo); o[3 + k] = std::max(o[3 + k], (float)v[a[k]].hi); } }
}
// volume, area, centroid and inertia about the centroid (xx yy zz xy yz zx) of a closed mesh of unit density, then its box: 17 numbers
API void fk_mass(const float* V, const u32* T, u64 nt, double* out) {
  const F3* v = (const F3*)V; F3 o = nt ? v[T[0]] : F3{0, 0, 0}; const u64 K = 8192, nc = (nt + K - 1) / K; std::vector<std::array<double, 17>> part(nc);
  parallel(nc, [&](size_t c, int) { auto& s = part[c]; s.fill(0); for (int k = 0; k < 3; k++) { s[11 + k] = INFINITY; s[14 + k] = -INFINITY; } for (u64 t = c * K, e = std::min(nt, t + K); t < e; t++) { double p[3][3]; for (int k = 0; k < 3; k++) { F3 q = v[T[3 * t + k]]; double g[3] = {q.x, q.y, q.z}, b[3] = {o.x, o.y, o.z}; for (int j = 0; j < 3; j++) { p[k][j] = g[j] - b[j]; s[11 + j] = std::min(s[11 + j], g[j]); s[14 + j] = std::max(s[14 + j], g[j]); } } double a[3], b[3]; for (int j = 0; j < 3; j++) { a[j] = p[1][j] - p[0][j]; b[j] = p[2][j] - p[0][j]; } double n[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}, d = p[0][0] * n[0] + p[0][1] * n[1] + p[0][2] * n[2]; s[0] += d / 6; s[1] += std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]) / 2; for (int j = 0; j < 3; j++) { s[2 + j] += d * (p[0][j] + p[1][j] + p[2][j]) / 24; int l = (j + 1) % 3; double q = 0, r = 0, sj = p[0][j] + p[1][j] + p[2][j], sl = p[0][l] + p[1][l] + p[2][l]; for (int k = 0; k < 3; k++) { q += p[k][j] * p[k][j]; r += p[k][j] * p[k][l]; } s[5 + j] += d * (q + sj * sj) / 120; s[8 + j] += d * (r + sj * sl) / 120; } } });
  std::array<double, 17> s{}; for (int k = 0; k < 3; k++) { s[11 + k] = INFINITY; s[14 + k] = -INFINITY; } for (auto& q : part) { for (int k = 0; k < 11; k++) s[k] += q[k]; for (int k = 0; k < 3; k++) { s[11 + k] = std::min(s[11 + k], q[11 + k]); s[14 + k] = std::max(s[14 + k], q[14 + k]); } }
  double V0 = s[0] ? s[0] : 1, c[3] = {s[2] / V0, s[3] / V0, s[4] / V0}, m[3], x[3]; for (int k = 0; k < 3; k++) { m[k] = s[5 + k] - s[0] * c[k] * c[k]; x[k] = s[8 + k] - s[0] * c[k] * c[(k + 1) % 3]; }
  out[0] = s[0]; out[1] = s[1]; out[2] = o.x + c[0]; out[3] = o.y + c[1]; out[4] = o.z + c[2]; out[5] = m[1] + m[2]; out[6] = m[0] + m[2]; out[7] = m[0] + m[1]; for (int k = 0; k < 3; k++) out[8 + k] = -x[k]; for (int k = 11; k < 17; k++) out[k] = s[k];
}
API Surface* fk_surface(Tape* t, const float* lo3, const float* hi3, float h, int sharp) { err().clear(); auto* s = new Surface; if (t->inputs != 3 || t->out.empty()) { fail("only a function of position can be meshed"); delete s; return nullptr; } Tape one = *t, p; one.out.resize(1); prune(one, nullptr, p); if (!surface(p, {lo3[0], lo3[1], lo3[2]}, {hi3[0], hi3[1], hi3[2]}, h, sharp, *s)) { delete s; return nullptr; } return s; }
API const float* fk_surface_verts(Surface* s, u64* n) { *n = s->v.size(); return (const float*)s->v.data(); }
API const u32* fk_surface_tris(Surface* s, u64* n) { *n = s->t.size() / 3; return s->t.data(); }
// fewer triangles in place, without a copy of the mesh
API void fk_surface_simplify(Surface* s, float tol) { simplify(s->v, s->t, tol); }
API double fk_surface_samples(Surface* s) { return (double)s->samples; }
API Surface* fk_simplify(const float* v, u64 nv, const u32* t, u64 nt, float tol) { auto* s = new Surface; s->v.assign((const F3*)v, (const F3*)v + nv); s->t.assign(t, t + 3 * nt); if (tol > 0) simplify(s->v, s->t, tol); return s; }
// The separate solids of a closed mesh, largest first; hollows, solids smaller than `least` and specks below a millionth of the largest do not count. out, up to cap times: volume, centre, box (10 numbers). label: number of the solid of each vertex, or -1. crumbs: how many solids are smaller than `least`, without the dust of rounding; a wall thinner than the cells leaves thousands. All three may be null.
API u64 fk_shells(const float* v, u64 nv, const u32* t, u64 nt, double least, u32* label, double* out, u64 cap, u64* crumbs) {
  std::vector<u32> up(nv); for (u64 i = 0; i < nv; i++) up[i] = (u32)i; auto root = [&](u32 i) { while (up[i] != i) i = up[i] = up[up[i]]; return i; }; for (u64 i = 0; i < 3 * nt; i += 3) for (int k = 1; k < 3; k++) { u32 a = root(t[i]), b = root(t[i + k]); if (a != b) up[std::max(a, b)] = std::min(a, b); }
  std::vector<double> w(nv, 0.); auto six = [&](const float* a, const float* b, const float* c) { return (double)a[0] * ((double)b[1] * c[2] - (double)b[2] * c[1]) + (double)a[1] * ((double)b[2] * c[0] - (double)b[0] * c[2]) + (double)a[2] * ((double)b[0] * c[1] - (double)b[1] * c[0]); };
  for (u64 i = 0; i < 3 * nt; i += 3) w[root(t[i])] += six(v + 3 * (u64)t[i], v + 3 * (u64)t[i + 1], v + 3 * (u64)t[i + 2]);
  double most = 0; for (double x : w) most = std::max(most, x); std::vector<u32> top; for (u64 i = 0; i < nv; i++) if (w[i] == most || w[i] > std::max(1e-6 * most, 6 * least)) top.push_back((u32)i);
  if (crumbs) { *crumbs = 0; for (double x : w) *crumbs += x > std::max(1e-9 * most, 6e-3 * least) && x <= 6 * least; }
  if (!label && !out) return top.size();
  std::sort(top.begin(), top.end(), [&](u32 a, u32 b) { return w[a] > w[b]; }); std::vector<u32> of(nv, ~0u); for (u64 i = 0; i < top.size(); i++) of[top[i]] = (u32)i; if (label) for (u64 i = 0; i < nv; i++) label[i] = of[root((u32)i)];
  if (out) { u64 n = std::min<u64>(cap, top.size()); for (u64 i = 0; i < n; i++) { double* o = out + 10 * i; o[0] = w[top[i]] / 6; o[1] = o[2] = o[3] = 0; for (int k = 0; k < 3; k++) o[4 + k] = INFINITY, o[7 + k] = -INFINITY; }
    for (u64 i = 0; i < 3 * nt; i += 3) { u32 k = of[root(t[i])]; if (k >= n) continue; const float *a = v + 3 * (u64)t[i], *b = v + 3 * (u64)t[i + 1], *c = v + 3 * (u64)t[i + 2]; double q = six(a, b, c), *o = out + 10 * k; for (int j = 0; j < 3; j++) { o[1 + j] += q * ((double)a[j] + b[j] + c[j]) / 24; for (const float* p : {a, b, c}) o[4 + j] = std::min(o[4 + j], (double)p[j]), o[7 + j] = std::max(o[7 + j], (double)p[j]); } }
    for (u64 i = 0; i < n; i++) for (int j = 0; j < 3; j++) out[10 * i + 1 + j] /= out[10 * i]; }
  return top.size();
}
// Vertices without a label (-1) get that of the labelled vertex that is fewest edges away
API void fk_spread(u64 nv, const u32* t, u64 nt, u32* label) {
  std::vector<u32> at(nv + 1, 0), to(6 * nt); for (u64 i = 0; i < 3 * nt; i++) at[t[i] + 1] += 2; for (u64 i = 0; i < nv; i++) at[i + 1] += at[i]; std::vector<u32> k(at.begin(), at.end() - 1); for (u64 i = 0; i < 3 * nt; i += 3) for (int a = 0; a < 3; a++) for (int b = 1; b < 3; b++) to[k[t[i + a]]++] = t[i + (a + b) % 3];
  std::vector<u32> q; q.reserve(nv); for (u64 i = 0; i < nv; i++) if (label[i] != ~0u) q.push_back((u32)i); for (u64 i = 0; i < q.size(); i++) for (u32 e = at[q[i]]; e < at[q[i] + 1]; e++) if (label[to[e]] == ~0u) { label[to[e]] = label[q[i]]; q.push_back(to[e]); }
}
API void fk_surface_free(Surface* s) { delete s; }
API void fk_render(Tape* t, const float* V, const u32* T, u64 nt, const float* view, const float* center, float half, int w, int h, float feature, u8* rgba, float* pos) { render(*t, (const F3*)V, T, nt, view, center, half, w, h, feature, rgba, pos); }
// Fields sampled on voxels (x fastest), see sample.h. box: 6 numbers, dims: 3. Returns how many voxels have coordinates.
API u64 fk_conform(int n, int m, int closedS, int closedT, const double* A, const double* D, const double* box, const int* dims, double w0, double w1, const double* in, float* out9, u8* known) { return Conform{n, m, closedS != 0, closedT != 0, A, D}.run(box, dims, w0, w1, in, out9, known); }
API void fk_prisms(u64 n, const double* P, const double* D, const u32* tri, const double* uv, const double* box, const int* dims, double w0, double w1, float* out12, u8* known) { Prisms{(size_t)n, P, D, tri, uv}.run(box, dims, w0, w1, out12, known); }
// For each point x with surface direction w: distance, in the plane that touches the surface there, to the nearest line between two of its k nearest centres p that are neighbours (lists at, to). dir: directions of the surface at the centres; those that face away do not count
API void fk_ribs(u64 n, int k, const float* x, const float* w, const u32* near, const float* p, const float* dir, const u32* at, const u32* to, float* out) {
  parallel((n + 4095) / 4096, [&](size_t c, int) { std::vector<float> f(3 * k); std::vector<u8> ok(k); for (size_t s = c * 4096; s < std::min<size_t>(n, (c + 1) * 4096); s++) { const float *X = x + 3 * s, *W = w + 3 * s; const u32* I = near + s * k; float best = INFINITY;
    for (int a = 0; a < k; a++) { const float *P = p + 3 * (size_t)I[a], *N = dir + 3 * (size_t)I[a]; float h = 0; for (int i = 0; i < 3; i++) h += (P[i] - X[i]) * W[i]; for (int i = 0; i < 3; i++) f[3 * a + i] = P[i] - X[i] - h * W[i]; ok[a] = N[0] * W[0] + N[1] * W[1] + N[2] * W[2] > .1f; }   // both ends are laid into the plane first: a chord of a strong curve lies well below the surface, at an angle
    for (int a = 0; a < k; a++) if (ok[a]) for (u32 e = at[I[a]]; e < at[I[a] + 1]; e++) for (int b = a + 1; b < k; b++) if (to[e] == I[b] && ok[b]) { const float *P = &f[3 * a], *Q = &f[3 * b]; float vv = 1e-12f, pv = 0, d = 0; for (int i = 0; i < 3; i++) { float v = Q[i] - P[i]; vv += v * v; pv -= P[i] * v; } float t = std::clamp(pv / vv, 0.f, 1.f); for (int i = 0; i < 3; i++) { float z = P[i] + t * (Q[i] - P[i]); d += z * z; } best = std::min(best, d); }
    out[s] = std::sqrt(best); } });
}
API u64 fk_locate(u64 n, const double* uv, u64 nb, const u32* border, u64 m, const double* q, u32* which, double* bary) { return locate(n, uv, nb, border, m, q, which, bary); }
API Blob* fk_step(const float* v, u64 nv, const u32* t, u64 nt, double tol, const char* name, const char* stamp, u64* faces) { err().clear(); StepWriter w; if (!w.run(v, nv, t, nt, tol, name, stamp)) return nullptr; *faces = w.faces; auto* b = new Blob; b->d.assign(w.s.begin(), w.s.end()); return b; }
API u64 fk_flips(const double* V, u64 nv, u32* tri, double* uv, const int* face, u64 nt) { (void)nv; return flips(V, tri, uv, face, nt); }
API void fk_relax(const int* dims, const int* wrap, const float* mask, float* u, double width, int steps) { Relax(dims, wrap, mask).run(u, width, steps); }
API void fk_fair(float* v, u64 nv, const u32* t, u64 nt, int rounds) { fair(v, nv, t, nt, rounds); }
// Contours of the planes zs: counts of loops per plane, points per loop, then the points
API Blob* fk_slices(const Tape* t, const double* lo, const double* hi, const float* zs, int layers, double h, float tol) {
  err().clear(); if (t->inputs != 3 || t->out.empty()) { fail("only a function of position can be sliced"); return nullptr; } for (int i = 0; i < 2; i++) if (!((hi[i] - lo[i]) / h < 60000)) { fail("resolution is too fine for the size of the body"); return nullptr; }
  Tape one = *t, p; one.out.resize(1); prune(one, nullptr, p); std::vector<Layer> L; Slicer(p, lo, hi, zs, h, tol).run(layers, L); auto* b = new Blob; auto put = [&](const void* q, size_t n) { b->d.insert(b->d.end(), (const u8*)q, (const u8*)q + n); };
  for (auto& l : L) { u32 n = (u32)l.start.size() - 1; put(&n, 4); } for (auto& l : L) for (size_t i = 1; i < l.start.size(); i++) { u32 n = l.start[i] - l.start[i - 1]; put(&n, 4); } for (auto& l : L) put(l.v.data(), l.v.size() * 4); return b;
}
API Blob* fk_slices_xml(const float* v, const u32* start, const u32* first, int layers, double x0, double y0, double layer) { auto* b = new Blob; sliceXml(v, start, first, layers, x0, y0, layer, b->d); return b; }
API void fk_raster(const float* v, const u32* start, u64 loops, double x0, double y0, double px, int w, int h, u8* out) { raster(v, start, loops, x0, y0, px, w, h, out); }
API Blob* fk_png16(const u16* v, int w, int h, int ch, int level) { auto* b = new Blob; writePng(v, w, h, ch, level, b->d); return b; }
API void fk_fill(const int* dims, int ch, float* v, u8* known) { fill(dims, ch, v, known); }
API void fk_scatter(u64 n, int ch, const double* points, const double* values, const double* box, const int* dims, int method, int near, double smooth, float* out) { Scatter(points, values, ch, n).run(box, dims, method, near, smooth, out); }

API void fk_phasor(u64 n, const float* p, const float* k, const float* z, const float* b, const double* box, const int* dims, const float* want, const float* soft, double a, float* out) { Phasor{(size_t)n, p, k, z, b}.run(box, dims, want, soft, a, out); }
// Places of even cells on a surface, see cells.h
API void fk_cells(u64 n, const double* p, const double* m, const double* q, const double* h, const double* across, const double* stay, const u32* at, const u32* to, const u32* order, double* o, int rounds) { using V = Cells::V; auto v = [](const double* a) { return (const V*)a; }; Cells{(size_t)n, v(p), v(m), v(q), h, v(across), v(stay), at, to, order}.run((V*)o, rounds); }
// Flow. One link for every step of a fluid point that ends at a border.
API Flow* fk_flow_new(const int* dims, const u8* open, const int* wrap, u64 nl, const u32* at, const u8* dir, const u8* kind, const int* tag, const float* q, const float* value, const float* normals) { return new Flow(dims, open, wrap, nl, at, dir, kind, tag, q, value, normals); }
API void fk_flow_free(Flow* f) { delete f; }
API void fk_flow_set(Flow* f, const float* v) { f->set(v); }
API void fk_flow_get(Flow* f, const double* force, float* v) { f->get(force, v); }
API double fk_flow_run(Flow* f, int steps, double nu, const double* force, double* flux, double* mean) { return f->run(steps, nu, force, flux, mean); }

// Structures and heat, on a grid through the body. comps: 3 for elasticity, 1 for conduction. n: blocks of 8 cells along each axis. Arrays of points are n x 3, forces n x comps.
struct FemAny { std::unique_ptr<Fem<3>> a; std::unique_ptr<Fem<1>> b; template <class F> auto with(F&& f) { return a ? f(*a) : f(*b); } };
API FemAny* fk_fem_new(const Tape* t, int comps, const int* n, const int* wrap, const double* lo, const double* h, int nthreads) {
  err().clear(); auto* F = new FemAny; int k = nthreads > 0 ? nthreads : threads(); if (comps == 3) F->a = std::make_unique<Fem<3>>(k); else F->b = std::make_unique<Fem<1>>(k);
  bool ok = F->with([&](auto& f) { Shape s; for (int i = 0; i < 3; i++) { s.n[i] = n[i]; s.wrap[i] = wrap[i]; s.lo[i] = lo[i]; s.h[i] = h[i]; } if (t->inputs != 3 || t->out.empty()) return fail("only a function of position can be computed"); if (!sampleShape(*t, s, f.team)) return false; if (s.cells.empty()) return fail("there is no material on this grid"); f.start(s); return true; }); if (!ok) { delete F; return nullptr; } return F;
}
API void fk_fem_free(FemAny* F) { delete F; }
API void fk_fem_info(FemAny* F, double* o) { F->with([&](auto& f) { auto& l = f.fine(); o[0] = (double)l.cells.size(); o[1] = (double)l.quads.size(); o[2] = f.volume; o[3] = (double)l.active; o[4] = f.st.levels; o[5] = f.st.its; o[6] = f.st.error; o[7] = f.dropped; o[8] = f.lost; o[9] = (double)l.B.size(); }); }
API void fk_fem_materials(FemAny* F, int n, const double* D) { F->with([&](auto& f) { constexpr int N2 = std::remove_reference_t<decltype(f.mats[0])>{}.size(); f.mats.resize(n); for (int i = 0; i < n; i++) for (int k = 0; k < N2; k++) f.mats[i][k] = D[i * N2 + k]; }); }
// centre, filled share of every cell
API void fk_fem_cells(FemAny* F, float* centre, float* fill) { F->with([&](auto& f) { auto& l = f.fine(); for (auto& b : l.B) for (u32 i = b.c0; i < b.c1; i++) { const Cell& c = l.cells[i]; if (centre) { centre[3 * i] = float(l.lo[0] + (b.x * 8 + (c.id & 7) + .5) * l.h[0]); centre[3 * i + 1] = float(l.lo[1] + (b.y * 8 + (c.id >> 3 & 7) + .5) * l.h[1]); centre[3 * i + 2] = float(l.lo[2] + (b.z * 8 + (c.id >> 6) + .5) * l.h[2]); } if (fill) { fill[i] = 1; if (c.quad >= 0) { fill[i] = 0; for (float w : l.quads[c.quad].w) fill[i] += w; } } } }); }
API void fk_fem_assign(FemAny* F, const float* scale, const u16* mat) { F->with([&](auto& f) { auto& c = f.fine().cells; for (size_t i = 0; i < c.size(); i++) { if (scale) c[i].scale = scale[i]; if (mat) c[i].mat = mat[i]; } }); }
// supports: points, held area (6 per point), outward normals; plain: elastic, a is a stiffness; tag: its number. Can be called more than once.
API void fk_fem_springs(FemAny* F, u64 n, const double* p, const double* a, const double* normal, int plain, int tag) { F->with([&](auto& f) { f.spring(n, p, a, normal, plain != 0, tag); }); }
API void fk_fem_support_load(FemAny* F, int tag, const double* value) { F->with([&](auto& f) { f.supportLoad(tag, value); }); }
API void fk_fem_reaction(FemAny* F, int slot, int tag, const double* value, double* out) { F->with([&](auto& f) { f.reaction(f.sol[slot], tag, value, out); }); }
API u64 fk_fem_rest(FemAny* F, int slot, double* pos, double* out) { return F->with([&](auto& f) { return (u64)f.rest(f.sol[slot], pos, out); }); }
API void fk_fem_anchor(FemAny* F) { F->with([&](auto& f) { f.anchor(); }); }
API int fk_fem_build(FemAny* F, double gamma, double beta, int steps) { err().clear(); return F->with([&](auto& f) { f.gamma = gamma; f.beta = beta; f.steps = steps; return (int)f.build(); }); }
API void fk_fem_rhs(FemAny* F, int op, u64 n, const double* p, const double* v) { F->with([&](auto& f) { if (op == 0) { f.rhs.assign(f.fine().size(), 0.); f.gross = 0; f.still.clear(); } else f.pointLoad(n, p, v); }); }
API void fk_fem_volume(FemAny* F, const double* force, const double* eigen, const float* amount, const double* density) { F->with([&](auto& f) { f.volumeLoad(force, eigen, amount, density); }); }
API int fk_fem_solve(FemAny* F, int slot, double tol, int most) { err().clear(); return F->with([&](auto& f) { if ((int)f.sol.size() <= slot) f.sol.resize(slot + 1); return (int)f.solve(tol, most, f.sol[slot]); }); }
API void fk_fem_eval(FemAny* F, int slot, u64 n, const double* p, double* v, double* g) { F->with([&](auto& f) { f.eval(f.sol[slot], n, p, v, g); }); }
API void fk_fem_strain(FemAny* F, int slot, u64 n, const double* p, double* out) { F->with([&](auto& f) { f.strains(f.sol[slot], n, p, out); }); }
API void fk_fem_energy(FemAny* F, int a, const double* ea, int b, const double* eb, double* out) { F->with([&](auto& f) { f.energy(f.sol[a], ea, f.sol[b], eb, out); }); }
API double fk_fem_work(FemAny* F, int slot) { return F->with([&](auto& f) { double t = 0; for (size_t i = 0; i < f.rhs.size(); i++) t += f.rhs[i] * f.sol[slot][i]; return t; }); }
API void fk_fem_thin(double v) { THIN = v; }

// ---- The levels of the elasticity solver for a graphics card (js/shaders.js, js/solver.js, python/fieldkit/gpu.py). Vectors there are blocks of 512 nodes with three numbers each, in single precision.
// Sizes of a level: blocks, cells, cut cells, springs, blocks with penalty, nodes, unknowns of the dense factor, cell x y z, volume of a cell, largest eigenvalue, materials
// 0: it has to stay on the processor: heat conduction, a last level too large to invert, or a grid that repeats. Nothing holds that one, so its last level is all but singular, too much for single precision
API int fk_gpu_levels(FemAny* F) { if (!F->a) return 0; auto& l = F->a->fine(); return F->a->L.back()->nd > 4500 || l.wrap[0] || l.wrap[1] || l.wrap[2] ? 0 : (int)F->a->L.size(); }
API void fk_gpu_info(FemAny* F, int i, double* o) { auto& l = *F->a->L[i]; int g = 0; for (auto& b : l.B) g += b.ghost; o[0] = (double)l.B.size(); o[1] = (double)l.cells.size(); o[2] = (double)l.quads.size(); o[3] = (double)l.springs.size(); o[4] = g; o[5] = (double)l.active; o[6] = l.nd; o[7] = l.h[0]; o[8] = l.h[1]; o[9] = l.h[2]; o[10] = l.vol; o[11] = l.top; o[12] = (double)l.mats->size(); }
// Blocks: 64 words. 0 up[8], 8 down[8], 16 c0, full end, c1, s0, s1, ghost index or -1, idle, 23 parent, 24 position in the parent, 25 springs that share a cell at most, 28 kids[27] (blocks of the finer level around 2 B)
API void fk_gpu_level(FemAny* F, int i, int* blocks, u32* cells, float* quads, float* springs, float* ghost, float* dinv, float* mats) {
  auto& f = *F->a; auto& l = *f.L[i]; const int nb = (int)l.B.size(); int gi = 0; auto miss = [](int v, int z) { return v < 0 ? z : v; };
  for (int b = 0; b < nb; b++) {
    auto& q = l.B[b]; int* o = blocks + 64 * b; memset(o, 0, 256); for (int k = 0; k < 8; k++) { o[k] = miss(q.up[k], nb); int d = q.down[k]; o[8 + k] = d < 0 || l.B[d].idle() ? nb : d; }
    u32 at = q.c0; for (int pass = 0; pass < 2; pass++) { for (u32 c = q.c0; c < q.c1; c++) { const Cell& a = l.cells[c]; if ((a.quad >= 0) != (pass == 1)) continue; u32* w = cells + 4 * at++; w[0] = a.id; w[1] = a.mat; w[2] = a.quad < 0 ? 0 : a.quad; memcpy(w + 3, &a.scale, 4); } if (!pass) o[17] = at; } o[16] = q.c0; o[18] = q.c1; o[19] = q.s0; o[20] = q.s1; o[21] = q.ghost ? gi : -1; o[22] = q.idle();
    if (q.ghost) { memcpy(ghost + (size_t)gi * 3 * BN, &l.ghost[(size_t)b * 3 * BN], 3 * BN * 4); gi++; }
    if (i + 1 < (int)f.L.size()) { auto& c = *f.L[i + 1]; o[23] = c.blockAt(q.x >> 1, q.y >> 1, q.z >> 1); o[24] = (q.x & 1) | (q.y & 1) << 1 | (q.z & 1) << 2; }
    if (i > 0) { auto& c = *f.L[i - 1]; const int z = (int)c.B.size(); for (int k = 0; k < 27; k++) { int X = q.x * 2 + k % 3 - 1, Y = q.y * 2 + k / 3 % 3 - 1, Z = q.z * 2 + k / 9 - 1; o[28 + k] = miss(c.blockAt(X, Y, Z), z); } }
    int seen[BN] = {}; for (u32 s = q.s0; s < q.s1; s++) { const Spring& a = l.springs[s]; const Cell& c = l.cells[l.at[(size_t)b * BN + a.id]]; float* w = springs + 136 * (size_t)s; u32 h[4] = {a.id, c.mat, a.plain, (u32)seen[a.id]++}; o[25] = std::max(o[25], seen[a.id]); memcpy(w, h, 16); w[4] = a.trac; w[5] = c.scale; w[6] = a.plain ? 1.f : (float)l.grip(c); w[7] = 0; for (int p = 0; p < 8; p++) { float* v = w + 8 + 16 * p; v[0] = a.x[p]; v[1] = a.y[p]; v[2] = a.z[p]; for (int e = 0; e < 3; e++) { v[4 + e] = a.a[e][p]; v[8 + e] = a.a[3 + e][p]; v[12 + e] = a.n[e][p]; } } }
    for (int n = 0; n < BN; n++) for (int e = 0; e < 6; e++) dinv[((size_t)b * BN + n) * 6 + e] = l.live[(size_t)b * BN + n] ? l.dinv[((size_t)b * 6 + e) * BN + n] : 0.f;
  }
  for (size_t q = 0; q < l.quads.size(); q++) for (int p = 0; p < 16; p++) { float* v = quads + (q * 16 + p) * 4; v[0] = l.quads[q].x[p]; v[1] = l.quads[q].y[p]; v[2] = l.quads[q].z[p]; v[3] = l.quads[q].w[p]; }
  for (size_t m = 0; m < l.mats->size(); m++) for (int e = 0; e < 36; e++) mats[m * 36 + e] = (float)(*l.mats)[m][e];
}
// Inverse of the coarsest matrix, and the unknown of each number (block * 512 + node) * 3 + direction
API void fk_gpu_coarse(FemAny* F, float* inv, u32* dof) {
  auto& l = *F->a->L.back(); const int n = l.nd; for (size_t i = 0; i < l.dof.size(); i++) if (l.dof[i] >= 0) { size_t b = i / (3 * BN), r = i % (3 * BN); dof[l.dof[i]] = u32((b * BN + r % BN) * 3 + r / BN); }
  std::vector<double> W((size_t)n * n, 0.);   // W = L^-1, lower
  for (int i = 0; i < n; i++) { const double* c = &l.chol[(size_t)i * n]; double* w = &W[(size_t)i * n]; for (int k = 0; k < i; k++) { const double v = c[k]; const double* q = &W[(size_t)k * n]; for (int j = 0; j <= k; j++) w[j] -= v * q[j]; } const double d = 1 / c[i]; for (int j = 0; j < i; j++) w[j] *= d; w[i] = d; }
  std::vector<double> R((size_t)n * n, 0.); for (int k = 0; k < n; k++) { const double* q = &W[(size_t)k * n]; for (int i = 0; i <= k; i++) { const double v = q[i]; double* r = &R[(size_t)i * n]; for (int j = 0; j <= i; j++) r[j] += v * q[j]; } }
  for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) inv[(size_t)i * n + j] = inv[(size_t)j * n + i] = (float)R[(size_t)i * n + j];
}
// Numbers in a vector, and the right side
API u64 fk_gpu_size(FemAny* F) { return F->a ? F->a->fine().size() : 0; }
API void fk_gpu_rhs(FemAny* F, float* o) { auto& f = *F->a; auto& l = f.fine(); f.rhs.resize(l.size(), 0.); for (size_t b = 0; b < l.B.size(); b++) for (int i = 0; i < BN; i++) for (int c = 0; c < 3; c++) o[(b * BN + i) * 3 + c] = l.live[b * BN + i] ? (float)f.rhs[(b * 3 + c) * BN + i] : 0.f; }
// The last solution as a first guess for the right side b -> work of the loads on it, or 0 if there is none
API double fk_gpu_guess(FemAny* F, int slot, const float* b, float* o) { auto& f = *F->a; auto& l = f.fine(); if ((int)f.sol.size() <= slot || f.sol[slot].size() != l.size()) return 0; auto& s = f.sol[slot]; double t = 0; for (size_t q = 0; q < l.B.size(); q++) for (int i = 0; i < BN; i++) for (int c = 0; c < 3; c++) { const size_t k = (q * BN + i) * 3 + c; const double v = s[(q * 3 + c) * BN + i]; o[k] = (float)v; t += v * b[k]; } return t; }
// Takes a solution, which comes as a sum of parts: part 0 starts it. 0: it holds numbers that are not finite and was reset to zero
API int fk_gpu_set(FemAny* F, int slot, const float* x, int part, int steps, double error) {
  auto& f = *F->a; auto& l = f.fine(); if ((int)f.sol.size() <= slot) f.sol.resize(slot + 1); auto& s = f.sol[slot]; if (!part || s.size() != l.size()) s.assign(l.size(), 0.); f.fitOf = nullptr; f.st.its = steps; f.st.error = error; bool good = true;
  for (size_t b = 0; b < l.B.size(); b++) for (int i = 0; i < BN; i++) if (l.live[b * BN + i]) for (int c = 0; c < 3; c++) { double& v = s[(b * 3 + c) * BN + i]; v += x[(b * BN + i) * 3 + c]; good &= std::isfinite(v); } if (!good) s.assign(l.size(), 0.); return good;
}
// Is this the solution? Residual and error in double precision, by the operator of the processor, for the right side as it is now. o: error in energy, the work of the loads
API int fk_gpu_check(FemAny* F, int slot, double tol, double* o) { auto& f = *F->a; double w = 0; const double e = f.left(f.sol[slot], w); if (o) o[0] = w > 0 ? std::sqrt(e / w) : 0, o[1] = w; return e <= 25 * tol * tol * w; }   // the steps end when the last five gained less than tol, which leaves up to a few times that

#ifndef __wasm__
// Volume meshes for other programs, and the search for triangles that cross each other
#include "tets.h"
API Crossing* fk_cross_new(const double* v, const u32* t, u64 nt, u64* n, u64* flat) { auto* c = new Crossing{v, t, (size_t)nt, {}, {}, {}, 0}; c->run(); *n = c->found.size(); *flat = c->flat; return c; }
API const u32* fk_cross_pairs(const Crossing* c) { return (const u32*)c->found.data(); }
API void fk_cross_free(Crossing* c) { delete c; }
API Tets* fk_tets_new(const Tape* t, const float* box, double a, int sharp, int coarse, int quadratic, u64 seed, double most) { err().clear(); Tape one; if (t) { Tape q = *t; q.out.resize(1); prune(q, nullptr, one); t = &one; } auto* m = new Tets{}; m->T = t; m->a = a; m->sharp = sharp; m->coarse = coarse; m->quadratic = quadratic; m->seed = seed; if (!m->fill({box[0], box[1], box[2]}, {box[3], box[4], box[5]}, most)) { delete m; return nullptr; } m->T = nullptr; return m; }
API const void* fk_tets_view(const Tets* m, int what, u64* n) { switch (what) { case 0: *n = m->X.size(); return m->X.data(); case 1: *n = m->E.size() / 4; return m->E.data(); case 2: *n = m->F.size() / 3; return m->F.data(); case 3: *n = m->W.size(); return m->W.data(); case 4: *n = m->kind.size(); return m->kind.data(); case 5: *n = m->Y.size(); return m->Y.data(); default: *n = m->G.size() / 6; return m->G.data(); } }
API void fk_tets_info(const Tets* m, double* o) { const double v[] = {m->angles[0], m->angles[1], m->angles[2], m->angles[3], m->volume, m->area, m->thinArea, m->thinnest, m->usual, m->where.x, m->where.y, m->where.z, (double)m->wrong, (double)m->torn, (double)m->crossings, (double)m->away, (double)m->open, (double)m->curved, (double)m->stiff, (double)m->rounds, (double)std::min(m->care, 2), (double)m->repeated}; memcpy(o, v, sizeof v); }
API void fk_tets_spent(const Tets* m, char* o, int n) { std::map<str, double> t; for (auto& [w, d] : m->spent) t[w] += d; str s; for (auto& [w, d] : t) s += w + " " + Tets::num(d) + " "; snprintf(o, n, "%s", s.c_str()); }
API void fk_tets_free(Tets* m) { delete m; }
API int fk_rows(const char* path, u64 n, int nc, const char* const* before, const int* kind, const void* const* data, const int* stride, const u64* add, const int* width, const char* after) { err().clear(); std::vector<Column> c; for (int i = 0; i < nc; i++) c.push_back({before[i], kind[i], data[i], stride[i], add[i], width[i]}); return rows(path, n, c, after); }
#endif
