// Turns the functions and objects of a 3MF document into a Tape.
#pragma once
#include <map>
#include "json.h"
#include "leaves.h"
#include "png.h"
namespace fk {
struct Val { int n = 0; int c[16]; int res = -1; str why; };                       // n = 1, 3 or 16 components, 0 with res >= 0 for a resource id, else undefined
struct View { const u8* d; u64 n; };                                             // a buffer of the document
struct Box { F3 lo{INFINITY, INFINITY, INFINITY}, hi{-INFINITY, -INFINITY, -INFINITY}; };
// Distance sources by (model part, id * 4 + kind) with kind 0 mesh, 1 unsigned mesh, 2 beam lattice, 3 image function. Kept between compilations.
struct Leaves { std::map<std::pair<str, int>, std::shared_ptr<Leaf>> own; std::map<std::pair<str, int>, Box> box; };

struct Compiler {
  const Json& doc; Leaves& L; const std::vector<View>& bufs; Build B; std::map<std::pair<str, int>, const Json*> res; std::vector<const Json*> stack; str part;
  Compiler(const Json& d, Leaves& l, const std::vector<View>& b) : doc(d), L(l), bufs(b) { for (auto& m : doc["models"].a) for (auto& r : m["resources"].a) res[{m["path"].s, r["id"].i()}] = &r; if (doc["models"].a.size()) part = doc["models"].a[0]["path"].s; }
  const Json* resource(int id) { auto f = res.find({part, id}); return f == res.end() ? nullptr : f->second; }
  template <class T> const T* view(const Json& j, size_t& n, size_t row) { int i = j.i(-1); n = 0; if (i < 0 || (size_t)i >= bufs.size()) return nullptr; n = bufs[i].n / sizeof(T) / row; return (const T*)bufs[i].d; }
  Box box(int id) { auto f = L.box.find({part, id}); if (f != L.box.end()) return f->second; Box b; if (auto* o = resource(id)) { size_t n; if (auto* v = view<F3>((*o)["vertices"], n, 1)) for (size_t i = 0; i < n; i++) { b.lo = lo(b.lo, v[i]); b.hi = hi(b.hi, v[i]); } } L.box[{part, id}] = b; return b; }
  // the distance source behind a resource, built from the buffers of the document on first use
  const Leaf* leaf(int id, int kind) {
    auto f = L.own.find({part, id * 4 + kind}); if (f != L.own.end()) return f->second.get(); auto* r = resource(id); if (!r) return nullptr; std::shared_ptr<Leaf> l;
    if (kind == 3) l = image(*r); else if ((*r)["kind"].s == "mesh") {
      size_t nv, nt, nb; auto* v = view<float>((*r)["vertices"], nv, 3); if (kind < 2) { auto* t = view<u32>((*r)["triangles"], nt, 3); if (v && t && nt) l = std::make_shared<MeshLeaf>(v, (int)nv, t, (int)nt, kind == 0); }
      else if (auto* q = r->find("beamlattice")) { auto* e = view<u32>((*q)["beams"], nb, 2); size_t nr, nc; auto* w = view<float>((*q)["radii"], nr, 2); auto* c = view<u8>((*q)["caps"], nc, 2); if (v && e && nb) { auto& a = (*q)["attrs"]; auto num = [](const Json& j, double d) { double x = d; const str& s = j.s; if (!s.empty()) number(s.data(), s.data() + s.size(), x); return x; }; float dr = (float)num(a["radius"], 1); const str& cm = a["cap"].s; u8 dc = cm == "hemisphere" ? 2 : cm == "butt" ? 3 : 1; std::vector<float> R(2 * nb); std::vector<u8> C(2 * nb); for (size_t i = 0; i < 2 * nb; i++) { R[i] = w && i < 2 * nr && !std::isnan(w[i]) ? w[i] : i & 1 && w && i < 2 * nr ? R[i - 1] : dr; C[i] = c && i < 2 * nc && c[i] ? c[i] : dc; } l = std::make_shared<BeamLeaf>(v, e, (int)nb, R.data(), C.data()); } } }
    if (!l) return nullptr; auto* p = l.get(); L.own[{part, id * 4 + kind}] = std::move(l); return p;
  }
  std::shared_ptr<Leaf> image(const Json& f) {
    auto num = [&](const char* k, double d) { double x = d; const str& s = f["attrs"][k].s; if (!s.empty()) number(s.data(), s.data() + s.size(), x); return x; }; auto* im = resource((int)num("image3did", -1)); if (!im) return nullptr; const Json* st = nullptr; for (auto& c : (*im)["children"].a) if (c["tag"].s == "v:imagestack") st = &c; if (!st) return nullptr;
    auto p = std::make_shared<ImageLeaf>(); p->w = p->h = p->d = p->ch = 0; std::vector<const Json*> sheets; for (auto& c : (*st)["children"].a) if (c["tag"].s == "v:imagesheet") sheets.push_back(&c); std::atomic<bool> ok{true}; if (sheets.empty()) return nullptr;
    auto load = [&](size_t i, int& w, int& h, int& ch, std::vector<float>& px) { const str& path = (*sheets[i])["attrs"]["path"].s; bool got = false; for (auto& q : doc["parts"].a) if (q["path"].s == path) { size_t n; auto* d = view<u8>(q["data"], n, 1); got = d && png(d, n, w, h, ch, px); } return got; };
    { std::vector<float> first; if (!load(0, p->w, p->h, p->ch, first)) return nullptr; } p->d = (int)sheets.size(); size_t row = (size_t)p->w * p->ch; p->v.q.resize(row * p->h * p->d);
    parallel(sheets.size(), [&](size_t k, int) { int w, h, ch; std::vector<float> px; if (!load(k, w, h, ch, px) || w != p->w || h != p->h || ch != p->ch) { ok = false; return; } for (int j = 0; j < h; j++) { u16* o = &p->v.q[(k * h + j) * row]; const float* s = &px[(h - 1 - j) * row]; for (size_t i = 0; i < row; i++) o[i] = (u16)(s[i] * 65535.f + .5f); } }); if (!ok) return nullptr;   // the last row of a sheet is at v = 0
    auto tile = [&](const char* k) { const str& s = f["attrs"][k].s; return s == "mirror" ? 1 : s == "clamp" ? 2 : 0; }; p->tile[0] = tile("tilestyleu"); p->tile[1] = tile("tilestylev"); p->tile[2] = tile("tilestylew"); p->nearest = f["attrs"]["filter"].s == "nearest"; p->off = (float)num("valueoffset", 0); p->scale = (float)num("valuescale", 1); p->prepare(); return p;
  }
  static Val bad(const str& w) { Val v; v.why = w; return v; }
  Val each(Op o, std::initializer_list<const Val*> in) { int n = 1; for (auto* v : in) { if (!v->n) return bad(v->why); n = std::max(n, v->n); } Val r; r.n = n; for (int i = 0; i < n; i++) { int a[4] = {-1, -1, -1, -1}, k = 0; for (auto* v : in) { if (v->n != n && v->n != 1) return bad("mixed value types"); a[k++] = v->c[v->n == 1 ? 0 : i]; } r.c[i] = B.op(o, a[0], a[1], a[2], a[3]); } return r; }
  int sum(std::initializer_list<int> v) { int s = -1; for (int i : v) s = s < 0 ? i : B.op(ADD, s, i); return s; }
  int dot3(const int* a, const int* b) { return sum({B.op(MUL, a[0], b[0]), B.op(MUL, a[1], b[1]), B.op(MUL, a[2], b[2])}); }
  int length(const int* a) { return B.op(SQRT, dot3(a, a)); }
  Val inverse(const Val& m) {
    auto mul = [&](int a, int b) { return B.op(MUL, a, b); }; auto sub = [&](int a, int b) { return B.op(SUB, a, b); }; const int* a = m.c; int s[6], c[6]; const int P[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    for (int k = 0; k < 6; k++) { int i = P[k][0], j = P[k][1]; s[k] = sub(mul(a[i], a[4 + j]), mul(a[j], a[4 + i])); c[k] = sub(mul(a[8 + i], a[12 + j]), mul(a[8 + j], a[12 + i])); }
    int det = B.op(ADD, sub(sum({mul(s[0], c[5]), mul(s[2], c[3]), mul(s[3], c[2]), mul(s[5], c[0])}), mul(s[1], c[4])), B.op(MUL, B.k(-1), mul(s[4], c[1]))); auto m3 = [&](int x, int p, int y, int q, int z, int r, bool neg) { int v = B.op(ADD, sub(mul(x, p), mul(y, q)), mul(z, r)); v = B.op(DIV, v, det); return neg ? B.op(MUL, B.k(-1), v) : v; };
    Val r; r.n = 16; r.c[0] = m3(a[5], c[5], a[6], c[4], a[7], c[3], 0); r.c[1] = m3(a[1], c[5], a[2], c[4], a[3], c[3], 1); r.c[2] = m3(a[13], s[5], a[14], s[4], a[15], s[3], 0); r.c[3] = m3(a[9], s[5], a[10], s[4], a[11], s[3], 1);
    r.c[4] = m3(a[4], c[5], a[6], c[2], a[7], c[1], 1); r.c[5] = m3(a[0], c[5], a[2], c[2], a[3], c[1], 0); r.c[6] = m3(a[12], s[5], a[14], s[2], a[15], s[1], 1); r.c[7] = m3(a[8], s[5], a[10], s[2], a[11], s[1], 0);
    r.c[8] = m3(a[4], c[4], a[5], c[2], a[7], c[0], 0); r.c[9] = m3(a[0], c[4], a[1], c[2], a[3], c[0], 1); r.c[10] = m3(a[12], s[4], a[13], s[2], a[15], s[0], 0); r.c[11] = m3(a[8], s[4], a[9], s[2], a[11], s[0], 1);
    r.c[12] = m3(a[4], c[3], a[5], c[1], a[6], c[0], 1); r.c[13] = m3(a[0], c[3], a[1], c[1], a[2], c[0], 0); r.c[14] = m3(a[12], s[3], a[13], s[1], a[14], s[0], 1); r.c[15] = m3(a[8], s[3], a[9], s[1], a[10], s[0], 0); return r;
  }
  using Env = std::map<str, Val>;
  Env call(int id, const Env& in) {
    Env out; auto fail1 = [&](const str& w) { out[""] = bad(w); return out; }; auto* f = resource(id); if (!f) return fail1("function " + std::to_string(id) + " does not exist");
    if ((*f)["kind"].s == "xml" && (*f)["tag"].s == "v:functionfromimage3d") { auto* l = leaf(id, 3); auto p = in.find("pos"); if (!l || p == in.end() || p->second.n != 3) return fail1("image function " + std::to_string(id) + " has no image data"); auto ch = [&](int c) { return B.leaf(l, p->second.c[0], p->second.c[1], p->second.c[2], c); }; Val c; c.n = 3; for (int k = 0; k < 3; k++) c.c[k] = ch(k); out["color"] = c; const char* const N[4] = {"red", "green", "blue", "alpha"}; for (int k = 0; k < 4; k++) { Val v; v.n = 1; v.c[0] = ch(3 + k); out[N[k]] = v; } return out; }
    if ((*f)["kind"].s != "function") return fail1("resource " + std::to_string(id) + " is not a function"); if (std::find(stack.begin(), stack.end(), f) != stack.end() || stack.size() > 200) return fail1("function '" + (*f)["name"].s + "' calls itself"); stack.push_back(f);
    Env v; for (auto& p : (*f)["in"].a) { auto a = in.find(p.a[0].s); v["inputs." + p.a[0].s] = a == in.end() ? bad("input '" + p.a[0].s + "' of '" + (*f)["name"].s + "' is not connected") : a->second; }
    std::unordered_map<str, const Json*> node; for (auto& n : (*f)["nodes"].a) node[n["id"].s] = &n; std::unordered_map<str, u8> state; std::vector<const Json*> work; auto owner = [&](const str& r) -> const Json* { size_t d = r.find('.'); auto q = node.find(r.substr(0, d)); return q == node.end() ? nullptr : q->second; };
    for (auto& p : (*f)["out"].a) { if (auto* n = owner(p.a.at(2).s)) work.push_back(n); while (!work.empty()) { auto* n = work.back(); u8& s = state[(*n)["id"].s]; if (s == 2) { work.pop_back(); continue; } if (s == 1) { eval(*n, v, (*f)["name"].s); s = 2; work.pop_back(); continue; } s = 1; for (auto& i : (*n)["in"].a) if (auto* q = owner(i.a.at(2).s)) { u8 t = state[(*q)["id"].s]; if (t == 1) { stack.pop_back(); return fail1("function '" + (*f)["name"].s + "' has a loop at '" + (*q)["id"].s + "'"); } if (!t) work.push_back(q); } }
      auto r = v.find(p.a[2].s); out[p.a[0].s] = r == v.end() ? bad("output '" + p.a[0].s + "' of '" + (*f)["name"].s + "' refers to unknown '" + p.a[2].s + "'") : r->second; }
    stack.pop_back(); return out;
  }
  void eval(const Json& n, Env& v, const str& fname) {
    const str &op = n["op"].s, id = n["id"].s; auto& at = n["attrs"]; Env in; for (auto& p : n["in"].a) { auto r = v.find(p.a.at(2).s); in[p.a[0].s] = r == v.end() ? bad("'" + id + "' in '" + fname + "' refers to unknown '" + p.a[2].s + "'") : r->second; }
    auto put1 = [&](const Val& r) { for (auto& p : n["out"].a) v[id + "." + p.a[0].s] = r; if (n["out"].a.empty()) v[id + ".result"] = r; }; auto A = [&](const char* k) -> const Val& { auto r = in.find(k); if (r != in.end()) return r->second; return in[k] = bad("'" + id + "' in '" + fname + "' has no input '" + k + "'"); }; auto S = [&](int i) { Val r; r.n = 1; r.c[0] = i; return r; };
    auto need = [&](const Val& x, int k) { if (x.n == k) return true; put1(bad(x.n || x.why.empty() ? "'" + id + "' in '" + fname + "' got the wrong type of input" : x.why)); return false; };
    static const std::map<str, Op> one = {{"abs", ABS}, {"sqrt", SQRT}, {"sin", SIN}, {"cos", COS}, {"tan", TAN}, {"asin", ASIN}, {"acos", ACOS}, {"atan", ATAN}, {"exp", EXP}, {"log", LOG}, {"log2", LOG2}, {"log10", LOG10}, {"sinh", SINH}, {"cosh", COSH}, {"tanh", TANH}, {"round", ROUND}, {"ceil", CEIL}, {"floor", FLOOR}, {"sign", SIGN}, {"fract", FRACT}};
    static const std::map<str, Op> two = {{"addition", ADD}, {"subtraction", SUB}, {"multiplication", MUL}, {"division", DIV}, {"min", MIN}, {"max", MAX}, {"atan2", ATAN2}, {"fmod", FMOD}, {"mod", MOD}, {"pow", POW}};
    if (auto o = one.find(op); o != one.end()) return put1(each(o->second, {&A("A")})); if (auto o = two.find(op); o != two.end()) return put1(each(o->second, {&A("A"), &A("B")}));
    if (op == "constant") { const str& tag = n["tag"].s; double k = at["value"].d(); return put1(S(tag.substr(0, 5) == "param" ? B.param(n.find("name") ? n["name"].s : id, tag, k) : B.k(k))); }
    if (op == "constvec") { Val r; r.n = 3; r.c[0] = B.k(at["x"].d()); r.c[1] = B.k(at["y"].d()); r.c[2] = B.k(at["z"].d()); return put1(r); }
    if (op == "constmat") { Val r; r.n = 16; auto& m = at["matrix"].a; if (m.size() != 16) return put1(bad("'" + id + "' needs 16 numbers")); for (int i = 0; i < 16; i++) r.c[i] = B.k(m[i].d()); return put1(r); }
    if (op == "constresourceid") { Val r; r.res = at["value"].i(-1); return put1(r); }
    if (op == "composevector") { Val r; r.n = 3; for (int i = 0; i < 3; i++) { const char k[2] = {char('x' + i), 0}; if (!need(A(k), 1)) return; r.c[i] = A(k).c[0]; } return put1(r); }
    if (op == "vectorfromscalar") { if (!need(A("A"), 1)) return; Val r; r.n = 3; r.c[0] = r.c[1] = r.c[2] = A("A").c[0]; return put1(r); }
    if (op == "decomposevector") { if (!need(A("A"), 3)) return; for (int i = 0; i < 3; i++) v[id + "." + char('x' + i)] = S(A("A").c[i]); return; }
    if (op == "composematrix") { Val r; r.n = 16; for (int i = 0; i < 16; i++) { char k[4] = {'m', char('0' + i / 4), char('0' + i % 4), 0}; if (!need(A(k), 1)) return; r.c[i] = A(k).c[0]; } return put1(r); }
    if (op == "matrixfromcolumns" || op == "matrixfromrows") { Val r; r.n = 16; bool row = op == "matrixfromrows"; for (int i = 0; i < 16; i++) r.c[i] = B.k(i == 15); for (int j = 0; j < 4; j++) { const char k[2] = {char('A' + j), 0}; if (!need(A(k), 3)) return; for (int i = 0; i < 3; i++) r.c[row ? 4 * j + i : 4 * i + j] = A(k).c[i]; } return put1(r); }
    if (op == "dot") { if (!need(A("A"), 3) || !need(A("B"), 3)) return; return put1(S(dot3(A("A").c, A("B").c))); }
    if (op == "length") { if (!need(A("A"), 3)) return; return put1(S(length(A("A").c))); }
    if (op == "cross") { if (!need(A("A"), 3) || !need(A("B"), 3)) return; const int *a = A("A").c, *b = A("B").c; Val r; r.n = 3; for (int i = 0; i < 3; i++) { int j = (i + 1) % 3, k = (i + 2) % 3; r.c[i] = B.op(SUB, B.op(MUL, a[j], b[k]), B.op(MUL, a[k], b[j])); } return put1(r); }
    if (op == "matvecmultiplication" || op == "matrixvectormultiplication") { if (!need(A("A"), 16) || !need(A("B"), 3)) return; const int *m = A("A").c, *b = A("B").c; Val r; r.n = 3; for (int i = 0; i < 3; i++) r.c[i] = B.op(ADD, dot3(m + 4 * i, b), m[4 * i + 3]); return put1(r); }
    if (op == "transpose") { if (!need(A("A"), 16)) return; Val r; r.n = 16; for (int i = 0; i < 16; i++) r.c[i] = A("A").c[i % 4 * 4 + i / 4]; return put1(r); } if (op == "inverse") { if (!need(A("A"), 16)) return; return put1(inverse(A("A"))); }
    if (op == "clamp") { Val m = each(MIN, {&A("A"), &A("max")}); return put1(each(MAX, {&A("min"), &m})); } if (op == "select") return put1(each(SEL, {&A("A"), &A("B"), &A("C"), &A("D")}));
    if (op == "mesh" || op == "unsignedmesh" || op == "beamlattice") { int kind = op == "mesh" ? 0 : op == "unsignedmesh" ? 1 : 2; auto r = in.find(kind == 2 ? "beamlattice" : "mesh"); int rid = r != in.end() ? r->second.res : at["objectid"].i(-1); auto* l = leaf(rid, kind); if (!l) return put1(bad("'" + id + "' in '" + fname + "' refers to object " + std::to_string(rid) + ", which has no " + (kind == 2 ? "beam lattice" : "mesh"))); if (!need(A("pos"), 3)) return; const int* p = A("pos").c; return put1(S(B.leaf(l, p[0], p[1], p[2], 0))); }
    if (op == "functioncall" || op == "functiongradient" || op == "normalizedistance") {
      auto r = in.find("functionID"); if (r == in.end() || r->second.res < 0) return put1(bad("'" + id + "' in '" + fname + "' does not say which function to call")); int fid = r->second.res; Env a = in; a.erase("functionID"); str why; if (op == "functioncall") { Env o = call(fid, a); auto e = o.find(""); for (auto& p : n["out"].a) { auto q = o.find(p.a[0].s); v[id + "." + p.a[0].s] = q != o.end() ? q->second : bad(e != o.end() ? e->second.why : "function " + std::to_string(fid) + " has no output '" + p.a[0].s + "'"); } return; }
      str so = at["scalaroutput"].s, vi = at["vectorinput"].s; a.erase("step"); auto pi = a.find(vi); if (pi == a.end() || !need(pi->second, 3) || !need(A("step"), 1)) return put1(bad("'" + id + "' in '" + fname + "' is missing its vector input or step")); int h = B.op(MAX, A("step").c[0], B.k(1e-8)); Val p = pi->second; auto f = [&](int ax, int sg) { Env b = a; if (ax >= 0) b[vi].c[ax] = B.op(sg > 0 ? ADD : SUB, p.c[ax], h); Env o = call(fid, b); auto q = o.find(so); if (q == o.end() || q->second.n != 1) { why = q == o.end() ? "function " + std::to_string(fid) + " has no output '" + so + "'" : q->second.why; return B.k(NAN); } return q->second.c[0]; };
      Val g; g.n = 3; for (int k = 0; k < 3; k++) g.c[k] = B.op(DIV, B.op(SUB, f(k, 1), f(k, -1)), B.op(MUL, B.k(2), h)); if (!why.empty()) return put1(bad(why)); int m = length(g.c), ms = B.op(MAX, m, B.k(1e-8)); if (op == "normalizedistance") return put1(S(B.op(DIV, f(-1, 0), ms))); Val u; u.n = 3; for (int k = 0; k < 3; k++) u.c[k] = B.op(DIV, g.c[k], ms); v[id + ".gradient"] = g; v[id + ".vector"] = u; v[id + ".magnitude"] = S(m); return;
    }
    put1(bad("unknown node '" + op + "' in '" + fname + "'"));
  }
  // --- objects: the shape a consumer has to build, as one signed field
  static bool affine(const Json& t, double* m) { static const double I[12] = {1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0}; memcpy(m, I, sizeof I); if (t.a.size() != 12) return false; for (int i = 0; i < 12; i++) m[i] = t.a[i].d(); return true; }
  Val apply(const double* m, const Val& p) { Val r; r.n = 3; for (int i = 0; i < 3; i++) r.c[i] = B.op(ADD, sum({B.op(MUL, B.k(m[i]), p.c[0]), B.op(MUL, B.k(m[3 + i]), p.c[1]), B.op(MUL, B.k(m[6 + i]), p.c[2])}), B.k(m[9 + i])); return r; }   // row vectors: x' = x M
  struct Shape { int d = -1; int c[3] = {-1, -1, -1}; };                       // distance and, when the file gives one, colour
  bool colour = false;
  Shape join(const Shape& a, const Shape& b) { if (a.d < 0) return b; if (b.d < 0) return a; Shape r; r.d = B.op(MIN, a.d, b.d); if (a.c[0] >= 0 || b.c[0] >= 0) for (int i = 0; i < 3; i++) { int g = B.k(i == 0 ? .7 : i == 1 ? .75 : .81); r.c[i] = B.op(SEL, a.d, b.d, a.c[0] >= 0 ? a.c[i] : g, b.c[0] >= 0 ? b.c[i] : g); } return r; }
  Shape placed(const Json& t, const Val& p, const std::function<Shape(const Val&)>& f) {
    double m[12]; if (!affine(t, m)) return f(p); double c[9] = {m[4] * m[8] - m[5] * m[7], m[2] * m[7] - m[1] * m[8], m[1] * m[5] - m[2] * m[4], m[5] * m[6] - m[3] * m[8], m[0] * m[8] - m[2] * m[6], m[2] * m[3] - m[0] * m[5], m[3] * m[7] - m[4] * m[6], m[1] * m[6] - m[0] * m[7], m[0] * m[4] - m[1] * m[3]}, det = m[0] * c[0] + m[1] * c[3] + m[2] * c[6]; if (!(std::fabs(det) > 1e-30)) { fail("singular transform"); return {}; }
    double i[12]; for (int k = 0; k < 9; k++) i[k] = c[k] / det; for (int k = 0; k < 3; k++) i[9 + k] = -(m[9] * i[k] + m[10] * i[3 + k] + m[11] * i[6 + k]); Shape d = f(apply(i, p)); if (d.d < 0) return d;
    double s = 1e300; for (int k = 0; k < 3; k++) s = std::min(s, std::sqrt(m[3 * k] * m[3 * k] + m[3 * k + 1] * m[3 * k + 1] + m[3 * k + 2] * m[3 * k + 2])); if (!(std::fabs(s - 1) < 1e-9)) d.d = B.op(MUL, d.d, B.k(s)); return d;
  }
  int slab(F3 a, F3 b, const Val& p) { int q[3], o[3]; double l[3] = {a.x, a.y, a.z}, h[3] = {b.x, b.y, b.z}; for (int i = 0; i < 3; i++) { q[i] = B.op(SUB, B.op(ABS, B.op(SUB, p.c[i], B.k((l[i] + h[i]) / 2))), B.k((h[i] - l[i]) / 2)); o[i] = B.op(MAX, q[i], B.k(0)); } return B.op(ADD, length(o), B.op(MIN, B.op(MAX, q[0], B.op(MAX, q[1], q[2])), B.k(0))); }
  // colour of the volume data a mesh or level set refers to, in linear RGB
  Shape tint(int d, const Json& ref, const Val& p) {
    Shape r; r.d = d; int id = -1; if (ref.t == Json::Num) id = ref.i(-1); else if (!ref.s.empty()) { double x; if (number(ref.s.data(), ref.s.data() + ref.s.size(), x)) id = (int)x; } auto* v = colour && d >= 0 && id >= 0 ? resource(id) : nullptr; if (!v) return r;
    for (auto& c : (*v)["children"].a) if (c["tag"].s == "v:color") { auto& a = c["attrs"]; double f = -1, m[12]; number(a["functionid"].s.data(), a["functionid"].s.data() + a["functionid"].s.size(), f); Json t = Json::arr(); const str& q = a["transform"].s; for (const char *b = q.data(), *e = b + q.size(); b < e;) { double x; const char* n = number(b, e, x); if (!n) break; t.push(x); b = n; while (b < e && *b == ' ') b++; } Env in; in["pos"] = affine(t, m) ? apply(m, p) : p; Env o = call((int)f, in); auto k = o.find(a["channel"].s); if (k != o.end() && k->second.n == 3) for (int i = 0; i < 3; i++) r.c[i] = B.op(NVL, k->second.c[i], B.k(0)); }
    return r;
  }
  Shape object(const str& path, int id, const Val& p, int depth = 0) {
    str old = part; if (!path.empty()) part = path; auto done = [&](Shape r) { part = old; return r; }; auto* o = resource(id); if (!o || depth > 60) { fail(o ? "objects nested too deeply" : "object " + std::to_string(id) + " does not exist"); return done({}); } const str& k = (*o)["kind"].s;
    if (k == "mesh") { int d = -1; if (auto* l = leaf(id, 0)) d = B.leaf(l, p.c[0], p.c[1], p.c[2], 0); if (auto* l = leaf(id, 2)) { int e = B.leaf(l, p.c[0], p.c[1], p.c[2], 0); d = d < 0 ? e : B.op(MIN, d, e); } if (d < 0) fail("object " + std::to_string(id) + " is empty"); return done(tint(d, (*o)["mesh_attrs"]["v:volumeid"].s.empty() ? (*o)["mesh_attrs"]["volumeid"] : (*o)["mesh_attrs"]["v:volumeid"], p)); }
    if (k == "components") { Shape d; for (auto& c : (*o)["components"].a) { Shape e = placed(c["transform"], p, [&](const Val& q) { return object(c["attrs"]["p:path"].s, c["objectid"].i(), q, depth + 1); }); if (e.d < 0) return done({}); d = join(d, e); } if (d.d < 0) fail("object " + std::to_string(id) + " is empty"); return done(d); }
    if (k == "levelset") {
      auto& l = (*o)["levelset"]; double m[12]; Env in; in["pos"] = affine(l["transform"], m) ? apply(m, p) : p; Env r = call(l["functionid"].i(), in); auto q = r.find(l["channel"].s); if (q == r.end() || q->second.n != 1) { fail(r.count("") ? r[""].why : q == r.end() ? "the function has no output '" + l["channel"].s + "'" : q->second.why.empty() ? "a level set needs a scalar output" : q->second.why); return done({}); }
      int d = B.op(NVL, q->second.c[0], B.k(l["fallbackvalue"].d(0))), mid = l["meshid"].i(); if (l["meshbboxonly"].b) { Box b = box(mid); if (b.lo.x <= b.hi.x) d = B.op(MAX, d, slab(b.lo, b.hi, p)); } else if (auto* ml = leaf(mid, 0)) d = B.op(MAX, d, B.leaf(ml, p.c[0], p.c[1], p.c[2], 0)); return done(tint(d, l["volumeid"], p));
    }
    fail("object " + std::to_string(id) + " uses a geometry type that is not supported"); return done({});
  }
  // what: {"function": id, "outputs": [...]} or {"object": id, "path": ...} or {"build": true} or {"build": index}
  bool compile(const Json& w, Tape& t) {
    Val p; p.n = 3; for (int i = 0; i < 3; i++) p.c[i] = B.input(i); int n = 3; colour = w["color"].b; auto emit = [&](const Shape& s) { B.t.out.push_back(s.d); if (s.c[0] >= 0) for (int i : s.c) B.t.out.push_back(i); }; if (w.find("path") && !w["path"].s.empty()) part = w["path"].s;
    if (w.find("function")) {
      auto* f = resource(w["function"].i()); if (!f) return fail("function " + std::to_string(w["function"].i()) + " does not exist"); Env in; for (auto& q : (*f)["in"].a) { Val v; if (q.a[1].s == "vector" && q.a[0].s == "pos") v = p; else { v.n = q.a[1].s == "scalar" ? 1 : q.a[1].s == "vector" ? 3 : 16; for (int i = 0; i < v.n; i++) v.c[i] = B.input(n++); } in[q.a[0].s] = v; }
      Env r = call(w["function"].i(), in); std::vector<str> outs; for (auto& q : w["outputs"].a) outs.push_back(q.s); if (outs.empty()) for (auto& q : (*f)["out"].a) outs.push_back(q.a[0].s); for (auto& o : outs) { auto q = r.find(o); if (q == r.end() || !q->second.n) return fail(q != r.end() ? q->second.why : r.count("") ? r[""].why : "the function has no output '" + o + "'"); for (int i = 0; i < q->second.n; i++) B.t.out.push_back(q->second.c[i]); }
    } else if (w.find("object")) { Shape d = object("", w["object"].i(), p); if (d.d < 0) return false; emit(d); }
    else { Shape d; int k = 0, only = w["build"].t == Json::Num ? w["build"].i(-1) : -1; if (doc["models"].a.empty()) return fail("empty document"); for (auto& i : doc["models"].a[0]["build"].a) { if (only >= 0 && k++ != only) continue; Shape e = placed(i["transform"], p, [&](const Val& q) { return object(i["attrs"]["p:path"].s, i["objectid"].i(), q); }); if (e.d < 0) return false; d = join(d, e); } if (d.d < 0) return fail("nothing to build"); emit(d); }
    if (B.t.ins.size() > 50000000) return fail("graph is too large"); B.t.inputs = n; prune(B.t, nullptr, t); return true;
  }
};
}  // namespace fk
