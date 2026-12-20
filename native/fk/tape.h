// The evaluator's program: a flat list of scalar operations in dependency order. Built from 3MF functions by graph.h.
#pragma once
#include <unordered_map>
#include "util.h"
namespace fk {
enum Op : u8 { CONST, INPUT, ADD, SUB, MUL, DIV, MIN, MAX, ABS, SQRT, SIN, COS, TAN, ASIN, ACOS, ATAN, ATAN2, FMOD, MOD, POW, EXP, LOG, LOG2, LOG10, SINH, COSH, TANH, ROUND, CEIL, FLOOR, SIGN, FRACT, SEL, NVL, LEAF, NOPS };
struct Iv { double lo, hi; bool nan = false; };                                                         // nan: the result can also be undefined somewhere in the box
inline const Iv ALL{-INFINITY, INFINITY}, ANY{-INFINITY, INFINITY, true};

// A distance source outside the graph: mesh, beam lattice, image stack or exact BRep. `out` picks the channel.
// Values of a source at point sets seen before. Changing a parameter moves few samples of a mesh, so most distances to imported parts are found here.
struct Memo {
#ifdef __wasm__
  struct Lock { void lock() {} void unlock() {} }; static constexpr int NS = 1; static constexpr size_t LIMIT = 96u << 20;
#else
  using Lock = std::mutex; static constexpr int NS = 64; static constexpr size_t LIMIT = 512u << 20;
#endif
  using Map = std::unordered_map<u64, std::unique_ptr<float[]>>; struct Shard { Lock m; Map now, old; size_t size = 0; }; Shard s[NS];
  static u64 key(const float* x, const float* y, const float* z, int n, int out) { u64 h = 0x9E3779B97F4A7C15ull * (u64)(n * 8 + out + 1); for (const float* p : {x, y, z}) { int i = 0; for (; i + 2 <= n; i += 2) { u64 w; memcpy(&w, p + i, 8); h = (h ^ w) * 0xD6E8FEB86659FD93ull; h ^= h >> 32; } if (i < n) { u32 w; memcpy(&w, p + i, 4); h = (h ^ w) * 0xD6E8FEB86659FD93ull; h ^= h >> 32; } } return h; }
  bool get(u64 k, float* r, int n) { Shard& q = s[k % NS]; std::lock_guard<Lock> g(q.m); auto i = q.now.find(k); if (i == q.now.end()) { auto o = q.old.find(k); if (o == q.old.end()) return false; i = q.now.emplace(k, std::move(o->second)).first; q.old.erase(o); q.size += n * 4 + 64; } memcpy(r, i->second.get(), n * 4); return true; }
  void put(u64 k, const float* r, int n) { std::unique_ptr<float[]> v(new float[n]); memcpy(v.get(), r, n * 4); Shard& q = s[k % NS]; std::lock_guard<Lock> g(q.m); if ((q.size += n * 4 + 64) > LIMIT / NS / 2) { q.old = std::move(q.now); q.now = Map(); q.size = n * 4 + 64; } q.now[k] = std::move(v); }
};
struct Leaf {
  virtual ~Leaf() {}
  virtual void eval(const float* x, const float* y, const float* z, float* r, int n, int out) const = 0;
  virtual Iv bound(Iv, Iv, Iv, int) const { return ALL; }
  enum Kind { OTHER, MESH, SHEET, BEAMS, IMAGE }; virtual Kind kind() const { return OTHER; }                  // what the GPU can evaluate: closed mesh, open mesh, beam lattice, image stack
  virtual bool pack(std::vector<u32>&) const { return false; }                                                 // the source as 32-bit words for the shaders of js/gpu.js
  virtual bool extent(float*) const { return false; }                                                          // box: low corner, high corner
  std::unique_ptr<Memo> memo;   // set by sources that are slower than a lookup
  void recall(const float* x, const float* y, const float* z, float* r, int n, int out) const { if (!memo) return eval(x, y, z, r, n, out); u64 k = Memo::key(x, y, z, n, out); if (memo->get(k, r, n)) return; eval(x, y, z, r, n, out); memo->put(k, r, n); }
};
// True distance fields change by at most one unit per unit moved, so one sample bounds a whole box.
struct DistanceLeaf : Leaf { DistanceLeaf() { memo = std::make_unique<Memo>(); } Iv bound(Iv x, Iv y, Iv z, int) const override { double a = x.hi - x.lo, b = y.hi - y.lo, c = z.hi - z.lo; if (!(a + b + c < 1e30)) return ALL; float X = float(x.lo + a / 2), Y = float(y.lo + b / 2), Z = float(z.lo + c / 2), d; recall(&X, &Y, &Z, &d, 1, 0); double r = std::sqrt(a * a + b * b + c * c) / 2 * 1.00001 + 1e-6 * (std::fabs(X) + std::fabs(Y) + std::fabs(Z)); return {d - r, d + r}; } };

struct Ins { Op op; int a = -1, b = -1, c = -1, d = -1; double k = 0; bool operator==(const Ins& o) const { return op == o.op && a == o.a && b == o.b && c == o.c && d == o.d && !memcmp(&k, &o.k, 8); } };
struct InsHash { size_t operator()(const Ins& i) const { u64 h, k; memcpy(&k, &i.k, 8); h = i.op; for (u64 v : {(u64)(u32)i.a, (u64)(u32)i.b, (u64)(u32)i.c, (u64)(u32)i.d, k}) h = (h ^ v) * 0x9e3779b97f4a7c15ull, h ^= h >> 29; return h; } };
struct Param { str name, tag; double value; int ins; double lo = 0, hi = 0; };          // lo, hi: used instead of value when the tape is `ranged`
struct Tape { std::vector<Ins> ins; std::vector<int> out; std::vector<Param> params; std::vector<const Leaf*> leaves; int inputs = 3; bool ranged = false; };

// one operation on plain numbers; used for constant folding
inline double apply(Op o, double a, double b = 0, double c = 0, double d = 0) {
  switch (o) { case ADD: return a + b; case SUB: return a - b; case MUL: return a * b; case DIV: return a / b; case MIN: return b < a ? b : a; case MAX: return b > a ? b : a; case ABS: return std::fabs(a); case SQRT: return std::sqrt(a); case SIN: return std::sin(a); case COS: return std::cos(a); case TAN: return std::tan(a); case ASIN: return std::asin(a); case ACOS: return std::acos(a); case ATAN: return std::atan(a); case ATAN2: return std::atan2(a, b); case FMOD: return std::fmod(a, b); case MOD: return a - b * std::floor(a / b); case POW: return std::pow(a, b); case EXP: return std::exp(a); case LOG: return std::log(a); case LOG2: return std::log2(a); case LOG10: return std::log10(a); case SINH: return std::sinh(a); case COSH: return std::cosh(a); case TANH: return std::tanh(a); case ROUND: return std::round(a); case CEIL: return std::ceil(a); case FLOOR: return std::floor(a); case SIGN: return (a > 0) - (a < 0); case FRACT: return a - std::floor(a); case SEL: return a < b ? c : d; case NVL: return std::isnan(a) ? b : a; default: return NAN; }
}

struct Build {
  Tape t; std::unordered_map<Ins, int, InsHash> seen;
  int emit(Ins i) { auto f = seen.find(i); if (f != seen.end()) return f->second; int n = (int)t.ins.size(); t.ins.push_back(i); seen.emplace(i, n); return n; }
  int k(double v) { return emit({CONST, -1, -1, -1, -1, v}); }
  int input(int i) { return emit({INPUT, i}); }
  int param(const str& name, const str& tag, double v) { for (auto& p : t.params) if (p.name == name) return p.ins; int n = (int)t.ins.size(); t.ins.push_back({CONST, -2, (int)t.params.size(), -1, -1, v}); t.params.push_back({name, tag, v, n}); return n; }
  bool isK(int i) const { return t.ins[i].op == CONST && t.ins[i].a == -1; } bool isK(int i, double v) const { return isK(i) && t.ins[i].k == v; }
  int op(Op o, int a, int b = -1, int c = -1, int d = -1) {
    bool all = true; for (int i : {a, b, c, d}) if (i >= 0 && !isK(i)) all = false; auto v = [&](int i) { return i < 0 ? 0.0 : t.ins[i].k; }; if (all) return k(apply(o, v(a), v(b), v(c), v(d)));
    if (o == ADD) { if (isK(a, 0)) return b; if (isK(b, 0)) return a; if (a > b) std::swap(a, b); } if (o == MUL) { if (isK(a, 1)) return b; if (isK(b, 1)) return a; if (isK(a, 0) || isK(b, 0)) return k(0); if (a > b) std::swap(a, b); } if (o == SUB && isK(b, 0)) return a; if (o == DIV && isK(b, 1)) return a; if ((o == MIN || o == MAX) && a == b) return a; if (o == SEL && c == d) return c;
    return emit({o, a, b, c, d});
  }
  int leaf(const Leaf* l, int x, int y, int z, int out) { int i = 0; while (i < (int)t.leaves.size() && t.leaves[i] != l) i++; if (i == (int)t.leaves.size()) t.leaves.push_back(l); return emit({LEAF, x, y, z, out, (double)i}); }
};
inline bool hasArg(const Ins& i, int k) { return i.op == CONST || i.op == INPUT ? false : i.op == LEAF ? k < 3 : k == 0 || (k == 1 && i.b >= 0) || (k == 2 && i.c >= 0) || (k == 3 && i.d >= 0); }
inline int& arg(Ins& i, int k) { return k == 0 ? i.a : k == 1 ? i.b : k == 2 ? i.c : i.d; } inline int arg(const Ins& i, int k) { return k == 0 ? i.a : k == 1 ? i.b : k == 2 ? i.c : i.d; }
// Drops operations no output needs. `alias` optionally redirects a result to another one (the winning side of a min or max).
inline void prune(const Tape& t, const std::vector<int>* alias, Tape& r) {
  int n = (int)t.ins.size(); auto res = [&](int i) { if (alias) while ((*alias)[i] != i) i = (*alias)[i]; return i; }; std::vector<int> m(n, -1); for (int o : t.out) m[res(o)] = 0;
  for (int i = n; i--;) if (m[i] == 0) for (int k = 0; k < 4; k++) if (hasArg(t.ins[i], k)) m[res(arg(t.ins[i], k))] = 0;
  r.ins.clear(); r.out.clear(); r.leaves = t.leaves; r.inputs = t.inputs; r.ranged = t.ranged; r.params = t.params; for (auto& p : r.params) p.ins = -1; for (int i = 0; i < n; i++) if (m[i] == 0) { Ins q = t.ins[i]; for (int k = 0; k < 4; k++) if (hasArg(q, k)) arg(q, k) = m[res(arg(q, k))]; m[i] = (int)r.ins.size(); if (q.op == CONST && q.a == -2) r.params[q.b].ins = m[i]; r.ins.push_back(q); } for (int o : t.out) r.out.push_back(m[res(o)]);
}

inline Iv ivTrig(Iv a, double phase) { if (!(a.hi - a.lo < 6.2831853)) return {-1, 1}; const double T = 6.283185307179586; double lo = std::min(std::sin(a.lo + phase), std::sin(a.hi + phase)), hi = std::max(std::sin(a.lo + phase), std::sin(a.hi + phase)); auto has = [&](double at) { return std::floor((a.hi + phase - at) / T) > std::floor((a.lo + phase - at) / T) || std::fabs(std::remainder(a.lo + phase - at, T)) < 1e-9; }; if (has(T / 4)) hi = 1; if (has(-T / 4)) lo = -1; return {lo - 1e-7, hi + 1e-7}; }
// Angle of the points (b, a): exact unless the box holds the origin or the jump from pi to -pi
inline Iv ivAtan2(Iv y, Iv x) { if ((x.lo <= 0 && y.lo <= 0 && y.hi >= 0) || std::isnan(x.lo + x.hi + y.lo + y.hi)) return {-3.1415928, 3.1415928}; double c[4] = {std::atan2(y.lo, x.lo), std::atan2(y.lo, x.hi), std::atan2(y.hi, x.lo), std::atan2(y.hi, x.hi)}; return {*std::min_element(c, c + 4) - 1e-7, *std::max_element(c, c + 4) + 1e-7}; }
// Range of every operation over a box. pick[i]: 0 both sides matter, 1 only a (or c of select), 2 only b (or d).
inline void intervals(const Tape& t, const Iv* in, std::vector<Iv>& v, std::vector<u8>& pick) {
  int n = (int)t.ins.size(); v.resize(n); pick.assign(n, 0); auto pad = [](double lo, double hi) -> Iv { if (std::isnan(lo) || std::isnan(hi)) return ANY; return {lo, hi}; };
  for (int i = 0; i < n; i++) {
    const Ins& q = t.ins[i]; Iv a = q.op > INPUT && q.a >= 0 ? v[q.a] : Iv{0, 0}, b = q.op > INPUT && q.b >= 0 ? v[q.b] : Iv{0, 0}, r = ANY; auto mono = [&](auto f) { return pad(f(a.lo), f(a.hi)); };
    switch (q.op) {
      case CONST: r = {q.k, q.k}; if (t.ranged && q.a == -2) r = {t.params[q.b].lo, t.params[q.b].hi}; break; case INPUT: r = in[q.a]; break; case ADD: r = pad(a.lo + b.lo, a.hi + b.hi); break; case SUB: r = pad(a.lo - b.hi, a.hi - b.lo); break;
      case MUL: if (q.a == q.b) { double x = std::fabs(a.lo), y = std::fabs(a.hi); r = pad(a.lo <= 0 && a.hi >= 0 ? 0 : std::min(x * x, y * y), std::max(x * x, y * y)); } else { double p[4] = {a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi}; bool bad = false; for (double x : p) bad |= std::isnan(x); if (!bad) r = {*std::min_element(p, p + 4), *std::max_element(p, p + 4)}; } break;
      case TAN: r = ALL; break; case DIV: if (b.lo > 0 || b.hi < 0) { double p[4] = {a.lo / b.lo, a.lo / b.hi, a.hi / b.lo, a.hi / b.hi}; bool bad = false; for (double x : p) bad |= std::isnan(x); if (!bad) r = {*std::min_element(p, p + 4), *std::max_element(p, p + 4)}; } break;
      case MIN: r = {std::min(a.lo, b.lo), std::min(a.hi, b.hi)}; if (a.hi < b.lo) pick[i] = 1; else if (b.hi < a.lo) pick[i] = 2; break; case MAX: r = {std::max(a.lo, b.lo), std::max(a.hi, b.hi)}; if (a.lo > b.hi) pick[i] = 1; else if (b.lo > a.hi) pick[i] = 2; break;
      case SEL: { Iv c = v[q.c], d = v[q.d]; if (a.hi < b.lo) { r = c; pick[i] = 1; } else if (a.lo >= b.hi && a.lo > -INFINITY) { r = d; pick[i] = 2; } else r = {std::min(c.lo, d.lo), std::max(c.hi, d.hi)}; break; }
      case ABS: r = a.lo >= 0 ? a : a.hi <= 0 ? Iv{-a.hi, -a.lo} : Iv{0, std::max(-a.lo, a.hi)}; break; case SQRT: r = {a.lo > 0 ? std::sqrt(a.lo) : 0, a.hi > 0 ? std::sqrt(a.hi) : 0, a.lo < 0}; break; case SIN: r = ivTrig(a, 0); break; case COS: r = ivTrig(a, 1.5707963267948966); break;
      case ASIN: r = {-1.5707964, 1.5707964, a.lo < -1 || a.hi > 1}; if (a.lo >= -1 && a.hi <= 1) r = mono([](double x) { return std::asin(x); }); break; case ACOS: r = {0, 3.1415927, a.lo < -1 || a.hi > 1}; if (a.lo >= -1 && a.hi <= 1) r = pad(std::acos(a.hi), std::acos(a.lo)); break; case ATAN: r = mono([](double x) { return std::atan(x); }); break; case ATAN2: r = ivAtan2(a, b); break;
      case MOD: if (b.lo == b.hi && b.lo > 0 && std::isfinite(a.lo) && std::isfinite(a.hi)) { double p = b.lo, k = std::floor(a.lo / p); r = std::floor(a.hi / p) == k ? Iv{std::max(0., a.lo - k * p), std::min(p, a.hi - k * p)} : Iv{0, p}; } else if (std::isfinite(b.lo) && std::isfinite(b.hi)) r = {std::min(0., b.lo), std::max(0., b.hi), b.lo <= 0 && b.hi >= 0}; break;
      case FMOD: { double m = std::max(std::fabs(b.lo), std::fabs(b.hi)); r = {a.lo >= 0 ? 0 : std::max(-m, a.lo), a.hi <= 0 ? 0 : std::min(m, a.hi), b.lo <= 0 && b.hi >= 0}; break; } case FRACT: { double k = std::floor(a.lo); r = std::isfinite(a.lo) && std::floor(a.hi) == k ? Iv{a.lo - k, a.hi - k} : Iv{0, 1}; break; }
      case POW: if (a.lo > 0) { double p[4] = {std::pow(a.lo, b.lo), std::pow(a.lo, b.hi), std::pow(a.hi, b.lo), std::pow(a.hi, b.hi)}; r = pad(*std::min_element(p, p + 4), *std::max_element(p, p + 4)); } break;
      case EXP: r = mono([](double x) { return std::exp(x); }); break; case LOG: if (a.lo > 0) r = mono([](double x) { return std::log(x); }); break; case LOG2: if (a.lo > 0) r = mono([](double x) { return std::log2(x); }); break; case LOG10: if (a.lo > 0) r = mono([](double x) { return std::log10(x); }); break; case SINH: r = mono([](double x) { return std::sinh(x); }); break; case COSH: { double m = std::max(std::fabs(a.lo), std::fabs(a.hi)); r = {a.lo <= 0 && a.hi >= 0 ? 1 : std::cosh(std::min(std::fabs(a.lo), std::fabs(a.hi))), std::cosh(m)}; break; } case TANH: r = mono([](double x) { return std::tanh(x); }); break;
      case ROUND: r = mono([](double x) { return std::round(x); }); break; case CEIL: r = mono([](double x) { return std::ceil(x); }); break; case FLOOR: r = mono([](double x) { return std::floor(x); }); break; case SIGN: r = {a.lo > 0 ? 1. : a.lo == 0 ? 0. : -1., a.hi < 0 ? -1. : a.hi == 0 ? 0. : 1.}; break; case NVL: r = a.nan ? Iv{std::min(a.lo, b.lo), std::max(a.hi, b.hi), b.nan} : a; if (!a.nan) pick[i] = 1; v[i] = r; continue;
      case LEAF: r = t.leaves[(int)q.k]->bound(v[q.a], v[q.b], v[q.c], q.d); break; default: break;
    }
    if (q.op > INPUT) for (int k = 0; k < 4; k++) if (hasArg(q, k) && !(pick[i] && q.op == SEL && k == (pick[i] == 1 ? 3 : 2))) r.nan |= v[arg(q, k)].nan;
    v[i] = r;
  }
}
// The same field restricted to a box: sides of min, max and select that cannot win there are dropped.
inline void specialize(const Tape& t, const std::vector<u8>& pick, Tape& r) { int n = (int)t.ins.size(); std::vector<int> al(n); for (int i = 0; i < n; i++) { const Ins& q = t.ins[i]; al[i] = !pick[i] ? i : q.op == SEL ? (pick[i] == 1 ? q.c : q.d) : pick[i] == 1 ? q.a : q.b; } prune(t, &al, r); }

// Register-allocated tape, evaluated in batches so each operation is a simple loop the compiler turns into SIMD.
constexpr int BATCH = 256;
#ifdef __clang__
#define FK_VEC _Pragma("clang loop vectorize(assume_safety)")
#else
#define FK_VEC _Pragma("GCC ivdep")
#endif
// atan2(y, x), or atan(y) without x: Cephes' polynomial after one division, without branches so that the compiler can vectorise it. Within 3e-7.
inline void atanf_n(const float* y, const float* x, float* r, int n) {
  FK_VEC for (int i = 0; i < n; i++) {
    float X = x ? x[i] : 1.f, b = std::fabs(X), a = std::fabs(y[i]); bool hi = a > 2.41421356f * b, mid = a > .41421356f * b; float p = hi ? -b : mid ? a - b : a, q = hi ? a : mid ? a + b : b, o = hi ? 1.57079633f : mid ? .785398163f : 0.f, t = p / (q > 0 ? q : 1.f), z = t * t;
    float v = o + t + t * z * (((8.05374449538e-2f * z - 1.38776856032e-1f) * z + 1.99777106478e-1f) * z - 3.33329491539e-1f); v = X < 0 ? 3.14159265f - v : v; r[i] = std::copysign(v, y[i]);
  }
}
inline void sincosf_n(const float* a, float* r, int n, int shift) {
  FK_VEC for (int i = 0; i < n; i++) { float x = a[i], q = __builtin_rintf(x * 0.636619772f); int k = (int)q + shift; float y = ((x - q * 1.5703125f) - q * 4.837512969970703125e-4f) - q * 7.549789948768648e-8f, z = y * y; float s = y + y * z * (-1.6666654611e-1f + z * (8.3321608736e-3f - z * 1.9515295891e-4f)), c = 1 - .5f * z + z * z * (4.166664568298827e-2f + z * (-1.388731625493765e-3f + z * 2.443315711809948e-5f)); float v = k & 1 ? c : s; r[i] = k & 2 ? -v : v; }
}
struct Prog {
  bool remember = false;   // look distances up in the memo of each source
  struct C { Op op; int r, a, b, c, d; float k; }; std::vector<C> code; std::vector<int> out; int regs = 0; std::vector<const Leaf*> leaves;
  void build(const Tape& t) {
    int n = (int)t.ins.size(); std::vector<int> last(n, -1), reg(n, -1), freeR; for (int i = 0; i < n; i++) for (int k = 0; k < 4; k++) if (hasArg(t.ins[i], k)) last[arg(t.ins[i], k)] = i; for (int o : t.out) last[o] = n; leaves = t.leaves; code.clear(); regs = 0;
    for (int i = 0; i < n; i++) { const Ins& q = t.ins[i]; C c{q.op, 0, -1, -1, -1, -1, (float)q.k}; int* A[4] = {&c.a, &c.b, &c.c, &c.d}; if (q.op == INPUT) c.a = q.a; if (q.op == LEAF) c.d = q.d; for (int k = 0; k < 4; k++) if (hasArg(q, k)) *A[k] = reg[arg(q, k)]; if (q.op != LEAF) for (int k = 0; k < 4; k++) if (hasArg(q, k)) { int s = arg(q, k); if (last[s] == i) { freeR.push_back(reg[s]); last[s] = -2; } } if (freeR.empty()) c.r = regs++; else { c.r = freeR.back(); freeR.pop_back(); } if (q.op == LEAF) for (int k = 0; k < 3; k++) { int s = arg(q, k); if (last[s] == i) { freeR.push_back(reg[s]); last[s] = -2; } } reg[i] = c.r; code.push_back(c); }
    out.clear(); for (int o : t.out) out.push_back(reg[o]);
  }
  // in[k] and res[k] hold n <= BATCH values each; mem is scratch owned by the calling thread
  void run(const float* const* in, float* const* res, int n, std::vector<float>& mem) const {
    mem.resize((size_t)std::max(regs, 1) * BATCH); float* M = mem.data();
    for (const C& q : code) {
      float* r = M + (size_t)q.r * BATCH; const float *a = q.a >= 0 ? M + (size_t)q.a * BATCH : nullptr, *b = q.b >= 0 ? M + (size_t)q.b * BATCH : nullptr, *c = q.c >= 0 ? M + (size_t)q.c * BATCH : nullptr, *d = M + (size_t)std::max(q.d, 0) * BATCH;
#define FK_EACH(e) FK_VEC for (int i = 0; i < n; i++) r[i] = e; break
      switch (q.op) {
        case CONST: FK_EACH(q.k); case INPUT: memcpy(r, in[q.a], n * 4); break; case ADD: FK_EACH(a[i] + b[i]); case SUB: FK_EACH(a[i] - b[i]); case MUL: FK_EACH(a[i] * b[i]); case DIV: FK_EACH(a[i] / b[i]); case MIN: FK_EACH(b[i] < a[i] ? b[i] : a[i]); case MAX: FK_EACH(b[i] > a[i] ? b[i] : a[i]); case ABS: FK_EACH(std::fabs(a[i])); case SQRT: FK_EACH(std::sqrt(a[i]));
        case SIN: sincosf_n(a, r, n, 0); break; case COS: sincosf_n(a, r, n, 1); break; case TAN: FK_EACH(std::tan(a[i])); case ASIN: FK_EACH(std::asin(a[i])); case ACOS: FK_EACH(std::acos(a[i])); case ATAN: atanf_n(a, nullptr, r, n); break; case ATAN2: atanf_n(a, b, r, n); break; case FMOD: FK_EACH(std::fmod(a[i], b[i])); case MOD: FK_EACH(a[i] - b[i] * std::floor(a[i] / b[i])); case POW: FK_EACH(std::pow(a[i], b[i])); case EXP: FK_EACH(std::exp(a[i])); case LOG: FK_EACH(std::log(a[i])); case LOG2: FK_EACH(std::log2(a[i])); case LOG10: FK_EACH(std::log10(a[i])); case SINH: FK_EACH(std::sinh(a[i])); case COSH: FK_EACH(std::cosh(a[i])); case TANH: FK_EACH(std::tanh(a[i]));
        case ROUND: FK_EACH(std::round(a[i])); case CEIL: FK_EACH(std::ceil(a[i])); case FLOOR: FK_EACH(std::floor(a[i])); case SIGN: FK_EACH(float(a[i] > 0) - float(a[i] < 0)); case FRACT: FK_EACH(a[i] - std::floor(a[i])); case SEL: FK_EACH(a[i] < b[i] ? c[i] : d[i]); case NVL: FK_EACH(a[i] != a[i] ? b[i] : a[i]);
        case LEAF: remember ? leaves[(int)q.k]->recall(a, b, c, r, n, q.d) : leaves[(int)q.k]->eval(a, b, c, r, n, q.d); break; default: break;
      }
#undef FK_EACH
    }
    for (size_t k = 0; k < out.size(); k++) memcpy(res[k], M + (size_t)out[k] * BATCH, n * 4);
  }
};

}  // namespace fk
