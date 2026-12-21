// The tape for WebGPU: WGSL for its value, for its range over a box, and for the places where it reads imported geometry. js/gpu.js holds the rest of the shaders.
#pragma once
#include <algorithm>
#include <array>
#include <functional>
#include "leaves.h"
namespace fk {
inline str wnum(double k) { float f = (float)k; if (!std::isfinite(f)) f = f > 0 ? 1e38f : -1e38f; str r; put(r, f); if (r.find_first_of(".e") == str::npos) r += ".0"; return "(" + r + ")"; }
// In min(x, max(c, h)) the value of h matters only where c < x: far from one body of a union, its box says enough. For each such min: the instructions that only h needs.
// -> for every instruction the min that it waits for, or -1. Blocks lie inside each other or apart. An image is read once for all its channels, so later channels count as users of the first.
inline std::vector<int> waits(const Tape& t, const std::vector<int>& first) {
  size_t n = t.ins.size(); std::vector<int> of(n, -1), uses(n, 0), cost(n, 1); std::vector<std::array<int, 5>> from(n); auto free = [&](int i) { return i >= 0 && t.ins[i].op != CONST && t.ins[i].op != INPUT; };
  for (size_t i = 0; i < n; i++) { const Ins& q = t.ins[i]; from[i] = {q.a, q.b, q.c, q.op == LEAF ? -1 : q.d, first[i] == (int)i ? -1 : first[i]}; if (!free((int)i)) from[i].fill(-1); for (int& j : from[i]) if (!free(j)) j = -1; else uses[j]++; if (q.op == LEAF) cost[i] = 30; else if (q.op >= SIN && q.op <= TANH && q.op != FMOD && q.op != MOD) cost[i] = 3; }
  for (int o : t.out) if (free(o)) uses[o] += 1 << 20;
  std::vector<int> left(n, 0), in; for (size_t M = n; M-- > 0;) {
    if (t.ins[M].op != MIN || t.ins[M].a == t.ins[M].b) continue; int best = 24; std::vector<int> keep;
    for (int m : {t.ins[M].a, t.ins[M].b}) { if (!free(m) || t.ins[m].op != MAX || uses[m] != 1 || t.ins[m].a == t.ins[m].b) continue; for (int h : {t.ins[m].a, t.ins[m].b}) {
      if (!free(h) || uses[h] != 1) continue; in.assign(1, h); int sum = 0; std::vector<int> seen; for (size_t k = 0; k < in.size(); k++) { sum += cost[in[k]]; for (int j : from[in[k]]) if (j >= 0) { if (!left[j]) seen.push_back(j); if (++left[j] == uses[j]) in.push_back(j); } } for (int j : seen) left[j] = 0;
      if (sum > best) { best = sum; keep = in; keep.push_back(m); } } }
    for (int i : keep) of[i] = (int)M;
  } return of;
}
// fn NAME(p: vec3f) -> f32 (or an array for several outputs). Parameters are read with PARAM(i), sources with <leaf><i>(p, channel), or (p, channel, how many sources were read before).
// For js/gpu.js (any other name than LEAF) image stacks are read with texels(image, channels, p), once for all channels at a place: every call is copied into the shader by its compiler, which takes long otherwise.
inline str wgsl(const Tape& t, const str& name, const str& leaf = "LEAF", bool number = false) {
  static const char* const F[] = {"", "", "+", "-", "*", "/", "min", "max", "abs", "sqrt", "sin", "cos", "tan", "asin", "acos", "atan", "atan2", "%", "", "", "exp", "log", "log2", "", "sinh", "cosh", "tanh", "", "ceil", "floor", "sign", "fract"};
  const str N = std::to_string(t.out.size()), type = t.out.size() == 1 ? str("f32") : "array<f32, " + N + ">"; str s = "fn " + name + "(p: vec3f) -> " + type + " {\n"; bool pow = false; int reads = 0;
  auto v = [&](int i) -> str { const Ins& q = t.ins[i]; if (q.op == INPUT) return q.a < 3 ? str("p.") + "xyz"[q.a] : "INPUT(" + std::to_string(q.a) + ")"; if (q.op == CONST) return q.a == -2 ? "PARAM(" + std::to_string(q.b) + ")" : wnum(q.k); return "t" + std::to_string(i); };
  std::vector<int> one(t.ins.size()); for (size_t i = 0; i < one.size(); i++) one[i] = (int)i;
  if (leaf != "LEAF") for (size_t i = 0; i < one.size(); i++) if (const Ins& q = t.ins[i]; q.op == LEAF && t.leaves[(int)q.k]->kind() == Leaf::IMAGE) { size_t j = 0; auto* im = (const ImageLeaf*)t.leaves[(int)q.k]; auto same = [&](const Ins& o) { return o.op == LEAF && o.k == q.k && o.a == q.a && o.b == q.b && o.c == q.c && im->channel(o.d) >= 0; }; if (im->channel(q.d) >= 0) { while (!same(t.ins[j])) j++; one[i] = (int)j; } }
  std::vector<int> of = leaf == "LEAF" || number || t.out.size() > 1 ? std::vector<int>(one.size(), -1) : waits(t, one); std::vector<std::vector<int>> block(one.size()); for (size_t i = 0; i < of.size(); i++) if (of[i] >= 0) block[of[i]].push_back((int)i);
  std::function<void(size_t)> line = [&](size_t i) {
    const Ins& q = t.ins[i]; if (q.op == CONST || q.op == INPUT) return; str a = v(q.a), b = q.b >= 0 ? v(q.b) : "", e;
    if (!block[i].empty()) {   // the last instruction of a block is the max
      int m = block[i].back(), x = q.a == m ? q.b : q.a; auto inside = [&](int k) { return k >= 0 && std::binary_search(block[i].begin(), block[i].end(), k); }; int c = inside(t.ins[m].a) ? t.ins[m].b : t.ins[m].a;
      s += "  var t" + std::to_string(i) + " = " + v(x) + ";\n  if (" + v(c) + " < t" + std::to_string(i) + ") {\n"; for (int k : block[i]) line(k); s += "  t" + std::to_string(i) + " = min(t" + std::to_string(i) + ", " + v(m) + ");\n  }\n"; return;
    }
    if (q.op == LEAF && leaf != "LEAF" && t.leaves[(int)q.k]->kind() == Leaf::IMAGE) {
      auto* im = (const ImageLeaf*)t.leaves[(int)q.k]; reads++; int c = im->channel(q.d); size_t j = one[i]; if (c < 0) { s += "  let t" + std::to_string(i) + " = 1.0;\n"; return; }
      if (j == i) s += "  let m" + std::to_string(i) + " = texels(SRC[" + std::to_string((int)q.k) + "u], " + std::to_string(im->ch) + "u, vec3f(" + a + ", " + b + ", " + v(q.c) + "));\n"; s += "  let t" + std::to_string(i) + " = " + wnum((double)im->lo0 * im->scale + im->off) + " + " + wnum((double)im->span * im->scale) + " * m" + std::to_string(j) + "." + "xyzw"[c] + ";\n"; return;
    }
    switch (q.op) {
      case ADD: case SUB: case MUL: case DIV: case FMOD: e = a + " " + F[q.op] + " " + b; break; case MOD: e = a + " - " + b + " * floor(" + a + " / " + b + ")"; break; case LOG10: e = "log(" + a + ") * 0.4342944819"; break; case ROUND: e = "sign(" + a + ") * floor(abs(" + a + ") + 0.5)"; break;
      case SEL: e = "select(" + v(q.d) + ", " + v(q.c) + ", " + a + " < " + b + ")"; break; case NVL: e = a; break; case LEAF: e = leaf + std::to_string((int)q.k) + "(vec3f(" + a + ", " + b + ", " + v(q.c) + "), " + std::to_string(q.d) + (number ? ", " + std::to_string(reads++) : str()) + ")"; break;
      case POW: pow = true; e = name + "_pow(" + a + ", " + b + ")"; break; case MIN: case MAX: case ATAN2: e = str(F[q.op]) + "(" + a + ", " + b + ")"; break; default: e = str(F[q.op]) + "(" + a + ")";
    }
    s += "  let t" + std::to_string(i) + " = " + e + ";\n";
  };
  for (size_t i = 0; i < t.ins.size(); i++) if (of[i] < 0) line(i);
  s += "  return "; if (t.out.size() == 1) s += v(t.out[0]); else { s += type + "("; for (size_t k = 0; k < t.out.size(); k++) s += (k ? ", " : "") + v(t.out[k]); s += ")"; } s += ";\n}\n";
  if (pow) s += "fn " + name + "_pow(a: f32, b: f32) -> f32 { let r = pow(abs(a), b); return select(r, -r, a < 0.0 && abs(b % 2.0) == 1.0); }\n"; return s;
}
// The same in interval arithmetic: fn NAME(lo: vec3f, hi: vec3f) -> vec2f. Sources are bounded by RANGE<i>(lo, hi, channel).
// With `reads`, nothing is returned and MARK(i, lo, hi) is called for the boxes at which each distance source is evaluated.
inline str wgslRange(const Tape& t, const str& name, bool reads = false) {
  static const char* const F[] = {"", "", "iAdd", "iSub", "iMul", "iDiv", "min", "max", "iAbs", "iSqrt", "iSin", "iCos", "iAny", "iAsin", "iAcos", "atan", "iAtan2", "iFmod", "iMod", "iPow", "iExp", "iLog", "iLog2", "iLog10", "iSinh", "iCosh", "tanh", "iRound", "ceil", "floor", "sign", "iFract"};
  str s = "fn " + name + "(lo: vec3f, hi: vec3f)" + (reads ? "" : " -> vec2f") + " {\n"; auto id = [](int i) { return std::to_string(i); };
  auto v = [&](int i) -> str { const Ins& q = t.ins[i]; if (q.op == INPUT) { str c(1, "xyz"[q.a]); return "vec2f(lo." + c + ", hi." + c + ")"; } if (q.op == CONST) return q.a == -2 ? "vec2f(PARAM(" + id(q.b) + "))" : "vec2f" + wnum(std::min(1e18, std::max(-1e18, q.k))); return "t" + id(i); }; auto side = [&](int i, int k) -> str { const Ins& q = t.ins[i]; if (q.op == INPUT) return str(k ? "hi." : "lo.") + "xyz"[q.a]; if (q.op == CONST) return q.a == -2 ? "PARAM(" + id(q.b) + ")" : wnum(q.k); return "t" + id(i) + (k ? ".y" : ".x"); };
  for (size_t i = 0; i < t.ins.size(); i++) {
    const Ins& q = t.ins[i]; if (q.op == CONST || q.op == INPUT) continue; str a = v(q.a), b = q.b >= 0 ? v(q.b) : "", e; auto K = [&](int j) { return t.ins[j].op == CONST; };
    switch (q.op) {
      case ADD: e = K(q.a) || K(q.b) ? (K(q.a) ? b + " + " + side(q.a, 0) : a + " + " + side(q.b, 0)) : a + " + " + b; break; case SUB: e = K(q.b) ? a + " - " + side(q.b, 0) : a + " - " + b + ".yx"; break; case MUL: e = q.a == q.b ? "iSqr(" + a + ")" : K(q.a) || K(q.b) ? "iScale(" + (K(q.a) ? b : a) + ", " + side(K(q.a) ? q.a : q.b, 0) + ")" : "iMul(" + a + ", " + b + ")"; break;
      case SEL: e = "iSel(" + a + ", " + b + ", " + v(q.c) + ", " + v(q.d) + ")"; break; case NVL: e = a; break; case CEIL: case FLOOR: case SIGN: case TANH: case ATAN: e = str(F[q.op]) + "(" + a + ")"; break;
      case LEAF: { str l = "vec3f(" + side(q.a, 0) + ", " + side(q.b, 0) + ", " + side(q.c, 0) + "), vec3f(" + side(q.a, 1) + ", " + side(q.b, 1) + ", " + side(q.c, 1) + ")"; auto k = t.leaves[(int)q.k]->kind(); if (reads && k != Leaf::IMAGE) s += "  MARK(" + id((int)q.k) + "u, " + l + ");\n"; e = "RANGE" + id((int)q.k) + "(" + l + ", " + id(q.d) + ")"; break; }
      default: e = str(F[q.op]) + "(" + a + (hasArg(q, 1) ? ", " + b : "") + ")";
    }
    s += "  let t" + id((int)i) + " = " + e + ";\n";
  }
  if (!reads) s += "  return " + v(t.out[0]) + ";\n"; return s + "}\n";
}
// Everything js/gpu.js needs to draw a tape whose first output is a distance and whose next three, if there are any, a colour.
inline bool gpu(const Tape& T, Json& o) {
  for (auto* l : T.leaves) if (l->kind() == Leaf::OTHER) return fail("this source cannot be evaluated on the GPU"); if (T.inputs != 3 || T.out.empty()) return fail("only a function of position can be drawn");
  Tape c = T, t; c.out.resize(1); prune(c, nullptr, t); std::vector<u8> used(T.leaves.size(), 0); bool dist = false; for (auto& q : t.ins) if (q.op == LEAF) { used[(int)q.k] = 1; dist |= T.leaves[(int)q.k]->kind() != Leaf::IMAGE; }
  str s = wgsl(t, "field", "CACHED"), g = wgslRange(t, "field_range"); if (dist) { s += wgsl(t, "field_exact", "EXACT") + wgsl(t, "field_even", "EVEN", true); Tape r = t, m; r.out.clear(); for (auto& q : t.ins) if (q.op == LEAF && T.leaves[(int)q.k]->kind() != Leaf::IMAGE) for (int i : {q.a, q.b, q.c}) r.out.push_back(i);
    // keep only what the positions depend on, and the sources themselves
    std::vector<int> need = r.out; r.out.clear(); for (size_t i = 0; i < t.ins.size(); i++) if (t.ins[i].op == LEAF && T.leaves[(int)t.ins[i].k]->kind() != Leaf::IMAGE) r.out.push_back((int)i); prune(r, nullptr, m); g += wgslRange(m, "field_reads", true); }
  if (T.out.size() >= 4) { Tape k = T, q; k.out = {T.out[1], T.out[2], T.out[3]}; prune(k, nullptr, q); s += wgsl(q, "tint3", "CACHED") + "fn tint(p: vec3f) -> vec3f { let c = tint3(p); return vec3f(c[0], c[1], c[2]); }\n"; for (auto& i : q.ins) if (i.op == LEAF) used[(int)i.k] = 1; }
  o = Json::obj(); o.set("wgsl", s); o.set("ranges", g); o.set("colour", (int)(T.out.size() >= 4)); o.set("distances", (int)dist); o.set("ops", t.ins.size()); int reads = 0; for (auto& q : t.ins) reads += q.op == LEAF; o.set("reads", reads); Json l = Json::arr(); for (size_t i = 0; i < T.leaves.size(); i++) { Json k = Json::obj(); k.set("kind", (int)T.leaves[i]->kind()); k.set("used", (int)used[i]); float b[6]; if (T.leaves[i]->extent(b)) { Json x = Json::arr(); for (float f : b) x.push((double)f); k.set("box", std::move(x)); } l.push(std::move(k)); } o.set("leaves", std::move(l)); return true;
}
}  // namespace fk
