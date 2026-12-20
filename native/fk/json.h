// Minimal JSON value, used to pass documents and graphs across the C API. Object keys keep their order.
#pragma once
#include "util.h"
namespace fk {
struct Json {
  enum T : u8 { Null, Bool, Num, Str, Arr, Obj } t = Null; bool b = false; double n = 0; str s; std::vector<Json> a; std::vector<std::pair<str, Json>> o;
  Json() {} Json(bool v) : t(Bool), b(v) {} Json(double v) : t(Num), n(v) {} Json(int v) : t(Num), n(v) {} Json(u32 v) : t(Num), n(v) {} Json(size_t v) : t(Num), n((double)v) {} Json(sv v) : t(Str), s(v) {} Json(const str& v) : t(Str), s(v) {} Json(const char* v) : t(Str), s(v) {}
  static Json arr() { Json j; j.t = Arr; return j; } static Json obj() { Json j; j.t = Obj; return j; }
  const Json* find(sv k) const { for (auto& x : o) if (x.first == k) return &x.second; return nullptr; }
  const Json& operator[](sv k) const { static const Json z; auto* p = find(k); return p ? *p : z; }
  Json& set(sv k, Json v) { t = Obj; for (auto& x : o) if (x.first == k) return x.second = std::move(v); o.emplace_back(str(k), std::move(v)); return o.back().second; }
  Json& push(Json v) { t = Arr; a.push_back(std::move(v)); return a.back(); }
  explicit operator bool() const { return t != Null && !(t == Bool && !b); }
  int i(int d = 0) const { return t == Num ? (int)n : t == Str ? (int)toD(s, d) : d; } double d(double v = 0) const { return t == Num ? n : t == Str ? toD(s, v) : v; }
  void dump(str& r) const {
    switch (t) {
      case Null: r += "null"; break; case Bool: r += b ? "true" : "false"; break; case Num: if (!std::isfinite(n)) quote(r, std::isnan(n) ? "nan" : n > 0 ? "inf" : "-inf"); else if (n == (double)(int64_t)n && std::fabs(n) < 9e15 && !(n == 0 && std::signbit(n))) put(r, (int64_t)n); else put(r, n); break; case Str: quote(r, s); break;
      case Arr: r += '['; for (size_t k = 0; k < a.size(); k++) { if (k) r += ','; a[k].dump(r); } r += ']'; break;
      case Obj: r += '{'; for (size_t k = 0; k < o.size(); k++) { if (k) r += ','; quote(r, o[k].first); r += ':'; o[k].second.dump(r); } r += '}'; break;
    }
  }
  static void quote(str& r, sv s) { r += '"'; for (char c : s) { if (c == '"' || c == '\\') { r += '\\'; r += c; } else if (c == '\n') r += "\\n"; else if (c == '\t') r += "\\t"; else if (c == '\r') r += "\\r"; else if ((u8)c < 32) { char b[8]; snprintf(b, 8, "\\u%04x", c); r += b; } else r += c; } r += '"'; }
  static bool parse(sv s, Json& v) { P p{s.data(), s.data() + s.size()}; return (p.val(v, 0) && (p.ws(), p.p == p.e)) || fail("invalid JSON at byte " + std::to_string(p.p - s.data())); }
  static void utf8(str& r, u32 c) { if (c < 128) r += (char)c; else if (c < 0x800) { r += char(0xc0 | c >> 6); r += char(0x80 | (c & 63)); } else if (c < 0x10000) { r += char(0xe0 | c >> 12); r += char(0x80 | (c >> 6 & 63)); r += char(0x80 | (c & 63)); } else { r += char(0xf0 | c >> 18); r += char(0x80 | (c >> 12 & 63)); r += char(0x80 | (c >> 6 & 63)); r += char(0x80 | (c & 63)); } }
 private:
  struct P {
    const char *p, *e;
    void ws() { while (p < e && space(*p)) p++; }
    bool lit(sv w) { if ((size_t)(e - p) < w.size() || sv(p, w.size()) != w) return false; p += w.size(); return true; }
    bool hex(u32& c) { if (e - p < 4) return false; auto r = std::from_chars(p, p + 4, c, 16); p += 4; return r.ptr == p; }
    bool string(str& r) {
      for (p++; p < e && *p != '"';) {
        const char* q = p; while (q < e && *q != '"' && *q != '\\') q++; r.append(p, q); p = q; if (p >= e || *p == '"') break; if (++p >= e) return false; char c = *p++;
        if (c == 'u') { u32 k = 0; if (!hex(k)) return false; if (k >= 0xd800 && k < 0xdc00 && lit("\\u")) { u32 l = 0; if (!hex(l)) return false; k = 0x10000 + ((k - 0xd800) << 10) + (l - 0xdc00); } utf8(r, k); } else r += c == 'n' ? '\n' : c == 't' ? '\t' : c == 'r' ? '\r' : c == 'b' ? '\b' : c == 'f' ? '\f' : c;
      }
      if (p >= e) return false; p++; return true;
    }
    bool val(Json& v, int depth) {
      ws(); if (p >= e || depth > 200) return false;
      if (*p == '{') { v.t = Obj; p++; ws(); if (p < e && *p == '}') { p++; return true; } for (;;) { ws(); if (p >= e || *p != '"') return false; v.o.emplace_back(); if (!string(v.o.back().first)) return false; ws(); if (p >= e || *p++ != ':' || !val(v.o.back().second, depth + 1)) return false; ws(); if (p >= e) return false; if (*p == ',') { p++; continue; } return *p++ == '}'; } }
      if (*p == '[') { v.t = Arr; p++; ws(); if (p < e && *p == ']') { p++; return true; } for (;;) { v.a.emplace_back(); if (!val(v.a.back(), depth + 1)) return false; ws(); if (p >= e) return false; if (*p == ',') { p++; continue; } return *p++ == ']'; } }
      if (*p == '"') { v.t = Str; return string(v.s); }
      if (lit("true")) { v.t = Bool; v.b = true; return true; } if (lit("false")) { v.t = Bool; return true; } if (lit("null")) return true;
      v.t = Num; const char* q = number(p, e, v.n); if (!q) return false; p = q; return true;
    }
  };
};
}  // namespace fk
