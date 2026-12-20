// Pull parser for the XML subset 3MF uses. Known namespaces are mapped to fixed prefixes, so the rest of the code can compare plain names.
#pragma once
#include "json.h"
namespace fk {
struct Ns { const char *prefix, *uri; };
inline const Ns NS[] = {{"", "http://schemas.microsoft.com/3dmanufacturing/core/2015/02"}, {"m", "http://schemas.microsoft.com/3dmanufacturing/material/2015/02"}, {"p", "http://schemas.microsoft.com/3dmanufacturing/production/2015/06"},
  {"b", "http://schemas.microsoft.com/3dmanufacturing/beamlattice/2017/02"}, {"bb", "http://schemas.microsoft.com/3dmanufacturing/beamlattice/balls/2020/07"}, {"s", "http://schemas.microsoft.com/3dmanufacturing/slice/2015/07"}, {"sc", "http://schemas.microsoft.com/3dmanufacturing/securecontent/2019/04"},
  {"t", "http://schemas.microsoft.com/3dmanufacturing/trianglesets/2021/07"}, {"v", "http://schemas.3mf.io/3dmanufacturing/volumetric/2022/01"}, {"i", "http://schemas.3mf.io/3dmanufacturing/implicit/2023/12"}, {"bo", "http://schemas.3mf.io/3dmanufacturing/booleanoperations/2023/07"}, {"d", "http://schemas.3mf.io/3dmanufacturing/displacement/2023/10"}, {"pa", "http://schemas.microsoft.com/3dmanufacturing/production/alternatives/2021/04"}, {"fk", "urn:fieldkit:2026"}};

struct Xml {
  enum Ev { Start, End, Text, Eof, Bad };
  struct Attr { str name; sv raw; };
  const char *p, *e, *b; str name; sv rawName, text; std::vector<Attr> at; bool self = false, pending = false; std::vector<std::pair<str, str>> ns; std::vector<size_t> scope; std::vector<sv> open;
  Xml(const u8* d, size_t n) : p((const char*)d), e(p + n), b(p) { if (n > 2 && d[0] == 0xef && d[1] == 0xbb && d[2] == 0xbf) p += 3; }
  Ev bad(const str& m) { fail("XML: " + m + " at byte " + std::to_string(p - b)); return Bad; }
  static str unescape(sv s) {
    if (s.find('&') == sv::npos) return str(s); str r;
    for (size_t i = 0; i < s.size(); i++) { if (s[i] != '&') { r += s[i]; continue; } size_t j = s.find(';', i); if (j == sv::npos) { r += s[i]; continue; } sv k = s.substr(i + 1, j - i - 1); if (k == "amp") r += '&'; else if (k == "lt") r += '<'; else if (k == "gt") r += '>'; else if (k == "quot") r += '"'; else if (k == "apos") r += '\''; else if (k.size() > 1 && k[0] == '#') { u32 c = 0; bool h = k[1] == 'x'; std::from_chars(k.data() + 1 + h, k.data() + k.size(), c, h ? 16 : 10); Json::utf8(r, c); } else { r += s[i]; continue; } i = j; }
    return r;
  }
  static void escape(str& o, sv s) { for (char c : s) { if (c == '&') o += "&amp;"; else if (c == '<') o += "&lt;"; else if (c == '>') o += "&gt;"; else if (c == '"') o += "&quot;"; else if (c == '\n') o += "&#10;"; else if (c == '\t') o += "&#9;"; else o += c; } }
  str uri(sv prefix) const { for (size_t i = ns.size(); i--;) if (ns[i].first == prefix) return ns[i].second; return {}; }
  str canon(sv q, bool attr) const { size_t c = q.find(':'); if (c == sv::npos && attr) return str(q); sv pre = c == sv::npos ? sv() : q.substr(0, c), loc = c == sv::npos ? q : q.substr(c + 1); str u = uri(pre); if (!u.empty()) for (auto& n : NS) if (u == n.uri) return *n.prefix ? str(n.prefix) + ":" + str(loc) : str(loc); return str(q); }
  str canonPrefix(sv pre) const { str u = uri(pre); for (auto& n : NS) if (u == n.uri) return n.prefix; return str(pre); }
  sv get(sv k) const { for (auto& a : at) if (a.name == k) return a.raw; return {}; }
  bool has(sv k) const { for (auto& a : at) if (a.name == k) return true; return false; }
  void pop() { if (!open.empty()) { open.pop_back(); ns.resize(scope.back()); scope.pop_back(); } }
  Ev next() {
    if (pending) { pending = false; pop(); return End; }
    for (;;) {
      if (p >= e) return open.empty() ? Eof : bad("unexpected end of file");
      if (*p != '<') { const char* q = (const char*)memchr(p, '<', e - p); if (!q) q = e; text = sv(p, q - p); p = q; bool ws = true; for (char c : text) if (!space(c)) { ws = false; break; } if (ws) continue; return Text; }
      if (e - p > 3 && !memcmp(p, "<!--", 4)) { size_t q = sv(p, e - p).find("-->"); if (q == sv::npos) return bad("unclosed comment"); p += q + 3; continue; }
      if (e - p > 8 && !memcmp(p, "<![CDATA[", 9)) { size_t q = sv(p, e - p).find("]]>"); if (q == sv::npos) return bad("unclosed CDATA"); text = sv(p + 9, q - 9); p += q + 3; return Text; }
      if (e - p > 1 && p[1] == '?') { size_t q = sv(p, e - p).find("?>"); if (q == sv::npos) return bad("unclosed declaration"); p += q + 2; continue; }
      if (e - p > 1 && p[1] == '!') return bad("document types are not allowed");
      break;
    }
    if (e - p > 1 && p[1] == '/') { const char* q = p += 2; while (q < e && *q != '>' && !space(*q)) q++; if (open.empty() || open.back() != sv(p, q - p)) return bad("mismatched end tag " + str(p, q)); name = canon(sv(p, q - p), false); while (q < e && *q != '>') q++; if (q >= e) return bad("unclosed tag"); p = q + 1; pop(); return End; }
    const char* q = ++p; while (q < e && !space(*q) && *q != '/' && *q != '>') q++; rawName = sv(p, q - p); if (rawName.empty()) return bad("empty tag"); p = q; at.clear(); scope.push_back(ns.size()); open.push_back(rawName); std::vector<std::pair<sv, sv>> raw;
    for (;;) {
      while (p < e && space(*p)) p++; if (p >= e) return bad("unclosed tag"); if (*p == '>') { self = false; p++; break; } if (*p == '/') { if (p + 1 >= e || p[1] != '>') return bad("bad tag"); self = pending = true; p += 2; break; }
      const char* k = p; while (p < e && *p != '=' && !space(*p) && *p != '>') p++; sv kn(k, p - k); while (p < e && space(*p)) p++; if (p >= e || *p != '=') return bad("attribute without value"); p++; while (p < e && space(*p)) p++; if (p >= e || (*p != '"' && *p != '\'')) return bad("unquoted attribute"); char c = *p++; const char* v = p; p = (const char*)memchr(p, c, e - p); if (!p) { p = e; return bad("unclosed attribute"); } sv val(v, p - v); p++;
      if (kn == "xmlns") ns.emplace_back("", unescape(val)); else if (kn.substr(0, 6) == "xmlns:") ns.emplace_back(str(kn.substr(6)), unescape(val)); else raw.emplace_back(kn, val);
    }
    name = canon(rawName, false); for (auto& r : raw) at.push_back({canon(r.first, true), r.second}); return Start;
  }
  // The current element (just started) as {tag, attrs, children, text}
  bool tree(Json& j, int depth = 0) {
    if (depth > 100) return fail("XML nested too deeply"); j = Json::obj(); j.set("tag", name); if (!at.empty()) { Json& a = j.set("attrs", Json::obj()); for (auto& x : at) a.o.emplace_back(x.name, Json(unescape(x.raw))); } str t; Json kids = Json::arr();
    for (;;) { Ev v = next(); if (v == End) break; if (v == Text) t += unescape(text); else if (v == Start) { if (!tree(kids.push({}), depth + 1)) return false; } else return false; }
    if (!kids.a.empty()) j.set("children", std::move(kids)); if (!t.empty()) j.set("text", t); return true;
  }
  bool skip() { int d = 1; while (d) { Ev v = next(); if (v == Start) d++; else if (v == End) d--; else if (v != Text) return false; } return true; }
  // Raw text of the current element's content, moving past its end tag. Used for vertex and triangle tables.
  bool body(sv& r) { if (self) { r = {}; return next() == End; } str c = "</" + str(rawName); size_t q = sv(p, e - p).find(c); if (q == sv::npos) return bad("unclosed " + str(rawName)), false; r = sv(p, q); p += q; return next() == End; }
};

// Calls row(k) for each element of a table and cell(k, name, value pointer, end) for each attribute, on parallel slices. T is the per-slice store.
template <class T, class F> bool table(sv s, std::vector<T>& out, F&& cell) {
  size_t n = threads() > 1 ? std::min<size_t>(threads() * 2, s.size() / (1 << 18) + 1) : 1; std::vector<size_t> cut(n + 1); cut[n] = s.size();
  for (size_t i = 1; i < n; i++) { size_t c = s.find('<', std::max(cut[i - 1], s.size() / n * i)); cut[i] = c == sv::npos ? s.size() : c; } if (n > 1 && s.find("<!--") != sv::npos) { n = 1; cut = {0, s.size()}; }
  out.assign(n, T()); std::atomic<bool> ok{true};
  parallel(n, [&](size_t i, int) {
    T& t = out[i]; const char *p = s.data() + cut[i], *e = s.data() + cut[i + 1];
    while (p < e) {
      if (*p != '<') { p++; continue; } if (p + 1 < e && p[1] == '!') { size_t q = sv(p, e - p).find("-->"); if (q == sv::npos) { ok = false; return; } p += q + 3; continue; } if (p + 1 < e && p[1] == '/') { while (p < e && *p != '>') p++; continue; }
      p++; while (p < e && !space(*p) && *p != '/' && *p != '>') p++; t.row();
      for (;;) { while (p < e && space(*p)) p++; if (p >= e) { ok = false; return; } if (*p == '/' || *p == '>') break; const char* k = p; while (p < e && *p != '=') p++; sv kn(k, p - k); while (!kn.empty() && space(kn.back())) kn.remove_suffix(1); p++; while (p < e && space(*p)) p++; if (p >= e || (*p != '"' && *p != '\'')) { ok = false; return; } char c = *p++; const char* v = p; cell(t, kn, v, e); p = (const char*)memchr(p, c, e - p); if (!p) { ok = false; return; } p++; }
    }
  });
  return ok ? true : fail("malformed vertex, triangle or beam table");
}
}  // namespace fk
