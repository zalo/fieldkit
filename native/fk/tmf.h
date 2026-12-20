// 3MF package <-> {JSON document, binary buffers}. Meshes become buffers, implicit functions a compact node list, anything unknown an XML tree
// that is written back unchanged. The document layout is described in docs/FIELDKIT.md.
#pragma once
#include "xml.h"
#include "zip.h"
namespace fk {
struct Buf { std::vector<u8> d; char type = 'B'; };             // B bytes, f float32, I uint32
struct Doc { Json j; str text; std::vector<Buf> bufs; };
inline const char* const MODEL_REL = "http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel";
inline const u32 NOPROP = 0xffffffff;

struct Reader {
  Doc& D; const ZipReader& Z; Xml* x = nullptr;
  template <class T> int buf(char type, const std::vector<std::vector<T>*>& parts) { Buf b; b.type = type; size_t n = 0; std::vector<size_t> o; for (auto* v : parts) { o.push_back(n); n += v->size(); } b.d.resize(n * sizeof(T)); parallel(parts.size(), [&](size_t i, int) { if (!parts[i]->empty()) memcpy(b.d.data() + o[i] * sizeof(T), parts[i]->data(), parts[i]->size() * sizeof(T)); }); D.bufs.push_back(std::move(b)); return (int)D.bufs.size() - 1; }
  Json attrs(std::initializer_list<sv> skip = {}) { Json a = Json::obj(); for (auto& t : x->at) if (std::find(skip.begin(), skip.end(), sv(t.name)) == skip.end()) a.o.emplace_back(t.name, Json(Xml::unescape(t.raw))); return a; }
  static Json nums(sv s) { Json a = Json::arr(); const char *p = s.data(), *e = p + s.size(); double v; while (p < e && (p = number(p, e, v))) { a.push(v); while (p < e && space(*p)) p++; } return a; }
  template <class F> bool each(F&& f) { for (;;) { auto v = x->next(); if (v == Xml::End) return true; if (v == Xml::Text) continue; if (v != Xml::Start || !f()) return false; } }
  bool meta(Json& list) { Json m = Json::obj(); for (auto& a : x->at) m.o.emplace_back(a.name, Json(Xml::unescape(a.raw))); str t; for (;;) { auto v = x->next(); if (v == Xml::End) break; if (v == Xml::Text) t += Xml::unescape(x->text); else return false; } m.set("value", t); list.push(std::move(m)); return true; }

  bool vertices(Json& m) { struct S { std::vector<float> v; void row() { v.insert(v.end(), {NAN, NAN, NAN}); } }; std::vector<S> s; sv r; if (!x->body(r) || !table(r, s, [](S& t, sv k, const char* v, const char* e) { if (k.size() == 1 && k[0] >= 'x' && k[0] <= 'z') { double d; if (number(v, e, d)) t.v[t.v.size() - 3 + (k[0] - 'x')] = (float)d; } })) return false;
    std::vector<std::vector<float>*> q; for (auto& t : s) { for (float f : t.v) if (std::isnan(f)) return fail("vertex with a missing coordinate"); q.push_back(&t.v); } m.set("vertices", buf('f', q)); return true; }
  bool triangles(Json& m) {
    struct S { std::vector<u32> v, p; bool any = false; void row() { v.insert(v.end(), {NOPROP, NOPROP, NOPROP}); if (any) p.insert(p.end(), 4, NOPROP); } void prop(int i, u32 x) { if (!any) { any = true; p.assign(v.size() / 3 * 4, NOPROP); } p[p.size() - 4 + i] = x; } }; std::vector<S> s; sv r;
    if (!x->body(r) || !table(r, s, [](S& t, sv k, const char* v, const char* e) { u32 n; if (k.size() == 2 && k[1] >= '1' && k[1] <= '3') { if (!integer(v, e, n)) return; if (k[0] == 'v') t.v[t.v.size() - 3 + (k[1] - '1')] = n; else if (k[0] == 'p') t.prop(k[1] - '0', n); } else if (k == "pid" && integer(v, e, n)) t.prop(0, n); })) return false;
    std::vector<std::vector<u32>*> q, p; bool any = false; for (auto& t : s) { any |= t.any; q.push_back(&t.v); } if (any) for (auto& t : s) { if (!t.any) t.p.assign(t.v.size() / 3 * 4, NOPROP); p.push_back(&t.p); } size_t nv = m.find("vertices") ? D.bufs[m["vertices"].i()].d.size() / 12 : 0; std::atomic<bool> ok{true}; parallel(q.size(), [&](size_t i, int) { u32 mx = 0; for (u32 t : *q[i]) mx = std::max(mx, t); if (!q[i]->empty() && mx >= nv) ok = false; }); if (!ok) return fail("triangle refers to a vertex that does not exist"); m.set("triangles", buf('I', q)); if (any) m.set("props", buf('I', p)); return true;
  }
  bool beams(Json& m) {
    const char* start = x->b; (void)start; Json l = Json::obj(); l.set("attrs", attrs()); Json rest = Json::arr();
    bool ok = each([&] {
      if (x->name == "b:beams") {
        struct S { std::vector<u32> v, p; std::vector<float> r; std::vector<u8> c; bool any = false; void row() { v.insert(v.end(), {NOPROP, NOPROP}); r.insert(r.end(), {NAN, NAN}); c.insert(c.end(), {0, 0}); p.insert(p.end(), 3, NOPROP); } }; std::vector<S> s; sv r;
        if (!x->body(r) || !table(r, s, [](S& t, sv k, const char* v, const char* e) { u32 n; double d; if (k == "v1" || k == "v2") { if (integer(v, e, n)) t.v[t.v.size() - 2 + (k[1] - '1')] = n; } else if (k == "r1" || k == "r2") { if (number(v, e, d)) t.r[t.r.size() - 2 + (k[1] - '1')] = (float)d; } else if (k == "cap1" || k == "cap2") t.c[t.c.size() - 2 + (k[3] - '1')] = *v == 's' ? 1 : *v == 'h' ? 2 : *v == 'b' ? 3 : 0; else if (k == "pid" || k == "p1" || k == "p2") { if (integer(v, e, n)) { t.p[t.p.size() - 3 + (k == "pid" ? 0 : k[1] - '0')] = n; t.any = true; } } })) return false;
        std::vector<std::vector<u32>*> q, p; std::vector<std::vector<float>*> w; std::vector<std::vector<u8>*> c; bool any = false; for (auto& t : s) { q.push_back(&t.v); w.push_back(&t.r); c.push_back(&t.c); p.push_back(&t.p); any |= t.any; } size_t nv = m.find("vertices") ? D.bufs[m["vertices"].i()].d.size() / 12 : 0; for (auto* v : q) for (u32 t : *v) if (t >= nv) return fail("beam refers to a vertex that does not exist"); l.set("beams", buf('I', q)); l.set("radii", buf('f', w)); l.set("caps", buf('B', c)); if (any) l.set("props", buf('I', p)); return true;
      }
      return x->tree(rest.push({})); });
    if (!rest.a.empty()) l.set("extra", std::move(rest)); m.set("beamlattice", std::move(l)); return ok;
  }
  bool sets(Json& m) { Json l = Json::arr(); bool ok = each([&] { if (x->name != "t:triangleset") return x->skip(); Json s = attrs(), r = Json::arr(); auto add = [&](u32 a, u32 b) { if (!r.a.empty() && r.a.back().n + 1 == a) r.a.back().n = b; else { r.push(a); r.push(b); } }; if (!each([&] { u32 a = 0, b = 0; sv q; if (x->name == "t:ref") { q = x->get("index"); if (integer(q.data(), q.data() + q.size(), a)) add(a, a); } else if (x->name == "t:refrange") { q = x->get("startindex"); integer(q.data(), q.data() + q.size(), a); q = x->get("endindex"); integer(q.data(), q.data() + q.size(), b); add(a, b); } return x->skip(); })) return false; s.set("ranges", std::move(r)); l.push(std::move(s)); return true; }); m.set("sets", std::move(l)); return ok; }

  bool object(Json& o) {
    o.set("id", toD(x->get("id"))); o.set("attrs", attrs({"id"})); o.set("kind", "object"); Json rest = Json::arr();
    bool ok = each([&] {
      if (x->name == "mesh") { o.set("kind", "mesh"); Json a = attrs(), more = Json::arr(); if (!a.o.empty()) o.set("mesh_attrs", std::move(a)); if (!each([&] { if (x->name == "vertices") return vertices(o); if (x->name == "triangles") return triangles(o); if (x->name == "t:trianglesets") return sets(o); if (x->name == "b:beamlattice") return beams(o); return x->tree(more.push({})); })) return false; if (!o.find("vertices")) o.set("vertices", buf<float>('f', {})); if (!o.find("triangles")) o.set("triangles", buf<u32>('I', {})); if (!more.a.empty()) o.set("mesh_extra", std::move(more)); return true; }
      if (x->name == "components") { o.set("kind", "components"); Json l = Json::arr(); bool k = each([&] { Json c = Json::obj(); c.set("objectid", toD(x->get("objectid"))); if (x->has("transform")) c.set("transform", nums(x->get("transform"))); Json a = attrs({"objectid", "transform"}); if (!a.o.empty()) c.set("attrs", std::move(a)); l.push(std::move(c)); return x->skip(); }); o.set("components", std::move(l)); return k; }
      if (x->name == "v:levelset") { o.set("kind", "levelset"); Json l = Json::obj(); for (auto& a : x->at) if (a.name == "transform") l.set("transform", nums(a.raw)); else if (a.name == "channel" || a.name.find(':') != str::npos) l.set(a.name, Xml::unescape(a.raw)); else if (a.name == "meshbboxonly") l.set(a.name, a.raw == "true" || a.raw == "1"); else l.set(a.name, toD(a.raw)); o.set("levelset", std::move(l)); return x->skip(); }
      if (x->name == "metadatagroup") { Json l = Json::arr(); bool k = each([&] { return meta(l); }); o.set("metadata", std::move(l)); return k; }
      return x->tree(rest.push({})); });
    if (!rest.a.empty()) o.set("extra", std::move(rest)); return ok;
  }
  // [identifier, type] or [identifier, type, ref], plus the display name when it says something new
  bool ports(Json& l, bool ref) { return each([&] { Json q = Json::arr(); str id = Xml::unescape(x->get("identifier")), ty = x->name.substr(0, 2) == "i:" ? x->name.substr(2) : x->name; if (ty.size() > 3 && ty.compare(ty.size() - 3, 3, "ref") == 0) ty.resize(ty.size() - 3); if (ty == "resource") ty = "resourceid"; q.push(id); q.push(ty); if (ref) q.push(Xml::unescape(x->get("ref"))); str dn = Xml::unescape(x->get("displayname")); if (!dn.empty() && dn != id) q.push(dn); l.push(std::move(q)); return x->skip(); }); }
  bool function(Json& f) {
    f.set("id", toD(x->get("id"))); f.set("kind", "function"); f.set("name", Xml::unescape(x->get("displayname"))); Json in = Json::arr(), out = Json::arr(), nodes = Json::arr();
    bool ok = each([&] {
      if (x->name == "i:in") return ports(in, false); if (x->name == "i:out") return ports(out, true); if (x->name.substr(0, 2) != "i:") return x->skip();
      Json n = Json::obj(); n.set("op", x->name.substr(2)); Json a = Json::obj(); for (auto& t : x->at) { if (t.name == "identifier") n.set("id", Xml::unescape(t.raw)); else if (t.name == "displayname") n.set("name", Xml::unescape(t.raw)); else if (t.name == "tag") { if (!t.raw.empty()) n.set("tag", Xml::unescape(t.raw)); } else if (t.name == "matrix") a.set("matrix", nums(t.raw)); else if (t.name == "scalaroutput" || t.name == "vectorinput") a.set(t.name, Xml::unescape(t.raw)); else if (t.name == "resourceid" && n["op"].s == "constresourceid") a.set("value", toD(t.raw)); else { double v; const char* q = number(t.raw.data(), t.raw.data() + t.raw.size(), v); if (q == t.raw.data() + t.raw.size()) a.set(t.name, v); else a.set(t.name, Xml::unescape(t.raw)); } }
      if (!a.o.empty()) n.set("attrs", std::move(a)); Json ni = Json::arr(), no = Json::arr(); if (!each([&] { return x->name == "i:in" ? ports(ni, true) : x->name == "i:out" ? ports(no, false) : x->skip(); })) return false; if (!ni.a.empty()) n.set("in", std::move(ni)); n.set("out", std::move(no)); nodes.push(std::move(n)); return true; });
    f.set("in", std::move(in)); f.set("nodes", std::move(nodes)); f.set("out", std::move(out)); return ok;
  }
  bool model(const std::vector<u8>& data, Json& m) {
    Xml X(data.data(), data.size()); x = &X; auto v = X.next(); if (v != Xml::Start || X.name != "model") return fail("not a 3MF model (root element is '" + X.name + "')");
    Json n = Json::obj(); for (auto& q : X.ns) { str c = X.canonPrefix(q.first); if (!c.empty()) n.set(c, q.second); } m.set("xmlns", std::move(n));
    for (auto k : {"requiredextensions", "recommendedextensions"}) if (X.has(k)) { Json l = Json::arr(); str s = Xml::unescape(X.get(k)); for (size_t i = 0; i < s.size();) { while (i < s.size() && space(s[i])) i++; size_t j = i; while (j < s.size() && !space(s[j])) j++; if (j > i) l.push(X.canonPrefix(sv(s).substr(i, j - i))); i = j; } m.set(*k == 'r' && k[2] == 'q' ? "required" : "recommended", std::move(l)); }
    m.set("attrs", attrs({"requiredextensions", "recommendedextensions"})); Json md = Json::arr(), res = Json::arr(), bld = Json::arr();
    bool ok = each([&] {
      if (X.name == "metadata") return meta(md);
      if (X.name == "resources") return each([&] { Json& r = res.push(Json::obj()); if (X.name == "object") return object(r); if (X.name == "i:implicitfunction" || X.name == "i:function") return function(r); /* i:function: name used by drafts of the specification */ Json t; if (!X.tree(t)) return false; r = std::move(t); r.set("kind", "xml"); r.set("id", toD(r["attrs"]["id"].s)); return true; });
      if (X.name == "build") { Json a = attrs(); if (!a.o.empty()) m.set("build_attrs", std::move(a)); return each([&] { if (X.name != "item") return X.skip(); Json i = Json::obj(); i.set("objectid", toD(X.get("objectid"))); if (X.has("transform")) i.set("transform", nums(X.get("transform"))); i.set("attrs", attrs({"objectid", "transform"})); Json l = Json::arr(); if (!each([&] { return X.name == "metadatagroup" ? each([&] { return meta(l); }) : X.skip(); })) return false; if (!l.a.empty()) i.set("metadata", std::move(l)); bld.push(std::move(i)); return true; }); }
      return X.skip(); });
    m.set("metadata", std::move(md)); m.set("resources", std::move(res)); m.set("build", std::move(bld)); return ok ? true : fail("malformed model XML");
  }
  bool package() {
    std::vector<u8> t; Json rels = Json::arr(), types = Json::obj(); types.set("defaults", Json::obj()); types.set("overrides", Json::obj()); D.j = Json::obj();
    if (auto* z = Z.find("[Content_Types].xml")) { if (!Z.read(*z, t)) return false; Xml X(t.data(), t.size()); for (Xml::Ev v; (v = X.next()) != Xml::Eof;) { if (v == Xml::Bad) return false; if (v != Xml::Start) continue; auto k = [&](const char* a) { return Xml::unescape(X.get(a)); }; if (X.name == "Default") types.o[0].second.set(k("Extension"), k("ContentType")); else if (X.name == "Override") types.o[1].second.set(k("PartName"), k("ContentType")); } }
    str root; std::vector<str> models; auto target = [](const str& src, const str& t) { if (!t.empty() && t[0] == '/') return t; str b = src.substr(0, src.rfind('/') + 1), r = b + t; for (size_t i; (i = r.find("/../")) != str::npos && i > 0;) { size_t j = r.rfind('/', i - 1); r.erase(j, i + 3 - j); } for (size_t i; (i = r.find("/./")) != str::npos;) r.erase(i, 2); return r; };
    for (auto& z : Z.e) if (z.name.size() > 5 && z.name.compare(z.name.size() - 5, 5, ".rels") == 0) {
      if (!Z.read(z, t)) return false; size_t k = z.name.rfind("_rels/"); str src = "/" + z.name.substr(0, k) + z.name.substr(k + 6, z.name.size() - k - 11); Xml X(t.data(), t.size());
      for (Xml::Ev v; (v = X.next()) != Xml::Eof;) { if (v == Xml::Bad) return false; if (v != Xml::Start || X.name != "Relationship") continue; Json r = Json::obj(); str tg = Xml::unescape(X.get("Target")), ty = Xml::unescape(X.get("Type")); if (X.get("TargetMode") != "External") tg = target(src, tg); r.set("source", src); r.set("id", Xml::unescape(X.get("Id"))); r.set("type", ty); r.set("target", tg); rels.push(std::move(r)); if (ty == MODEL_REL) { if (src == "/") root = tg; else models.push_back(tg); } }
    }
    if (root.empty()) return fail("no 3D model in this package"); models.insert(models.begin(), root); Json ms = Json::arr(), ps = Json::arr(); std::vector<const ZipEntry*> used;
    for (auto& p : models) { auto* z = Z.find(p); if (!z) return fail("missing model part " + p); if (std::find(used.begin(), used.end(), z) != used.end()) continue; used.push_back(z); if (!Z.read(*z, t)) return false; Json& m = ms.push(Json::obj()); m.set("path", p); if (!model(t, m)) return false; std::vector<u8>().swap(t); }
    for (auto& z : Z.e) { if (std::find(used.begin(), used.end(), &z) != used.end() || z.name == "[Content_Types].xml" || (z.name.size() > 5 && z.name.compare(z.name.size() - 5, 5, ".rels") == 0)) continue; Buf b; if (!Z.read(z, b.d)) return false; D.bufs.push_back(std::move(b)); Json p = Json::obj(); p.set("path", "/" + z.name); p.set("data", D.bufs.size() - 1); ps.push(std::move(p)); }
    D.j.set("models", std::move(ms)); D.j.set("parts", std::move(ps)); D.j.set("rels", std::move(rels)); D.j.set("types", std::move(types)); return true;
  }
};

struct BufView { const u8* d; u64 n; };
struct Writer {
  const Json& J; const std::vector<BufView>& B; std::vector<ZipWriter::Chunk> seg; str s;
  void flush(size_t min = 0) { if (s.size() > min) { auto p = std::make_shared<str>(std::move(s)); seg.push_back([p](str& t) { t += *p; }); s.clear(); } }
  void at(sv k, sv v) { s += ' '; s += k; s += "=\""; Xml::escape(s, v); s += '"'; }
  void at(sv k, double v) { s += ' '; s += k; s += "=\""; num(v); s += '"'; }
  void num(double v) { if (v == (double)(int64_t)v && std::fabs(v) < 1e15) put(s, (int64_t)v); else put(s, v); }
  void val(const Json& v) { if (v.t == Json::Num) num(v.n); else if (v.t == Json::Bool) s += v.b ? "true" : "false"; else if (v.t == Json::Arr) { for (size_t i = 0; i < v.a.size(); i++) { if (i) s += ' '; val(v.a[i]); } } else Xml::escape(s, v.s); }
  void ats(const Json& a) { for (auto& k : a.o) { if (!k.second && k.second.t != Json::Bool) continue; s += ' '; s += k.first; s += "=\""; val(k.second); s += '"'; } }
  void tree(const Json& t) { s += '<'; s += t["tag"].s; ats(t["attrs"]); auto& c = t["children"]; auto& x = t["text"].s; if (c.a.empty() && x.empty()) { s += "/>\n"; return; } s += '>'; if (!x.empty()) Xml::escape(s, x); else s += '\n'; for (auto& k : c.a) { tree(k); flush(1 << 20); } s += "</"; s += t["tag"].s; s += ">\n"; }
  void meta(const Json& l) { for (auto& m : l.a) { s += "<metadata"; for (auto& k : m.o) if (k.first != "value") { s += ' '; s += k.first; s += "=\""; val(k.second); s += '"'; } s += '>'; for (char c : m["value"].s) { if (c == '&') s += "&amp;"; else if (c == '<') s += "&lt;"; else if (c == '>') s += "&gt;"; else s += c; } s += "</metadata>\n"; } }
  const BufView* buf(const Json& j, size_t elem) { static const BufView none{nullptr, 0}; int i = j.i(-1); if (i < 0) return &none; if ((size_t)i >= B.size() || B[i].n % elem) { fail("document refers to a bad buffer"); return nullptr; } return &B[i]; }
  // rows [0, n) in chunks; f(out, i) returns the new end, at most `width` bytes later
  template <class F> void rows(size_t n, size_t width, F f) { flush(); const size_t K = 16384; for (size_t a = 0; a < n; a += K) { size_t b = std::min(n, a + K); seg.push_back([=](str& t) { t.resize((b - a) * width); char* o = &t[0]; for (size_t i = a; i < b; i++) o = f(o, i); t.resize(o - t.data()); }); } }
  template <class T> static char* cell(char* o, sv k, T v) { *o++ = ' '; o = put(o, k); *o++ = '='; *o++ = '"'; o = put(o, v); *o++ = '"'; return o; }

  bool mesh(const Json& r) {
    s += "<mesh"; ats(r["mesh_attrs"]); s += ">\n<vertices>\n"; auto *V = buf(r["vertices"], 12), *T = buf(r["triangles"], 12), *P = buf(r["props"], 16); if (!V || !T || !P) return false; size_t nv = V->n / 12, nt = T->n / 12; if (P->n && P->n / 16 != nt) return fail("triangle properties do not match the triangles");
    { const float* v = (const float*)V->d; for (size_t i = 0; i < nv * 3; i++) if (!std::isfinite(v[i])) return fail("mesh has a vertex that is not finite"); rows(nv, 80, [=](char* o, size_t i) { const float* q = v + 3 * i; o = put(o, sv("<vertex")); o = cell(o, "x", q[0] + 0.f); o = cell(o, "y", q[1] + 0.f); o = cell(o, "z", q[2] + 0.f); return put(o, sv("/>\n")); }); }
    s += "</vertices>\n<triangles>\n"; { const u32 *t = (const u32*)T->d, *p = P->n ? (const u32*)P->d : nullptr; for (size_t i = 0; i < nt * 3; i++) if (t[i] >= nv) return fail("triangle refers to a vertex that does not exist");
      rows(nt, 140, [=](char* o, size_t i) { const u32* q = t + 3 * i; o = put(o, sv("<triangle")); o = cell(o, "v1", q[0]); o = cell(o, "v2", q[1]); o = cell(o, "v3", q[2]); if (p) { static const char* const K[4] = {"pid", "p1", "p2", "p3"}; for (int k = 0; k < 4; k++) if (p[4 * i + k] != NOPROP) o = cell(o, K[k], p[4 * i + k]); } return put(o, sv("/>\n")); }); }
    s += "</triangles>\n";
    if (auto* l = r.find("beamlattice")) {
      s += "<b:beamlattice"; ats((*l)["attrs"]); s += ">\n<b:beams>\n"; auto *E = buf((*l)["beams"], 8), *R = buf((*l)["radii"], 8), *C = buf((*l)["caps"], 2), *Q = buf((*l)["props"], 12); if (!E || !R || !C || !Q) return false; size_t n = E->n / 8; if ((R->n && R->n / 8 != n) || (C->n && C->n / 2 != n) || (Q->n && Q->n / 12 != n)) return fail("beam arrays differ in length"); const u32 *e = (const u32*)E->d, *q = Q->n ? (const u32*)Q->d : nullptr; const float* w = R->n ? (const float*)R->d : nullptr; const u8* c = C->n ? C->d : nullptr; for (size_t i = 0; i < 2 * n; i++) if (e[i] >= nv) return fail("beam refers to a vertex that does not exist");
      rows(n, 200, [=](char* o, size_t i) { static const char* const K[4] = {"", "sphere", "hemisphere", "butt"}; o = put(o, sv("<b:beam")); o = cell(o, "v1", e[2 * i]); o = cell(o, "v2", e[2 * i + 1]); if (w && !std::isnan(w[2 * i])) o = cell(o, "r1", w[2 * i]); if (w && !std::isnan(w[2 * i + 1])) o = cell(o, "r2", w[2 * i + 1]); if (c) for (int k = 0; k < 2; k++) if (int m = c[2 * i + k] & 3) o = cell(o, k ? "cap2" : "cap1", sv(K[m])); if (q) { static const char* const N[3] = {"pid", "p1", "p2"}; for (int k = 0; k < 3; k++) if (q[3 * i + k] != NOPROP) o = cell(o, N[k], q[3 * i + k]); } return put(o, sv("/>\n")); });
      s += "</b:beams>\n"; for (auto& t : (*l)["extra"].a) tree(t); s += "</b:beamlattice>\n";
    }
    for (auto& t : r["mesh_extra"].a) tree(t);
    // single references, not refrange: lib3mf 2.5 does not know ranges and drops them
    if (r["sets"].a.size()) { s += "<t:trianglesets>\n"; for (auto& t : r["sets"].a) { s += "<t:triangleset"; for (auto& k : t.o) if (k.first != "ranges") at(k.first, k.second.s); s += ">\n"; auto& g = t["ranges"].a; for (size_t i = 0; i + 1 < g.size(); i += 2) { u32 a = (u32)g[i].n, b = (u32)g[i + 1].n; if (b < a) continue; if (b >= nt) return fail("a triangle set refers to a triangle that does not exist"); auto row = [a](char* o, size_t k) { o = put(o, sv("<t:ref")); o = cell(o, "index", a + (u32)k); return put(o, sv("/>\n")); }; if (b - a > 4096) rows(b - a + 1, 40, row); else { size_t e = s.size(); s.resize(e + (b - a + 1) * 40); char* o = &s[e]; for (u32 k = 0; k <= b - a; k++) o = row(o, k); s.resize(o - s.data()); } } s += "</t:triangleset>\n"; flush(1 << 20); } s += "</t:trianglesets>\n"; }
    s += "</mesh>\n"; return true;
  }
  bool function(const Json& f) {
    std::vector<std::pair<str, str>> ty; std::string key; auto type = [&](const str& r) -> const str* { auto i = std::lower_bound(ty.begin(), ty.end(), r, [](auto& a, auto& b) { return a.first < b; }); return i != ty.end() && i->first == r ? &i->second : nullptr; };
    for (auto& p : f["in"].a) ty.emplace_back("inputs." + p.a.at(0).s, p.a.at(1).s); for (auto& n : f["nodes"].a) for (auto& p : n["out"].a) ty.emplace_back(n["id"].s + "." + p.a.at(0).s, p.a.at(1).s); std::sort(ty.begin(), ty.end());
    auto decl = [&](const Json& l) { for (auto& p : l.a) { s += "<i:"; s += p.a[1].s; at("identifier", p.a[0].s); at("displayname", p.a.size() > 2 ? p.a[2].s : p.a[0].s); s += "/>\n"; } };
    auto refs = [&](const Json& l, int at_) { for (auto& p : l.a) { const str* t = type(p.a.at(at_).s); if (!t && p.a[at_].s.empty()) t = &p.a[1].s; if (!t) return fail("function '" + f["name"].s + "' uses '" + p.a[at_].s + "', which no node provides"); s += "<i:"; s += *t == "resourceid" ? str("resource") : *t; s += "ref"; at("identifier", p.a[0].s); at("displayname", p.a.size() > size_t(at_ + 1) ? p.a[at_ + 1].s : p.a[0].s); at("ref", p.a[at_].s); s += "/>\n"; } return true; };
    s += "<i:implicitfunction"; at("id", f["id"].n); at("displayname", f["name"].s); s += ">\n<i:in>\n"; decl(f["in"]); s += "</i:in>\n";
    for (auto& n : f["nodes"].a) { str tag = "i:" + n["op"].s; s += '<'; s += tag; at("identifier", n["id"].s); at("displayname", n.find("name") ? n["name"].s : n["id"].s); if (n.find("tag")) at("tag", n["tag"].s); ats(n["attrs"]); s += ">\n"; if (n["in"].a.size()) { s += "<i:in>\n"; if (!refs(n["in"], 2)) return false; s += "</i:in>\n"; } s += "<i:out>\n"; decl(n["out"]); s += "</i:out>\n</"; s += tag; s += ">\n"; flush(1 << 20); }
    s += "<i:out>\n"; if (!refs(f["out"], 2)) return false; s += "</i:out>\n</i:implicitfunction>\n"; return true;
  }
  bool object(const Json& r) {
    s += "<object"; at("id", r["id"].n); ats(r["attrs"]); s += ">\n"; if (r["metadata"].a.size()) { s += "<metadatagroup>\n"; meta(r["metadata"]); s += "</metadatagroup>\n"; } const str& k = r["kind"].s;
    if (k == "mesh") { if (!mesh(r)) return false; } else if (k == "levelset") { s += "<v:levelset"; ats(r["levelset"]); s += "/>\n"; }
    else if (k == "components") { s += "<components>\n"; for (auto& c : r["components"].a) { s += "<component"; at("objectid", c["objectid"].n); if (c.find("transform")) { s += " transform=\""; val(c["transform"]); s += '"'; } ats(c["attrs"]); s += "/>\n"; } s += "</components>\n"; }
    for (auto& t : r["extra"].a) tree(t); s += "</object>\n"; return true;
  }
  bool model(const Json& m) {
    seg.clear(); s = "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<model xmlns=\""; s += NS[0].uri; s += '"'; for (auto& n : m["xmlns"].o) at("xmlns:" + n.first, n.second.s); for (auto k : {"required", "recommended"}) if (m[k].a.size()) { str l; for (auto& p : m[k].a) { if (!l.empty()) l += ' '; l += p.s; } at(str(k) + "extensions", l); } ats(m["attrs"]); s += ">\n"; meta(m["metadata"]); s += "<resources>\n";
    for (auto& r : m["resources"].a) { const str& k = r["kind"].s; if (k == "function") { if (!function(r)) return false; } else if (k == "xml") tree(r); else if (!object(r)) return false; flush(1 << 20); }
    s += "</resources>\n<build"; ats(m["build_attrs"]); s += ">\n"; for (auto& i : m["build"].a) { s += "<item"; at("objectid", i["objectid"].n); if (i.find("transform")) { s += " transform=\""; val(i["transform"]); s += '"'; } ats(i["attrs"]); if (i["metadata"].a.size()) { s += "><metadatagroup>\n"; meta(i["metadata"]); s += "</metadatagroup></item>\n"; } else s += "/>\n"; } s += "</build>\n</model>\n"; flush(); return true;
  }
  bool package(ZipWriter& Z) {
    if (J["models"].t != Json::Arr || J["models"].a.empty()) return fail("a document needs a list of models");
    s = "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<Types xmlns=\"http://schemas.openxmlformats.org/package/2006/content-types\">\n"; auto& ty = J["types"]; for (auto& d : ty["defaults"].o) { s += "<Default"; at("Extension", d.first); at("ContentType", d.second.s); s += "/>\n"; } for (auto& d : ty["overrides"].o) { s += "<Override"; at("PartName", d.first); at("ContentType", d.second.s); s += "/>\n"; } s += "</Types>\n"; Z.add("[Content_Types].xml", s.data(), s.size());
    std::vector<str> src; for (auto& r : J["rels"].a) if (std::find(src.begin(), src.end(), r["source"].s) == src.end()) src.push_back(r["source"].s); auto entry = [](const str& p) { return !p.empty() && p[0] == '/' ? p.substr(1) : p; };
    for (auto& q : src) { s = "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<Relationships xmlns=\"http://schemas.openxmlformats.org/package/2006/relationships\">\n"; for (auto& r : J["rels"].a) if (r["source"].s == q) { s += "<Relationship"; at("Target", r["target"].s); at("Id", r["id"].s); at("Type", r["type"].s); if (r["target"].s.find("://") != str::npos) at("TargetMode", "External"); s += "/>\n"; } s += "</Relationships>\n"; size_t k = q.rfind('/'); Z.add(entry(q.substr(0, k + 1) + "_rels/" + q.substr(k + 1) + ".rels"), s.data(), s.size()); }
    for (auto& m : J["models"].a) { if (!model(m)) return false; Z.add(entry(m["path"].s), seg, Z.level); seg.clear(); }
    for (auto& p : J["parts"].a) { auto* b = buf(p["data"], 1); if (!b) return false; str x = p["path"].s.substr(p["path"].s.rfind('.') + 1); for (char& c : x) c = tolower(c); bool packed = x == "png" || x == "jpg" || x == "jpeg" || x == "br" || x == "gz" || x == "zst"; Z.add(entry(p["path"].s), b->d, b->n, packed ? 0 : Z.level); }
    return Z.finish();
  }
};
}  // namespace fk
