// A closed mesh as a STEP solid (AP214): flat areas become single faces with straight edges and holes, everything else stays triangles.
#pragma once
#include "weld.h"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
namespace fk {
struct StepWriter {
  using D3 = std::array<double, 3>; static double dot(const D3& a, const D3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; } static D3 sub(const D3& a, const D3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; } static D3 cross(const D3& a, const D3& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
  static D3 unit(D3 a) { double l = std::sqrt(dot(a, a)); if (l > 0) for (auto& x : a) x /= l; return a; }
  std::vector<D3> V; const u32* T; size_t nt; std::vector<int> opp, reg; std::vector<D3> N; std::vector<double> A; std::vector<D3> pn; std::vector<double> pd; std::vector<u32> count; double off = 0; u64 faces = 0; std::string s;
  static int next(int e) { return e % 3 == 2 ? e - 2 : e + 1; }
  void num(double v) { if (std::fabs(v) < 1e-12) v = 0; char b[40]; auto r = std::to_chars(b, b + 40, v, std::chars_format::general, 11); std::string_view q(b, r.ptr - b); size_t e = q.find('e'); std::string_view m = q.substr(0, e); s += m; if (m.find('.') == m.npos) s += '.'; if (e != q.npos) { s += 'E'; s += q.substr(e + 1); } }
  void ref(u64 i) { s += '#'; s += std::to_string(i); }
  void triple(const char* what, u64 id, const D3& v) { ref(id); s += what; num(v[0]); s += ','; num(v[1]); s += ','; num(v[2]); s += "));\n"; }
  std::vector<u32> tri;
  // where the surface pinches, two points can share a place: they step apart a little, each towards its own neighbours
  void part(double least) {
    for (int round = 0; round < 6; round++) { std::vector<u8> move(V.size(), 0); bool any = false; for (size_t e = 0; e < 3 * nt; e++) { u32 a = T[e], b = T[next((int)e)]; D3 d = sub(V[a], V[b]); if (dot(d, d) < least * least) move[a] = move[b] = 1, any = true; } if (!any) return;
      std::vector<D3> sum(V.size(), D3{}); std::vector<u32> k(V.size(), 0); for (size_t e = 0; e < 3 * nt; e++) { u32 a = T[e], b = T[next((int)e)]; if (move[a] && !move[b]) { for (int c = 0; c < 3; c++) sum[a][c] += V[b][c]; k[a]++; } if (move[b] && !move[a]) { for (int c = 0; c < 3; c++) sum[b][c] += V[a][c]; k[b]++; } }
      for (size_t v = 0; v < V.size(); v++) if (move[v] && k[v]) { D3 d = sub({sum[v][0] / k[v], sum[v][1] / k[v], sum[v][2] / k[v]}, V[v]); double l = std::sqrt(dot(d, d)), s = l > 0 ? std::min(.2, 4 * least / l) : 0; for (int c = 0; c < 3; c++) V[v][c] += s * d[c]; } }
  }
  // flat areas, largest triangles first
  void grow(double tol) {
    N.resize(nt); A.resize(nt); for (size_t i = 0; i < nt; i++) { D3 n = cross(sub(V[T[3 * i + 1]], V[T[3 * i]]), sub(V[T[3 * i + 2]], V[T[3 * i]])); A[i] = std::sqrt(dot(n, n)); N[i] = unit(n); }
    reg.assign(nt, -1); std::vector<u32> o(nt), todo; std::iota(o.begin(), o.end(), 0); std::stable_sort(o.begin(), o.end(), [&](u32 a, u32 b) { return A[a] > A[b]; });
    for (u32 seed : o) { if (reg[seed] >= 0) continue; int r = (int)count.size(); D3 n = N[seed], sum{}; double d = dot(n, V[T[3 * seed]]); u32 k = 0; reg[seed] = r; todo.assign(1, seed); std::vector<u32> all;
      while (!todo.empty()) { u32 t = todo.back(); todo.pop_back(); k++; all.push_back(t); for (int c = 0; c < 3; c++) sum[c] += N[t][c] * A[t]; for (int c = 0; c < 3; c++) { int g = opp[3 * t + c] / 3; if (reg[g] >= 0) continue; double lean = dot(N[g], n), high = A[g] > 0 ? A[g] / std::sqrt(std::max(1e-300, longest(g))) : 0; if (lean < .9995 && !(lean > -.5 && high < .1 * tol)) continue; bool in = true; for (int q = 0; q < 3; q++) in &= std::fabs(dot(n, V[T[3 * g + q]]) - d) < tol; if (in) { reg[g] = r; todo.push_back(g); } } }
      n = unit(sum); double m = 0, w = 0; for (u32 t : all) for (int q = 0; q < 3; q++) { m += A[t] * dot(n, V[T[3 * t + q]]); w += A[t]; } pn.push_back(n); pd.push_back(w > 0 ? m / w : d); count.push_back(k); }
  }
  double longest(size_t t) const { double l = 0; for (int c = 0; c < 3; c++) { D3 e = sub(V[T[3 * t + (c + 1) % 3]], V[T[3 * t + c]]); l = std::max(l, dot(e, e)); } return l; }
  // points of flat areas go exactly onto their planes
  void settle(double tol) {
    std::vector<std::vector<int>> of(V.size()); for (size_t i = 0; i < nt; i++) if (count[reg[i]] > 1) for (int q = 0; q < 3; q++) { auto& o = of[T[3 * i + q]]; if (std::find(o.begin(), o.end(), reg[i]) == o.end()) o.push_back(reg[i]); }
    for (size_t v = 0; v < V.size(); v++) { D3 x = V[v]; D3 basis[3]; int nb = 0; std::sort(of[v].begin(), of[v].end(), [&](int a, int b) { return count[a] > count[b]; });
      for (int r : of[v]) { if (nb == 3) break; D3 q = pn[r]; for (int b = 0; b < nb; b++) { double c = dot(q, basis[b]); for (int k = 0; k < 3; k++) q[k] -= c * basis[b][k]; } double l = std::sqrt(dot(q, q)); if (l < .03) continue; for (auto& c : q) c /= l; double e = (pd[r] - dot(pn[r], x)) / dot(pn[r], q); if (std::fabs(e) > 20 * tol) continue; for (int k = 0; k < 3; k++) x[k] += e * q[k]; basis[nb++] = q; }
      V[v] = x; for (int r : of[v]) off = std::max(off, std::fabs(dot(pn[r], x) - pd[r])); }
  }
  bool run(const float* v, size_t nv, const u32* t, size_t n, double tol, const char* name, const char* stamp) {
    V.resize(nv); for (size_t i = 0; i < nv; i++) for (int k = 0; k < 3; k++) V[i][k] = v[3 * i + k]; T = t; nt = n; if (!nt) return fail("the mesh is empty"); tri = weld(v, t, n, .02 * tol); T = tri.data(); nt = tri.size() / 3;
    opp.assign(3 * nt, -1); { std::unordered_map<u64, u32> open; open.reserve(3 * nt); for (size_t e = 0; e < 3 * nt; e++) { u64 a = T[e], b = T[next((int)e)]; auto it = open.find(b << 32 | a); if (it != open.end()) { opp[e] = (int)it->second; opp[it->second] = (int)e; open.erase(it); } else if (!open.emplace(a << 32 | b, (u32)e).second) return fail("the mesh is not a clean closed surface"); } if (!open.empty()) return fail("the mesh is not closed"); }
    part(.1 * tol); grow(tol); settle(tol);
    // points where edges of the solid end: all but those in the middle of a straight edge between two flat areas
    auto rim = [&](int e) { return reg[e / 3] != reg[opp[e] / 3]; }; std::vector<u32> deg(nv, 0); std::vector<std::array<u32, 2>> ends(nv); for (size_t e = 0; e < 3 * nt; e++) if (rim((int)e)) { u32 a = T[e]; if (deg[a] < 2) ends[a][deg[a]] = T[next((int)e)]; deg[a]++; }
    std::vector<u8> keep(nv, 0); for (size_t a = 0; a < nv; a++) if (deg[a]) { keep[a] = 1; if (deg[a] == 2) { D3 p = sub(V[ends[a][0]], V[a]), q = sub(V[a], V[ends[a][1]]), c = cross(p, q); double l = std::sqrt(dot(p, p) * dot(q, q)); if (dot(p, q) > 0 && std::sqrt(dot(c, c)) < 1e-6 * l) keep[a] = 0; } }
    // solids: pieces of surface, those that enclose empty space belong to the piece around them
    std::vector<int> piece(nt, -1); std::vector<double> vol; std::vector<u32> first; { std::vector<u32> todo; for (size_t i = 0; i < nt; i++) if (piece[i] < 0) { int p = (int)vol.size(); double sum = 0; first.push_back((u32)i); piece[i] = p; todo.assign(1, (u32)i); while (!todo.empty()) { u32 q = todo.back(); todo.pop_back(); sum += dot(V[T[3 * q]], cross(V[T[3 * q + 1]], V[T[3 * q + 2]])); for (int c = 0; c < 3; c++) { int g = opp[3 * q + c] / 3; if (piece[g] < 0) { piece[g] = p; todo.push_back(g); } } } vol.push_back(sum / 6); } }
    int np = (int)vol.size(); std::vector<int> owner(np, -1); for (int p = 0; p < np; p++) if (vol[p] < 0) { D3 x = V[T[3 * first[p]]]; std::vector<int> hits(np, 0); for (size_t i = 0; i < nt; i++) { if (vol[piece[i]] <= 0) continue; const D3 &a = V[T[3 * i]], &b = V[T[3 * i + 1]], &c = V[T[3 * i + 2]]; double y = x[1] + 1.234e-7, z = x[2] + 2.345e-7; auto side = [&](const D3& p, const D3& q) { return (q[1] - p[1]) * (z - p[2]) - (q[2] - p[2]) * (y - p[1]); }; double s1 = side(a, b), s2 = side(b, c), s3 = side(c, a); if (!((s1 > 0 && s2 > 0 && s3 > 0) || (s1 < 0 && s2 < 0 && s3 < 0))) continue; double w = s1 + s2 + s3; if ((a[0] * s2 + b[0] * s3 + c[0] * s1) / w > x[0]) hits[piece[i]] ^= 1; } for (int q = 0; q < np; q++) if (hits[q] && (owner[p] < 0 || vol[q] < vol[owner[p]])) owner[p] = q; if (owner[p] < 0) return fail("a hollow space lies outside of the solid"); }
    s.reserve(nt * 500); std::string label; for (const char* c = name; *c; c++) { if (*c == '\'') label += "''"; else if ((u8)*c >= 32 && (u8)*c < 127 && *c != '\\') label += *c; }
    s = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('fieldkit solid'),'2;1');\nFILE_NAME('" + label + "','" + stamp + "',(''),(''),'fieldkit','fieldkit','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n";
    u64 id = 40; std::vector<u32> vid(nv, 0); std::vector<std::vector<u64>> shell(np); std::unordered_map<u64, u32> eid; eid.reserve(2 * nt); auto unitTo = [&](u32 a, u32 b) { return unit(sub(V[b], V[a])); };
    for (size_t v = 0; v < nv; v++) if (keep[v]) { triple("=CARTESIAN_POINT('',(", id, V[v]); vid[v] = (u32)id + 1; ref(id + 1); s += "=VERTEX_POINT('',"; ref(id); s += ");\n"; id += 2; }
    std::vector<u8> seen(3 * nt, 0); std::vector<std::vector<int>> starts(count.size()); for (size_t e = 0; e < 3 * nt; e++) if (rim((int)e)) starts[reg[e / 3]].push_back((int)e);
    for (size_t r = 0; r < count.size(); r++) {
      std::vector<std::vector<u32>> loops; std::vector<double> area; const D3& n = pn[r];
      for (int e0 : starts[r]) { if (seen[e0]) continue; std::vector<u32> L; int e = e0; D3 o = V[T[e0]], sum{}; do { seen[e] = 1; u32 a = T[e]; D3 p = sub(V[a], o), q = sub(V[T[next(e)]], o), c = cross(p, q); for (int k = 0; k < 3; k++) sum[k] += c[k]; if (keep[a]) L.push_back(a); e = next(e); while (!rim(e)) e = next(opp[e]); } while (e != e0); if (L.size() < 3) return fail("a face of the solid has no area"); loops.push_back(std::move(L)); area.push_back(dot(sum, n)); }
      if (loops.empty()) return fail("a flat piece without a border"); size_t outer = std::max_element(area.begin(), area.end()) - area.begin(); std::vector<u64> bounds;
      for (size_t l = 0; l < loops.size(); l++) { auto& L = loops[l]; std::vector<u64> oe; for (size_t i = 0; i < L.size(); i++) { u32 a = L[i], b = L[(i + 1) % L.size()]; auto it = eid.find((u64)b << 32 | a); u64 curve; bool same = false;
            if (it != eid.end()) curve = it->second; else { D3 d = unitTo(a, b); triple("=DIRECTION('',(", id, d); ref(id + 1); s += "=VECTOR('',"; ref(id); s += ",1.);\n"; ref(id + 2); s += "=LINE('',"; ref(vid[a] - 1); s += ','; ref(id + 1); s += ");\n"; ref(id + 3); s += "=EDGE_CURVE('',"; ref(vid[a]); s += ','; ref(vid[b]); s += ','; ref(id + 2); s += ",.T.);\n"; curve = id + 3; id += 4; eid[(u64)a << 32 | b] = (u32)curve; same = true; }
            ref(id); s += "=ORIENTED_EDGE('',*,*,"; ref(curve); s += same ? ",.T.);\n" : ",.F.);\n"; oe.push_back(id++); }
        ref(id); s += "=EDGE_LOOP('',("; for (size_t i = 0; i < oe.size(); i++) { if (i) s += ','; ref(oe[i]); } s += "));\n"; ref(id + 1); s += l == outer ? "=FACE_OUTER_BOUND('',": "=FACE_BOUND('',"; ref(id); s += ",.T.);\n"; bounds.push_back(id + 1); id += 2; }
      auto& L = loops[outer]; D3 x = unitTo(L[0], L[1]); double c = dot(x, n); for (int k = 0; k < 3; k++) x[k] -= c * n[k]; x = unit(x); triple("=DIRECTION('',(", id, n); triple("=DIRECTION('',(", id + 1, x); ref(id + 2); s += "=AXIS2_PLACEMENT_3D('',"; ref(vid[L[0]] - 1); s += ','; ref(id); s += ','; ref(id + 1); s += ");\n"; ref(id + 3); s += "=PLANE('',"; ref(id + 2); s += ");\n"; ref(id + 4); s += "=ADVANCED_FACE('',("; for (size_t i = 0; i < bounds.size(); i++) { if (i) s += ','; ref(bounds[i]); } s += "),"; ref(id + 3); s += ",.T.);\n"; shell[piece[starts[r][0] / 3]].push_back(id + 4); id += 5; faces++;
    }
    std::vector<u64> closed(np), solid; for (int p = 0; p < np; p++) { ref(id); s += "=CLOSED_SHELL('',("; for (size_t i = 0; i < shell[p].size(); i++) { if (i) s += ','; ref(shell[p][i]); } s += "));\n"; closed[p] = id++; }
    for (int p = 0; p < np; p++) if (vol[p] > 0) { std::vector<u64> holes; for (int q = 0; q < np; q++) if (owner[q] == p) { ref(id); s += "=ORIENTED_CLOSED_SHELL('',*,"; ref(closed[q]); s += ",.T.);\n"; holes.push_back(id++); } ref(id); if (holes.empty()) { s += "=MANIFOLD_SOLID_BREP('"; s += label; s += "',"; ref(closed[p]); s += ");\n"; } else { s += "=BREP_WITH_VOIDS('"; s += label; s += "',"; ref(closed[p]); s += ",("; for (size_t i = 0; i < holes.size(); i++) { if (i) s += ','; ref(holes[i]); } s += "));\n"; } solid.push_back(id++); }
    if (solid.empty()) return fail("the mesh encloses no material");
    s += "#1=APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#2);\n#2=APPLICATION_CONTEXT('core data for automotive mechanical design processes');\n#3=SHAPE_DEFINITION_REPRESENTATION(#4,#10);\n#4=PRODUCT_DEFINITION_SHAPE('','',#5);\n#5=PRODUCT_DEFINITION('design','',#6,#9);\n#6=PRODUCT_DEFINITION_FORMATION('','',#7);\n#7=PRODUCT('" + label + "','" + label + "','',(#8));\n#8=PRODUCT_CONTEXT('',#2,'mechanical');\n#9=PRODUCT_DEFINITION_CONTEXT('part definition',#2,'design');\n#10=ADVANCED_BREP_SHAPE_REPRESENTATION('" + label + "',(#11"; for (u64 q : solid) { s += ','; ref(q); }
    s += "),#20);\n#11=AXIS2_PLACEMENT_3D('',#12,#13,#14);\n#12=CARTESIAN_POINT('',(0.,0.,0.));\n#13=DIRECTION('',(0.,0.,1.));\n#14=DIRECTION('',(1.,0.,0.));\n#15=PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,(#7));\n#20=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#24))GLOBAL_UNIT_ASSIGNED_CONTEXT((#21,#22,#23))REPRESENTATION_CONTEXT('Context #1','3D Context with UNIT and UNCERTAINTY'));\n#21=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n#22=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n#23=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());\n#24=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE("; num(std::max(1e-5, 1.1 * off)); s += "),#21,'distance_accuracy_value','confusion accuracy');\nENDSEC;\nEND-ISO-10303-21;\n"; return true;
  }
};
}
