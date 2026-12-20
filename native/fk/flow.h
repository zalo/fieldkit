// Steady flow of a liquid or gas through the space of a body: lattice Boltzmann, 19 directions, two relaxation times (Ginzburg), incompressible form (He and Luo).
// Walls lie between the grid points at the distance that the field gives (Bouzidi, Firdaouss and Lallemand 2001). Values are deviations from rest, so slow flow keeps its digits.
#pragma once
#include "util.h"
#include <cmath>
#include <cstring>
#include <memory>
#include <vector>
namespace fk {
constexpr int FQ = 19; constexpr int FE[FQ][3] = {{0, 0, 0}, {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}, {1, 1, 0}, {-1, -1, 0}, {1, -1, 0}, {-1, 1, 0}, {1, 0, 1}, {-1, 0, -1}, {1, 0, -1}, {-1, 0, 1}, {0, 1, 1}, {0, -1, -1}, {0, 1, -1}, {0, -1, 1}};
constexpr float FW[FQ] = {1 / 3.f, 1 / 18.f, 1 / 18.f, 1 / 18.f, 1 / 18.f, 1 / 18.f, 1 / 18.f, 1 / 36.f, 1 / 36.f, 1 / 36.f, 1 / 36.f, 1 / 36.f, 1 / 36.f, 1 / 36.f, 1 / 36.f, 1 / 36.f, 1 / 36.f, 1 / 36.f, 1 / 36.f};
struct Flow {
  static constexpr int S = 8, C = 512; struct Link { u16 cell; u8 dir, kind; int tag; float q, value; };   // kind 0: wall, 1: moving wall (value: 6 w e.u), 2: pressure (value: 3 p), 3: the same, but what flows back comes from still fluid, which keeps eddies at an outlet from growing
  int n[3], b[3]; std::vector<int> block; std::vector<std::array<int, 27>> near; std::vector<float> f[2]; std::vector<u32> mask, first; std::vector<Link> links; std::vector<std::array<float, 3>> out; int now = 0, tags = 0; double cells = 0; std::unique_ptr<Team> team;
  static constexpr int opp(int i) { return i == 0 ? 0 : ((i - 1) ^ 1) + 1; }
  // dims: points per axis; open: 1 where the fluid is; links: point, direction and so on of every step that ends at a border
  Flow(const int* dims, const u8* open, const int* wrap, u64 nl, const u32* at, const u8* dir, const u8* kind, const int* tag, const float* q, const float* value, const float* normals) {
    for (int k = 0; k < 3; k++) n[k] = dims[k], b[k] = (dims[k] + S - 1) / S; std::vector<int> id((size_t)b[0] * b[1] * b[2], -1); auto index = [&](int x, int y, int z) { return ((size_t)z * b[1] + y) * b[0] + x; };
    for (int z = 0; z < b[2]; z++) for (int y = 0; y < b[1]; y++) for (int x = 0; x < b[0]; x++) { std::array<u32, C> m{}; bool any = false; for (int c = 0; c < C; c++) { int i = 8 * x + (c & 7), j = 8 * y + (c >> 3 & 7), k = 8 * z + (c >> 6); if (i < n[0] && j < n[1] && k < n[2] && open[((size_t)k * n[1] + j) * n[0] + i]) m[c] = ~0u, any = true, cells++; } if (!any) continue; id[index(x, y, z)] = (int)block.size(); block.push_back((int)index(x, y, z)); mask.insert(mask.end(), m.begin(), m.end()); }
    near.resize(block.size()); for (size_t i = 0; i < block.size(); i++) { int x = block[i] % b[0], y = block[i] / b[0] % b[1], z = block[i] / b[0] / b[1]; for (int c = 0; c < 27; c++) { int p[3] = {x + c % 3 - 1, y + c / 3 % 3 - 1, z + c / 9 - 1}; bool in = true; for (int k = 0; k < 3; k++) { if (wrap[k]) p[k] = (p[k] + b[k]) % b[k]; in &= p[k] >= 0 && p[k] < b[k]; } near[i][c] = in ? id[index(p[0], p[1], p[2])] : -1; } }
    first.assign(block.size() + 1, 0); auto owner = [&](u32 a, int& c) { int i = a % n[0], j = a / n[0] % n[1], k = a / n[0] / n[1]; c = (i & 7) | (j & 7) << 3 | (k & 7) << 6; return id[index(i >> 3, j >> 3, k >> 3)]; }; int c; for (u64 i = 0; i < nl; i++) first[owner(at[i], c) + 1]++; for (size_t i = 0; i < block.size(); i++) first[i + 1] += first[i];
    links.resize(nl); std::vector<u32> to(first.begin(), first.end() - 1); for (u64 i = 0; i < nl; i++) { int o = owner(at[i], c); links[to[o]++] = {(u16)c, dir[i], kind[i], tag[i], q[i], value[i]}; tags = std::max(tags, tag[i] + 1); } for (int k = 0; k < tags; k++) out.push_back({normals[3 * k], normals[3 * k + 1], normals[3 * k + 2]}); team = std::make_unique<Team>(std::clamp((int)block.size() / 6, 1, threads())); for (auto& a : f) a.assign(block.size() * FQ * C, 0.f);
  }
  template <class G> void each(G&& g) { for (size_t i = 0; i < block.size(); i++) { int x = block[i] % b[0] * 8, y = block[i] / b[0] % b[1] * 8, z = block[i] / b[0] / b[1] * 8; for (int c = 0; c < C; c++) if (mask[i * C + c]) g(i, c, ((size_t)(z + (c >> 6)) * n[1] + y + (c >> 3 & 7)) * n[0] + x + (c & 7)); } }
  // rho' (3 x pressure) and velocity at all points
  void set(const float* v) { each([&](size_t i, int c, size_t a) { const float *u = v + 4 * a, uu = 1.5f * (u[1] * u[1] + u[2] * u[2] + u[3] * u[3]); for (int d = 0; d < FQ; d++) { float e = FE[d][0] * u[1] + FE[d][1] * u[2] + FE[d][2] * u[3]; f[now][(i * FQ + d) * C + c] = FW[d] * (u[0] + 3 * e + 4.5f * e * e - uu); } }); }
  void get(const double* F, float* v) { each([&](size_t i, int c, size_t a) { double r[4] = {}; for (int d = 0; d < FQ; d++) { float g = f[now][(i * FQ + d) * C + c]; r[0] += g; for (int k = 0; k < 3; k++) r[1 + k] += FE[d][k] * g; } v[4 * a] = (float)r[0]; for (int k = 0; k < 3; k++) v[4 * a + 1 + k] = (float)(r[1 + k] - .5 * F[k]); }); }   // stored after the collision, which has added the force
  // flux: volume that leaves through each tag per step, of the last step; mean: velocity summed over all points; returns the highest speed
  double run(int steps, double nu, const double* force, double* flux, double* mean) {
    const float wp = float(1 / (3 * nu + .5)), wm = float(std::max(.8, 1 / (.5 + 3. / 16 / (3 * nu)))), Fx = (float)force[0], Fy = (float)force[1], Fz = (float)force[2]; const bool pushed = Fx != 0 || Fy != 0 || Fz != 0; double top = 0; const int T = team->n;
    for (int s = 0; s < steps; s++) {
      const bool last = s == steps - 1; const float* A = f[now].data(); float* B = f[1 - now].data(); std::vector<double> part((size_t)T * (tags + 4), 0.); 
      team->each(block.size(), [&](size_t i, int w) {
        alignas(64) float q[FQ][C], r[C], u[C], v[C], z[C]; double* P = part.data() + (size_t)w * (tags + 4);
        {
          for (int d = 0; d < FQ; d++) {   // what arrives comes from the points behind
            const int ex = FE[d][0], ey = FE[d][1], ez = FE[d][2]; for (int k = 0; k < 8; k++) for (int j = 0; j < 8; j++) { int y = j - ey, zz = k - ez, by = y < 0 ? 0 : y > 7 ? 2 : 1, bz = zz < 0 ? 0 : zz > 7 ? 2 : 1, row = ((zz & 7) * 8 + (y & 7)) * 8, o = near[i][bz * 9 + by * 3 + 1]; float* t = q[d] + (k * 8 + j) * 8; const float* a = o < 0 ? nullptr : A + ((size_t)o * FQ + d) * C + row;
              if (ex == 0) { if (a) memcpy(t, a, 32); else memset(t, 0, 32); } else { int p = near[i][bz * 9 + by * 3 + 1 - ex]; const float* h = p < 0 ? nullptr : A + ((size_t)p * FQ + d) * C + row; if (ex > 0) { if (a) memcpy(t + 1, a, 28); else memset(t + 1, 0, 28); t[0] = h ? h[7] : 0; } else { if (a) memcpy(t, a + 1, 28); else memset(t, 0, 28); t[7] = h ? h[0] : 0; } } }
          }
          for (u32 l = first[i]; l < first[i + 1]; l++) {
            const Link& L = links[l]; const int c = L.cell, d = L.dir, o = opp(d); const float* a = A + i * FQ * C; const float out = a[d * C + c]; float in;
            if (L.kind >= 2) { float ux = 0, uy = 0, uz = 0; for (int m = 1; m < FQ; m++) { float g = a[m * C + c]; ux += FE[m][0] * g; uy += FE[m][1] * g; uz += FE[m][2] * g; } float e = FE[d][0] * ux + FE[d][1] * uy + FE[d][2] * uz; const auto& N = this->out[L.tag]; const float uu = ux * ux + uy * uy + uz * uz; in = -out + 2 * FW[d] * (L.value + 4.5f * e * e - (L.kind == 3 && N[0] * ux + N[1] * uy + N[2] * uz < 0 ? 3.f : 1.5f) * uu); }
            else in = L.q < .5f ? 2 * L.q * out + (1 - 2 * L.q) * q[d][c] - L.value : (out - L.value) / (2 * L.q) + (1 - 1 / (2 * L.q)) * a[o * C + c];
            q[o][c] = in; if (last && L.kind) P[4 + L.tag] += out - in;
          }
          const u32* m = mask.data() + i * C; float* t = B + i * FQ * C;
          for (int c = 0; c < C; c++) { r[c] = q[0][c]; u[c] = v[c] = z[c] = 0; } for (int d = 1; d < FQ; d++) { const float *a = q[d], ex = (float)FE[d][0], ey = (float)FE[d][1], ez = (float)FE[d][2]; for (int c = 0; c < C; c++) { r[c] += a[c]; u[c] += ex * a[c]; v[c] += ey * a[c]; z[c] += ez * a[c]; } }
          if (pushed) for (int c = 0; c < C; c++) { u[c] += .5f * Fx; v[c] += .5f * Fy; z[c] += .5f * Fz; }
          if (last) { double S0 = 0, S1 = 0, S2 = 0; float big = 0; for (int c = 0; c < C; c++) if (m[c]) { S0 += u[c]; S1 += v[c]; S2 += z[c]; big = std::max(big, u[c] * u[c] + v[c] * v[c] + z[c] * z[c]); } P[0] += S0; P[1] += S1; P[2] += S2; P[3] = std::max(P[3], (double)(big == big ? big : INFINITY)); if (!(S0 == S0)) P[3] = INFINITY; }
          auto save = [&](float* o, const float* a) { u32 x[8]; for (int c = 0; c < C; c += 8) { memcpy(x, a + c, 32); for (int k = 0; k < 8; k++) x[k] &= m[c + k]; memcpy(o + c, x, 32); } };
          // The symmetric half keeps nothing but its shear stress (regularised, Latt and Chopard 2006), so sound and other ripples die at once; the flow itself does not notice.
          alignas(64) float still[C], x[C], y[C], ev[9][C], S[6][C]; for (int c = 0; c < C; c++) still[c] = r[c] - 1.5f * (u[c] * u[c] + v[c] * v[c] + z[c] * z[c]); for (auto& s : S) for (int c = 0; c < C; c++) s[c] = 0;
          for (int d = 1; d < FQ; d += 2) { const int X = FE[d][0], Y = FE[d][1], Z = FE[d][2]; const float ex = (float)X, ey = (float)Y, ez = (float)Z, W = FW[d], xx = 2 * ex * ex, yy = 2 * ey * ey, zz = 2 * ez * ez, xy = 2 * ex * ey, xz = 2 * ex * ez, yz = 2 * ey * ez; const float *a = q[d], *h = q[d + 1]; float* E = ev[d / 2];
            for (int c = 0; c < C; c++) { float e = ex * u[c] + ey * v[c] + ez * z[c]; E[c] = W * (still[c] + 4.5f * e * e); float p = .5f * (a[c] + h[c]) - E[c]; S[0][c] += xx * p; S[1][c] += yy * p; S[2][c] += zz * p; S[3][c] += xy * p; S[4][c] += xz * p; S[5][c] += yz * p; } }
          for (int c = 0; c < C; c++) { float m3 = (S[0][c] + S[1][c] + S[2][c]) / 3; S[0][c] -= m3; S[1][c] -= m3; S[2][c] -= m3; x[c] = FW[0] * still[c]; } const float gp = 1 - .5f * wp, gm = 1 - .5f * wm; if (pushed) for (int c = 0; c < C; c++) x[c] -= gp * FW[0] * 3 * (u[c] * Fx + v[c] * Fy + z[c] * Fz); save(t, x);
          for (int d = 1; d < FQ; d += 2) {
            const float ex = (float)FE[d][0], ey = (float)FE[d][1], ez = (float)FE[d][2], W = FW[d], K = (1 - wp) * 4.5f * W, xx = K * ex * ex, yy = K * ey * ey, zz = K * ez * ez, xy = 2 * K * ex * ey, xz = 2 * K * ex * ez, yz = 2 * K * ey * ez; const float *a = q[d], *h = q[d + 1], *E = ev[d / 2];
            for (int c = 0; c < C; c++) { float e = ex * u[c] + ey * v[c] + ez * z[c], p = E[c] + xx * S[0][c] + yy * S[1][c] + zz * S[2][c] + xy * S[3][c] + xz * S[4][c] + yz * S[5][c], k = .5f * (a[c] - h[c]); k -= wm * (k - 3 * W * e); x[c] = p + k; y[c] = p - k; }
            if (pushed) { const float eF = ex * Fx + ey * Fy + ez * Fz; for (int c = 0; c < C; c++) { float e = ex * u[c] + ey * v[c] + ez * z[c], p = gp * W * (9 * e * eF - 3 * (u[c] * Fx + v[c] * Fy + z[c] * Fz)), k = gm * W * 3 * eF; x[c] += p + k; y[c] += p - k; } } save(t + d * C, x); save(t + (d + 1) * C, y);
          }
        }
      }, 2);
      now = 1 - now; if (last) { for (int k = 0; k < tags; k++) flux[k] = 0; for (int k = 0; k < 3; k++) mean[k] = 0; for (int w = 0; w < T; w++) { const double* P = part.data() + (size_t)w * (tags + 4); for (int k = 0; k < 3; k++) mean[k] += P[k]; top = std::max(top, P[3]); for (int k = 0; k < tags; k++) flux[k] += P[4 + k]; } }
    }
    return std::sqrt(top);
  }
};
}
