// Small shared helpers: errors, threads, number parsing and formatting.
#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>
#ifndef __wasm__
#include <thread>
#endif
#ifdef __linux__
#include <cstdio>
#include <sched.h>
#endif
namespace fk {
using str = std::string;
using sv = std::string_view;
using u8 = uint8_t; using u16 = uint16_t; using u32 = uint32_t; using u64 = uint64_t;

// The library is built without exceptions (WASM), so the first error of a call is kept here. Set only from the calling thread.
inline str& err() { static thread_local str e; return e; }
inline bool fail(const str& m) { if (err().empty()) err() = m.empty() ? "unknown error" : m; return false; }

// how far a long job is, from 0 to 1; only the browser wants to know (see progress() in js/core.js)
#ifdef __wasm__
extern "C" __attribute__((import_module("env"), import_name("progress"))) void fk_progress(double done);
inline void progress(double done) { fk_progress(done); }
#else
inline void progress(double) {}
#endif

// Processors that this process may really use. In a container or under taskset that can be far fewer than the machine has, and too many threads then wait for each other
inline int processors() {
#ifdef __wasm__
  return 1;
#else
  int n = (int)std::max(1u, std::thread::hardware_concurrency());
#ifdef __linux__
  cpu_set_t c; CPU_ZERO(&c); if (!sched_getaffinity(0, sizeof c, &c)) if (int k = CPU_COUNT(&c)) n = std::min(n, k);
  auto limit = [&](const str& f, const str& g) { double a = 0, b = 1e5; if (FILE* q = fopen(f.c_str(), "r")) { int k = fscanf(q, g.empty() ? "%lf %lf" : "%lf", &a, &b); fclose(q); if (k < 1) return; } if (!g.empty()) if (FILE* q = fopen(g.c_str(), "r")) { if (fscanf(q, "%lf", &b) < 1) b = 1e5; fclose(q); } if (a > 0 && b > 0) n = std::min(n, std::max(1, (int)std::ceil(a / b))); };   // "max" is no number: no limit
  limit("/sys/fs/cgroup/cpu/cpu.cfs_quota_us", "/sys/fs/cgroup/cpu/cpu.cfs_period_us"); str at; if (FILE* q = fopen("/proc/self/cgroup", "r")) { char l[4096]; while (fgets(l, sizeof l, q)) if (!strncmp(l, "0::/", 4)) { at = l + 3; while (!at.empty() && (at.back() == '\n' || at.back() == '/')) at.pop_back(); } fclose(q); }
  for (;; at.resize(at.rfind('/'))) { limit("/sys/fs/cgroup" + at + "/cpu.max", ""); if (at.empty() || at.rfind('/') == str::npos) break; }   // a limit of any group around it counts
#endif
  return n;
#endif
}
inline int threads() {
#ifdef __wasm__
  return 1;
#else
  static int n = [] { const char* e = getenv("FIELDKIT_THREADS"); int v = e ? atoi(e) : 0; return v > 0 ? v : processors(); }(); return n;
#endif
}
// f(i, worker) for i in [0, n), handed out one at a time
template <class F> void parallel(size_t n, F&& f) {
#ifndef __wasm__
  int k = (int)std::min<size_t>(threads(), n);
  if (k > 1) { std::atomic<size_t> next{0}; std::vector<std::thread> t; auto run = [&](int w) { for (size_t i; (i = next.fetch_add(1)) < n;) f(i, w); }; for (int w = 1; w < k; w++) t.emplace_back(run, w); run(0); for (auto& x : t) x.join(); return; }
#endif
  for (size_t i = 0; i < n; i++) f(i, 0);
}

// Threads that stay awake between the many short loops of a solver
struct Team {
#ifdef __wasm__
  int n = 1; Team(int) {} template <class F> void run(F&& f, int = 1) { f(0); }
#else
  int n; std::vector<std::thread> t; std::atomic<u32> go{0}; std::atomic<int> left{0}; void (*fn)(void*, int) = nullptr; void* arg = nullptr; bool quit = false;
  static void relax() {
#if defined(__x86_64__)
    __builtin_ia32_pause();
#endif
  }
  // go: how many take part in this round (lowest 10 bits), and the number of the round. Those who do not take part may miss rounds, so each reads the newest value only.
  // It must change by exchange and not by store: notify_all looks for sleepers next, and a plain store could become visible after that look, so that a thread falls asleep unseen
  Team(int k) : n(std::min(1023, std::max(1, k))) { for (int w = 1; w < n; w++) t.emplace_back([this, w] { for (u32 seen = 0, v;;) { for (int s = 0; (v = go.load(std::memory_order_acquire)) == seen;) if (++s < 6000) relax(); else go.wait(seen); seen = v; if (quit) return; if (w >= int(v & 1023)) continue; fn(arg, w); left.fetch_sub(1, std::memory_order_release); } }); }
  ~Team() { quit = true; go.fetch_add(1024); go.notify_all(); for (auto& x : t) x.join(); }
  Team(const Team&) = delete;
  template <class F> void run(F&& f, int k = 1023) { k = std::min(k, n); if (k <= 1) { f(0); return; } fn = [](void* a, int w) { (*(std::remove_reference_t<F>*)a)(w); }; arg = (void*)&f; left.store(k - 1); go.exchange(((go.load(std::memory_order_relaxed) >> 10) + 1) << 10 | u32(k)); go.notify_all(); f(0); for (int s = 0; left.load(std::memory_order_acquire);) if (++s < 6000) relax(); else std::this_thread::yield(); }
#endif
  template <class F> void each(size_t m, F&& f, size_t grain = 1) { if (m <= grain) { for (size_t i = 0; i < m; i++) f(i, 0); return; } std::atomic<size_t> next{0}; run([&](int w) { for (size_t i; (i = next.fetch_add(grain)) < m;) for (size_t e = std::min(m, i + grain); i < e; i++) f(i, w); }, (int)std::min<size_t>(1023, (m / grain + 3) / 4)); }
};

inline bool space(char c) { return c == ' ' || c == '\n' || c == '\t' || c == '\r'; }
// Decimal text to double. Exact for up to 15 digits and small exponents (every number we write), std::from_chars otherwise.
inline const char* number(const char* p, const char* e, double& v) {
  static const double P[] = {1, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22};
  while (p < e && space(*p)) p++; const char* s = p; bool neg = false; if (p < e && (*p == '-' || *p == '+')) neg = *p++ == '-'; const char* b = p; u64 m = 0; int x = 0;
  while (p < e && (unsigned)(*p - '0') < 10) m = m * 10 + (*p++ - '0'); int nd = int(p - b);
  if (p < e && *p == '.') { const char* f = ++p; while (p < e && (unsigned)(*p - '0') < 10) m = m * 10 + (*p++ - '0'); x = -int(p - f); nd += int(p - f); }
  if (!nd) { v = NAN; if (e - b >= 3 && (b[0] | 32) == 'i') { v = neg ? -INFINITY : INFINITY; return b + 3; } if (e - b >= 3 && (b[0] | 32) == 'n') return b + 3; return nullptr; }
  if (p < e && (*p | 32) == 'e') { const char* q = p + 1; bool en = false; if (q < e && (*q == '-' || *q == '+')) en = *q++ == '-'; if (q < e && (unsigned)(*q - '0') < 10) { int k = 0; while (q < e && (unsigned)(*q - '0') < 10) k = std::min(9999, k * 10 + (*q++ - '0')); x += en ? -k : k; p = q; } }
  if (nd <= 19 && m < (1ull << 53) && x >= -22 && x <= 22) { double d = (double)m; d = x < 0 ? d / P[-x] : d * P[x]; v = neg ? -d : d; return p; }
  if (*s == '+') s++; auto r = std::from_chars(s, p, v); if (r.ec == std::errc::result_out_of_range) v = x < 0 ? 0 : (neg ? -INFINITY : INFINITY); return p;
}
inline const char* integer(const char* p, const char* e, u32& v) { while (p < e && space(*p)) p++; const char* b = p; u32 m = 0; while (p < e && (unsigned)(*p - '0') < 10) m = m * 10 + (*p++ - '0'); v = m; return p == b ? nullptr : p; }
inline double toD(sv s, double def = 0) { double v; return !s.empty() && number(s.data(), s.data() + s.size(), v) ? v : def; }
template <class T> char* put(char* o, T v) { return std::to_chars(o, o + 40, v).ptr; }          // shortest text that reads back exactly
template <class T> void put(str& o, T v) { char b[40]; o.append(b, put(b, v)); }
inline str sha256(const std::vector<std::pair<const u8*, size_t>>& parts) {
  static const u32 K[64] = {0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3, 0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};
  u32 H[8] = {0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19}; auto rr = [](u32 x, int n) { return x >> n | x << (32 - n); }; u8 buf[128]; size_t fill = 0; u64 total = 0;
  auto block = [&](const u8* p) { u32 w[64]; for (int i = 0; i < 16; i++) w[i] = (u32)p[4 * i] << 24 | (u32)p[4 * i + 1] << 16 | (u32)p[4 * i + 2] << 8 | p[4 * i + 3]; for (int i = 16; i < 64; i++) w[i] = w[i - 16] + (rr(w[i - 15], 7) ^ rr(w[i - 15], 18) ^ w[i - 15] >> 3) + w[i - 7] + (rr(w[i - 2], 17) ^ rr(w[i - 2], 19) ^ w[i - 2] >> 10); u32 s[8]; memcpy(s, H, 32); for (int i = 0; i < 64; i++) { u32 a = s[7] + (rr(s[4], 6) ^ rr(s[4], 11) ^ rr(s[4], 25)) + ((s[4] & s[5]) ^ (~s[4] & s[6])) + K[i] + w[i], b = (rr(s[0], 2) ^ rr(s[0], 13) ^ rr(s[0], 22)) + ((s[0] & s[1]) ^ (s[0] & s[2]) ^ (s[1] & s[2])); for (int k = 7; k > 0; k--) s[k] = s[k - 1]; s[4] += a; s[0] = a + b; } for (int i = 0; i < 8; i++) H[i] += s[i]; };
  for (auto& [p, n] : parts) { total += n; size_t i = 0; if (fill) { i = std::min(n, 64 - fill); memcpy(buf + fill, p, i); fill += i; if (fill < 64) continue; block(buf); fill = 0; } for (; i + 64 <= n; i += 64) block(p + i); if (i < n) { fill = n - i; memcpy(buf, p + i, fill); } }
  size_t e = fill < 56 ? 64 : 128; memset(buf + fill, 0, e - fill); buf[fill] = 0x80; for (int i = 0; i < 8; i++) buf[e - 1 - i] = (u8)(total * 8 >> (8 * i)); block(buf); if (e == 128) block(buf + 64); str r; for (u32 h : H) for (int i = 7; i >= 0; i--) r += "0123456789abcdef"[h >> (4 * i) & 15]; return r;
}
inline char* put(char* o, sv s) { memcpy(o, s.data(), s.size()); return o + s.size(); }
}  // namespace fk
