// Loops on all processors for the exact engine, with nothing but the standard library.
#pragma once
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <thread>
#include <vector>
// f(from, to) for parts of [0, n), handed out `chunk` at a time; chunk 0: a few parts per thread. threads 0: $FIELDKIT_THREADS, or one per processor.
template <class F> void par_for(int64_t n, int64_t chunk, int threads, F&& f) {
  static const int most = [] { const char* e = std::getenv("FIELDKIT_THREADS"); int v = e ? std::atoi(e) : 0; return v > 0 ? v : (int)std::max(1u, std::thread::hardware_concurrency()); }();
  if (threads <= 0) threads = most; if (chunk <= 0) chunk = std::max<int64_t>(64, n / (8 * (int64_t)threads)); int k = (int)std::min<int64_t>(threads, (n + chunk - 1) / chunk); if (k <= 1) { f((int64_t)0, n); return; }
  std::atomic<int64_t> next{0}; auto run = [&] { for (int64_t a; (a = next.fetch_add(chunk)) < n;) f(a, std::min(n, a + chunk)); }; std::vector<std::thread> t; for (int w = 1; w < k; w++) t.emplace_back(run); run(); for (auto& x : t) x.join();
}
