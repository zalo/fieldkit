// ZIP container for 3MF. Large parts are compressed as independent chunks in parallel and joined into one ordinary deflate stream.
#pragma once
#include "util.h"
extern "C" {
#include "libdeflate/libdeflate.h"
}
namespace fk {
struct ZipEntry { str name; int method; u32 crc; u64 csize, size, offset; };

struct ZipReader {
  const u8* d; u64 n; std::vector<ZipEntry> e;
  u32 g2(u64 o) const { return d[o] | d[o + 1] << 8; } u32 g4(u64 o) const { return g2(o) | g2(o + 2) << 16; } u64 g8(u64 o) const { return g4(o) | (u64)g4(o + 4) << 32; }
  bool open(const u8* p, u64 len) {
    d = p; n = len; if (n < 22) return fail("not a zip file"); int64_t k = n - 22, lo = std::max<int64_t>(0, k - 65535); while (k >= lo && g4(k) != 0x06054b50) k--; if (k < lo) return fail("not a zip file (no end record)");
    u64 cnt = g2(k + 10), off = g4(k + 16); if ((cnt == 0xffff || off == 0xffffffff) && k >= 20 && g4(k - 20) == 0x07064b50) { u64 z = g8(k - 12); if (z > n - 56 || g4(z) != 0x06064b50) return fail("bad zip64 record"); cnt = g8(z + 32); off = g8(z + 48); }
    for (u64 i = 0; i < cnt; i++) {
      if (off > n || n - off < 46 || g4(off) != 0x02014b50) return fail("bad zip directory"); u32 nl = g2(off + 28), xl = g2(off + 30), cl = g2(off + 32); if (n - off - 46 < (u64)nl + xl + cl) return fail("bad zip directory");
      ZipEntry z{str((const char*)d + off + 46, nl), (int)g2(off + 10), g4(off + 16), g4(off + 20), g4(off + 24), g4(off + 42)};
      for (u64 x = off + 46 + nl, xe = x + xl; x + 4 <= xe;) { u32 id = g2(x), sz = g2(x + 2); x += 4; if (id == 1) { u64 q = x; if (z.size == 0xffffffff && q + 8 <= xe) { z.size = g8(q); q += 8; } if (z.csize == 0xffffffff && q + 8 <= xe) { z.csize = g8(q); q += 8; } if (z.offset == 0xffffffff && q + 8 <= xe) z.offset = g8(q); } x += sz; }
      if (g2(off + 8) & 1) return fail("encrypted zip entry: " + z.name); if (!z.name.empty() && z.name.back() != '/') e.push_back(std::move(z)); off += 46 + nl + xl + cl;
    }
    return true;
  }
  const ZipEntry* find(sv name) const { auto eq = [](sv a, sv b) { if (a.size() != b.size()) return false; for (size_t i = 0; i < a.size(); i++) if (tolower((u8)a[i]) != tolower((u8)b[i])) return false; return true; }; if (!name.empty() && name[0] == '/') name.remove_prefix(1); for (auto& z : e) if (eq(z.name, name)) return &z; return nullptr; }
  bool read(const ZipEntry& z, std::vector<u8>& out) const {
    if (z.offset > n || n - z.offset < 30 || g4(z.offset) != 0x04034b50) return fail("bad zip entry: " + z.name); u64 o = z.offset + 30 + g2(z.offset + 26) + g2(z.offset + 28); if (o > n || z.csize > n - o) return fail("truncated zip entry: " + z.name);
    if (z.size > (u64)1032 * z.csize + 64) return fail("implausible size of zip entry: " + z.name); out.resize(z.size);
    if (z.method == 0) { if (z.size != z.csize) return fail("bad stored entry: " + z.name); if (z.size) memcpy(out.data(), d + o, z.size); }
    else if (z.method == 8) { auto* c = libdeflate_alloc_decompressor(); size_t got = 0; auto r = libdeflate_deflate_decompress(c, d + o, z.csize, out.data(), z.size, &got); libdeflate_free_decompressor(c); if (r != LIBDEFLATE_SUCCESS || got != z.size) return fail("corrupt data in " + z.name); }
    else return fail("unsupported compression in " + z.name);
    if (libdeflate_crc32(0, out.data(), out.size()) != z.crc) return fail("checksum mismatch in " + z.name); return true;
  }
};

// crc of A+B from crc(A), crc(B) and the length of B
inline u32 crcJoin(u32 a, u32 b, u64 len) {
  auto times = [](const u32* m, u32 v) { u32 s = 0; for (; v; v >>= 1, m++) if (v & 1) s ^= *m; return s; }; u32 e[32], o[32]; o[0] = 0xedb88320; for (int i = 1; i < 32; i++) o[i] = 1u << (i - 1);
  auto sq = [&](u32* r, const u32* m) { for (int i = 0; i < 32; i++) r[i] = times(m, m[i]); }; sq(e, o); sq(o, e); if (!len) return a;
  do { sq(e, o); if (len & 1) a = times(e, a); len >>= 1; if (!len) break; sq(o, e); if (len & 1) a = times(o, a); len >>= 1; } while (len); return a ^ b;
}

struct ZipWriter {
  using Chunk = std::function<void(str&)>;       // appends its text; called once, from any thread
  std::vector<u8> out; str dir; int count = 0, level; bool big = false;
  explicit ZipWriter(int l) : level(l) {}
  static void w2(u8* p, u32 v) { p[0] = v; p[1] = v >> 8; } static void w4(u8* p, u32 v) { w2(p, v); w2(p + 2, v >> 16); }
  // Adds one part. level 0 stores it as is (for data that is already compressed).
  void add(sv name, const std::vector<Chunk>& chunks, int lvl) {
    struct R { std::vector<u8> z; u32 crc; u64 n; }; std::vector<R> r(chunks.size()); std::vector<libdeflate_compressor*> cs(threads(), nullptr); std::vector<str> tx(threads()); std::vector<std::vector<u8>> zb(threads());   // the compressor needs room for the worst case; one buffer per worker is enough for that
    parallel(chunks.size(), [&](size_t i, int w) {
      str& t = tx[w]; t.clear(); chunks[i](t); R& q = r[i]; q.n = t.size(); q.crc = libdeflate_crc32(0, t.data(), t.size()); if (!lvl) { q.z.assign(t.begin(), t.end()); return; }
      if (t.size() < 128) { if (t.empty()) return; q.z.resize(5 + t.size()); q.z[0] = 0; w2(&q.z[1], t.size()); w2(&q.z[3], ~t.size()); memcpy(&q.z[5], t.data(), t.size()); return; }
      if (!cs[w]) { cs[w] = libdeflate_alloc_compressor(lvl); libdeflate_set_partial(cs[w], 1); } auto& b = zb[w]; const size_t most = libdeflate_deflate_compress_bound(cs[w], t.size()) + 16; if (b.size() < most) b.resize(most); const size_t m = libdeflate_deflate_compress(cs[w], t.data(), t.size(), b.data(), b.size()); q.z.assign(b.begin(), b.begin() + m);
    });
    for (auto* c : cs) if (c) libdeflate_free_compressor(c); tx = {}; zb = {};
    u32 crc = 0; u64 n = 0, z = lvl ? 5 : 0, at = out.size(); for (auto& q : r) { crc = crcJoin(crc, q.crc, q.n); n += q.n; z += q.z.size(); } if (n >= 0xffffffff || z >= 0xffffffff || at + z >= 0xffffffff) big = true;
    u8 h[46] = {}; w4(h, 0x04034b50); w2(h + 4, 20); w2(h + 6, 0x800); w2(h + 8, lvl ? 8 : 0); w4(h + 10, 0x00210000); w4(h + 14, crc); w4(h + 18, z); w4(h + 22, n); w2(h + 26, name.size());
    out.resize(at + 30 + name.size() + z); u8* p = out.data() + at; memcpy(p, h, 30); memcpy(p + 30, name.data(), name.size()); p += 30 + name.size(); std::vector<u64> o(r.size() + 1); for (size_t i = 0; i < r.size(); i++) o[i + 1] = o[i] + r[i].z.size();
    for (size_t i = 0; i < r.size(); i++) if (!r[i].z.empty()) { memcpy(p + o[i], r[i].z.data(), r[i].z.size()); std::vector<u8>().swap(r[i].z); } if (lvl) { static const u8 end[5] = {1, 0, 0, 0xff, 0xff}; memcpy(p + o.back(), end, 5); }
    u8 c[46] = {}; w4(c, 0x02014b50); w2(c + 4, 20); memcpy(c + 6, h + 4, 24); w4(c + 42, (u32)at); dir.append((char*)c, 46); dir += name; count++;
  }
  void add(sv name, const void* p, size_t n, int lvl = -1) {
    if (lvl < 0) lvl = level; std::vector<Chunk> c; const size_t B = 1 << 20; for (size_t i = 0; i < n || !i; i += B) c.push_back([=](str& t) { t.append((const char*)p + i, std::min(B, n - i)); }); add(name, c, lvl);
  }
  bool finish() { if (big || count > 65534) return fail("package is over 4 GB; zip64 writing is not supported"); u8 e[22] = {}; w4(e, 0x06054b50); w2(e + 8, count); w2(e + 10, count); w4(e + 12, dir.size()); w4(e + 16, (u32)out.size()); out.insert(out.end(), dir.begin(), dir.end()); out.insert(out.end(), e, e + 22); return true; }
};
}  // namespace fk
