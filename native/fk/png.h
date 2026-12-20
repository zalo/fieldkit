// Minimal PNG reader for image stacks: every bit depth and colour type, not interlaced. Samples come out as 0..1 floats without colour management.
#pragma once
#include "libdeflate/libdeflate.h"
#include "util.h"
namespace fk {
inline bool png(const u8* d, size_t n, int& w, int& h, int& ch, std::vector<float>& out) {
  auto u4 = [&](size_t i) { return (u32)d[i] << 24 | d[i + 1] << 16 | d[i + 2] << 8 | d[i + 3]; }; static const u8 SIG[8] = {137, 80, 78, 71, 13, 10, 26, 10}; if (n < 33 || memcmp(d, SIG, 8)) return fail("image is not a PNG");
  int bits = 0, ct = 0; std::vector<u8> z, pal, tr; w = h = 0;
  for (size_t i = 8; i + 12 <= n;) { u32 l = u4(i); if (l > n - i - 12) return fail("PNG is cut off"); const u8* p = d + i + 8; if (!memcmp(d + i + 4, "IHDR", 4) && l >= 13) { w = (int)u4(i + 8); h = (int)u4(i + 12); bits = p[8]; ct = p[9]; if (p[12]) return fail("interlaced PNGs are not supported"); } else if (!memcmp(d + i + 4, "IDAT", 4)) z.insert(z.end(), p, p + l); else if (!memcmp(d + i + 4, "PLTE", 4)) pal.assign(p, p + l); else if (!memcmp(d + i + 4, "tRNS", 4)) tr.assign(p, p + l); i += 12 + (size_t)l; }
  int in = ct == 0 || ct == 3 ? 1 : ct == 2 ? 3 : ct == 4 ? 2 : ct == 6 ? 4 : 0; if (!in || w <= 0 || h <= 0 || w > 65536 || h > 65536 || !(bits == 8 || (bits == 16 && ct != 3) || (in == 1 && (bits == 1 || bits == 2 || bits == 4)))) return fail("unsupported PNG");
  size_t row = ((size_t)w * in * bits + 7) / 8, bpp = std::max(1, in * bits / 8); std::vector<u8> r((row + 1) * h); auto* D = libdeflate_alloc_decompressor(); bool ok = z.size() > 6 && libdeflate_deflate_decompress(D, z.data() + 2, z.size() - 6, r.data(), r.size(), nullptr) == LIBDEFLATE_SUCCESS; libdeflate_free_decompressor(D); if (!ok) return fail("PNG data is damaged");
  for (int y = 0; y < h; y++) { u8 *q = &r[(row + 1) * y], f = *q++; const u8* up = y ? q - row - 1 : nullptr; for (size_t x = 0; x < row; x++) { int a = x >= bpp ? q[x - bpp] : 0, b = up ? up[x] : 0, c = up && x >= bpp ? up[x - bpp] : 0, v = 0; if (f == 1) v = a; else if (f == 2) v = b; else if (f == 3) v = (a + b) / 2; else if (f == 4) { int e = a + b - c, pa = abs(e - a), pb = abs(e - b), pc = abs(e - c); v = pa <= pb && pa <= pc ? a : pb <= pc ? b : c; } q[x] = u8(q[x] + v); } }
  bool alpha = ct == 3 && !tr.empty(); ch = ct == 3 ? 3 + alpha : in; out.resize((size_t)w * h * ch); float s = 1.f / float((1 << bits) - 1);
  for (int y = 0; y < h; y++) { const u8* q = &r[(row + 1) * y + 1]; float* o = &out[(size_t)y * w * ch]; for (int x = 0; x < w * in; x++) { u32 v = bits == 8 ? q[x] : bits == 16 ? q[2 * x] << 8 | q[2 * x + 1] : q[x * bits / 8] >> (8 - bits - x * bits % 8) & ((1 << bits) - 1); if (ct != 3) o[x] = v * s; else { for (int c = 0; c < 3; c++) o[ch * x + c] = 3 * v + c < pal.size() ? pal[3 * v + c] / 255.f : 0; if (alpha) o[ch * x + 3] = v < tr.size() ? tr[v] / 255.f : 1; } } }
  return true;
}
/** 16-bit PNG of h rows of w pixels with ch (1, 3 or 4) channels, the last row first. */
inline void writePng(const u16* v, int w, int h, int ch, int level, std::vector<u8>& o) {
  size_t row = (size_t)w * ch * 2, bpp = (size_t)ch * 2; std::vector<u8> r((row + 1) * h); u32 a = 1, b = 0;
  for (int y = 0; y < h; y++) { u8* q = &r[(row + 1) * y]; *q++ = 1; const u16* s = v + (size_t)(h - 1 - y) * w * ch; for (size_t i = 0; i < row / 2; i++) { q[2 * i] = u8(s[i] >> 8); q[2 * i + 1] = u8(s[i]); } for (size_t i = row; i-- > bpp;) q[i] = u8(q[i] - q[i - bpp]); }   // every sample less its left neighbour
  for (size_t i = 0; i < r.size();) { size_t e = std::min(r.size(), i + 5000); for (; i < e; i++) { a += r[i]; b += a; } a %= 65521; b %= 65521; }
  auto* C = libdeflate_alloc_compressor(level); libdeflate_set_partial(C, 0); std::vector<u8> z(libdeflate_deflate_compress_bound(C, r.size()) + 6); z[0] = 0x78; z[1] = 1; size_t n = libdeflate_deflate_compress(C, r.data(), r.size(), z.data() + 2, z.size() - 6) + 2; libdeflate_free_compressor(C);
  for (u32 x : {b >> 8, b, a >> 8, a}) z[n++] = u8(x);
  auto u4 = [&](u32 x) { for (int k = 24; k >= 0; k -= 8) o.push_back(u8(x >> k)); }; auto part = [&](const char* t, const u8* d, size_t l) { u4((u32)l); size_t at = o.size(); o.insert(o.end(), t, t + 4); o.insert(o.end(), d, d + l); u4(libdeflate_crc32(0, &o[at], l + 4)); };
  const u8 sig[8] = {137, 80, 78, 71, 13, 10, 26, 10}, W[13] = {u8(w >> 24), u8(w >> 16), u8(w >> 8), u8(w), u8(h >> 24), u8(h >> 16), u8(h >> 8), u8(h), 16, u8(ch == 1 ? 0 : ch == 3 ? 2 : 6), 0, 0, 0}; o.assign(sig, sig + 8); part("IHDR", W, 13); part("IDAT", z.data(), n); part("IEND", W, 0);
}
}  // namespace fk
