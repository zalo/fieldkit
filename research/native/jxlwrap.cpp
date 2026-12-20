// Minimal libjxl wrapper: interleaved gray/RGB, 8/16-bit, lossless or lossy, optional frame settings.
#include <jxl/encode.h>
#include <jxl/decode.h>
#include <jxl/thread_parallel_runner.h>
#include <vector>
#include <cstring>
#include <cstdio>
#include <cstdint>
extern "C" {
// opts: pairs (JxlEncoderFrameSettingId, value). Returns size, or -1.
int64_t jx_encode(const void* px, int w, int h, int ch, int bits, float distance, int effort, const int* opts, int nopt, int threads, uint8_t* out, int64_t cap) {
  JxlEncoder* e = JxlEncoderCreate(nullptr); void* tp = threads != 1 ? JxlThreadParallelRunnerCreate(nullptr, threads > 0 ? threads : JxlThreadParallelRunnerDefaultNumWorkerThreads()) : nullptr; if (tp) JxlEncoderSetParallelRunner(e, JxlThreadParallelRunner, tp);
  auto fail = [&](const char* m) { fprintf(stderr, "jxl: %s err %d\n", m, JxlEncoderGetError(e)); JxlEncoderDestroy(e); if (tp) JxlThreadParallelRunnerDestroy(tp); return (int64_t)-1; };
  JxlBasicInfo bi; JxlEncoderInitBasicInfo(&bi); bi.xsize = w; bi.ysize = h; bi.bits_per_sample = bits; bi.num_color_channels = ch; bi.uses_original_profile = distance == 0 || 1; if (JxlEncoderSetBasicInfo(e, &bi)) return fail("info");
  JxlColorEncoding ce; JxlColorEncodingSetToLinearSRGB(&ce, ch == 1); if (distance == 0) JxlColorEncodingSetToSRGB(&ce, ch == 1); if (JxlEncoderSetColorEncoding(e, &ce)) return fail("color");
  JxlEncoderFrameSettings* fs = JxlEncoderFrameSettingsCreate(e, nullptr); JxlEncoderFrameSettingsSetOption(fs, JXL_ENC_FRAME_SETTING_EFFORT, effort); if (distance == 0) JxlEncoderSetFrameLossless(fs, JXL_TRUE); else JxlEncoderSetFrameDistance(fs, distance);
  for (int i = 0; i < nopt; i++) if (JxlEncoderFrameSettingsSetOption(fs, (JxlEncoderFrameSettingId)opts[2 * i], opts[2 * i + 1])) return fail("option");
  JxlPixelFormat pf = {(uint32_t)ch, bits > 8 ? JXL_TYPE_UINT16 : JXL_TYPE_UINT8, JXL_NATIVE_ENDIAN, 0}; JxlBitDepth bd = {JXL_BIT_DEPTH_FROM_CODESTREAM, 0, 0}; JxlEncoderSetFrameBitDepth(fs, &bd);
  if (JxlEncoderAddImageFrame(fs, &pf, px, (size_t)w * h * ch * (bits > 8 ? 2 : 1))) return fail("frame"); JxlEncoderCloseInput(e);
  uint8_t* p = out; size_t av = cap; JxlEncoderStatus s; if ((s = JxlEncoderProcessOutput(e, &p, &av))) return fail(s == JXL_ENC_NEED_MORE_OUTPUT ? "cap" : "process"); JxlEncoderDestroy(e); if (tp) JxlThreadParallelRunnerDestroy(tp); return p - out;
}
int jx_decode(const uint8_t* in, int64_t n, void* px, int64_t bytes, int ch, int bits, int threads) {
  JxlDecoder* d = JxlDecoderCreate(nullptr); void* tp = threads != 1 ? JxlThreadParallelRunnerCreate(nullptr, threads > 0 ? threads : JxlThreadParallelRunnerDefaultNumWorkerThreads()) : nullptr; if (tp) JxlDecoderSetParallelRunner(d, JxlThreadParallelRunner, tp);
  JxlDecoderSubscribeEvents(d, JXL_DEC_FULL_IMAGE); JxlDecoderSetInput(d, in, n); JxlDecoderCloseInput(d); JxlPixelFormat pf = {(uint32_t)ch, bits > 8 ? JXL_TYPE_UINT16 : JXL_TYPE_UINT8, JXL_NATIVE_ENDIAN, 0}; int r = -1;
  for (;;) { JxlDecoderStatus s = JxlDecoderProcessInput(d); if (s == JXL_DEC_NEED_IMAGE_OUT_BUFFER) { if (JxlDecoderSetImageOutBuffer(d, &pf, px, bytes)) break; JxlBitDepth bd = {JXL_BIT_DEPTH_FROM_CODESTREAM, 0, 0}; JxlDecoderSetImageOutBitDepth(d, &bd); } else if (s == JXL_DEC_FULL_IMAGE) { r = 0; } else if (s == JXL_DEC_SUCCESS) break; else { r = -(int)s - 10; break; } }
  JxlDecoderDestroy(d); if (tp) JxlThreadParallelRunnerDestroy(tp); return r;
}
}
