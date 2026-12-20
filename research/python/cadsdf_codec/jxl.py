import ctypes as C, numpy as np
from cadsdf.engine import ptr; from . import ROOT
_J = C.CDLL(str(ROOT / "native/libjxlwrap.so")); _J.jx_encode.restype = C.c_int64
# JxlEncoderFrameSettingId values used in experiments
OPT = dict(decoding_speed=1, resampling=2, epf=9, gaborish=10, modular=11, group_order=13, responsive=16, color_transform=24, modular_color_space=25, group_size=26, predictor=27, ma_tree=28, prev_channels=29, no_perceptual=39)


def encode(a, distance=0.0, effort=7, bits=None, threads=1, **opts):
    a = np.ascontiguousarray(a); assert a.dtype in (np.uint8, np.uint16); h, w = a.shape[:2]; ch = 1 if a.ndim == 2 else a.shape[2]; bits = bits or a.dtype.itemsize * 8
    o = np.array([[OPT[k], v] for k, v in opts.items()], "i4").reshape(-1, 2); cap = a.nbytes * 2 + 65536; out = np.empty(cap, "u1")
    n = _J.jx_encode(ptr(a), w, h, ch, bits, C.c_float(distance), effort, ptr(o), len(o), threads, ptr(out), C.c_int64(cap)); assert n > 0, "jxl encode failed"; return out[:n].tobytes()


def decode(b, shape, dtype, bits=None, threads=1):
    a = np.empty(shape, dtype); s = np.frombuffer(b, "u1"); r = _J.jx_decode(ptr(s), C.c_int64(len(s)), ptr(a), C.c_int64(a.nbytes), 1 if a.ndim == 2 else a.shape[2], bits or a.dtype.itemsize * 8, threads); assert r == 0, r; return a
