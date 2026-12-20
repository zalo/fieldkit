"""Octree residual codec: brick = trilinear prediction from the decoded parent + quantised residual, 8^3 unique samples per brick."""
import ctypes as C
import numpy as np
from cadsdf.engine import L, ptr


def upsample(parents, pidx, octs):
    out = np.empty((len(pidx), 9, 9, 9), "f4"); L.bm_upsample(len(pidx), ptr(np.ascontiguousarray(parents, "f4")), ptr(np.ascontiguousarray(pidx, "i4")), ptr(np.ascontiguousarray(octs, "i4")), ptr(out)); return out


def morton(ijk):
    def sp(x):
        x = x.astype(np.uint64); r = np.zeros_like(x)
        for b in range(16): r |= ((x >> np.uint64(b)) & np.uint64(1)) << np.uint64(3 * b)
        return r
    return sp(ijk[:, 0]) | sp(ijk[:, 1]) << np.uint64(1) | sp(ijk[:, 2]) << np.uint64(2)


def neighbours(nodes):
    """For each node, index of the same-level brick at each of 26 offsets, or -1. Order: itertools over dz,dy,dx in -1..1."""
    n = nodes[:, 1:4].astype(np.int64); key = lambda a, l: (((l * 4096 + a[:, 2]) * 4096 + a[:, 1]) * 4096 + a[:, 0]); k = key(n, nodes[:, 0].astype(np.int64)); o = np.argsort(k); ks = k[o]; res = {}
    for dz in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dx in (-1, 0, 1):
                if dx == dy == dz == 0: continue
                a = n + (dx, dy, dz); q = key(a, nodes[:, 0].astype(np.int64)); q[(a < 0).any(1)] = -1; p = np.minimum(np.searchsorted(ks, q), len(ks) - 1); res[dz, dy, dx] = np.where(ks[p] == q, o[p], -1)
    return res


def conform_mask(nodes, nb=None):
    """True where a 9^3 sample touches a missing same-level brick: its residual is forced to zero (within tol by construction),
    which makes the field continuous across level changes. Root level is exempt."""
    nb = nb or neighbours(nodes); m = np.zeros((len(nodes), 9, 9, 9), bool); sl = {-1: slice(0, 1), 0: slice(None), 1: slice(8, 9)}
    for (dz, dy, dx), j in nb.items(): m[(j < 0,) + (sl[dz], sl[dy], sl[dx])] = True
    m[nodes[:, 0] == 0] = False; return m


def encode_residuals(bm, q, dead=0.5, conform=True):
    """Closed loop. q: step (absolute units). dead: |r|/q below which the residual is dropped (0.5 = plain rounding).
    Returns int32 residuals (n,9,9,9) and decoded values. Root bricks are coded as values/q."""
    nodes = bm.nodes; dec = np.empty_like(bm.val); res = np.zeros(bm.val.shape, "i4"); mask = conform_mask(nodes) if conform else None
    for l in range(nodes[:, 0].max() + 1):
        s = np.flatnonzero(nodes[:, 0] == l)
        if l == 0: r = np.rint(bm.val[s] / q); pred = 0
        else:
            pred = upsample(dec, nodes[s, 4], nodes[s, 5]); e = (bm.val[s] - pred) / q; r = np.rint(e); r[np.abs(e) < dead] = 0
            if conform: r[mask[s]] = 0
        res[s] = r; dec[s] = (pred + r * np.float32(q)).astype("f4")
    return res, dec


# ---- packing 8^3 bricks into an image -------------------------------------------------------------------------------
def order(nodes, how="morton"):
    if how == "build": return np.arange(len(nodes))
    if how == "raster": return np.lexsort((nodes[:, 1], nodes[:, 2], nodes[:, 3], nodes[:, 0]))
    return np.lexsort((morton(nodes[:, 1:4]), nodes[:, 0]))


def zcurve2d(n):
    x = np.zeros(n, int); y = np.zeros(n, int); a = np.arange(n)
    for b in range(12): x |= ((a >> (2 * b)) & 1) << b; y |= ((a >> (2 * b + 1)) & 1) << b
    return x, y


def pack(v, layout="strip", width=1024):
    """v: (n,8,8,8) [z,y,x] in storage order -> 2D image."""
    n = len(v)
    if layout == "strip": t = v.reshape(n, 64, 8); tw, th = 8, 64            # slices stacked vertically
    elif layout == "row": t = v.transpose(0, 2, 1, 3).reshape(n, 8, 64); tw, th = 64, 8
    elif layout == "tile": t = v.reshape(n, 2, 4, 8, 8).transpose(0, 1, 3, 2, 4).reshape(n, 16, 32); tw, th = 32, 16
    elif layout == "tilefold":                                               # odd slices mirrored so tile seams stay continuous
        w = v.copy(); w[:, 1::2] = w[:, 1::2, :, ::-1]; t = w.reshape(n, 2, 4, 8, 8).transpose(0, 1, 3, 2, 4).reshape(n, 16, 32); tw, th = 32, 16
    elif layout == "planes":                                                 # one sub-image per z slice, bricks on a 2D Z-curve
        x, y = zcurve2d(n); W, H = (x.max() + 1) * 8, (y.max() + 1) * 8; im = np.zeros((8 * H, W), v.dtype)
        for z in range(8):
            for j in range(8):
                for i in range(8): im[z * H + y * 8 + j, x * 8 + i] = v[:, z, j, i]
        return im
    c = min(width // tw, n); r = -(-n // c); g = np.zeros((r * c, th, tw), v.dtype); g[:n] = t; return g.reshape(r, c, th, tw).transpose(0, 2, 1, 3).reshape(r * th, c * tw)


def zigzag(r): return np.where(r >= 0, 2 * r, -2 * r - 1).astype(np.uint32)
