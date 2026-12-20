"""`.bsdf` container: header JSON + deflated tables + plain 8-bit grayscale lossless JPEG XL images.

  'BSDF' u32 version, u32 header_len, header JSON (section name -> [offset, length]), sections
Nodes are stored in breadth-first order (children of a node in octant order), so the octree is one child-mask byte per node.
A node is: child mask, op, and per channel a kind: primitive id, or the next voxel brick (optionally a back-reference to an identical one).
Voxel bricks: R = 8^3 residual against the parent's trilinear interpolation, Q = 9^3 residual against a plane.
Residual v is stored as (v+128) & 255 in one image and (v+128) >> 8 (+128) in a second one that is almost constant."""
import json, struct, zlib
import numpy as np
from . import jxl, fcodec as fc
from cadsdf.brickmap import FeatureMap, ND, NOREF

RT, QT = (32, 16), (27, 27)


def _defl(a): c = zlib.compressobj(9, zlib.DEFLATED, -15); return c.compress(a) + c.flush()
def _shuf(a): a = np.ascontiguousarray(a); return a.view("u1").reshape(-1, a.itemsize).T.tobytes()
def _split(v): b = v + 128; return (b & 255).astype("u1"), np.clip((b >> 8) + 128, 0, 255).astype("u1")
def _tiles(v, kind, W=1024):
    n = len(v)
    if kind == "R": t = v.reshape(n, 2, 4, 8, 8).transpose(0, 1, 3, 2, 4).reshape(n, 16, 32); w, h = 32, 16
    else: t = v.reshape(n, 3, 3, 9, 9).transpose(0, 1, 3, 2, 4).reshape(n, 27, 27); w, h = 27, 27
    c = max(1, min(W // w, n)); r = max(1, -(-n // c)); g = np.zeros((r * c, h, w), v.dtype); g[:n] = t; return g.reshape(r, c, h, w).transpose(0, 2, 1, 3).reshape(r * h, c * w)
def _untile(im, n, kind):
    w, h = RT if kind == "R" else QT; r, c = im.shape[0] // h, im.shape[1] // w; g = im.reshape(r, h, c, w).transpose(0, 2, 1, 3).reshape(r * c, h, w)[:n]
    return g.reshape(n, 2, 8, 4, 8).transpose(0, 1, 3, 2, 4).reshape(n, 8, 8, 8) if kind == "R" else g.reshape(n, 3, 9, 3, 9).transpose(0, 1, 3, 2, 4).reshape(n, 9, 9, 9)
def _dedupe(a):
    """Returns unique bricks in first-seen order and the index of each brick."""
    if not len(a): return a, np.zeros(0, "u4")
    k = np.ascontiguousarray(a.reshape(len(a), -1)); _, first, inv = np.unique(k.view([("", k.dtype)] * k.shape[1]).ravel(), return_index=True, return_inverse=True); o = np.argsort(first); rank = np.empty_like(o); rank[o] = np.arange(len(o)); return a[np.sort(first)], rank[inv.ravel()].astype("u4")


def write(m, q, name="", effort=9, extra=None, dead=0.5):
    e, dec = fc.encode(m, q, dead=dead); n = m.nodes
    er = np.abs(dec.vox - m.vox) / (q + 0.02 * np.abs(m.vox) + 1e-30); w = er.max((1, 2, 3)) if len(er) else np.zeros(1)      # in units of the pointwise tolerance
    bounds = dict(codec_err_p999=float(np.quantile(er, .999)) if er.size else 0., codec_err_max=float(w.max())); assert bounds["codec_err_p999"] < 2.5, bounds
    N = len(n); mask = np.zeros(N, "u1"); k = n["parent"] >= 0; np.bitwise_or.at(mask, n["parent"][k], (1 << n["oct"][k]).astype("u1"))
    assert (np.diff(n["level"]) >= 0).all() and all((np.diff(n["parent"][n["level"] == l] * 8 + n["oct"][n["level"] == l]) > 0).all() for l in range(1, n["level"].max() + 1))
    ref = n["ref"]; pu = np.unique(~ref[(ref < 0) & (ref != NOREF)]); pid = np.full(len(m.prims) + 1, 0xFFFF, "i8"); pid[pu] = np.arange(len(pu)); assert len(pu) < 0xFFFE
    kind = np.full((N, 3), 0xFFFF, "u2"); a = (ref < 0) & (ref != NOREF); kind[a] = pid[~ref[a]]; kind[ref >= 0] = 0xFFFE       # voxel
    ps = np.zeros(len(m.vox), int); ps[e["psi_ref"]] = np.arange(len(e["psi_ref"])) ; isq = np.zeros(len(m.vox), bool); isq[e["psi_ref"]] = True
    order = ref[ref >= 0]; qo = ps[order[isq[order]]]                                                                           # Q bricks in node/channel order
    R, Ri = _dedupe(e["R"]); Q, Qi = _dedupe(e["Q"][qo]); cr = np.c_[n["c"], n["r"]].astype("<f4")[n["op"] > 0]; Qp = e["planes_q"][qo].astype("<i4"); S = {}
    S["mask"] = _defl(mask.tobytes()); S["op"] = _defl(n["op"].astype("u1").tobytes()); S["kind"] = _defl(_shuf(kind.T.astype("<u2"))); S["cr"] = _defl(_shuf(cr.T)); S["prims"] = _defl(_shuf(m.prims[pu].T.astype("<f4"))); S["exp"] = _defl(e["exp"].tobytes())
    S["qplane"] = _defl(_shuf(Qp.T)); d = lambda i: _defl(_shuf(np.diff(i.astype("i8"), prepend=-1).astype("<i4"))); S["ri"] = d(Ri); S["qi"] = d(Qi); J, C = {}, {}
    for nm, v in (("R", R), ("Q", Q)):
        if len(v):
            lo, hi = _split(v); J[nm] = _tiles(lo, nm).shape; C[nm + "lo"], C[nm + "hi"] = (zlib.crc32(np.ascontiguousarray(_tiles(x, nm))) for x in (lo, hi)); S[nm + "lo"] = jxl.encode(_tiles(lo, nm), effort=effort, group_size=3); S[nm + "hi"] = jxl.encode(_tiles(hi, nm), effort=effort, group_size=3)
    H = dict(name=name, org=list(map(float, m.org)), h0=m.h0, nb=m.nb.tolist(), levels=m.L, q=q, nodes=N, prims=len(pu), plain=len(e["R"]), psi=len(qo), R=len(R), Q=len(Q), img=J, crc=C, **(extra or {})); off = 0; T = {}
    for k2, v in S.items(): T[k2] = [off, len(v)]; off += len(v)
    H["sections"] = T; hj = json.dumps(H, separators=(",", ":")).encode(); return b"BSDF" + struct.pack("<II", 1, len(hj)) + hj + b"".join(S.values()), dec, {**{k2: len(v) for k2, v in S.items()}, **bounds}


def read(b):
    """Reference decoder (mirrors web/src/bsdf.js). Returns a FeatureMap."""
    assert b[:4] == b"BSDF"; hl = struct.unpack("<I", b[8:12])[0]; H = json.loads(b[12:12 + hl]); base = 12 + hl; sec = lambda k: b[base + H["sections"][k][0]: base + sum(H["sections"][k])]; inf = lambda k: zlib.decompress(sec(k), -15)
    un = lambda k, t: np.frombuffer(inf(k), "u1").reshape(np.dtype(t).itemsize, -1).T.copy().view(t).ravel(); N = H["nodes"]; n = np.zeros(N, ND); mask = np.frombuffer(inf("mask"), "u1"); nb = H["nb"]; n0 = int(np.prod(nb)); i = np.arange(n0)
    n["parent"][:n0] = -1; n["ijk"][:n0] = np.c_[i % nb[0], i // nb[0] % nb[1], i // nb[0] // nb[1]]; bits = (mask[:, None] >> np.arange(8)) & 1; par, oc = np.nonzero(bits); n["parent"][n0:] = par; n["oct"][n0:] = oc
    for c in range(n0, N): p = n["parent"][c]; n["level"][c] = n["level"][p] + 1; o = n["oct"][c]; n["ijk"][c] = n["ijk"][p] * 2 + (o & 1, o >> 1 & 1, o >> 2)
    n["op"] = np.frombuffer(inf("op"), "u1"); kind = un("kind", "<u2").reshape(3, N).T; f = n["op"] > 0; cr = un("cr", "<f4").reshape(4, -1).T; n["c"][f] = cr[:, :3]; n["r"][f] = cr[:, 3]; prims = un("prims", "<f4").reshape(12, -1).T.copy()
    ref = np.where(kind == 0xFFFF, NOREF, ~kind.astype("i4")); isv = kind == 0xFFFE; ref[isv] = np.arange(isv.sum()); n["ref"] = ref; q = np.float32(H["q"]); vox = np.zeros((isv.sum(), 9, 9, 9), "f4"); D = {}
    for nm in "RQ":
        if H[nm]: sh = H["img"][nm]; lo, hi = (jxl.decode(sec(nm + x), sh, "u1").astype("i4") for x in ("lo", "hi")); D[nm] = _untile(lo + (hi - 128) * 256 - 128, H[nm], nm)[np.cumsum(un(nm.lower() + "i", "<i4").astype("i8")) - 1]
    m = FeatureMap(H["org"], H["h0"], nb, H["levels"], n, vox, prims); psi = f | fc.whole(m); vr = ref[psi]; vr = vr[isv[psi]]; s = np.float32(q / 4)
    if len(vr): vox[vr] = fc.plane_values((un("qplane", "<i4").reshape(4, -1).T * s).astype("f4")) + D["Q"] * q
    nbt = fc.nb_table(n, nb); idx = np.flatnonzero(~psi & isv[:, 0]); ex = np.frombuffer(inf("exp"), "u1"); pos = np.full(N, -1); pos[idx] = np.arange(len(idx)); V = np.zeros((N, 9, 9, 9), "f4"); o = np.setdiff1d(np.arange(N), idx); V[o] = fc.node_values(m, o, vox); ff = fc.feature_faces(m, nbt)
    for l in range(n["level"].max() + 1):
        t = idx[n["level"][idx] == l]
        if len(t): pred = fc.upsample(V, n["parent"][t], n["oct"][t]) if l else np.zeros((len(t), 9, 9, 9), "f4"); fc.apply_plain(V, nbt, t, pred, D["R"][pos[t]] * (float(q) * 2.0 ** ex[pos[t]]).astype("f4")[:, None, None, None], l, m, vox, ff); vox[ref[t, 0]] = V[t]
    return m, H
