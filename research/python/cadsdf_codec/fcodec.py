"""Codec for FeatureMap. Integer payloads:
  R  (n1,8,8,8)  plain voxel bricks: residual against trilinear interpolation of the parent (root: value)
  Q  (n2,9,9,9)  feature channels: residual against a per-channel quantised plane
Step of brick b is q*2^exp[b]; exp relaxes the step where the brick is far from the surface."""
import ctypes as C
import numpy as np
from cadsdf.engine import L, ptr
from cadsdf.brickmap import NOREF
from .codec import upsample, neighbours, morton

X9 = np.arange(-4, 5, dtype="f4"); SL = {-1: slice(0, 1), 0: slice(None), 1: slice(8, 9)}
L.fb_combine.restype = None; L.fb_prim.restype = L.fb_eval.restype = None


def plane_values(p): return p[:, 0, None, None, None] * X9 + p[:, 1, None, None, None] * X9[:, None] + p[:, 2, None, None, None] * X9[:, None, None] + p[:, 3, None, None, None]


def fit_planes(v):
    s = 60 * 81; return np.stack([np.einsum("nzyx,x->n", v, X9) / s, np.einsum("nzyx,y->n", v, X9) / s, np.einsum("nzyx,z->n", v, X9) / s, v.mean((1, 2, 3))], 1).astype("f4")


def prim_values(m, pid, nodes):
    """Closed-form channels on the node lattice."""
    o = np.empty((len(pid), 9, 9, 9), "f4"); L.fb_prim(C.c_int64(len(pid)), ptr(np.ascontiguousarray(m.prims)), ptr(pid.astype("i4")), ptr(np.ascontiguousarray(nodes)), C.c_double(m.h0), ptr(o)); return o


def channel_values(m, ref, vox, nodes):
    """9^3 values for an array of refs (voxel or primitive)."""
    out = np.zeros((len(ref), 9, 9, 9), "f4"); a = ref >= 0; out[a] = vox[ref[a]]; b = (ref < 0) & (ref != NOREF); out[b] = prim_values(m, ~ref[b], nodes[b]); return out


def node_values(m, sel, vox):
    """Combined lattice values of nodes (what a neighbour sees on its shared face)."""
    n = m.nodes[sel]; v = [channel_values(m, n["ref"][:, a], vox, n) for a in range(3)]; u = n["ref"] == NOREF
    for a in (1, 2): v[a][u[:, a]] = v[0][u[:, a]]
    V = np.stack(v, -1).reshape(-1, 3).astype("f4"); out = np.empty(len(V), "f4"); op = np.repeat(n["op"].astype("i4"), 729); c = np.repeat(np.c_[n["c"], n["r"]], 729, 0).astype("f4"); L.fb_combine(C.c_int64(len(V)), ptr(op), ptr(np.ascontiguousarray(V)), ptr(np.ascontiguousarray(c)), ptr(out)); return out.reshape(-1, 9, 9, 9)


def nb_table(n, nb=None):
    """Same-level neighbour index, -1 if absent, -2 if outside the domain."""
    t = neighbours(np.c_[n["level"], n["ijk"]])
    if nb is not None:
        D = np.asarray(nb)[None] << n["level"][:, None]
        for (dz, dy, dx), j in t.items(): a = n["ijk"] + (dx, dy, dz); j[((a < 0) | (a >= D)).any(1)] = -2
    return t


def encode(m, q, dead=0.5, relax=0.5, alpha=0.02, qp_bits=None):
    """q in absolute units. Returns dict of integer payloads plus the decoded FeatureMap."""
    n = m.nodes; N = len(n); vox = np.zeros_like(m.vox); nb = nb_table(n, m.nb); ex = np.zeros(N, "u1"); mag = np.full(N, np.inf)
    psi = (n["op"] > 0)                                        # feature nodes: every voxel channel is coded against its plane
    psi |= whole(m)
    pr = n["ref"][psi]; fr = pr[pr >= 0]; pl = fit_planes(m.vox[fr]); qs = q / 4; pq = np.rint(pl / qs).astype("i4"); base = plane_values((pq * np.float32(qs)).astype("f4")); Q = np.rint((m.vox[fr] - base) / q); Q = Q.astype("i4"); vox[fr] = base + Q * np.float32(q)
    P = ~psi & (n["ref"][:, 0] >= 0); idx = np.flatnonzero(P); R = np.zeros((len(idx), 8, 8, 8), "i4"); pos = np.full(N, -1); pos[idx] = np.arange(len(idx)); V = np.zeros((N, 9, 9, 9), "f4")
    o = np.flatnonzero(~P); V[o] = node_values(m, o, vox); ff = feature_faces(m, nb)
    for l in range(n["level"].max() + 1):
        s = idx[n["level"][idx] == l]
        if not len(s): continue
        t = m.vox[n["ref"][s, 0]]; mn = np.abs(t).min((1, 2, 3)); e = np.clip(np.floor(np.log2(1 + relax * alpha * mn / q)), 0, 7).astype("u1"); ex[s] = e; st = (q * 2.0 ** e).astype("f4")[:, None, None, None]
        pred = upsample(V, n["parent"][s], n["oct"][s]) if l else np.zeros_like(t); d = (t - pred) / st; r = np.rint(d); r[np.abs(d) < dead] = 0
        if l: r[miss_mask(nb, s)] = 0
        r = r[:, :8, :8, :8]; R[pos[s]] = r; apply_plain(V, nb, s, pred, r * st, l, m, vox, ff); vox[n["ref"][s, 0]] = V[s]
    return dict(R=R, Q=Q, planes_q=pq, exp=ex[idx], level=n["level"][idx], plain=idx, psi_ref=fr), m.with_data(vox)


def whole(m):
    """Bricks stored as 9^3: root bricks and those touching the far side of the domain, whose far faces no neighbour supplies."""
    n = m.nodes; return (n["level"] == 0) | (n["ijk"] + 1 == (m.nb[None] << n["level"][:, None])).any(1)


def plain_mask(m): return (m.nodes["op"] == 0) & (m.nodes["ref"][:, 0] >= 0)


def miss_mask(nb, s):
    k = np.zeros((len(s), 9, 9, 9), bool)
    for (dz, dy, dx), j in nb.items(): k[(j[s] == -1,) + (SL[dz], SL[dy], SL[dx])] = True
    return k


def feature_faces(m, nb):
    """(direction, node, covering feature node) for every face/edge/corner that borders a coarser feature brick."""
    n = m.nodes; X = m.nb.astype(np.int64) << m.L; out = []
    for d, j in nb.items():
        a = np.flatnonzero(j == -1); g = (n["ijk"][a].astype(np.int64) + d[::-1]) << (m.L - n["level"][a])[:, None]; c = m.idx[(g[:, 2] * X[1] + g[:, 1]) * X[0] + g[:, 0]]; k = n["op"][c] > 0; out.append((d, a[k], c[k]))
    return out


def apply_plain(V, nb, s, pred, r8, l, m=None, vox=None, ff=()):
    """V[s] = pred + residual on the 8^3 core. Samples shared with a coarser feature brick take that brick's value; the far faces
    come from same-level neighbours when they exist. Everything else on a level boundary keeps the parent's interpolation."""
    v = pred.copy(); v[:, :8, :8, :8] += r8; V[s] = v
    for (d, a, c) in ff:
        k = m.nodes["level"][a] == l; k &= np.isin(a, s) if len(a) else k
        if not k.any(): continue
        a, c = a[k], c[k]; z, y, x = (np.arange(9)[SL[t]] for t in d); g = np.stack(np.meshgrid(z, y, x, indexing="ij"), -1).reshape(-1, 3)[:, ::-1]; P = ((m.nodes["ijk"][a][:, None] * 8 + g[None]) * (m.h0 / 2.0 ** l)).reshape(-1, 3).astype("f8"); o = np.empty(len(P), "f4"); ci = np.repeat(c, len(g)).astype("i4")
        L.fb_eval(C.c_int64(len(P)), ptr(np.ascontiguousarray(m.nodes)), ptr(np.ascontiguousarray(vox)), ptr(np.ascontiguousarray(m.prims)), C.c_double(m.h0), ptr(ci), ptr(P), ptr(o)); V[a[:, None], np.tile(g[:, 2], (len(a), 1)), np.tile(g[:, 1], (len(a), 1)), np.tile(g[:, 0], (len(a), 1))] = o.reshape(len(a), -1)
    for (dz, dy, dx) in ((0, 0, 1), (0, 1, 0), (1, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0), (1, 1, 1)):
        j = nb[dz, dy, dx][s]; a = np.flatnonzero(j >= 0)
        if not len(a): continue
        D = tuple(slice(8, 9) if d else slice(0, 8) for d in (dz, dy, dx)); S = tuple(slice(0, 1) if d else slice(0, 8) for d in (dz, dy, dx)); V[(s[a],) + D] = V[(j[a],) + S]


def tile9(Q, width=1026):
    """(n,9,9,9) -> 27x27 tiles of nine slices."""
    n = len(Q); t = Q.reshape(n, 3, 3, 9, 9).transpose(0, 1, 3, 2, 4).reshape(n, 27, 27); c = min(width // 27, max(n, 1)); r = -(-n // c); g = np.zeros((r * c, 27, 27), Q.dtype); g[:n] = t; return g.reshape(r, c, 27, 27).transpose(0, 2, 1, 3).reshape(r * 27, c * 27)


# ---- format v1: independent bricks ---------------------------------------------------------------------------------
def encode_v1(m, q, relax=0.5, alpha=0.02):
    """Every voxel channel = quantised plane + residual, step q*2^e. Returns residuals (n,9,9,9), planes, exponents and the decoded map."""
    v = m.vox; mn = np.abs(v).min((1, 2, 3)); e = np.clip(np.floor(np.log2(1 + relax * alpha * mn / q)), 0, 7).astype("i4"); st = (q * 2.0 ** e).astype("f4"); pl = fit_planes(v); S = st[:, None] * np.array([1 / 16, 1 / 16, 1 / 16, 1], "f4"); pq = np.rint(pl / S).astype("i4")
    base = plane_values((pq * S).astype("f4")); r = np.rint((v - base) / st[:, None, None, None]).astype("i4"); return r, pq, e, m.with_data(vox=base + r * st[:, None, None, None])
