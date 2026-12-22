"""Feet (beta): put a scan in place, measure it, and bend a last or a whole shoe to it.

Place: mm; the heel touches x = 0, x points to the toes, the foot stands on z = 0, y points to the outside of the foot. A right foot is mirrored to be treated as a left one; mirror the finished shoe back.
Checked with made-up feet of known size only. Not a medical device: a person has to look at every result."""
import numpy as np
from .body import Body, body
from .cad import mesh
from .fit import Morph

AT = (.06, .18, .34, .5, .62, .74, .86, .95)   # where marks are taken, in lengths of the foot
SIZES = dict(length="heel to longest toe", ball_width="widest place of the front half, straight across", ball_at="its distance from the heel", heel_width="at 15 % of the length", ball_girth="tape around the ball", instep_height="top of the foot at half its length", instep_girth="tape around it there", arch_height="free height under the inner side, highest place")


def _tri(foot): m = foot if hasattr(foot, "tris") else body(foot).mesh(); return np.asarray(m.verts, float), np.asarray(m.tris)


def _cut(V, T, x):
    """Where a mesh crosses the plane at x: ends of short lines, (n, 2, 2) in y and z"""
    d = V[T][:, :, 0] - x; hit = (d.min(1) < 0) & (d.max(1) >= 0); t, d = T[hit], d[hit]
    if not len(t): raise ValueError(f"the foot has nothing at x = {x:.0f} mm")
    odd = np.where((d < 0).sum(1) == 1, np.argmin(d, 1), np.argmax(d, 1)); r = np.arange(len(t)); g = lambda k: V[t[r, odd]] + (V[t[r, k]] - V[t[r, odd]]) * (d[r, odd] / (d[r, odd] - d[r, k]))[:, None]; return np.stack([g((odd + 1) % 3), g((odd + 2) % 3)], 1)[:, :, 1:]


def _across(S, axis, at):
    """Lowest and highest crossing of an outline with a line: axis 0 a line of constant y, axis 1 of constant z"""
    a, b = S[:, 0], S[:, 1]; hit = (a[:, axis] < at) != (b[:, axis] < at); a, b = a[hit], b[hit]
    if not len(a): return None
    o = 1 - axis; v = a[:, o] + (b[:, o] - a[:, o]) * (at - a[:, axis]) / (b[:, axis] - a[:, axis]); return float(v.min()), float(v.max())


def _girth(S): from scipy.spatial import ConvexHull; return float(ConvexHull(S.reshape(-1, 2)).area)


def stand(scan, side="left", up="+z", toes=None):
    """A scan put in place, as a body. up: the direction that points up in the scan. toes: a direction towards the toes; without it the end under the ankle counts as the heel, so the scan has to reach at least a little above the instep."""
    if side not in ("left", "right"): raise ValueError("side is 'left' or 'right'")
    V, T = _tri(scan); D = {s + a: (1 if s == "+" else -1) * np.eye(3)[i] for i, a in enumerate("xyz") for s in "+-"}; u = np.asarray(D[up] if isinstance(up, str) else up, float); u = u / np.linalg.norm(u); a = np.linalg.svd(u[None])[2][1:]; R = np.array([a[0], np.cross(u, a[0]), u]); V = V @ R.T; V[:, 2] -= np.quantile(V[:, 2], .002)
    V, T, _ = _place(V, T, side, None if toes is None else R @ np.asarray(toes, float)); return mesh(V.astype("f4"), T.astype("u4"), name=f"{side} foot")


def _place(V, T, side="left", toes=None):
    """Turn about z and shift: (points, triangles, the way back as a function)"""
    from scipy.spatial import ConvexHull; h = V[:, 2].max(); low = V[V[:, 2] < min(.5 * h, 40)]; H = low[ConvexHull(low[:, :2]).vertices, :2]
    w = np.radians(np.arange(0, 180, .1)); s = np.ptp(H @ np.array([-np.sin(w), np.cos(w)]), axis=0); w = w - w[np.argmin(s)]; w0 = np.radians(np.arange(0, 180, .1))[np.argmin(s)]; w = (w + np.pi / 2) % np.pi - np.pi / 2; k = np.exp(-(s - s.min())) * (np.abs(w) < .35); w0 += (k * w).sum() / k.sum()   # the long side of the narrowest box around the footprint; the mean of nearly equal answers, which would jump otherwise
    d = np.array([np.cos(w0), np.sin(w0)]); x = V[:, :2] @ d; mid = (x.min() + x.max()) / 2; top = V[:, 2] > .8 * h
    if (toes is not None and np.asarray(toes, float)[:2] @ d < 0) or (toes is None and x[top].mean() > mid): d = -d
    W = np.c_[V[:, :2] @ d, V[:, :2] @ np.array([-d[1], d[0]]), V[:, 2]]; x0 = W[W[:, 2] < min(.5 * h, 40), 0].min(); W[:, 0] -= x0; m = -1 if side == "right" else 1; W[:, 1] *= m; T = T[:, ::-1] if m < 0 else T
    L = W[W[:, 2] < 40, 0].max(); q = W[(W[:, 0] < .25 * L) & (W[:, 2] < 40), 1]; y0 = (q.min() + q.max()) / 2; W[:, 1] -= y0
    return W, T, lambda p: np.c_[(p[:, :1] + x0) * d + (p[:, 1:2] + y0) * m * np.array([-d[1], d[0]]), p[:, 2]]


def measure(foot):
    """Sizes of a foot that stands in place, in mm (`foot.SIZES` says what each one is)"""
    V, T = _tri(foot); low = V[V[:, 2] < 40]; L = float(low[:, 0].max()); X = np.linspace(.55, .82, 28) * L; C = [_cut(V, T, x) for x in X]; W = np.array([np.ptp(c[..., 0][c[..., 1] < 45]) for c in C]); k = np.exp((W - W.max()) / .5); k /= k.sum(); heel = _cut(V, T, .15 * L); mid = _cut(V, T, .5 * L); arch = 0.
    for x in np.linspace(.32, .55, 12) * L:
        c = _cut(V, T, x); y0 = c[..., 0].min(); w = np.ptp(c[..., 0]); q = _across(c, 0, y0 + .22 * w); arch = max(arch, q[0] if q else 0.)
    return dict(length=L, ball_width=float(W.max()), ball_at=float(k @ X), heel_width=float(np.ptp(heel[..., 0][heel[..., 1] < 45])), ball_girth=float(k @ [_girth(c) for c in C]), instep_height=float(mid[..., 1].max()), instep_girth=_girth(mid), arch_height=arch)


def marks(foot):
    """Points on a foot that mean the same on every foot: rows of eight sections, each with both sides, under side and, in front of the ankle, the top; and the ends"""
    V, T = _tri(foot); L = float(V[V[:, 2] < 40, 0].max()); r = []
    for a in AT:
        c = _cut(V, T, a * L); near = c[c[..., 1].min(1) < .16 * L]; y0, y1 = float(near[..., 0].min()), float(near[..., 0].max()); m = (y0 + y1) / 2; q = _across(c, 0, m); tall = q[1] if a > .3 else .2 * L; z = q[0] + .36 * (tall - q[0]) if a > .3 else .07 * L; s = _across(c, 1, z); r += [(a * L, s[0], z), (a * L, s[1], z), (a * L, m, q[0])]
        if a > .3: r.append((a * L, m, q[1]))
        else: s = _across(c, 1, .2 * L); r += [(a * L, s[0], .2 * L), (a * L, s[1], .2 * L)] if s else [(a * L, y0, .2 * L), (a * L, y1, .2 * L)]
    e = V[V[:, 2] < .12 * L]; r += [tuple(e[np.argmin(e[:, 0])]), tuple(e[np.argmax(e[:, 0])])]; return np.array(r, float)


def fit(last, foot, width=0., toes=0., instep=0., count=260, rounds=4):
    """The change of shape that brings a last, and all that was built around it, to a foot: first by the marks, then by `count` points of its surface that are drawn onto that of the foot.
    width: more room at each side of the front half, toes: in front, instep: above; in mm. The two need not lie the same way; what was built around the last stays in the place of the last."""
    foot = body(foot); V, T = _tri(last); W, T2, back = _place(V, T); a, b = marks(mesh(W.astype("f4"), T2.astype("u4"))), marks(foot); m = Morph(a, b, .002); top = min(float(foot.hi[2]) - 15, .3 * W[:, 0].max()); r = np.random.default_rng(0)
    c = W[T2].mean(1); n = np.cross(W[T2[:, 1]] - W[T2[:, 0]], W[T2[:, 2]] - W[T2[:, 0]]); w = np.linalg.norm(n, axis=1); w[c[:, 2] > top] = 0; k = r.choice(len(c), 40 * count, p=w / w.sum()); c = np.unique(c[k], axis=0); pick = [int(np.argmin(c[:, 0]))]; far = np.full(len(c), np.inf)   # evenly spread points
    while len(pick) < min(count, len(c)): far = np.minimum(far, np.linalg.norm(c - c[pick[-1]], axis=1)); pick.append(int(np.argmax(far)))
    p = c[pick]
    for i in range(rounds): q = m.points(p); q = q - foot.normals(q) * np.asarray(foot(q), float)[:, None]; low = q[:, 2] < float(foot.hi[2]) - 10; m = Morph(p[low], q[low], .004 if i < rounds - 1 else .001)
    p, q = m.a, m.b.copy(); L = q[:, 0].max(); f = q[:, 0] / L; mid = np.interp(f, np.linspace(0, 1, 12), [np.ptp(q[np.abs(f - x) < .07, 1]) / 2 + q[np.abs(f - x) < .07, 1].min() for x in np.linspace(0, 1, 12)]); half = np.interp(f, np.linspace(0, 1, 12), [np.ptp(q[np.abs(f - x) < .07, 1]) / 2 for x in np.linspace(0, 1, 12)])
    q[:, 1] += width * np.clip((f - .3) / .3, 0, 1) * np.clip((q[:, 1] - mid) / np.maximum(half, 1), -1, 1); q[:, 0] += toes * np.clip((f - .5) / .5, 0, 1) ** 2; q[:, 2] += instep * np.clip((f - .3) / .15, 0, 1) * np.clip(q[:, 2] / 40, 0, 1)
    return Morph(back(p), q, .001)
