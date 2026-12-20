"""Does a body hang together? Which pieces are loose, and which would come off if thin material did not print or broke.

    c = part.connections(least=.8)      # least: the smallest width that the printer makes, or that you trust
    print(c)                            # in words
    c.whole, c.pieces, c.parts, c.necks, c.thin"""
import math
import numpy as np
from . import native as N

SLACK = .1    # material may be this much thinner than asked: walls that were made exactly as wide as the limit are fine
SCRAP = .01   # pieces below this share of the largest are called scraps


def _describe(r, unit=1.):
    big = r[0, 0] if len(r) else 1.; return [{"volume": float(q[0]), "centre": [round(float(v), 3) for v in q[1:4]], "size": [round(float(v), 3) for v in q[7:10] - q[4:7]], "share": float(q[0] / r[:, 0].sum()), "scrap": bool(q[0] < SCRAP * big)} for q in r]
def _n(v, d=3): return f"{v:,.0f}" if abs(v) >= 1000 else f"{v:.{d}g}"
def _at(p): return "(" + ", ".join(f"{round(v, 1) + 0.:.1f}" for v in p) + ")"
def _line(q): return f"{_n(q['volume'])} mm3 at {_at(q['centre'])}, {' x '.join(f'{v:.1f}' for v in q['size'])} mm"
def _count(n, one, many=None): return f"{n:,} {one if n == 1 else many or one + 's'}"


def notice(r, h, settled=True, meant=1, name=None, fixed=False, crumbs=0, most=4):
    """Text about pieces that nobody announced, or None. r: from native.shells, fixed: the cell size was given, so smaller cells were not tried, crumbs: number of specks that show torn walls"""
    n = len(r)
    if n == meant and settled and not crumbs: return None
    q = _describe(r); s = f"{name or 'the body'} "
    if n < meant: return s + f"is in {_count(n, 'piece')}, but {meant} were announced: parts that should be separate touch each other"
    if n == meant and crumbs: return s + f"has walls thinner than the cells of the mesh ({h:.2g} mm), which are torn: {_count(crumbs, 'crumb')} smaller than a cell {'is' if crumbs == 1 else 'are'} left of them. " + ("Use a smaller h, or none to let it be found" if fixed else "Thicken them, or use a smaller h")
    if n == meant: return s + f"is in {n} pieces as announced, but at cells of {h:.2g} mm their number was still falling; use a smaller h to be sure"
    large, scraps = [c for c in q if not c["scrap"]], [c for c in q if c["scrap"]]; rest = q[meant:]
    s += f"is not in one piece: {n:,} separate pieces" if meant == 1 else f"is in {n:,} separate pieces, {meant} were announced"
    if scraps: s += f", of which {_count(len(scraps), 'small scrap')}"
    s += f" (found with cells of {h:.2g} mm). Loose: " + "; ".join(_line(c) for c in rest[:most]) + (f"; and {len(rest) - most:,} more" if len(rest) > most else "") + ". "
    if not settled or fixed: s += "Walls thinner than the cells also look torn: " + ("a smaller h, or none, tells which it is. " if fixed else "their number was still falling with smaller cells, so try a smaller h. ")
    return s + (f"Thicken what should hold {'them' if len(rest) > 1 else 'it'}, drop {'them' if len(rest) > 1 else 'it'} with .connected(" + (f"keep={meant}" if meant > 1 else "") + ")" + (", or announce the pieces with pieces=" + str(len(large)) if len(large) > meant else "") + ".")


class Connections:
    """pieces   separate solids, largest first: volume (mm3), centre, size, share of the whole, and scrap (below 1 % of the largest)
    whole    True when there are no more pieces than announced, and thin material holds nothing on
    split    True when large pieces are apart, or would be without the thin material; small scraps and bits do not count
    settled  False when smaller cells still changed the number of pieces: some walls are thinner than cells of h
    With least=:
    parts    what remains connected by material of at least that width, largest first, in the same form
    necks    thinner places between two parts: at, width (mm), between (numbers in parts), narrowest first
    thin     share of the volume that is thinner"""
    def __init__(s, pieces, h, settled, meant, least=None, parts=None, necks=None, thin=None): s.pieces, s.h, s.settled, s.meant, s.least, s.parts, s.necks, s.thin = pieces, h, settled, meant, least, parts, necks, thin
    @property
    def scraps(s): return [p for p in s.pieces if p["scrap"]]
    @property
    def whole(s): return s.settled and len(s.pieces) <= s.meant and (s.parts is None or 0 < len(s.parts) <= s.meant and s.thin < .5)
    @property
    def split(s): return sum(not p["scrap"] for p in (s.pieces if s.parts is None else s.parts)) > s.meant
    def as_dict(s): return {"whole": s.whole, "split": s.split, "count": len(s.pieces), "announced": s.meant, "settled": s.settled, "h": s.h, "pieces": s.pieces} | ({} if s.least is None else {"least": s.least, "thin": s.thin, "parts": s.parts, "necks": s.necks})
    def __repr__(s):
        n, q = len(s.pieces), s.pieces; r = [("All connected: one piece" if n == 1 else f"{n:,} separate pieces" + (f", {s.meant} announced" if s.meant > 1 else "")) + (f", {_count(len(s.scraps), 'of them a small scrap', 'of them small scraps')}" if s.scraps else "") + f" (cells of {s.h:.2g} mm)"]
        if n > 1: r += [f"  {'scrap  ' if p['scrap'] else 'piece  '}{_line(p)}" for p in q[:8]] + ([f"  and {n - 8:,} more"] if n > 8 else [])
        if not s.settled: r.append("  Their number was still falling with smaller cells: some walls are thinner than the cells, choose a smaller h to be sure")
        if s.least is None: return "\n".join(r)
        w = f"{s.least:g} mm"; k = len(s.parts); big = sum(not p["scrap"] for p in s.parts)
        if not k: r.append(f"Everything is thinner than {w}"); return "\n".join(r)
        r.append(f"Material thinner than {w}: {'none' if s.thin < 5e-4 else f'{s.thin:.1%} of the volume'}. " + (("Without it the body still hangs together" if s.thin < .5 else "Without it most of the body is missing") if k <= max(1, min(n, s.meant)) else f"Without it {_count(k - big, 'small bit comes', 'small bits come')} off, the rest holds together" if big <= max(1, s.meant) else f"Without it the body falls into {big:,} parts" + (f" and {_count(k - big, 'small bit')}" if k > big else "")))
        if k > 1: r += [f"  part {i + 1}  {_line(p)}" for i, p in enumerate(s.parts[:6])] + ([f"  and {k - 6:,} more"] if k > 6 else [])
        if s.necks: r += [f"  neck    {c['width']:.2g} mm wide at {_at(c['at'])}, between part {c['between'][0] + 1} and part {c['between'][1] + 1}" for c in s.necks[:8]] + ([f"  and {len(s.necks) - 8:,} more necks"] if len(s.necks) > 8 else [])
        return "\n".join(r)


def connections(b, least=None, h=None, engine=None, most=4e6):
    """See Body.connections"""
    m, n, settled = b._settled(h, engine, most) if h or least or b._stored is None else (b._stored, b._stored.pieces(), b._stored.crumbs() <= 20); r, _ = m.shells(); c = Connections(_describe(r), m.h, settled, b._apart)
    if least is None: return c
    least = float(least)
    if least <= 0: raise ValueError("least has to be a width in mm")
    while m.h > .38 * least and 2 * len(m.tris) < most: m = b.mesh(max(.36 * least, .7 * m.h), engine=engine)   # sharp notches need several samples across them
    c.least = least; c.parts, c.necks, c.thin = _thin(b, m, (1 - SLACK) * least, engine); return c


def _width(at, way, least, h, depth, field):
    """Shortest way through the material at places `at`, across the directions `way`, in the narrowest cross-section within a cell or so; infinite where there is no material"""
    u = np.where(np.abs(way[:, :1]) < .7, np.array([1., 0, 0]), np.array([0, 1., 0])); u = u - way * (u * way).sum(1)[:, None]; u /= np.maximum(np.linalg.norm(u, axis=1, keepdims=True), 1e-30); w = np.cross(way, u); star = [u * math.cos(math.pi * i / 8) + w * math.sin(math.pi * i / 8) for i in range(16)]; best = np.full(len(at), np.inf); spot = at.copy()
    def middle(k, z):   # of the widest ball in a cross-section
        p0 = at[k] + way[k] * z[:, None]; e0 = depth(p0); p1 = p0.copy()
        for r in np.linspace(.15, 1.2, 8) * least:
            for v in star: p = p0 + v[k] * r; e = depth(p); g = e > e0; e0[g] = e[g]; p1[g] = p[g]
        return e0, p1
    def across(k, p):   # by the field, which is exact
        ray = np.linspace(0, 1.25, 26)[1:] * least; D = []; r = np.arange(len(k)); x0 = np.minimum(field(p), -1e-9)
        for v in star: x = np.concatenate([x0[:, None], field((p[:, None] + v[k][:, None] * ray[:, None]).reshape(-1, 3)).reshape(len(k), -1)], 1); out = (x > 0).any(1); i = np.maximum(np.argmax(x > 0, 1), 1); y0, y1 = x[r, i - 1], x[r, i]; D.append(np.where(out, (i - 1 + y0 / np.where(y0 == y1, 1, y0 - y1)) * ray[0], ray[-1]))
        return np.min([D[i] + D[i + 8] for i in range(8)], axis=0)
    k = np.arange(len(at)); step = h / 4
    for level in range(5):   # finer and finer around the narrowest: two balls that touch have a neck without length
        D = np.full((len(k), 9), np.inf); P = np.zeros((len(k), 9, 3))
        for i in range(9):
            z = np.full(len(k), (i - 4) * step); e, p = middle(k, z) if level == 0 else (depth(q := spot[k] + way[k] * z[:, None]), q); g = e > 0; P[:, i] = p
            if g.any(): D[g, i] = across(k[g], p[g])
        dip = np.full(D.shape, np.inf); a = D[:, 1:-1]; g = (a <= D[:, :-2]) & (a <= D[:, 2:]) & np.isfinite(D[:, :-2]) & np.isfinite(D[:, 2:]); dip[:, 1:-1][g] = a[g]   # wider on both sides, so not where the material just ends
        none = ~np.isfinite(dip).any(1); dip[none, 4] = D[none, 4]; r = np.arange(len(k)); i = np.argmin(dip + 1e-9 * np.abs(np.arange(9) - 4), 1); d = dip[r, i]; c = d < best[k] - 1e-6; best[k[c]] = d[c]; spot[k[c]] = P[r, i][c]
        k = np.where(np.isfinite(best) & (best > .6 * least))[0]; step /= 4
        if not len(k): break
    return best, spot


def _thin(b, m, least, engine):
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree
    V, T = m.verts.astype(float), m.tris.astype(np.int64); nv = len(V); leaf = N.Source.mesh(m.verts, m.tris); t = b.tape(engine); field = lambda p: t(np.ascontiguousarray(p, "f4"))[:, 0]; half = least / 2
    def depth(p): d = np.abs(leaf(p)).astype(float); return np.where(field(p) < 0, d, -d)   # how far by the mesh, on which side by the field: a mesh with folded slivers can be wrong about its sides
    f = V[T]; g = np.cross(f[:, 1] - f[:, 0], f[:, 2] - f[:, 0]); n = np.stack([np.bincount(T.ravel(), np.repeat(g[:, i], 3), nv) for i in range(3)], 1); n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-30)
    # A surface point is thick when a ball of the width `least` fits below it: tested by the sign of the field, which is exact, and for grooves too sharp for that by the distance to the mesh, which cuts curves short
    c = V - n * half; u = np.where(np.abs(n[:, :1]) < .7, np.array([1., 0, 0]), np.array([0, 1., 0])); u = u - n * (u * n).sum(1)[:, None]; u /= np.maximum(np.linalg.norm(u, axis=1, keepdims=True), 1e-30); w = np.cross(n, u); dc = depth(c); k = np.where(dc > half * max(.3, .96 - 1 + math.sqrt(max(1 - (m.h / least) ** 2, 0))))[0]
    for z in np.linspace(.2, .97, 7) * least: k = k[field(V[k] - n[k] * z) < 0]
    for i in range(12): o = math.pi * i / 6; k = k[field(c[k] + (u[k] * math.cos(o) + w[k] * math.sin(o)) * (.97 * half)) < 0]
    for i in range(8): o = math.pi * i / 4; k = k[field(c[k] + ((u[k] * math.cos(o) + w[k] * math.sin(o)) * .7 - n[k] * (.7 if i % 2 else -.7)) * (.95 * half)) < 0]
    thick = np.zeros(nv, bool); thick[k] = True
    if not len(k): return [], [], 1.
    # The centres of two such balls are connected when the material between them is as thick: along the surface, across it, around inside corners and through the bulk
    links = []; lim = lambda p, q: np.minimum(.95 * half, np.minimum(p, q) - .04 * least)
    def march(p, way, far, least_):   # how far the material stays that thick along a line, from a point inside; steps are shorter than the distance, so they do not leave it
        z = np.zeros(len(p)); last = z.copy(); live = np.arange(len(p)); low = np.broadcast_to(least_, len(p)); far = np.broadcast_to(far, len(p))
        for _ in range(3000):
            e = np.abs(leaf(p[live] + way[live] * z[live][:, None])).astype(float); g = e > low[live]; live, e = live[g], e[g]; last[live] = z[live]; g = z[live] < far[live]; live, e = live[g], e[g]
            if not len(live): break
            z[live] = np.minimum(z[live] + np.maximum(e - low[live], .05 * least), far[live])
        return last
    def clear(p, q): v = q - p; L = np.linalg.norm(v, axis=1); return march(p, v / np.maximum(L, 1e-30)[:, None], L, lim(depth(p), depth(q))) >= L if len(p) else np.zeros(0, bool)
    i = np.arange(12) + .5; y = 1 - i / 6; ball = np.stack([np.sqrt(1 - y * y) * np.cos(i * 2.39996323), np.sqrt(1 - y * y) * np.sin(i * 2.39996323), y], 1)
    def open_(p, q, low):   # the same along a line by the field: the mesh closes gaps narrower than its cells, such as those around the place where two balls touch
        v = q - p; L = np.linalg.norm(v, axis=1); m_ = np.ceil(L / (.1 * least)).astype(int) + 1; who = np.repeat(np.arange(len(p)), m_); z = (np.arange(len(who)) - np.repeat(np.cumsum(m_) - m_, m_)) / np.maximum(m_ - 1, 1)[who]; ok = np.ones(len(p), bool); i = np.argsort(z * L[who], kind="stable"); who, z = who[i], z[i]
        for a in range(0, len(who), 100000):
            w, y = who[a:a + 100000], z[a:a + 100000]; g = ok[w]; w, y = w[g], y[g]; o = p[w] + v[w] * y[:, None]; f = -field(o); ok[w[f <= 0]] = False; g = (f < .95 * low[w]) & ok[w]; w, o = np.repeat(w[g], 12), np.repeat(o[g], 12, 0)   # no field grows faster than the distance: where it is large enough there is room
            x = o + np.tile(ball, (int(g.sum()), 1)) * (.7 * low[w])[:, None]
            for step in range(4):   # from points around it to the nearest surface
                e = -field(x); hit = (e < .01 * least) & (np.linalg.norm(x - o, axis=1) < .97 * low[w]); ok[w[hit]] = False; g = ok[w] & (np.linalg.norm(x - o, axis=1) < 1.5 * low[w]); w, o, x, e = w[g], o[g], x[g], e[g]
                if step == 3 or not len(x): break
                d = np.stack([field(x + t_) + e for t_ in np.eye(3) * (.01 * least)], 1); x = x + d / np.maximum(np.linalg.norm(d, axis=1), 1e-12)[:, None] * np.clip(e, 0, .5 * low[w])[:, None]
        return ok
    def comp(): return connected_components(coo_matrix((np.ones(sum(map(len, links)), "i1"), np.concatenate(links).T), (nv, nv)), directed=False)[1]
    E = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]); E = E[(E[:, 0] < E[:, 1]) & thick[E].all(1)]; bend = np.linalg.norm(c[E[:, 0]] - c[E[:, 1]], axis=1) > np.linalg.norm(V[E[:, 0]] - V[E[:, 1]], axis=1) + .1 * least; ok = ~bend; ok[bend] = clear(c[E[bend, 0]], c[E[bend, 1]]); links.append(E[ok]); corner = E[~ok]
    tree = cKDTree(c[k]); K = comp(); doubt = []
    def join(o, q, far, sure=True):   # o: vertices, q: points that can be reached from their centres through thick material, sure: also by the field
        nonlocal K
        d, j = tree.query(q, 4, distance_upper_bound=far, workers=-1); g = j < len(k); o, q, j = np.repeat(o, 4)[g.ravel()], np.repeat(q, 4, 0)[g.ravel()], k[j[g]]; g = K[o] != K[j]; o, q, j = o[g], q[g], j[g]; g = clear(q, c[j]); o, q, j = o[g], q[g], j[g]
        if sure and len(o):   # a few of the shortest ways between each two parts are enough, more of them only where these fail
            size = np.bincount(K[k], minlength=nv); g = (size[K[o]] >= 3) & (size[K[j]] >= 3); o, q, j = o[g], q[g], j[g]; a, z = np.minimum(K[o], K[j]).astype(np.int64), np.maximum(K[o], K[j]); a, L = a * nv + z, np.linalg.norm(q - c[o], axis=1) + np.linalg.norm(c[j] - q, axis=1); good = np.zeros(len(o), bool); left = np.arange(len(o))
            for many in (2, 16, 96):
                i = left[np.lexsort((L[left], a[left]))]; _, first, which = np.unique(a[i], return_index=True, return_inverse=True); i = i[np.arange(len(i)) - first[which] < many]; e = depth(q[i]); y = open_(c[o[i]], q[i], np.minimum(np.minimum(dc[o[i]], e), .95 * half)); y[y] = open_(q[i[y]], c[j[i[y]]], np.minimum(np.minimum(e[y], dc[j[i[y]]]), .95 * half)); good[i[y]] = True
                left = np.setdiff1d(left, i); left = left[~np.isin(a[left], a[good])]
                if not len(left): break
            fail = ~np.isin(a, a[good]); doubt.append(np.concatenate([o[fail], j[fail]])); o, j = o[good], j[good]
        links.append(np.c_[o, j]); K = comp()
    single = lambda: (np.bincount(K[k]) >= 3).sum() < 2   # fewer are too few to count
    join(k, c[k], .35 * least, False)
    size = np.bincount(K[k], minlength=nv); i = k[size[K[k]] < min(2000, size.max())]; i = i[~open_(c[i], c[i], lim(dc[i], dc[i]))]   # small groups may lie at such a gap, where only the mesh is thick
    if len(i): thick[i] = False; k = np.where(thick)[0]; tree = cKDTree(c[k]); corner = corner[thick[corner].all(1)]
    corner = corner[K[corner[:, 0]] != K[corner[:, 1]]]
    if len(corner):   # around inside corners, where the straight line would pass too close to the edge: a star of short walks from each end
        o = np.unique(corner); o = o if len(o) < 20000 else np.random.default_rng(0).choice(o, 20000, replace=False); i = np.arange(96) + .5; y = 1 - i / 48; e = np.sqrt(1 - y * y); D = np.stack([e * np.cos(i * 2.39996323), e * np.sin(i * 2.39996323), y], 1)
        q, w = np.repeat(c[o], len(D), 0), np.tile(D, (len(o), 1)); z = march(q, w, 1.5 * least, np.repeat(lim(dc[o], dc[o]), len(D))); g = z > .1 * least; join(np.repeat(o, len(D))[g], (q + w * z[:, None])[g], 1.5 * least)
    if not single():   # rays straight through, some from each part so far
        size = np.bincount(K[k], minlength=nv); o = np.random.default_rng(0).permutation(k); o = o[np.argsort(K[o], kind="stable")]; first = np.r_[0, np.cumsum(size)][K[o]]; o = o[np.arange(len(o)) - first < np.maximum(48, 20000 * size[K[o]] / len(k))]; z = march(c[o], -n[o], 2 * float(np.ptp(V, axis=0).max()), .88 * half); join(o, c[o] - n[o] * z[:, None], .5 * least + m.h)
    # Small groups where the mesh found a way and the field did not: decided on a fine grid of the field around them, whose half cell below the surface counts as outside, so that no gap is missed
    size = np.bincount(K[k], minlength=nv); u = np.unique(K[np.concatenate(doubt)]) if doubt else []; u = [a for a in u if 3 <= size[a] < min(2000, size.max())][:100]
    for a in u:
        from scipy.ndimage import distance_transform_edt, label
        i = k[K[k] == a]; lo, hi = c[i].min(0) - 1.7 * least, c[i].max(0) + 1.7 * least; s = max(.055 * least, float((hi - lo).max()) / 120)
        if s > .12 * least: continue
        g = [np.arange(lo[e], hi[e] + s, s) for e in range(3)]; f = field(np.stack(np.meshgrid(*g, indexing="ij"), -1).reshape(-1, 3)).reshape([len(e) for e in g]); L = label(distance_transform_edt(f < -.5 * s) * s > .93 * half)[0]; at = np.stack(np.nonzero(L), 1)
        if not len(at): continue
        near = cKDTree(at * s + lo); of = lambda v: (lambda d, y: np.where(d < .3 * least, L[tuple(at[np.minimum(y, len(at) - 1)].T)], 0))(*near.query(c[v])); y = k[((c[k] > lo) & (c[k] < hi)).all(1) & (K[k] != a)]; mine, others = of(i), of(y); g = np.isin(others, mine[mine > 0])
        if g.any(): links.append(np.c_[np.full(int(g.sum()), i[0]), y[g]])
    if len(u): K = comp()
    lab = np.full(nv, -1, "i4"); u, inv, cnt = np.unique(K[k], return_inverse=True, return_counts=True); good = cnt >= 3; new = np.where(good, np.cumsum(good) - 1, -1); lab[k] = new[inv]; parts = int(good.sum())
    if not parts: return [], [], 1.
    # Necks: thin surface goes to the nearest part along the surface; where two parts meet, there is the neck between them
    src = N.spread(m.tris, np.where(lab >= 0, np.arange(nv), -1)); S = np.where(src >= 0, lab[src], -1); q = S[T]; g = (q.min(1) >= 0) & (q.min(1) != q.max(1)); q, tt = np.sort(q[g], axis=1), T[g]; at = np.zeros((0, 3)); width = np.zeros(0); ends = np.zeros((0, 2), int)
    if len(q):
        pair = q[:, 0].astype(np.int64) * parts + q[:, 2]; key = pair[:, None] * nv + tt; j, i = np.unique(key, return_inverse=True); i = i.reshape(-1, 3); of = connected_components(coo_matrix((np.ones(2 * len(i), "i1"), (i[:, :2].T.ravel(), i[:, 1:].T.ravel())), (len(j), len(j))), directed=False)[1][i[:, 0]]; nn = int(of.max()) + 1; mean = lambda y: np.stack([np.bincount(of, y[:, a], nn) for a in range(3)], 1) / np.bincount(of, minlength=nn)[:, None]
        pr = np.zeros(nn, np.int64); pr[of] = pair; ends = np.stack([pr // parts, pr % parts], 1); at = mean(V[tt].mean(1)); y = V[tt]; right = (S[tt] != pair[:, None] // parts).astype(float)[..., None]; from_ = c[src[tt]]; w1 = (from_ * right).sum(1) / np.maximum(right.sum(1), 1) - (from_ * (1 - right)).sum(1) / np.maximum((1 - right).sum(1), 1); way = mean(w1); way /= np.maximum(np.linalg.norm(way, axis=1, keepdims=True), 1e-30)
        # measured in the middle and at a few places of the line, since a wide web has its narrowest place anywhere
        o = np.random.default_rng(0).permutation(len(tt)); o = o[np.argsort(of[o], kind="stable")]; first = np.r_[0, np.cumsum(np.bincount(of, minlength=nn))][of[o]]; o = o[np.arange(len(o)) - first < (6 if nn < 2000 else 2)]; n1 = n[tt[o]].mean(1); w1 = w1[o]; w1 /= np.maximum(np.linalg.norm(w1, axis=1, keepdims=True), 1e-30)
        who = np.r_[np.arange(nn), of[o]]; wd, sp = _width(np.concatenate([at, y[o].mean(1) - n1 * .25 * least]), np.concatenate([way, w1]), least, m.h, depth, field); i = np.lexsort((wd, who)); i = i[np.r_[True, np.diff(who[i]) > 0]]; width, spot = wd[i], sp[i]; low = np.where(np.isfinite(width), 0., np.inf)
        g = width >= .97 * least; lab_ = connected_components(coo_matrix((np.ones(int(g.sum()), "i1"), ends[g].T), (parts, parts)), directed=False)[1]; lab = np.where(lab >= 0, lab_[lab], -1); ends = np.sort(lab_[ends], axis=1); parts = int(lab_.max()) + 1; g = (ends[:, 0] != ends[:, 1]) & np.isfinite(low); at, width, ends = spot[g], width[g], ends[g]
    # Volumes: of random points in the body, those near such a centre, or deep inside, belong to its part
    k = k[lab[k] >= 0]; r = np.random.default_rng(0); tree = cKDTree(c[k]); lo, hi = V.min(0), V.max(0); x = []; tried = 0
    while sum(map(len, x)) < 60000 and tried < 2.4e7: p = r.uniform(lo, hi, (500000, 3)); tried += len(p); x.append(p[field(p) < 0])
    x = np.concatenate(x)[:400000]; d, j = tree.query(x, workers=-1); mine = (d < .87 * least + .25 * m.h) | (np.abs(leaf(x)) > .95 * half); total = float(m.shells()[0][:, 0].sum()); vol = np.bincount(lab[k[j[mine]]], minlength=parts) * total / max(len(x), 1); thin = float(1 - mine.mean()) if len(x) else 0.
    P = V[k]; l = lab[k]; low, high, mid = np.full((parts, 3), np.inf), np.full((parts, 3), -np.inf), np.stack([np.bincount(l, c[k][:, i], parts) for i in range(3)], 1) / np.bincount(l, minlength=parts)[:, None]; np.minimum.at(low, l, P); np.maximum.at(high, l, P)
    order = np.argsort(-vol, kind="stable"); rank = np.empty(parts, int); rank[order] = np.arange(parts); out = _describe(np.c_[vol, mid, low, high][order]) if vol.sum() > 0 else []
    necks, done = [], {}
    for i in np.argsort(width):   # a neck around a hollow has an inner and an outer edge
        z = done.setdefault(tuple(ends[i]), [])
        if any(np.linalg.norm(at[i] - y) < 2 * least for y in z): continue
        z.append(at[i]); necks.append({"at": [round(float(y), 3) for y in at[i]], "width": round(float(width[i]), 3), "between": sorted(int(rank[e]) for e in ends[i])})
    return out, necks, thin
