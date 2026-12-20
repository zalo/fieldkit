"""Lattices whose cells follow a field of directions, after "Freely orientable microstructures for designing deformable 3D prints" (Tricard et al., ACM Trans. Graph. 39(6), 2020).

    part = fk.box(60, 60, 60)
    way  = fk.vector(-fk.y, fk.x, 0)                                  # round the z axis
    b = fk.fibres(part, along=way, cell=6, wall=.8)                   # thin walls along that way: stiff along it, soft across
    c = fk.oriented_cells(part, along=way, cell=8, waves=3)           # the same for any lattice: fk.gyroid(c, 1)

No grid can follow free directions, so the cells come from waves: two (or three) phases that advance by one from cell to cell. Each is a sum of small oscillating kernels whose
phases are first brought into line. Where directions turn or cells grow, a wave has to split now and then. Such forks are lines in space, and the lattice stays closed around them."""
import math
import numpy as np
from . import graph as G, native as N
from .graph import Value, lift, vector, atan2, maximum, minimum, sqrt, pos, floor
from .body import Body, num
from .conform import CellMap
from .source import volume

PI2 = 2 * math.pi
N.L.fk_phasor.restype = None


def _values(f, p, what):
    """A number, field or function of points, at points p"""
    if num(f): return np.full(len(p), float(f))
    v = np.asarray(Body(lift(f))(p) if isinstance(f, Value) else f(p), float).reshape(len(p)); 
    if not np.isfinite(v).all(): raise ValueError(f"{what} is not a finite number everywhere")
    return v


def _ways(f, p):
    """Directions at points: three numbers, a vector field, or a function points -> (n, 3)"""
    if isinstance(f, Value): d = np.stack([Body(f[i])(p) for i in range(3)], -1)
    elif callable(f): d = np.asarray(f(p), float).reshape(len(p), 3)
    else: d = np.broadcast_to(np.asarray([float(c) for c in f], float), (len(p), 3)).copy()
    d = d.astype(float); l = np.linalg.norm(d, axis=1, keepdims=True); bad = ~((l[:, 0] > 1e-9) & (l[:, 0] < np.inf)); d[bad] = 0; l[bad] = 1
    if bad.all(): raise ValueError("along has no direction anywhere; it has to be a vector other than zero")
    d = d / np.maximum(l, 1e-300)
    if bad.any(): from scipy.spatial import cKDTree; d[bad] = d[~bad][cKDTree(p[~bad]).query(p[bad])[1]]
    return d


def _frame(u, up):
    """The two directions across u, the first one level, so that walls between them rise at 45 degrees or steeper."""
    v = np.cross(u, up); l = np.linalg.norm(v, axis=1, keepdims=True); other = np.eye(3)[np.argmin(np.abs(up))]; e = np.cross(u, other); v = np.where(l > 1e-3, v / np.maximum(l, 1e-300), e / np.maximum(np.linalg.norm(e, axis=1, keepdims=True), 1e-300)); return v, np.cross(v, u)


class _Links:
    """Neighbouring kernels: pairs (a, b) and how close they are"""
    def __init__(s, p, lam):
        from scipy.spatial import cKDTree
        s.p, s.lam, s.n = p, lam, len(p); m = min(25, s.n); s.near = cKDTree(p); r, j = s.near.query(p, m, workers=-1); i = np.repeat(np.arange(s.n), m); j, r = j.ravel(), r.ravel(); q = i != j; a, b = np.minimum(i, j)[q], np.maximum(i, j)[q]; r = r[q]; _, q = np.unique(a.astype(np.int64) * s.n + b, return_index=True); s.a, s.b = a[q], b[q]; s.r = r[q] / np.maximum(lam[s.a], lam[s.b]); s.w = np.exp(-.5 * s.r ** 2)
    def spread(s, start, w, step, join):
        """Values handed on along a tree through the best links: join(value, step or its inverse)"""
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import breadth_first_order, connected_components, minimum_spanning_tree
        T = minimum_spanning_tree(coo_matrix((1.001 - w, (s.a, s.b)), (s.n, s.n)).tocsr()); _, lab = connected_components(T, directed=False); link = dict(zip(zip(s.a.tolist(), s.b.tolist()), step.tolist())); z = start.copy()
        for root in np.unique(lab, return_index=True)[1].tolist():
            order, before = breadth_first_order(T, root, directed=False); got = {root: z[root].item()}
            for v, u in zip(order[1:].tolist(), before[order[1:]].tolist()): got[v] = join(got[u], link[u, v] if u < v else link[v, u].conjugate())
            z[order] = [got[v] for v in order.tolist()]
        return z
    def orient(s, d, at, e):
        """Directions without a sense (d at the kernels, e at other points) turned so that neighbours point the same way as far as possible"""
        c = (d[s.a] * d[s.b]).sum(1)
        if not (c < -.2).any(): return d, e
        sign = s.spread(np.ones(s.n), np.abs(c) * s.w, np.where(c < 0, -1., 1.), lambda x, y: x * y)[:, None]; d = d * sign; return d, np.where((d[s.near.query(at, workers=-1)[1]] * e).sum(1)[:, None] < 0, -e, e)
    def agree(s, k, rounds, seed, tree=True):
        """Complex values of the kernels, such that neighbours continue each other's waves. Starts from a tree through the neighbours that agree best, then every kernel takes the mean of what its neighbours suggest."""
        from scipy.sparse import coo_matrix
        a, b, n = s.a, s.b, s.n; z = np.exp(1j * np.random.default_rng(seed).uniform(0, PI2, n)); c = (k[a] * k[b]).sum(1) * np.minimum(s.lam[a], s.lam[b]) ** 2; w = np.clip(c, 0, 1) ** 2 * s.w; step = np.exp(1j * PI2 * ((k[a] + k[b]) / 2 * (s.p[b] - s.p[a])).sum(1)); A = coo_matrix((np.concatenate([w * step, w * step.conj()]), (np.concatenate([b, a]), np.concatenate([a, b]))), (n, n)).tocsr()
        if tree and n > 1: z = s.spread(z, w, step, lambda x, y: x * y)
        for _ in range(rounds):
            y = A @ z + .3 * z; y /= np.maximum(np.abs(y), 1e-12); go = float(np.abs(y - z).mean()); z = y
            if go < 1e-3: break
        return z


def _waves(p, k, lam, z, box, dims, want, soft, blur): o = np.empty((*dims[::-1], 2), "f4"); N.L.fk_phasor(N.U64(len(p)), *[N.ptr(np.ascontiguousarray(q, "f4")) for q in (p, k, np.stack([z.real, z.imag], 1), .9 / lam ** 2)], N.ptr(box), N.ptr(dims.astype("i4")), N.ptr(np.ascontiguousarray(want, "f4")), N.ptr(np.ascontiguousarray(soft, "f4")), N.D(blur), N.ptr(o)); return o[..., 0] + 1j * o[..., 1]


def _forks(g, h, inside):
    """Length of the lines around which a wave gains or loses a turn, in mm"""
    t = 0.; s = lambda i, d: np.angle(np.roll(g, -1, d) * g.conj())
    for a, b in ((0, 1), (1, 2), (0, 2)): q = s(g, a) + np.roll(s(g, b), -1, a) - np.roll(s(g, a), -1, b) - s(g, b); m = np.abs(np.round(q / PI2)) * inside; cut = tuple(slice(0, -1) if d in (a, b) else slice(None) for d in range(3)); t += float(m[cut].sum())
    return t * h / 1.5   # a slanted line crosses more faces than its length


def oriented_cells(within, along, cell=6., spread=0., waves=2, up=(0, 0, 1), seed=0, tol=None):
    """Cells that follow a field of directions, for any repeating lattice: pass the result where a cell size is asked for.

    within   body that has to be filled
    along    direction of the cells: (x, y, z), a vector field, or a function points -> directions, such as `result.principal` of a study. Its sense does not matter. It becomes the third direction of the cells (z of a honeycomb)
    cell     size: number, field, or (across, across, along)
    spread   0 to 1.57: by how much, in radians, the direction may wander at random. It evens out stiffness: at 1.57 no direction is left. A number or a field
    waves    2: tubes without an end along the way, for honeycomb and fibres. 3: full cells, for fk.gyroid and the like
    up       build direction. The first direction across is level, which keeps diamond tubes free of overhangs
    tol      spacing of the samples, default 1/6 of a cell"""
    b = within; lo, hi = b.extent(); 
    if waves not in (2, 3): raise ValueError("waves has to be 2 or 3")
    sizes = tuple(cell) if isinstance(cell, (tuple, list, np.ndarray)) else (cell,) * 3
    if len(sizes) != 3: raise ValueError("cell is a number, a field, or three of them")
    up = np.asarray(up, float); up = up / np.linalg.norm(up); probe = np.random.default_rng(1).uniform(lo, hi, (4000, 3)); S = np.stack([_values(c, probe, "cell") for c in sizes], 1)[:, :waves]; small, large = float(S.min()), float(S.max())
    if small <= 0: raise ValueError("cell has to be positive everywhere")
    # kernels: one per cell or so, at random places, denser where cells are small
    rng = np.random.default_rng(seed); P = []; pad = 1.2 * large
    for level in range(int(math.log2(large / small) + 1e-9) + 1):
        g = .85 * small * 2 ** level; n = np.ceil((hi - lo + 2 * pad) / g).astype(int)
        if np.prod(n.astype(float)) > 3e7: raise ValueError(f"cells of {small:.3g} mm are too small for a body of this size")
        q = lo - pad + (np.stack(np.meshgrid(*[np.arange(k) for k in n], indexing="ij"), -1).reshape(-1, 3) + rng.uniform(0, 1, (int(np.prod(n)), 3))) * g; q = q[b(q) < pad]; s = np.min([_values(c, q, "cell") for c in sizes[:waves]], axis=0) / small; P.append(q[np.clip(np.floor(np.log2(np.maximum(s, 1)) + 1e-9), 0, 60).astype(int) == level])
    P = np.concatenate(P); U = _ways(along, P); links = _Links(P, np.min([_values(c, P, "cell") for c in sizes[:waves]], axis=0)); turn = _values(spread, P, "spread") * rng.uniform(-1, 1, len(P));
    # samples
    h = float(tol or small / 6); dims = np.ceil((hi - lo) / h).astype(int) + 4
    if np.prod(dims.astype(float)) > 2e7: raise ValueError(f"{np.prod(dims.astype(float)):.3g} samples are needed for cells of {small:.3g} mm in this body; use larger cells or split the body")
    mid = (lo + hi) / 2; box = np.array([mid - dims * h / 2, mid + dims * h / 2]); X = np.stack(np.meshgrid(*[box[0][i] + (np.arange(dims[i]) + .5) * h for i in range(3)], indexing="ij"), -1).transpose(2, 1, 0, 3).reshape(-1, 3); near = b(X) < 2.5 * h; Q = X[near]; D = _ways(along, Q)
    if waves == 3: U, D = links.orient(U, Q, D)
    (v, w), (a, c) = _frame(U, up), _frame(D, up)
    if waves == 2: v, a = links.orient(v, Q, a); w, c = links.orient(w, Q, c)
    dirs, axes = [v * np.cos(turn)[:, None] + U * np.sin(turn)[:, None], w, U][:waves], [a, c, D][:waves]; soft = np.zeros(len(X)); soft[near] = np.clip(1 - np.sin(np.clip(np.abs(_values(spread, Q, "spread")), 0, PI2 / 4)), 0, 1)
    ch, G3, L3, size, forks = [], [], [], [], 0.; shape = tuple(dims[::-1]); known = near.reshape(shape)
    for i in range(waves):
        lam = _values(sizes[i], P, "cell"); k = dirs[i] / lam[:, None]; z = links.agree(k, 60, seed + i); want = np.zeros((len(X), 3)); want[near] = axes[i] / _values(sizes[i], Q, "cell")[:, None]; g = _waves(P, k, lam, z, box, dims, want, soft, .5); mag = np.abs(g); core = .4 * float(np.median(mag[known])); calm = np.clip(mag / core - 1, 0, 1); g = g / np.maximum(mag, max(core, 1e-12)); forks += _forks(g, h, known[...] & (b(X) < 0).reshape(shape))
        d = [np.angle(g[tuple(slice(1, None) if e == 2 - x else slice(None) for e in range(3))] * g[tuple(slice(0, -1) if e == 2 - x else slice(None) for e in range(3))].conj()) / (PI2 * h) for x in range(3)]; grad = np.stack([(np.pad(q, [(1, 0) if e == 2 - x else (0, 0) for e in range(3)], mode="edge") + np.pad(q, [(0, 1) if e == 2 - x else (0, 0) for e in range(3)], mode="edge")) / 2 for x, q in enumerate(d)], -1)
        l = np.linalg.norm(grad, axis=-1); wish = np.linalg.norm(want, axis=1).reshape(shape); wish[~known] = 1 / large; L3.append(wish + calm * (np.clip(l, .6 * wish, 1.7 * wish) - wish)); G3.append(grad / np.maximum(l, 1e-12)[..., None]); ch += [g.real, g.imag]
    pairs = [(0, 1), (0, 2), (1, 2)][:1 if waves == 2 else 3]; ch += [1 / q for q in L3] + [(G3[i] * G3[j]).sum(-1) for i, j in pairs]; V = np.ascontiguousarray(np.stack(ch, -1), "f4"); mark = np.ascontiguousarray(known, "u1"); V[~known] = 0; N.L.fk_fill(N.ptr(dims.astype("i4")), V.shape[3], N.ptr(V), N.ptr(mark)); c = volume(V, box[0], box[1], "waves", bits=[12] * (2 * waves) + [9] * (V.shape[3] - 2 * waves), sure=known)
    uvw = [atan2(c[2 * i + 1], c[2 * i]) * (1 / PI2) for i in range(waves)]; size = [c[2 * waves + i] for i in range(waves)]; cos = [c[3 * waves + i] for i in range(len(pairs))]
    m = CellMap(vector(*uvw, *([0.] if waves == 2 else [])), vector(*size, *([lift(sizes[2])] if waves == 2 else [])), (cos[0], 0, 0) if waves == 2 else tuple(cos), b); m.cut = False; m.forks = forks; m.kernels = len(P); m.waves = waves; return m


def fibres(within, along, cell=6., wall=.8, profile="diamond", spread=0., up=(0, 0, 1), seed=0, tol=None):
    """Thin walls that run along a field of directions: stiff along it like embedded fibres, soft across it. The tubes between the walls have no ends inside.

    along, cell, spread, up, seed: see oriented_cells. The share of solid material is about 2.8 wall / cell for diamonds, 2 wall / cell for the other profiles
    wall      thickness (number, field or parameter)
    profile   "diamond": prints without supports in any direction. "hexagon": equally soft in all directions across, but with level walls. "square": stiffest across"""
    if profile not in ("diamond", "hexagon", "square"): raise ValueError('profile is "diamond", "hexagon" or "square"')
    R = 3 ** .5
    if profile == "hexagon": cell = tuple(cell) if isinstance(cell, (tuple, list)) else (cell, lift(cell) * R if not num(cell) else cell * R, cell)
    m = oriented_cells(within, along, cell, spread, 2, up, seed, tol)
    if profile == "hexagon": from .lattice import honeycomb; b = honeycomb(m, wall)
    else:
        a, c = m.uvw.x, m.uvw.y; off = lambda q: abs(q - floor(q)- .5)   # distance to the wall between two cells, in cells
        d = minimum(off(a + c) / m.slope(vector(1., 1., 0.)), off(a - c) / m.slope(vector(1., -1., 0.))) if profile == "diamond" else minimum(off(a) * m.size.x, off(c) * m.size.y); b = Body(d - lift(wall) * .5)
    b = (Body(b.field, *within.extent()) & within).named("fibres"); b.cells = m; return b
