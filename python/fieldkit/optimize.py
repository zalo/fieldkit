"""Where should the material go? Topology optimisation and lattices graded by load, on the grid solver of study.py.

    t = fk.topology(space, "AlSi10Mg")                 # space: all the room the part may use, for example a CAD body
    t.fix((space, 4)).load("+z", force=(0, 0, -500))   # the same words as fk.study
    r = t.solve(volume=.3)                             # the stiffest part that fills 30 % of the space
    r.preview("part.png"); r.body.save("part.3mf"); print(r.check())

    g = fk.grade(space, lambda wall: fk.gyroid(8, wall), cell=8, sizes=(.5, 2.5), skin=1.5).fix(...).load(...)
    r = g.solve(volume=.35); r.body                    # the lattice, thick where the load flows

Both search for the stiffest part (least work of the loads) with a given amount of material. Units as in study.py."""
import math
from copy import copy
import numpy as np
from . import gpu
from . import graph as G
from . import native as N
from .body import Body, body
from .graph import vector
from .samples import distances, fill
from .source import volume as _volume
from .study import Effective, Study, _auto, effective, material as _material, study

L = N.L; AXIS = {"x": 0, "y": 1, "z": 2}


TOL = 1e-3   # of the solutions in a search, in energy. Ten times as much saves half of the time, but bars that carry little then come off by chance


class _Cells:
    """The cells of a grid as dense arrays [x, y, z], and the filters that work on them"""
    def __init__(s, skin, grid, radius, symmetry="", extrude=None):
        from scipy.ndimage import correlate1d
        s.c, s.fill = grid.cells(); s.lo, s.h = skin.lo, grid.h; s.n = np.maximum(np.round((skin.hi - skin.lo) / grid.h).astype(int), 1); i = np.clip(np.floor((s.c - s.lo) / s.h).astype(int), 0, s.n - 1); s.i = tuple(i.T); s.flat = np.ravel_multi_index(s.i, s.n); s.inside = np.zeros(s.n, bool); s.inside[s.i] = True
        s.tents = [np.maximum(1 - np.abs(np.arange(-int(r), int(r) + 1)) / r, 0).astype("f4") for r in np.maximum(radius / s.h, 1.001)]; s._conv = correlate1d; s.weight = np.maximum(s.blur(s.dense(s.fill)), 1e-9)
        s.mirror, s.along = [AXIS[a] for a in symmetry or ""], None if extrude is None else AXIS[extrude]
        if s.mirror or s.along is not None: s.count = np.maximum(s._spread(s.dense(np.ones(len(s.c), "f4"))), 1e-9)
    def dense(s, v): a = np.zeros(s.n, "f4"); a[s.i] = v; return a
    def blur(s, a):
        for k in range(3): a = s._conv(a, s.tents[k], k, mode="constant")
        return a
    def smooth(s, v): return (s.blur(s.dense(v * s.fill)) / s.weight)[s.i]
    def back(s, d): """Derivatives by the smoothed values -> derivatives by the values before"""; return s.fill * s.blur(s.dense(d) / s.weight)[s.i]
    def _spread(s, a):
        for k in s.mirror: a = a + np.flip(a, k)
        return a if s.along is None else np.broadcast_to(a.mean(s.along, keepdims=True), a.shape)
    def even(s, v): """Mean over mirrored cells, and along the direction of extrusion"""; return v if not s.mirror and s.along is None else (s._spread(s.dense(v)) / s.count)[s.i]


def _way(direction):
    """'+z' -> axis, whether the layers grow downwards"""
    q = direction.strip().lower(); q = q if len(q) == 2 else "+" + q
    if q[0] not in "+-" or q[1:] not in AXIS: raise ValueError(f"printed names the direction the layers grow in, such as '+z', not {direction!r}")
    return AXIS[q[1]], q[0] == "-"


class _Printable:
    """Every cell needs one below it, or below one of its four sides: nothing hangs over by more than about 45 degrees where cells are as high as wide (Langelaar 2017)."""
    P = 40.; Q = 40. + math.log(5) / math.log(.5); E = 1e-4
    def __init__(s, cells, direction, keep):
        s.c = cells; s.axis, s.down = _way(direction); s.keep = s._turn(cells.dense(keep.astype("f4")) > 0); room = s._turn(cells.inside)
        k = s.keep.astype(float); s.bare = s.keep.copy(); s.bare[0] = False; s.bare[1:] &= np.array([s._near(a) == 0 for a in k[:-1]]); s.bare[1:] &= np.array([s._near(a) > 0 for a in room[:-1].astype(float)])   # kept cells that need something below them, and have room for it
    def _turn(s, a): a = np.moveaxis(a, s.axis, 0); return a[::-1] if s.down else a
    @staticmethod
    def _p40(a): b = a * a; b *= b; b *= b; c = b * b; return c * c * b
    @staticmethod
    def _near(a): r = a.copy(); r[1:] += a[:-1]; r[:-1] += a[1:]; r[:, 1:] += a[:, :-1]; r[:, :-1] += a[:, 1:]; return r
    def forward(s, v):
        x = s._turn(s.c.dense(v)).astype(float); y = np.empty_like(x); y[0] = x[0]; s.x, s.y, s.t = x, y, np.ones_like(x)
        for i in range(1, len(x)):
            t = np.maximum(s._near(s._p40(y[i - 1])), 1e-200); s.t[i] = t; m = t ** (1 / s.Q); y[i] = np.where(s.keep[i], x[i], .5 * (x[i] + m - np.sqrt((x[i] - m) ** 2 + s.E) + s.E ** .5))
        r = np.empty_like(x); r[:] = y; s.y = y; return s._turn_back(r)[s.c.i]
    def _turn_back(s, a): a = a[::-1] if s.down else a; return np.moveaxis(a, 0, s.axis)
    def hanging(s):
        """Share of the kept cells that nothing supports yet"""
        return float(np.maximum(1 - s.t[s.bare] ** (1 / s.Q), 0).mean()) if s.bare.any() else 0.
    def back(s, d, pull=0.):
        """pull: derivative by the share of kept cells that hang in the air. Kept cells stay whatever is below them, so without it nothing would grow to support them"""
        each = -pull / max(int(s.bare.sum()), 1); l = s._turn(s.c.dense(d)).astype(float).copy(); r = np.empty_like(l)
        for i in range(len(l) - 1, 0, -1):
            m = s.t[i] ** (1 / s.Q); q = (s.x[i] - m) / np.sqrt((s.x[i] - m) ** 2 + s.E); a = np.where(s.keep[i], 1., .5 * (1 - q)); b = np.where(s.keep[i], 0., .5 * (1 + q)); r[i] = l[i] * a; l[i - 1] += s._near((l[i] * b + each * (s.bare[i] & (m < 1))) * s.t[i] ** (1 / s.Q - 1)) * s.P / s.Q * s._p40(s.y[i - 1]) / np.maximum(s.y[i - 1], 1e-9)
        r[0] = l[0]; return s._turn_back(r)[s.c.i]


class _Design(Study):
    """Loads and supports of an optimisation; several load cases are held up at the same time."""
    def __init__(s, *a): super().__init__(*a); s._cases = [(1., s.loads)]
    def case(s, weight=1.):
        """Start another load case: the loads that follow act on their own, not together with those before. weight: its share in the goal."""
        if not s.loads: s._cases.pop()
        s.loads = []; s._cases.append((float(weight), s.loads)); return s
    def _kinds(s, bad, why):
        for _, c in s._cases:
            for l in c:
                if l[0] in bad: raise ValueError(f"{why}; put it into the check afterwards")
        s._cases = [q for q in s._cases if q[1]] or s._cases[:1]
    def _shape(s, printed, angle):
        """Support reaches one cell sideways per layer of cells, so the height of the cells sets the angle; their volume stays the same"""
        c = np.ones(3)
        if printed:
            if not 25 <= angle <= 65: raise ValueError(f"angle is how far a surface may lean out from upright, between 25 and 65 degrees, not {angle}")
            t = math.tan(math.radians(angle)); c[:] = t ** (1 / 3); c[_way(printed)[0]] /= t
        if tuple(c) != tuple(s._cell): s._cell = tuple(c); s._grid.clear()
    def _begin(s, h):
        k, g, near = s._prepare(h); keep, touched = s.loads, []
        for _, c in s._cases: s.loads = c; touched += s._rhs(k, g)[1]
        s.loads = keep; return k, g, near, touched
    def _run(s, k, g, tol):
        """Solves all cases on the present stiffness -> work of the loads, and twice the energy of every cell"""
        g.build(); J, e, keep, done = 0., 0., s.loads, False
        if gpu.wanted(g.info["cells"], True):
            b = []
            for _, c in s._cases: s.loads = c; s._rhs(k, g); b.append(g.rhs())
            done = gpu.solve(g, b, 0, tol, many=True)
        for i, (w, c) in enumerate(s._cases):
            q = g.energy(i, None, i, None) if done else None
            if not done or abs(q.sum() - done[i]) > .01 * done[i]: s.loads = c; s._rhs(k, g); g.solve(i, tol); q = g.energy(i, None, i, None)   # energy and work are the same at the solution
            J += w * float(q.sum()); e = e + w * q
        s.loads = keep; return J, e
    def _studies(s, b, parts, h, scale=None):
        r = []
        for i, (_, c) in enumerate(s._cases):
            q = Study(b, parts, h, scale, s.engine); q.supports, q.loads, q._slot = list(s.supports), list(c), i; r.append(q)
            if i: q._skin, q._grid = r[0]._skin, r[0]._grid   # the same part on the same grid; only the loads differ
        return r
    def _solved(s, b, h=None, tol=1e-4, **k):
        """Result of every load case for a finished part"""
        r = s._studies(b, s.parts if len(s.parts) > 1 else s.material, None); h = float(h or _auto(b, s.engine))
        if len(r) > 1 and gpu._state["on"] is not False:   # all at once where a card does it
            t, g, _ = r[0]._prepare(h)
            if gpu.wanted(g.info["cells"], True):
                f = []
                for q in r: q._rhs(t, g); f.append(g.rhs())
                if gpu.solve(g, f, 0, tol) is not None: g.ready = range(len(r))
        return [q.solve(h, tol=tol, **k) for q in r]


def _update(x, dJ, dV, share, target, fixed, move, guess):
    """Optimality criteria: more material where it saves the most work, until the amount fits. share(x) -> amount"""
    dV = np.asarray(dV, float); B = np.sqrt(np.maximum(-np.asarray(dJ, float), 0) / np.maximum(dV, max(1e-6 * dV.max(), 1e-12))); a, b = np.maximum(x - move, 0), np.minimum(x + move, 1); at = lambda t: np.where(fixed, x, np.clip(x * B * math.exp(-t), a, b)); t = guess if guess is not None else math.log(float((x * B).sum() / max(x.sum(), 1e-9)) or 1.); ends = {}
    for k in range(60):   # the amount falls with t: bracket, then regula falsi (Illinois)
        z = at(t); f = share(z) - target
        if abs(f) < 3e-4 * max(target, 1e-3) or abs(t) > 200: break   # so far out, every cell has moved as much as it may in one step; the next step goes on from there
        side = f > 0; ends[side] = [t, f]
        if len(ends) < 2: t += (.3 if side else -.3) * 1.5 ** k
        else:
            (u, p), (v, q) = ends[True], ends[False]
            if abs(u - v) < 1e-7: break
            if k and side == last: ends[not side][1] *= .5; (u, p), (v, q) = ends[True], ends[False]
            t = (u * q - v * p) / (q - p)
        last = side
    return z, t if abs(t) <= 200 else None   # a value from so far out must not be the next guess, or the amount runs away


def _dilate(c, points, depth):
    """Cells within `depth` mm of points"""
    from scipy.spatial import cKDTree
    return cKDTree(np.concatenate(points)).query(c, distance_upper_bound=depth)[0] <= depth if len(points) else np.zeros(len(c), bool)


class Topology(_Design):
    """See fk.topology"""
    def __init__(s, space, mat, h, keep, avoid, engine):
        b = body(space); s.space = b; s.keeps = [body(v) for v in keep]
        for v in avoid: b = b - body(v)
        super().__init__(b, mat, h, None, engine)
    def solve(s, volume=None, h=None, member=None, symmetry=None, extrude=None, printed=None, angle=45., steps=None, detail=1., progress=None, mass=None, gradual=None, start=None, grow=None):
        """The stiffest shape with a given amount of material.

        volume    share of the space that is filled, between 0 and 1; default .3
        mass      the amount in grams instead
        h         cell size in mm; default: about 200 thousand cells. Several sizes, such as (6, 4, 3), from coarse to fine: every search looks only around the shape before it, so thin
                  struts in a large space stay affordable
        member    thickness in mm that bars should have at least, roughly; default and least: 2.5 cells
        symmetry  "x", "xy" ...: mirrored about the middle of the space
        extrude   "z": the same cross-section all along that direction
        printed   "+z": layers grow in this direction and nothing hangs over by more than `angle`, so it prints without supports. Regions under load and those to keep
                  stay as they are; if they hang in the air, material grows below them
        angle     how far a surface may lean out from upright, in degrees, about; between 25 and 65
        gradual   begin with far more material and take it away step by step. Slower, but long struts survive; default: below 8 % of the space
        start     go on from this result or body, for example from a file; the search stays within `grow` mm of it (default: five cells, and room for a new bar)
        steps     how many steps at most; default 80, 180 when gradual, 90 from a start
        progress  function that is called with (step, work of the loads, share of undecided cells)"""
        if isinstance(h, (tuple, list)):
            if not len(h): raise ValueError("h is one cell size or several")
            for q in h: start = s.solve(volume, q, member, symmetry, extrude, printed, angle, steps, detail, progress, mass, gradual, start, grow)
            return start
        s._kinds(("gravity", "spin", "heat"), "own weight, rotation and heat change with the shape and are not part of this optimisation")
        if mass is not None:
            if volume is not None or len(s.parts) > 1: raise ValueError("give either volume or mass" if volume is not None else "with several materials, give the amount as volume, not as mass")
            volume = mass / (s.material.density * 1e-3) / s._room()
        volume = .3 if volume is None else volume
        if not 0 < volume < 1: raise ValueError("volume is a share of the space, between 0 and 1" if mass is None else f"{mass:g} g would be {volume:.0%} of the space")
        s._shape(printed, angle); part = s if start is None else s._around(start, float(h or s.h or 0), member, grow, symmetry); V0 = part._room(); volume *= s._room() / V0; h = float(h or s.h or (V0 / 2e5) ** (1 / 3))
        if volume >= 1: raise ValueError("the room around the shape to start from is smaller than the amount of material; use a larger grow")
        try: return part._search(s, h, volume, member, symmetry, extrude, printed, start, steps, detail, progress, gradual)
        finally: gpu.rest()
    def _room(s):
        if s._volume is None: s._volume = s.body.mesh(engine=s.engine).measure()["volume"]
        return s._volume
    _volume = None
    def _around(s, start, h, member, grow, symmetry):
        """The same task in the room near a shape"""
        b = start.body if isinstance(start, TopologyResult) else body(start); reach = 5 * float(np.mean(start.cell)) if isinstance(start, TopologyResult) else math.inf   # its distances end there
        h = h or (b.mesh(engine=s.engine).measure()["volume"] / 1e5) ** (1 / 3); near = b.offset(min(float(grow or max(5 * h, 1.25 * float(member or 0))), reach))
        for k in s.keeps: near = near | k.offset(2 * h)
        r = copy(s); r._skin, r._grid, r._volume = {}, {}, None; r.near = near; r.body = s.body & near; k, q = r._surface(h), s._surface(h)
        for a in symmetry or "":
            i = AXIS[a]
            if abs(k.lo[i] + k.hi[i] - q.lo[i] - q.hi[i]) > .5 * h: raise ValueError(f"the shape to start from is not symmetric about the middle of the space along {a}")
        return r
    def _search(s, whole, h, volume, member, symmetry, extrude, printed, start, steps, detail, progress, gradual):
        k, g, near, touched = s._begin(h); H = float(np.mean(g.h)); r = max(1.25 * float(member or 0), 2.8 * H); c = _Cells(k, g, r, symmetry, extrude); must = _dilate(c.c, touched, (1.6 if start is None else 1.2) * H)
        for b in s.keeps: must |= b(c.c) < 0
        must = c.even(must.astype("f4")) > 1e-6; total = float(c.fill.sum()); share = float(c.fill[must].sum()) / total
        if share >= volume: raise ValueError(f"the regions to keep and those under load already fill {share:.0%} of the space; use a larger volume")
        # most steps, share of the space at the end, sharpness, fewest steps, change of the work that ends the phase. At a few percent of the space, bars are lost that the search has not found worth it yet:
        # so it begins with more, at the full penalty for grey, takes that away while shapes are still soft, and sharpens last
        first = max(.16, 1.5 * volume); gradual = (volume < .08 and start is None) if gradual is None else gradual and start is None
        plan = [(18, volume, 2. ** i, 12 if i == 0 else 6, 2e-3) for i in range(5)] if not gradual and start is None else [(n, v, b, int(.7 * n) + 6, 5e-4) for n, v, b in ([(30, first, 1.), (20, first, 3.), (90, volume, 5.), (20, volume, 10.), (20, volume, 16.)] if gradual else [(30, volume, 6.), (25, volume, 8.), (35, volume, 16.)])]
        if steps and (gradual or start is not None): z = steps / sum(q[0] for q in plan); plan = [(max(2, round(n * z)), v, b, max(2, round(l * z)), e) for n, v, b, l, e in plan]
        steps = steps or (80 if not gradual and start is None else 10 ** 6); layers = _Printable(c, printed, must) if printed else None; soft, p, beta = 1e-4, 3., 1.; v = plan[0][1]; J, history, it = None, [], 0
        x = np.where(must, 1., (v - share) / (1 - share)) if start is None else np.where(must, 1., np.clip(.5 - (start.shape if isinstance(start, TopologyResult) else body(start))(c.c) / (2 * H), .002, 1))
        def dens(x, cut=.5):   # sharpened at a level: .5 gives the shape itself, more a thinner copy
            y = c.smooth(x); a, t, b = math.tanh(beta * cut), np.tanh(beta * (y - cut)), math.tanh(beta * (1 - cut)); q = np.where(must, 1., (a + t) / (a + b)); return np.clip(layers.forward(q) if layers else q, 0, 1), np.where(must, 0., beta * (1 - t * t) / (a + b))
        PROP = 1.   # kept regions that hang in the air cost as much as this multiple of the work of the loads
        THIN = .62   # stiffness is that of a slightly thinner copy, so that parts too thin to survive that do not pay (Wang, Lazarov, Sigmund 2011)
        for n, end, beta, least, calm in plan:
            was, guess = v, None
            for i in range(n):
                if it >= steps: break
                v = was * (end / was) ** min(1, (i + 1) / (.7 * n)); rho, d = dens(x, THIN); S = soft + (1 - soft) * rho ** p; g.assign(S)
                try: J0, (J, e) = J, s._run(k, g, TOL)
                except N.FieldkitError as q: raise N.FieldkitError(f"the solver failed in step {it + 1} of the search ({q}). Mostly the shape has come apart by then, because the volume is too small to link all loads and supports: try a larger one than {volume:.3g}, or gradual=True") from q
                grey = float(4 * (rho * (1 - rho) * c.fill).sum() / total); history.append(J); it += 1
                if progress: progress(it - 1, J, grey)
                chain = lambda v, d, pull=0.: c.even(c.back((layers.back(v, pull) if layers else v) * d)); dJ = chain(-p * (1 - soft) * rho ** (p - 1) * e / S, d, PROP * J); _, d = dens(x); dV = chain(c.fill.astype(float), d); x, guess = _update(x, dJ, dV, lambda z: float((dens(z)[0] * c.fill).sum()) / total, v, must, .2 / beta ** .5, guess); x = np.where(must, 1., c.even(x))
                if i + 1 >= least and J0 and abs(J - J0) < calm * J: break
        rho = dens(x)[0] if layers else np.where(must, 1., c.smooth(x))
        if not (rho[~must] > .5).any(): raise ValueError(f"nothing solid was left: this is too little material for bars of {float(member or 2.5 * H):.3g} mm between all loads and supports. Give more volume or mass, or allow thinner bars with a smaller member and smaller cells")
        return TopologyResult(whole, h, c, rho, history, v, detail, .9 if layers else .5 if start is None else .8, s.near, symmetry)   # the smoothed values have the same boundary as the sharp ones, without steps
    near = None


class _Outcome:
    def check(s, h=None, **k):
        """Studies of the finished part, with everything it was designed for: a Result, or one for each load case."""
        r = s.design._solved(s.body, h, **k); return r[0] if len(r) == 1 else r
    def preview(s, path=None, **k): return s.body.preview(path, **k)


class TopologyResult(_Outcome):
    """body: the finished shape. shape: the same before it is cut to its space, for round edges there: r.shape.intersect(space, round=2). density: field from 0 (empty) to 1 (full). history: work of the loads after every step (N mm). volume: share of the space."""
    def __init__(s, design, h, cells, rho, history, target, detail, blur, near=None, symmetry=None):
        from scipy.ndimage import gaussian_filter, zoom
        s.design, s.h, s.history, s.cell, s.symmetry, c = design, h, history, cells.h, symmetry, cells; W = gaussian_filter(c.dense(c.fill), blur, mode="constant"); a = gaussian_filter(c.dense(rho * c.fill), blur, mode="constant") / np.maximum(W, 1e-3); pad = 2; n = c.n + 2 * pad; v = np.zeros((*n[::-1], 1), "f4"); known = np.zeros(n[::-1], "u1"); core = (slice(pad, -pad),) * 3
        v[core][..., 0] = a.transpose(2, 1, 0); known[core] = c.inside.transpose(2, 1, 0); lo, hi = c.lo - pad * c.h, c.lo + (c.n + pad) * c.h
        if near is not None:   # empty where the search did not look
            o = np.argwhere(~known.astype(bool)); q = lo + (o[:, ::-1] + .5) * c.h; o = o[(near(q) > 0) & (design.body(q) < 0)]; known[tuple(o.T)] = 1
        v = fill(v[..., 0], known)
        # the level at which the finished shape has the wanted volume, on samples twice as fine
        f = 2; fine = zoom(v, f, order=3, mode="nearest", grid_mode=True).astype("f4"); inner = zoom(np.pad(c.dense(c.fill), pad).transpose(2, 1, 0), f, order=0, grid_mode=True, mode="nearest"); u, w = fine.ravel(), inner.ravel(); o = np.argsort(-u); m = np.cumsum(w[o]); level = float(np.clip(u[o][min(int(np.searchsorted(m, target * m[-1])), len(o) - 1)], .15, .85))
        q = float(np.mean(c.h)); s.density = _volume(fine[..., None], lo, hi, "density")[0]
        # true distances from the smooth surface, kept as samples: small in the file, and good for offsets, fillets and lattices
        d, _ = distances((level - fine) * (3 * q), lo, hi, .5 * q / detail, q / (1.5 * detail), 6 * q)
        keep = None
        for b in design.keeps: keep = b if keep is None else keep | b
        want, off = target * float(c.fill.sum()) * float(np.prod(c.h)), 0.; was = None
        for _ in range(4):   # evened out, thin bars lost a little: move the surface until the amount is right
            s.shape = Body(d - off if off else d, lo, hi); shape = s.shape & design.body; s.body = (shape if keep is None else shape | (keep & design.body)).named(f"{design.space.name or 'part'}, optimised"); m = s.body.mesh(.4 * q).measure(); miss = want - m["volume"]
            if abs(miss) < 3e-3 * want: break
            area = m["area"] if was is None else np.clip((m["volume"] - was[1]) / (off - was[0]), .2 * m["area"], m["area"]); was = off, m["volume"]; off += miss / float(area)   # faces of the space do not move
        s.volume = m["volume"] / design._room()
    def hollow(s, wall, stress=None, most=None, holes=3., rounds=3, h=None, body=None):
        """The same shape with a hollow inside: much stiffer than solid bars of the same weight, so search with two or three times the weight, and a `member` well above two walls. -> Hollow

        wall    thickness in mm. What is kept, and the material behind the surfaces that carry loads and supports, stays solid
        stress  MPa: where any load case has more than this, the wall gets thicker inwards, up to `most` mm in all (default: 3 walls), in as many rounds as `rounds`
        holes   diameter in mm of drain holes, for powder or resin. Every hollow space gets at least two, far apart, where the stress is low, and is filled if none fits; 0: sealed
        h       cell size of the studies in mm; default: one and a half walls
        body    the outside, for example with rounded edges: r.shape.intersect(space, round=2); default: r.body"""
        from .hollow import Hollow
        return Hollow(s, float(wall), stress, 3 * wall if most is None else float(most), float(holes), rounds, float(h or 1.5 * wall), s.body if body is None else body)
    def __repr__(s): return f"<topology: {s.volume:.1%} of the space filled, work of the loads {s.history[-1]:.4g} N mm after {len(s.history)} steps on cells of {s.h:.3g} mm>"


def topology(space, material="AlSi10Mg", h=None, keep=(), avoid=(), engine=None):
    """Find the stiffest shape within a space for given supports and loads (fix, spring, load, case; then solve).

    space   body with all the room the part may use. Its own faces stay exact where the part reaches them.
    keep    bodies that are always filled, such as bosses around screws. Surfaces under load are kept by themselves.
    avoid   bodies that stay empty, such as room for a tool"""
    one = lambda v: [v] if isinstance(v, Body) or hasattr(v, "wrapped") else list(v); return Topology(space, material, h, one(keep), one(avoid), engine)


class Grade(_Design):
    """See fk.grade"""
    def __init__(s, space, lattice, cell, sizes, material, skin, h, engine):
        super().__init__(space, material, h, None, engine); s.lattice, s.cell, s.sizes, s.skin = lattice, np.broadcast_to(np.asarray(cell, float), 3).astype(float), (float(sizes[0]), float(sizes[1])), skin
        if not 0 < s.sizes[0] < s.sizes[1]: raise ValueError("sizes are the least and the greatest wall or strut size, such as (0.5, 2.5)")
        s._law = None
    def law(s, n=16, count=7):
        """Stiffness and density of the lattice at sizes over the range: [(size, Effective)]"""
        if s._law is None:
            s._law = [(float(t), effective(s.lattice(float(t)), s.cell, s.material, n, s.engine)) for t in np.linspace(*s.sizes, count)]
            if s._law[0][1].fill < .005 or s._law[0][1].soft: raise ValueError(f"at size {s.sizes[0]:g} the lattice falls apart; use a larger least size")
        return s._law
    def solve(s, volume=None, mass=None, h=None, smooth=None, steps=60, symmetry=None, progress=None, again=None):
        """The stiffest distribution of sizes with a given amount of material.

        volume   share of the space that is solid material, skin included; or give mass in g
        h        cell size in mm of the averaged model; default: half a lattice cell, or less in small parts
        smooth   distance in mm over which sizes may change; default: one lattice cell"""
        from scipy.interpolate import PchipInterpolator
        s._kinds(("heat", "gravity", "spin"), "own weight, rotation and heat are not part of this optimisation"); law = s.law(); t = np.array([q[0] for q in law]); C = np.stack([q[1].matrix for q in law]); F = np.array([q[1].fill for q in law]); size = float(s.cell.max()); V0 = s.body.mesh(engine=s.engine).measure()["volume"]; h = float(h or s.h or np.clip(size / 2, (V0 / 4e5) ** (1 / 3), (V0 / 2e4) ** (1 / 3)))
        k, g, near, touched = s._begin(h); c = _Cells(k, g, max(float(smooth or size), 1.5 * float(np.mean(g.h))), symmetry); solid = np.zeros(len(c.c)) if not s.skin else np.clip((s.body(c.c) + float(s.skin)) / float(np.mean(g.h)) + .5, 0, 1); total = float(c.fill.sum()); u = np.linspace(0, 1, 65); T = s.sizes[0] + u * (s.sizes[1] - s.sizes[0]); mats = PchipInterpolator(t, C.reshape(len(t), 36))(T).reshape(-1, 6, 6); fills = PchipInterpolator(t, F)
        if mass is not None: volume = mass / (total * float(np.prod(g.h)) * s.material.density * 1e-3)
        lo, hi = [((solid + (1 - solid) * f) * c.fill).sum() / total for f in (F[0], F[-1])]
        if volume is None or not lo < volume < hi: raise ValueError(f"with these sizes between {lo:.1%} and {hi:.1%} of the space can be solid" + ("; choose a volume in between" if volume is None else f", not {volume:.1%}"))
        g.materials(list(mats)); ref = np.trace(mats, axis1=1, axis2=2); full = float(np.trace(s.material.stiffness)); stiff = PchipInterpolator(T, ref); slope, dfill = stiff.derivative(), fills.derivative(); span = s.sizes[1] - s.sizes[0]; want, x, gain = again or (volume, np.full(len(c.c), (volume - lo) / (hi - lo)), None); J, history, guess = None, [], None
        amount = lambda q: float(((solid + (1 - solid) * fills(s.sizes[0] + span * q)) * c.fill).sum()) / total
        for it in range(steps):
            q = c.smooth(x); z = s.sizes[0] + span * q; b = np.clip(np.round(q * 64).astype(int), 0, 64); S = solid * full + (1 - solid) * stiff(z); g.assign(S / ref[b], b); J0, (J, e) = J, s._run(k, g, TOL); history.append(J)
            if progress: progress(it, J, 0.)
            if J0 and it > 8 and abs(J - J0) < 5e-4 * J: break
            dJ, dV = (c.even(c.back(v * (1 - solid))) for v in (-e * slope(z) / S * span, c.fill * dfill(z) * span)); x, guess = _update(np.maximum(x, 1e-3), dJ, dV, lambda v: amount(c.smooth(v)), volume, np.zeros(len(x), bool), .15, guess); x = c.even(x)
        r = GradeResult(s, h, c, s.sizes[0] + span * c.smooth(x), solid, history, gain); off = r.volume - want
        return r if again or abs(off) < .004 or not lo < volume - off < hi else s.solve(volume - off, None, h, smooth, steps, symmetry, progress, (want, x, r.gain))   # skin and lattice share some room, which the averages do not know


class GradeResult(_Outcome):
    """body: the lattice within the space, with its skin. size: field of wall or strut sizes. gain: share of the work that grading saves. history: work of the loads after every step (N mm)."""
    def __init__(s, design, h, cells, z, solid, history, gain):
        s.design, s.h, s.history, c = design, h, history, cells; s.gain = gain or 1 - history[-1] / history[0]; pad = 1; n = c.n + 2 * pad; v = np.zeros((*n[::-1], 1), "f4"); known = np.zeros(n[::-1], "u1"); core = (slice(pad, -pad),) * 3; v[core][..., 0] = c.dense(z).transpose(2, 1, 0); known[core] = (c.dense(solid < .9) > 0).transpose(2, 1, 0); v = fill(v[..., 0], known)[..., None] if known.any() else v
        s.size = _volume(v, c.lo - pad * c.h, c.lo + (c.n + pad) * c.h, "size", bits=[12])[0]; core = design.lattice(s.size) & design.body; s.body = (core if not design.skin else design.body.shell(design.skin) | core).named(f"{design.body.name or 'part'}, graded lattice"); s.volume = s.body.mesh().measure()["volume"] / design.body.mesh().measure()["volume"]
    def __repr__(s): return f"<graded lattice: {s.volume:.1%} of the space solid, work of the loads {s.history[-1]:.4g} N mm, {s.gain:.0%} less than with one size everywhere>"


def grade(space, lattice, cell, sizes, material="AlSi10Mg", skin=None, h=None, engine=None):
    """Find the wall or strut size of a lattice at every place, so that the part is as stiff as possible for its weight.

    lattice   function from a size to an endless lattice: lambda t: fk.gyroid(8, t)
    cell      length after which the lattice repeats: a number or (x, y, z)
    sizes     least and greatest size, in mm
    skin      thickness of a solid outer wall, or None

    The optimisation treats the lattice as a material whose stiffness follows from its size (fk.effective), which is right when the part is several cells thick. check() computes the real one."""
    return Grade(space, lattice, cell, sizes, material, skin, h, engine)
