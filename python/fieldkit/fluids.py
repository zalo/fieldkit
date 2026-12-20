"""Steady flow of a liquid or gas through the space of a body.

    space = fk.box(20, 20, 40) & ~fk.gyroid(10, 1)                                  # the body that the fluid fills
    r = fk.flow(space, "water").inlet("-z", flow=.5).outlet("+z").solve()           # flow in litres per minute
    print(r); r.pressure_drop                                                      # Pa
    space.color(fk.colormap(r.speed, 0, r.fastest)).save("flow.3mf")                # fields: r.speed, r.velocity (m/s), r.pressure (Pa)
    fk.permeability(fk.gyroid(10, 1), 10)                                          # mm2 along x, y and z, for slow flow

There is no model of turbulence, so the results hold for laminar flow; where the flow keeps swinging they are averages. The method is lattice Boltzmann (see native/fk/flow.h), with walls at their true distance between the grid points."""
import math, warnings
from dataclasses import dataclass
import numpy as np
from . import graph as G, native as N
from .body import Body, body
from .graph import Value, lift
from .study import Skin, side, _name

N.L.fk_flow_new.restype = N.P; N.L.fk_flow_run.restype = N.C.c_double; N.L.fk_flow_free.restype = N.L.fk_flow_set.restype = N.L.fk_flow_get.restype = None
E = np.array([(0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1), (1, 1, 0), (-1, -1, 0), (1, -1, 0), (-1, 1, 0), (1, 0, 1), (-1, 0, -1), (1, 0, -1), (-1, 0, 1), (0, 1, 1), (0, -1, -1), (0, 1, -1), (0, -1, 1)]); W = np.array([1 / 3] + [1 / 18] * 6 + [1 / 36] * 12)


@dataclass(frozen=True)
class Fluid:
    """density in kg/m3, viscosity in Pa s"""
    name: str; density: float; viscosity: float
    @property
    def nu(s): """Kinematic viscosity in m2/s"""; return s.viscosity / s.density


FLUIDS = {f.name: f for f in (Fluid("water", 998.2, 1.002e-3), Fluid("air", 1.204, 1.825e-5), Fluid("warm water", 983.2, 4.66e-4), Fluid("blood", 1060., 3.5e-3), Fluid("oil", 870., .065), Fluid("glycol 50 %", 1068., 3.6e-3), Fluid("resin", 1100., .4))}
def fluid(f):
    if isinstance(f, Fluid): return f
    if f not in FLUIDS: raise ValueError(f"unknown fluid {f!r}; choose from {', '.join(FLUIDS)}, or use fk.Fluid(name, density, viscosity)")
    return FLUIDS[f]


class _Grid:
    """Points of the fluid, links to its borders, and the state of the solver on one grid."""
    def __init__(s, space, engine, lo, hi, h, repeat, openings):
        s.handle = None; T = space.tape(engine); L = hi - lo; w = np.array([a in repeat for a in "xyz"]); n = np.maximum(np.round(L / h).astype(int), 2)
        if w.any():   # whole blocks along repeating axes, with cells that are as close to cubes as possible
            a = int(np.argmin(np.where(w, L, np.inf))); best = None; k0 = max(1, int(L[a] / h / 8 + .5))
            for k in range(k0, k0 + 8):
                m = np.maximum(np.where(w, np.round(L * k / L[a]) * 8, np.round(L * 8 * k / L[a])), 2).astype(int); off = np.ptp(L / m) / (L / m).min() + .06 * (k / k0 - 1); best = min(best or (np.inf,), (off, *m))
            n = np.array(best[1:])
        s.n, s.H, s.lo, s.wrap = n, L / n, lo, w; s.h = float(np.prod(s.H) ** (1 / 3))
        if np.prod(n.astype(float)) > 6e7: raise ValueError(f"cells of {h:.3g} mm give {np.prod(n.astype(float)):.3g} points; use a larger h")
        ax = [lo[i] + (np.arange(-1, n[i] + 1) + .5) * s.H[i] for i in range(3)]; X = np.stack(np.meshgrid(*ax, indexing="ij"), -1).transpose(2, 1, 0, 3); shape = X.shape[:3]; d = T(X.reshape(-1, 3))[:, 0].astype("f8").reshape(shape); inner = (slice(1, -1),) * 3; open_ = np.zeros(shape, bool); open_[inner] = d[inner] < 0; wrap = lambda a: np.pad(a[inner], [(1, 1)] * 3, mode="constant") if not w.any() else _wrapped(a, w)
        from scipy.ndimage import label
        lab, k = label(open_[inner])
        if not k: raise ValueError("there is no room for the fluid at this resolution")
        if w.any():   # pieces that touch through the repeating sides
            up = np.arange(k + 1)
            def root(i):
                while up[i] != i: up[i] = up[up[i]]; i = up[i]
                return i
            for a in np.where(w)[0]:
                q = 2 - a; x, y = np.take(lab, 0, q).ravel(), np.take(lab, -1, q).ravel(); m = (x > 0) & (y > 0)
                for u, v in np.unique(np.stack([x[m], y[m]], 1), axis=0): up[root(u)] = root(v)
            lab = np.array([root(i) for i in range(k + 1)])[lab]
        def links(open_):
            full = wrap(open_); out = []; pts = np.argwhere(open_)
            for i in range(1, 19):
                e = E[i][::-1]; q = pts + e; m = ~full[tuple(q.T)]; p = pts[m]; a = d[tuple(p.T)]; b = d[tuple((p + e).T)]; t = np.where(b > 0, a / np.minimum(a - b, -1e-12), .5); x0 = X[tuple(p.T)]; step = E[i] * s.H
                for _ in range(2):   # the field is not straight along the link: look again where the wall seems to be
                    t = np.clip(t, .02, 1); c = T(x0 + t[:, None] * step)[:, 0].astype(float); ok = b > 0; far = c < 0; u = np.where(far, t + (1 - t) * c / np.minimum(c - b, -1e-12), t * a / np.minimum(a - c, -1e-12)); t = np.where(ok & np.isfinite(u), u, t)
                out.append((p, np.full(len(p), i), np.clip(t, .02, 1), x0 + np.clip(t, .02, 1)[:, None] * step))
            return [np.concatenate(c) for c in zip(*out)]
        def tags(p, i, P):
            tag = np.full(len(p), -1)
            for k, (where, *_r) in enumerate(openings):
                if isinstance(where, str): a, up = side(where); m = (E[i][:, a] * up > 0) & (np.abs(P[:, a] - (hi if up > 0 else lo)[a]) < .02 * s.H[a] + 1e-5 * L.max())
                else: c = Skin.__new__(Skin); c.p, c.n, c.a, c.h, c.lo, c.hi = P, E[i].astype(float), np.ones(len(P)), s.h, lo, hi; m = c.pick(where)
                if not m.any(): raise ValueError(f"the fluid does not reach {_name(where)}")
                tag[m] = k
            return tag
        p, i, t, P = links(open_); tag = tags(p, i, P)
        if openings:   # still water behind walls has no part in this
            m = tag >= 0; first = np.unique(lab[tuple((p[m] - 1).T)]); keep = [c for c in first if len(np.unique(tag[m][lab[tuple((p[m] - 1).T)] == c])) > 1]
            if not keep: raise ValueError("no way leads from an inlet to an outlet; the channels may be narrower than the cells (use a smaller h) or closed")
        else: c = np.bincount(lab.ravel())[1:]; keep = np.arange(1, len(c) + 1)
        lost = open_.copy(); ok = np.isin(lab, keep); lost[inner] &= ~ok; s.lost = float(lost.sum() / open_.sum())
        if s.lost: open_[inner] &= ok; p, i, t, P = links(open_); tag = tags(p, i, P)
        s.open, s.p, s.i, s.t, s.P, s.tag, s.X, s.d = open_[inner], p - 1, i, t, P, tag, X[inner], d[inner]; s.points = int(s.open.sum()); s.openings = openings
        s.t[tag >= 0] = .5
        for k in range(len(openings)):
            if np.unique(E[s.i[tag == k]], axis=0).shape[0] == 0: raise ValueError(f"the fluid does not reach {_name(openings[k][0])}")
    def out(s, k):
        """Outward normal of an opening at its links"""
        w = s.openings[k][0]; m = s.tag == k
        if isinstance(w, str): a, up = side(w); return np.eye(3)[a] * up
        v = np.zeros(3); np.add.at(v, slice(None), 0); v = (E[s.i[m]] * W[s.i[m]][:, None]).sum(0); return v / np.linalg.norm(v)
    def area(s, k): m = s.tag == k; return float((6 * W[s.i[m]] * np.maximum(E[s.i[m]] @ s.out(k), 0)).sum() * s.h ** 2)   # of what the links carry, mm2
    def start(s, values, kinds):
        a = [np.ascontiguousarray(v, t) for v, t in ((s.n, "i4"), (s.open, "u1"), (s.wrap, "i4"), ((s.p[:, 0] * s.n[1] + s.p[:, 1]) * s.n[0] + s.p[:, 2], "u4"), (s.i, "u1"), (kinds, "u1"), (np.maximum(s.tag, 0), "i4"), (s.t, "f4"), (values, "f4"), (np.array([s.out(k) for k in range(len(s.openings))] or [(0, 0, 0)]), "f4"))]; s.free(); s.handle = N.P(N.L.fk_flow_new(N.ptr(a[0]), N.ptr(a[1]), N.ptr(a[2]), N.U64(len(s.p)), *[N.ptr(q) for q in a[3:]]))
    def set(s, v): N.L.fk_flow_set(s.handle, N.ptr(np.ascontiguousarray(v, "f4")))
    def get(s, force=(0, 0, 0)): v = np.zeros((*s.n[::-1], 4), "f4"); N.L.fk_flow_get(s.handle, N.ptr(np.array(force, float)), N.ptr(v)); return v
    def run(s, steps, nu, force=(0, 0, 0)): f, m = np.zeros(max(1, len(s.openings))), np.zeros(3); top = N.L.fk_flow_run(s.handle, steps, N.D(nu), N.ptr(np.array(force, float)), N.ptr(f), N.ptr(m)); return top, f, m
    def free(s):
        if s.handle: N.L.fk_flow_free(s.handle); s.handle = None
    def __del__(s): s.free()
    def level(s, v, k):
        """Mean of rho' at an opening: the points next to it, extended to the border"""
        m = s.tag == k; q = s.p[m]; e = E[s.i[m]]; a = v[..., 0][tuple(q.T)]; b = q - e[:, ::-1]; ok = ((b >= 0) & (b < s.n[::-1])).all(1); g = np.zeros(len(q)); c = b[ok]; g[ok] = np.where(s.open[tuple(c.T)], a[ok] - v[..., 0][tuple(c.T)], 0); w = W[s.i[m]] * np.maximum(e @ s.out(k), 0); return float(((a + .5 * g) * w).sum() / w.sum())


def _wrapped(a, w):
    """Fill the outer layer from the opposite side, one axis after another, so that edges and corners are right as well"""
    b = a.copy()
    for i in range(3):
        if w[i]:
            for k, take in ((0, -2), (-1, 1)): q = [slice(None)] * 3; q[2 - i] = k; b[tuple(q)] = np.take(b, take, 2 - i)
    return b


def _finer(v, c, f):
    """Values on the coarse grid c at the points of the grid f"""
    from scipy.ndimage import map_coordinates, distance_transform_edt
    near = distance_transform_edt(~c.open, return_distances=False, return_indices=True); v = v[tuple(near)]; ax = [((f.lo[i] + (np.arange(f.n[i]) + .5) * f.H[i]) - c.lo[i]) / c.H[i] - .5 for i in range(3)]; g = np.stack(np.meshgrid(ax[2], ax[1], ax[0], indexing="ij")); return np.stack([map_coordinates(v[..., k], g, order=1, mode="nearest") for k in range(4)], -1) * f.open[..., None]


class Flow:
    def __init__(s, space, f, repeat, engine): s.space, s.fluid, s.repeat, s.engine, s.openings = body(space), fluid(f), repeat, engine, []
    def inlet(s, where, speed=None, flow=None, pressure=None):
        """Where the fluid comes in, and one of: speed in m/s, flow in litres per minute, pressure in Pa. where: a side such as "-z", a body that encloses the opening, a CAD face, or (part, face number)."""
        if sum(v is not None for v in (speed, flow, pressure)) != 1: raise ValueError("an inlet needs one of speed, flow and pressure")
        s.openings.append((where, "in", speed, flow, pressure)); return s
    def outlet(s, where, pressure=0., speed=None, flow=None):
        """Where the fluid leaves: a pressure in Pa, or a speed or flow that is drawn off."""
        s.openings.append((where, "out", None if speed is None else -speed, None if flow is None else -flow, pressure if speed is None and flow is None else None)); return s
    def solve(s, h=None, tol=2e-3, most=60000):
        """h: distance of the grid points in mm (default: about 10 across a typical channel, between 2 and 1500 thousand points). tol: relative change at which the flow counts as settled."""
        if not any(o[1] == "in" for o in s.openings) or not any(o[4] is not None for o in s.openings): raise ValueError("a flow needs an inlet and at least one opening with a given pressure, such as outlet(\"+z\")")
        e = s.space.extent(s.engine); m = s.space.mesh(engine=s.engine); lo, hi = np.maximum(e[0], m.verts.min(0)).astype(float), np.minimum(e[1], m.verts.max(0)).astype(float); q = m.measure(); V, A = q["volume"], q["area"]; wide = 4 * V / A; rho = s.fluid.density; h = float(h or np.clip(wide / 10, (V / 1.5e6) ** (1 / 3), (V / 2e3) ** (1 / 3)))
        for i, a in enumerate("xyz"):
            if a in s.repeat: lo[i], hi[i] = e[0][i], e[1][i]
        levels = [h * 2 ** k for k in (2, 1, 0) if k == 0 or (hi - lo).min() / (h * 2 ** k) > 6 and wide / (h * 2 ** k) > 2.5]; state = None; fastest = None; its = 0   # speeds in mm/s
        for hh in levels:
            try: g = _Grid(s.space, s.engine, lo, hi, hh, s.repeat, s.openings)
            except ValueError:
                if hh != h: continue
                raise
            speed = [None if o[4] is not None else 1e3 * o[2] if o[2] is not None else o[3] * 1e6 / 60 / g.area(k) for k, o in enumerate(s.openings)]; press = [o[4] for o in s.openings]
            if fastest is None:
                top = max([abs(v) for v in speed if v is not None], default=0) * 2.5; p = [v for v in press if v is not None]; dp = max(p) - min(p)
                if dp > 0: long = float((hi - lo).max()); top = max(top, min(math.sqrt(2 * dp / rho) * 1e3, wide ** 2 / 32 * dp * 1e-6 / (s.fluid.viscosity * 1e-6 * long)))
                fastest = max(top, 1e-9)
            r = s._settle(g, speed, press, fastest, state, tol * (4 if hh != h else 1), most)
            if r is None and hh != h: state = None; continue
            if r is None: raise ValueError(f"the flow does not settle with cells of {hh:.3g} mm: it is fast for this grid (about {fastest * 1e-3:.2g} m/s) and may not be steady at all. Use a smaller h or less flow")
            v, flux, lev, fastest, swing, n = r; state = (v, g); its += n
        return FlowResult(s, h, g, v, flux, lev, fastest * 1e-3, its, wide, swing)
    def _settle(s, g, speed, press, fastest, state, tol, most):
        """Runs one grid until it settles. Returns the flow in mm/s and Pa, or None if the grid is too coarse for the speed."""
        nu = s.fluid.nu * 1e6; rho = s.fluid.density; e = E[g.i] * W[g.i][:, None]
        for attempt in range(5):
            lat = min(.3, .1 / (fastest * g.h / nu)); c = nu / (lat * g.h); pa = rho * (c * 1e-3) ** 2 / 3; kinds, val = np.zeros(len(g.p)), np.zeros(len(g.p))   # viscosity on the grid; speed of one point per step in mm/s; pressure of rho' = 1 in Pa
            if lat < .0012: return None
            for k, o in enumerate(s.openings):
                m = g.tag == k; kinds[m] = 1 if speed[k] is not None else 3 if o[1] == "out" else 2; val[m] = 6 * e[m] @ (-g.out(k) * speed[k] / c) if speed[k] is not None else press[k] / pa
                if o[3] is not None: val[m] *= -o[3] * 1e6 / 60 / (c * g.h ** 2) / val[m].sum()
            g.start(val, kinds)
            if state is not None: v = _finer(state[0], state[1], g); v[..., 1:] /= c; v[..., 0] /= pa; g.set(v)
            chunk = int(np.clip(.02 * (4 * g.points / max((g.i > 0).sum() / 5, 1)) ** 2 / lat, 50, 1000)); old = []; done = 0; good = False; limit = most; total = 0; count = 0; begun = chunk; swing = 0.; drops = []
            while done < limit:
                top, flux, mean = g.run(chunk, lat); done += chunk
                if not top < .3: break
                v = g.get(); lev = [g.level(v, k) for k in range(len(s.openings))]; old.append(np.array([*(flux / max(np.abs(flux).max(), 1e-30)), max(lev) - min(lev), np.linalg.norm(mean)]))
                if done >= 2 * begun: total = 0; count = 0; begun = done; drops = []   # averages over the later half, in case the flow keeps swinging
                total = total + v; count += 1; drops.append([*lev, *flux]); pace = old[-1][-1] / g.points; limit = min(most, max(limit if limit < most else 0, int(8 * g.n.max() / max(pace, 1e-9))))
                if len(old) > 4:
                    q = np.array(old[-5:]); size = np.maximum(np.abs(q[-1]), 1e-30); size[:len(flux)] = 1; step = np.abs(np.diff(q, axis=0)) / size; x, y = step[:2].max(0), step[2:].max(0); r = np.sqrt(np.clip(y / np.maximum(x, 1e-30), 0, .98)); left = (y * np.maximum(1, r / (1 - r))).max()
                    if left < tol: good = True; break
            if not good and drops: v = total / count; q = np.array(drops); mean_ = q.mean(0); lev, flux = list(mean_[:len(lev)]), mean_[len(lev):]; d = q[:, :len(lev)].max(1) - q[:, :len(lev)].min(1); swing = float(d.std() / max(abs(d.mean()), 1e-30))
            if top < .3 and (top < .17 or lat == .3): v = v.astype("f4"); v[..., 1:] *= c; v[..., 0] *= pa; return v, flux * c * g.h ** 2 * 60e-6, [x * pa for x in lev], top * c, None if good else swing, done
            fastest = max(fastest * 1.5, top * c * 1.1) if top < .3 else fastest * 2.5
        return None


class FlowResult:
    """pressure_drop in Pa (from the first inlet to the lowest outlet); flows in litres per minute through each opening, positive where fluid comes in; fastest: highest speed in m/s; reynolds: with the mean speed and the hydraulic width; swing: None if the flow is steady, else how much the pressure drop varies around its average."""
    def __init__(s, flow, h, grid, v, flux, levels, fastest, steps, wide, swing):
        s.flow_, s.h, s.grid, s._v, s.fluid, s.steps, s.swing = flow, h, grid, v, flow.fluid, steps, swing; s.flows = [-float(q) for q in flux]; s.pressures = levels; s.fastest = float(fastest); g = grid; s.mean = float(np.linalg.norm(v[g.open][:, 1:], axis=1).mean()) * 1e-3
        i = next(k for k, o in enumerate(flow.openings) if o[1] == "in"); s.pressure_drop = float(levels[i] - min(levels)); s.flow = float(sum(q for q in s.flows if q > 0)); s.width = wide; s.reynolds = s.mean * wide * 1e-3 / s.fluid.nu; s._cache = {}
    def _field(s, key, v):
        from .source import volume
        if key not in s._cache:
            g = s.grid; known = np.ascontiguousarray(g.open, "u1").copy(); a = np.ascontiguousarray(v, "f4").copy(); a[~g.open] = 0; N.L.fk_fill(N.ptr(g.n.astype("i4")), a.shape[3], N.ptr(a), N.ptr(known)); s._cache[key] = volume(a, g.lo, g.lo + g.n * g.H, key, bits=[12] * a.shape[3])
        return s._cache[key]
    @property
    def velocity(s): """m/s, a vector field"""; return G.vector(*s._field("velocity", s._v[..., 1:] * 1e-3))
    @property
    def speed(s): """m/s"""; return s._field("speed", np.linalg.norm(s._v[..., 1:], axis=-1, keepdims=True) * 1e-3)[0]
    @property
    def pressure(s): """Pa"""; return s._field("pressure", s._v[..., :1])[0]
    def at(s, points):
        """{"velocity" m/s, "pressure" Pa} at points"""
        from scipy.ndimage import map_coordinates
        p = np.asarray(points, float).reshape(-1, 3); g = s.grid; x = ((p - g.lo) / g.H - .5).T[::-1]; v = np.stack([map_coordinates(s._v[..., k], x, order=1, mode="nearest") for k in range(4)], -1); return {"velocity": v[:, 1:] * 1e-3, "pressure": v[:, 0]}
    def streamlines(s, n=60, seed=0):
        """Paths of n particles from the inlets, as arrays of points"""
        g = s.grid; k = [i for i, o in enumerate(s.flow_.openings) if s.flows[i] > 0]; m = np.isin(g.tag, k); q = np.unique(g.p[m], axis=0); r = np.random.default_rng(seed); v = s._v[..., 1:][tuple(q.T)]; w = np.linalg.norm(v, axis=1); q = q[r.choice(len(q), min(n, len(q)), replace=False, p=w / w.sum())]; x = g.lo + (q[:, ::-1] + r.uniform(.2, .8, (len(q), 3))) * g.H; path = [x.copy()]; live = np.ones(len(x), bool); end = np.full(len(x), 1 << 30)
        for step in range(int(6 * g.n.sum())):
            a = s.at(x)["velocity"]; b = s.at(x + .5 * g.h * _unit(a))["velocity"]; l = np.linalg.norm(b, axis=1); inside = ((x > g.lo) & (x < g.lo + g.n * g.H)).all(1); stop = live & (~inside | (l < 1e-3 * s.mean)); end[stop] = len(path); live &= ~stop
            if not live.any(): break
            x = x + np.where(live[:, None], .5 * g.h * _unit(b), 0); path.append(x.copy())
        P = np.stack(path); return [P[:min(end[i], len(P)), i] for i in range(P.shape[1])]
    def lines(s, radius=.3, n=60, seed=0):
        """Those paths as thin tubes, to be shown with the part"""
        from .cad import beams
        V, L, o = [], [], 0
        for p in s.streamlines(n, seed):
            p = p[::4]
            if len(p) > 2: V.append(p); L.append(np.stack([np.arange(len(p) - 1), np.arange(1, len(p))], 1) + o); o += len(p)
        return beams(np.concatenate(V), np.concatenate(L), radius, name="streamlines")
    def summary(s): return {"pressure_drop_Pa": s.pressure_drop, "flow_l_min": s.flow, "flows_l_min": s.flows, "pressures_Pa": s.pressures, "fastest_m_s": s.fastest, "mean_m_s": s.mean, "reynolds": s.reynolds, "cell": s.h, "points": s.grid.points, "steps": s.steps, "notes": s.notes}
    @property
    def notes(s):
        n = []
        if s.swing is not None: n.append(f"the flow does not become steady; these are averages, and the pressure drop swings by {s.swing:.1%} around them")
        if s.reynolds > 1800: n.append(f"at a Reynolds number of {s.reynolds:.0f} real flow is turbulent, with a higher pressure drop than this laminar result")
        if s.width / s.h < 6: n.append(f"a typical channel is only {s.width / s.h:.1f} cells wide; use a smaller h for exact numbers")
        if s.grid.lost > .001: n.append(f"{s.grid.lost:.1%} of the space is cut off from the flow and was left out")
        return n
    def __repr__(s): return f"<{s.fluid.name}: {s.flow:.4g} l/min, pressure drop {s.pressure_drop:.4g} Pa, up to {s.fastest:.3g} m/s, Reynolds {s.reynolds:.3g}; {s.grid.points:,} points {s.h:.3g} mm apart>" + "".join(f"\n  note: {n}" for n in s.notes)


def _unit(v): return v / np.maximum(np.linalg.norm(v, axis=1, keepdims=True), 1e-30)


def flow(space, fluid="water", repeat="", engine=None):
    """Steady laminar flow. space: the body that the fluid fills, such as `inside_of_the_case - lattice`.

    fluid    name (see fk.FLUIDS) or fk.Fluid(name, density in kg/m3, viscosity in Pa s)
    repeat   axes along which the space repeats, such as "xy" for a piece of a large panel; there the box of the body is one period"""
    return Flow(space, fluid, repeat, engine)


def permeability(lattice, cell, n=48, engine=None):
    """How easily slow flow passes an endless lattice along x, y and z, in mm2 (Darcy: speed = permeability / viscosity x pressure drop / length, with the speed before the lattice). For quick flow use fk.flow.

    lattice   the solid, repeating with `cell`: a number or (x, y, z) in mm.   n: grid points along the shortest side"""
    b = body(lattice); cell = np.broadcast_to(np.asarray(cell, float), 3).astype(float); q = np.random.default_rng(0).uniform(-.5, .5, (400, 3)) * cell; d = b(q, engine); off = max(float(np.abs(b(q + np.eye(3)[i] * cell[i], engine) - d).max()) for i in range(3))
    if off > 1e-2 * cell.max(): raise ValueError(f"this body does not repeat with a cell of {' x '.join(f'{c:g}' for c in cell)} mm")
    space = Body(-b.field, -cell / 2, cell / 2); K = np.zeros(3); nu = 1 / 6; before = [None] * 3; steps = [k for k in (n // 4, n // 2, n) if k >= 12 or k == n]
    for k in steps:   # each grid starts from the flow on the coarser one
        try: g = _Grid(space, engine, -cell / 2, cell / 2, float(cell.min()) / k, "xyz", [])
        except ValueError:
            if k != n: continue
            raise
        for a in range(3):
            g.start(np.zeros(len(g.p)), np.zeros(len(g.p))); F = np.eye(3)[a] * 1e-6; old = []
            if before[a] is not None: v, c = before[a]; v = _finer(v, c, g); v[..., 1:] *= (c.h / g.h) ** 2; v[..., 0] *= c.h / g.h; g.set(v)
            for _ in range(400):
                _, _, m = g.run(max(20, int(k * k / 200 / nu)), nu, F); old.append(m[a])
                if len(old) > 3: x, y = abs(old[-2] - old[-3]), abs(old[-1] - old[-2]); r = min(y / max(x, 1e-30), 0.99); left = y * r / (1 - r) / max(abs(old[-1]), 1e-30)
                if len(old) > 3 and left < 5e-4: break
            K[a] = old[-1] / np.prod(g.n) * nu / 1e-6 * g.h ** 2; before[a] = g.get(F), g
    return K
