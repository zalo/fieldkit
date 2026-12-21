"""Will it hold? Stress, deflection and heat in a body, computed on a grid straight from its field, so nothing has to be meshed by hand.

    s = fk.study(part, "AlSi10Mg")
    s.fix((part, 4))                          # a face of the CAD part
    s.load("+z", force=(0, 0, -500))          # everything that ends the part at the top
    r = s.solve()
    print(r); r.preview("stress.png")
    wall = fk.ramp(r.stress, 20, 150, 0.8, 3)     # results are fields and can drive the design

Units: mm, N, MPa, g/cm3, W, K. Small deflections of elastic material only: no yielding, contact or buckling."""
import ctypes as C, math, warnings
from dataclasses import dataclass, field as _f, replace
import numpy as np
from . import gpu
from . import native as N
from . import graph as G
from .body import Body, body
from .graph import Value, lift, vector

L = N.L; P, D, U64 = N.P, N.D, N.U64
L.fk_fem_new.restype = P; L.fk_fem_work.restype = D; L.fk_fem_rest.restype = U64
for _n in ("fk_fem_free", "fk_fem_info", "fk_fem_materials", "fk_fem_cells", "fk_fem_assign", "fk_fem_springs", "fk_fem_support_load", "fk_fem_reaction", "fk_fem_anchor", "fk_fem_rhs", "fk_fem_volume", "fk_fem_eval", "fk_fem_strain", "fk_fem_energy", "fk_fem_thin"): getattr(L, _n).restype = None
VOIGT = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))   # order of the six stresses


@dataclass(frozen=True)
class Material:
    """E: stiffness (MPa), nu: Poisson's ratio, density (g/cm3), strength: yield or tensile strength (MPa), k: heat conduction (W/m K), expansion (1/K).
    matrix: a 6 x 6 stiffness (xx yy zz yz xz xy, MPa) instead of E and nu, for example from fk.effective."""
    name: str; E: float = None; nu: float = .3; density: float = 1.; strength: float = None; k: float = None; expansion: float = 0.; matrix: tuple = _f(default=None, repr=False)
    @property
    def stiffness(s):
        if s.matrix is not None: return np.array(s.matrix, float).reshape(6, 6)
        if not 0 <= s.nu < .5: raise ValueError(f"Poisson's ratio has to be at least 0 and below 0.5, not {s.nu}")
        l, m = s.E * s.nu / ((1 + s.nu) * (1 - 2 * s.nu)), s.E / (2 * (1 + s.nu)); A = np.zeros((6, 6)); A[:3, :3] = l; A[range(3), range(3)] += 2 * m; A[range(3, 6), range(3, 6)] = m; return A
    def but(s, **k): """The same with other values: fk.material("PLA").but(strength=35)"""; return replace(s, **k)


# Typical values from data sheets of printed or wrought material. Strength depends on process, direction and heat treatment: give your own where it matters.
MATERIALS = {m.name: m for m in (Material("AlSi10Mg", 70e3, .33, 2.68, 230, 140, 21e-6), Material("Ti-6Al-4V", 114e3, .34, 4.43, 880, 6.7, 8.6e-6), Material("Steel 316L", 190e3, .3, 7.9, 450, 15, 16e-6), Material("Steel S235", 210e3, .3, 7.85, 235, 50, 12e-6), Material("Al 6061-T6", 68.9e3, .33, 2.7, 276, 167, 23.6e-6), Material("CuCrZr", 120e3, .34, 8.9, 300, 320, 17e-6),
                                  Material("PLA", 3.0e3, .35, 1.24, 50, .13, 68e-6), Material("PETG", 2.1e3, .38, 1.27, 48, .2, 60e-6), Material("ABS", 2.2e3, .35, 1.04, 40, .17, 90e-6), Material("Nylon PA12", 1.7e3, .39, 1.01, 45, .25, 100e-6), Material("TPU 95A", 26., .45, 1.22, 8.6, .2, 150e-6), Material("TPU 85A", 12., .45, 1.19, 4., .2, 150e-6))}


def material(name):
    if isinstance(name, Material): return name
    k = {n.lower().replace(" ", "").replace("-", ""): m for n, m in MATERIALS.items()}; q = str(name).lower().replace(" ", "").replace("-", "")
    m = k.get(q) or next((v for n, v in k.items() if len(q) > 2 and q in n), None)
    if m is None: raise ValueError(f"unknown material {name!r}; known are {', '.join(MATERIALS)}, or make one with fk.Material(name, E=..., nu=...)")
    return m


def von_mises(s): a, b, c, d, e, f = np.moveaxis(np.asarray(s), -1, 0); return np.sqrt(np.maximum(.5 * ((a - b) ** 2 + (b - c) ** 2 + (c - a) ** 2) + 3 * (d * d + e * e + f * f), 0))


@G.function
def stress_colour(t):
    """0: metal grey, .5: orange, 1: dark red"""
    return G.mix(G.mix(vector(.62, .68, .74), vector(.98, .5, .08), G.clip(t * 2, 0, 1)), vector(.5, .01, .02), G.clip(t * 2 - 1, 0, 1))


class Grid:
    """The compiled equations of one body on one grid (a handle of the C++ core)."""
    on, ready = None, ()   # solver of the last solution; slots that gpu.solve has filled for the loads that come next
    def __init__(s, tape, comps, lo, h, blocks, wrap=(0, 0, 0)):
        s.c, s.lo, s.h = comps, np.array(lo, float), np.broadcast_to(np.asarray(h, float), 3).copy(); n, w = np.array(blocks, "i4"), np.array(wrap, "i4"); s.tape = tape; s.p = P(N.check(L.fk_fem_new(tape.h, comps, N.ptr(n), N.ptr(w), N.ptr(s.lo), N.ptr(s.h), 0)))
    def __del__(s):
        if getattr(s, "p", None): L.fk_fem_free(s.p); s.p = None
    @property
    def info(s): o = np.zeros(10); L.fk_fem_info(s.p, N.ptr(o)); return {"cells": int(o[0]), "cut": int(o[1]), "volume": o[2], "nodes": int(o[3]), "levels": int(o[4]), "steps": int(o[5]), "error": o[6], "loose": int(o[7]), "loose_volume": o[8], "solver": s.on}
    def materials(s, m): a = np.ascontiguousarray(m, float).reshape(len(m), -1); L.fk_fem_materials(s.p, len(a), N.ptr(a))
    def cells(s): n = s.info["cells"]; c, f = np.empty((n, 3), "f4"), np.empty(n, "f4"); L.fk_fem_cells(s.p, N.ptr(c), N.ptr(f)); return c, f
    def assign(s, scale=None, mat=None): a, b = None if scale is None else np.ascontiguousarray(scale, "f4"), None if mat is None else np.ascontiguousarray(mat, "u2"); L.fk_fem_assign(s.p, None if a is None else N.ptr(a), None if b is None else N.ptr(b))
    def hold(s, points, area, normals, tag, plain=False): p, a, n = (np.ascontiguousarray(v, float) for v in (points, area, normals)); L.fk_fem_springs(s.p, U64(len(p)), N.ptr(p), N.ptr(a), N.ptr(n), int(plain), tag)
    def anchor(s): L.fk_fem_anchor(s.p)
    def build(s, ghost=5e-4, grip=25., smooth=2): N.check(L.fk_fem_build(s.p, D(ghost), D(grip), smooth))
    def clear(s): L.fk_fem_rhs(s.p, 0, U64(0), None, None)
    def push(s, points, forces): p, f = np.ascontiguousarray(points, float), np.ascontiguousarray(forces, float); L.fk_fem_rhs(s.p, 1, U64(len(p)), N.ptr(p), N.ptr(f))
    def fill(s, force=None, eigen=None, amount=None, density=None): a = [None if v is None else np.ascontiguousarray(v, t) for v, t in ((force, float), (eigen, float), (amount, "f4"), (density, float))]; L.fk_fem_volume(s.p, *[None if v is None else N.ptr(v) for v in a])
    def move(s, tag, value): v = np.ascontiguousarray(value, float); L.fk_fem_support_load(s.p, tag, N.ptr(v))
    def reaction(s, slot, tag, value=None): o = np.zeros(6); v = None if value is None else np.ascontiguousarray(value, float); L.fk_fem_reaction(s.p, slot, tag, None if v is None else N.ptr(v), N.ptr(o)); return o
    def reactions(s, given, where, slot=0):
        """Forces of all supports on the part. given: values prescribed there, or None; where: points of each support.
        The solver stops when the error is small in energy. Supports are so stiff that their forces then can still be far off, so every support also gets its share of
        what is missing to equilibrium, by distance. The sum is then exact."""
        n = int(L.fk_fem_rest(s.p, slot, None, None)); p, r = np.empty((n, 3)), np.empty((n, s.c)); L.fk_fem_rest(s.p, slot, N.ptr(p), N.ptr(r)); m = r.any(1); p, r = p[m], r[m]; f = np.array([s.reaction(slot, i, v)[:s.c] for i, v in enumerate(given)]).reshape(-1, s.c)
        if len(given) == 1: return f - r.sum(0)
        from scipy.spatial import cKDTree
        w = np.stack([np.maximum(cKDTree(q).query(p)[0], .1 * s.h.min()) if len(q) else np.full(len(p), np.inf) for q in where]); w = (w.min(0) / w) ** 4; return f - (w / w.sum(0)) @ r
    def rhs(s): """The right side as it is now, for gpu.solve"""; o = np.empty(int(L.fk_gpu_size(s.p)), "f4"); L.fk_gpu_rhs(s.p, N.ptr(o)); return o
    def solve(s, slot=0, tol=1e-4, most=1000):
        ready, s.ready = slot in s.ready, [i for i in s.ready if i != slot]
        for go in (lambda: ready, lambda: s.c == 3 and gpu.wanted(s.info["cells"]) and gpu.solve(s, [s.rhs()], slot, tol, most) is not None):
            if go() and L.fk_gpu_check(s.p, slot, D(tol), None): s.on = gpu.graphics(); return
        s.on = "CPU"; N.check(L.fk_fem_solve(s.p, slot, D(tol), most)); q = s.info
        if q["steps"] >= most and q["error"] > tol: warnings.warn(f"the solver stopped after {most} steps with an error of about {q['error']:.1e} in energy; {tol:.0e} was asked for", stacklevel=4)
    def work(s, slot=0): return L.fk_fem_work(s.p, slot)
    def eval(s, slot, points): p = np.ascontiguousarray(points, float).reshape(-1, 3); v, g = np.empty((len(p), s.c)), np.empty((len(p), s.c, 3)); L.fk_fem_eval(s.p, slot, U64(len(p)), N.ptr(p), N.ptr(v), N.ptr(g)); return v, g
    def strain(s, slot, points): p = np.ascontiguousarray(points, float).reshape(-1, 3); e = np.empty((len(p), 6 if s.c == 3 else 3)); L.fk_fem_strain(s.p, slot, U64(len(p)), N.ptr(p), N.ptr(e)); return e
    def energy(s, a, ea, b, eb): o = np.empty(s.info["cells"]); L.fk_fem_energy(s.p, a, None if ea is None else N.ptr(np.ascontiguousarray(ea, float)), b, None if eb is None else N.ptr(np.ascontiguousarray(eb, float)), N.ptr(o)); return o


def side(name):
    """"+z" or "top" -> (2, 1): the axis and the direction of a side"""
    q = name.strip().lower(); names = {"left": "-x", "right": "+x", "front": "-y", "back": "+y", "bottom": "-z", "top": "+z"}; q = names.get(q, q)
    if len(q) != 2 or q[0] not in "+-" or q[1] not in "xyz": raise ValueError(f"{name!r} is not a side; use -x +x -y +y -z +z or left right front back bottom top")
    return "xyz".index(q[1]), 1 if q[0] == "+" else -1


class Skin:
    """Points spread over the surface of a body, each with its area and outward normal, and the choice of regions among them."""
    def __init__(s, b, h, engine=None):
        m = b.mesh(h / 2, engine=engine); f = m.verts[m.tris].astype(float); n = np.cross(f[:, 1] - f[:, 0], f[:, 2] - f[:, 0]); a = np.linalg.norm(n, axis=1) / 2; k = a > 1e-9 * h * h; s.a = a[k]; s.m, s.h = m, h; T = b.tape(engine); e = max(1e-3 * h, 2e-6 * float(np.abs(m.verts).max()))
        def back(p, other):   # triangles cut across curved faces, and a vertex can overshoot an edge: go back to the surface
            q = np.concatenate([p] + [p + o * e for o in np.eye(3)] + [p - o * e for o in np.eye(3)]); d = T(q)[:, 0].astype(float).reshape(7, -1); g = ((d[1:4] - d[4:7]) / (2 * e)).T; l = np.linalg.norm(g, axis=1); g = np.where((l > .2)[:, None], g / np.maximum(l, 1e-9)[:, None], other); return p - g * np.clip(d[0] / np.maximum(l, .2), -.2 * h, .2 * h)[:, None], g
        s.p, s.n = back(f[k].mean(1), n[k] / (2 * s.a[:, None])); s.lo, s.hi = s.p.min(0), s.p.max(0); v = m.verts.astype(float); v = v[((v < s.lo) | (v > s.hi)).any(1)]
        if len(v): v = back(back(v, np.zeros(3))[0], np.zeros(3))[0]; s.lo, s.hi = np.minimum(s.lo, v.min(0)), np.maximum(s.hi, v.max(0))
    def pick(s, where):
        """Which points belong to `where`: see Study.fix"""
        if isinstance(where, str):
            i, up = side(where); e = up * (s.hi if up > 0 else s.lo)[i]; q = up * s.p[:, i]; to = up * s.n[:, i] > .7; tol = .02 * s.h + 1e-6 * (s.hi - s.lo).max(); far = float(q[to].max()) if to.any() else e; e = far if abs(far - e) < .1 * s.h else e; m = to & (q > e - .5 * s.h)
            if m.any():   # single points at thin edges can lie a little outside. The level of the side is where area begins to gather
                o = np.argsort(q[m]); x, c = q[m][o], np.concatenate([[0], np.cumsum(s.a[m][o])]); area = c[np.searchsorted(x, x + 2 * tol, "right")] - c[np.arange(len(x))]; k = np.where(area > .5 * area.max())[0][-1]; e = min(e, float(np.median(x[k:np.searchsorted(x, x[k] + 2 * tol, "right")]))) if area[k] > 4 * s.a[to & (np.abs(q - e) < tol)].sum() else e
            return to & (np.abs(q - e) < tol)
        if isinstance(where, Body): return where(s.p) <= 1e-4 * s.h
        if isinstance(where, Value): return np.abs(Body(where)(s.p)) < s._tol()
        if callable(where) and not hasattr(where, "wrapped"): return np.asarray(where(s.p), bool)
        if isinstance(where, (tuple, list)) and len(where) == 2 and isinstance(where[0], Body) and not isinstance(where[1], Body):
            from .cad import sources
            part, ids = where; ids = [ids] if isinstance(ids, (int, np.integer)) else list(ids); q = sources(part); src = q[0] if q and getattr(q[0], "faces", None) else None
            if src is None: raise ValueError("this body was not made from a STEP file or build123d object, so it has no numbered faces")
            if any(not 0 <= i < len(src.faces) for i in ids): raise ValueError(f"{src.name} has faces 0 to {len(src.faces) - 1}")
            t = np.concatenate([src.tris[src.faces[i][1]:src.faces[i][2]] for i in ids]); return np.abs(N.Source.mesh(src.verts, t, signed=False)(s.p)) < s._tol(src)
        if hasattr(where, "wrapped") or hasattr(where, "__iter__"):
            fs = list(where.faces()) if hasattr(where, "faces") else list(where)
            if all(hasattr(f, "wrapped") for f in fs) and fs:
                from .conform import _Face
                V, T, o = [], [], 0; size = float((s.hi - s.lo).max())
                for f in fs: v, t = f.tessellate(size / 4000, .1); V += [tuple(c) for c in v]; T += [tuple(i + o for i in c) for c in t]; o = len(V)
                return np.abs(N.Source.mesh(np.array(V), np.array(T), signed=False)(s.p)) < s._tol()
            r = np.zeros(len(s.p), bool)
            for f in fs: r |= s.pick(f)
            return r
        raise TypeError("a place is a CAD face, (part, face number), a body that encloses the surface, a side such as '-z', or a function of points")
    def _tol(s, src=None): return max(.01 * s.h, 6e-4 * float((s.hi - s.lo).max()))


def _name(w): return w if isinstance(w, str) else f"face {w[1]} of {w[0].name or 'the part'}" if isinstance(w, (tuple, list)) and len(w) == 2 and isinstance(w[0], Body) and not isinstance(w[1], Body) else (w.name or "a region") if isinstance(w, Body) else "a CAD face" if hasattr(w, "wrapped") else "a region"


def _auto(b, engine):
    """Cell size: two and a half cells through a typical wall, between 20 thousand and a million cells' worth of material."""
    m = b.mesh(engine=engine).measure(); v = max(m["volume"], 1e-12); return float(np.clip(2 * v / m["area"] / 2.5, (v / 1e6) ** (1 / 3), (v / 2e4) ** (1 / 3)))


class _Base:
    def __init__(s, part, mat, h, scale, engine):
        s.body = body(part); s.parts = [(None, material(mat))] if not isinstance(mat, (list, tuple)) else [(body(b), material(m)) for b, m in mat]; s.h, s.scale, s.engine = h, scale, engine; s.supports, s.loads, s._skin, s._grid = [], [], {}, {}
    @property
    def material(s): return s.parts[0][1]
    def _surface(s, h):
        if h not in s._skin: s._skin[h] = Skin(s.body, h, s.engine)
        return s._skin[h]
    def _pick(s, k, w):
        m = k.pick(w)
        if not m.any(): raise ValueError(f"no surface of the part lies in {_name(w)}; it may have been cut away")
        return m
    _cell, _slot = (1., 1., 1.), 0   # proportions of a cell; which of the solutions of a grid is this one's
    def _open(s, h, comps, matrices):
        k = s._surface(h); size = np.maximum(k.hi - k.lo, 1e-9); n = np.maximum(1, np.ceil(size / (h * np.asarray(s._cell)) - 1e-3)).astype(int); H = size / n; g = Grid(s.body.tape(s.engine), comps, k.lo, H, -(-n // 8)); g.materials(matrices)
        if len(s.parts) > 1 or s.scale is not None:
            c, _ = g.cells(); mat = np.zeros(len(c), "u2"); sc = None
            if len(s.parts) > 1:
                mat[:] = 65535
                for i, (b, _m) in enumerate(s.parts): mat[(mat == 65535) & (b(c) < .5 * h)] = i
                if (mat == 65535).any(): mat[mat == 65535] = len(s.parts) - 1
            if s.scale is not None: sc = np.maximum(Body(lift(s.scale), values=s.body.values)(c), 1e-6)
            g.assign(sc, mat)
        return k, g


class Study(_Base):
    """Elastic stress and deflection of a body. See fk.study."""
    # --- supports
    def fix(s, where, axes="xyz", move=None):
        """Hold a part of the surface. where: a build123d face or list of faces, (part, face number or numbers), a body that encloses the surface to hold, a side
        ("-z" or "bottom": all that ends the part there), or a function points -> mask. axes: directions that are held, "n" for sliding along the face.
        move: displacement (x, y, z) in mm that is imposed instead of zero."""
        if axes != "n" and (not axes or set(axes) - set("xyz")): raise ValueError(f"axes is made of the letters x, y and z, or 'n' for the direction of the surface, not {axes!r}")
        s.supports.append((where, axes, None if move is None else np.asarray(move, float), None)); s._grid.clear(); return s
    def spring(s, where, stiffness): """Elastic support: stiffness in N/mm for the whole region, in every direction."""; s.supports.append((where, "xyz", None, float(stiffness))); s._grid.clear(); return s
    # --- loads
    def load(s, where, force=None, pressure=None, moment=None, about=None, bearing=False):
        """Load on a part of the surface (see fix for `where`). force: total (x, y, z) in N, spread evenly over the area, or with bearing=True like a pin that presses into
        a hole. pressure: MPa, a number or a field, pushing into the surface. moment: total (x, y, z) in N mm, about the middle of the region or the point `about`."""
        if sum(v is not None for v in (force, pressure, moment)) != 1: raise ValueError("give one of force, pressure and moment")
        s.loads.append(("surface", where, force, pressure, moment, about, bearing)); return s
    def gravity(s, g=(0, 0, -9.81)): """Own weight, or any steady acceleration, in m/s2."""; s.loads.append(("gravity", np.asarray(g, float))); return s
    def spin(s, rpm, axis="z", about=(0, 0, 0)): """Forces of a steady rotation."""; s.loads.append(("spin", float(rpm), axis, np.asarray(about, float))); return s
    def heat(s, rise): """Thermal expansion: temperature rise in K, as a number or a field, such as fk.heat(...).solve().temperature - 20."""; s.loads.append(("heat", rise)); return s

    def _prepare(s, h):
        if h in s._grid: return s._grid[h]
        k, g = s._open(h, 3, [m.stiffness for _, m in s.parts]); held = np.zeros((6, 6)); mid = (k.lo + k.hi) / 2; R = float((k.hi - k.lo).max()) / 2; near = []
        if not s.supports: raise ValueError("the part is not held anywhere; call fix() first")
        for i, (w, axes, mv, st) in enumerate(s.supports):
            m = s._pick(k, w); p, a, n = k.p[m], k.a[m], k.n[m]; A = np.zeros((len(p), 6))
            if axes == "n": A[:] = np.stack([n[:, x] * n[:, y] for x, y in VOIGT], 1) * a[:, None]
            else: A[:, ["xyz".index(c) for c in axes]] = a[:, None]
            if st is not None: A *= st / a.sum()
            g.hold(p, A, n, i, st is not None); r = (p - mid) / R; J = np.zeros((len(p), 3, 6)); J[:, range(3), range(3)] = 1; J[:, 0, 4], J[:, 0, 5], J[:, 1, 3], J[:, 1, 5], J[:, 2, 3], J[:, 2, 4] = r[:, 2], -r[:, 1], -r[:, 2], r[:, 0], r[:, 1], -r[:, 0]
            T = np.empty((len(p), 3, 3)); 
            for q, (x, y) in enumerate(VOIGT): T[:, x, y] = T[:, y, x] = A[:, q]
            held += np.einsum("nia,nij,njb->ab", J, T, J) / A[:, :3].sum(); near.append(p)
        w, v = np.linalg.eigh(held)
        if w[0] < 1e-7:
            d = v[:, 0]; t, o = d[:3], d[3:]; way = ("turn about " if np.abs(o).max() > .5 * np.abs(t).max() else "move along ") + "xyz"[int(np.argmax(np.abs(o if np.abs(o).max() > .5 * np.abs(t).max() else t)))]
            raise ValueError(f"the part is not held completely: it can still {way}. Add a support or hold more axes")
        g.anchor(); g.build(); s._grid[h] = k, g, near; return s._grid[h]

    def _spread(s, l, p, a, n):
        """Forces of a surface load at points with their areas and normals, so that they add up to what was asked for"""
        _, w, force, pressure, moment, about, bearing = l
        if force is not None:
            F = np.asarray(force, float); q = a * np.maximum(-(n @ F), 0) if bearing else a
            if not q.sum() > 0: raise ValueError(f"no surface in {_name(w)} faces against the force, so nothing can bear it")
            return q[:, None] / q.sum() * F
        if pressure is not None: v = float(pressure) if isinstance(pressure, (int, float)) else Body(lift(pressure), values=s.body.values)(p); return -n * (a * v)[:, None]
        M = np.asarray(moment, float); c = (p * a[:, None]).sum(0) / a.sum() if about is None else np.asarray(about, float); r = p - c; I = np.einsum("n,nab->ab", a, (r * r).sum(1)[:, None, None] * np.eye(3) - r[:, :, None] * r[:, None, :])
        if np.linalg.cond(I) > 1e10: raise ValueError(f"{_name(w)} is too small or too thin to carry a moment")
        return np.cross(np.linalg.solve(I, M), r) * a[:, None]
    def _rhs(s, k, g):
        g.clear(); total = np.zeros(6); touched = []; dens = [m.density * 1e-6 for _, m in s.parts]; rise = None
        for l in s.loads:
            if l[0] == "surface":
                m = s._pick(k, l[1]); p = k.p[m]; f = s._spread(l, p, k.a[m], k.n[m])
                g.push(p, f); total += np.concatenate([f.sum(0), np.cross(p, f).sum(0)]); touched.append(p)
            elif l[0] == "gravity": f = np.zeros((3, 4)); f[:, 0] = l[1]; g.fill(force=f, density=dens)
            elif l[0] == "spin":
                a = {"x": (1, 0, 0), "y": (0, 1, 0), "z": (0, 0, 1)}.get(l[2], l[2]) if isinstance(l[2], str) else l[2]; a = np.asarray(a, float); a = a / np.linalg.norm(a); w = l[1] * 2 * math.pi / 60; Q = (np.eye(3) - np.outer(a, a)) * w * w * 1e-3; g.fill(force=np.c_[-Q @ l[3], Q], density=dens)
            else:
                c, _ = g.cells(); v = np.full(len(c), float(l[1])) if isinstance(l[1], (int, float)) else Body(lift(l[1]), values=s.body.values)(c); rise = v if rise is None else rise + v
                for i, (_, m) in enumerate(s.parts):   # each material expands by its own amount
                    pick = np.ones(len(c)) if len(s.parts) == 1 else np.array(s._which(c, i), float); g.fill(eigen=np.array([1, 1, 1, 0, 0, 0]) * m.expansion, amount=v * pick)
        for i, (_, _, mv, _) in enumerate(s.supports):
            if mv is not None: g.move(i, np.c_[mv, np.zeros((3, 3))])
        if not s.loads and all(q[2] is None for q in s.supports): raise ValueError("there is no load; call load(), gravity(), spin() or heat()")
        return total, touched
    def _which(s, c, i):
        free = np.ones(len(c), bool)
        for j, (b, _) in enumerate(s.parts):
            hit = free & (b(c) < .5 * (s.h or 1)) if j < len(s.parts) - 1 else free
            if j == i: return hit
            free &= ~hit
    def _solve(s, h, tol):
        k, g, near = s._prepare(h)
        for again in (False, True):
            total, touched = s._rhs(k, g)
            try: g.solve(s._slot, tol); break
            except N.FieldkitError:
                if again: raise
                L.fk_fem_thin(D(2)); g.build(); L.fk_fem_thin(D(.6))   # springs alone at the supports: a little softer, but always solvable
        for l, p in zip([l for l in s.loads if l[0] == "surface"], touched):
            if not np.isfinite(g.eval(s._slot, p)[0]).any(): raise ValueError(f"the load on {_name(l[1])} acts on a loose piece that no support holds: the part is not connected there")
        return k, g, near, total, touched
    def solve(s, h=None, check=True, tol=1e-4):
        """h: cell size in mm (default: about 2.5 cells through a typical wall). check: also solve on cells 1.5 times as large and report how much the answers differ."""
        h = float(h or s.h or _auto(s.body, s.engine)); r = Result(s, h, *s._solve(h, tol))
        if check:
            try: c = Result(s, 1.5 * h, *s._solve(1.5 * h, tol)); r.error = {q: abs(getattr(r, q) - getattr(c, q)) / max(abs(getattr(r, q)), 1e-30) for q in ("max_stress", "deflection")}; r.growth = r.max_stress / max(c.max_stress, 1e-30) - 1
            except (ValueError, N.FieldkitError): pass
        return r
    def export(s, path, h=None, quadratic=True, mesh=None):
        """Writes the whole case for CalculiX or Abaqus (.inp): elements, supports, loads and material, to check a result with another program. h: element size in mm; mesh: one from fk.fea_mesh. Returns the mesh."""
        from .tets import export; return export(s, path, h, quadratic, mesh)


class _Fields:
    """Shared by results: values at points, and fields sampled on a grid"""
    def _sample(s, f, comps, name, step=None):
        """f(points) -> (n, comps), as a field. Outside the material the nearest values go on."""
        from .source import volume
        k, g = s.skin, s.grid; e = np.maximum(k.hi - k.lo, 1e-9); q = float(step or s.h); q = max(q, (float(np.prod(e)) / 3e6) ** (1 / 3)); n = np.maximum(np.ceil(e / q).astype(int), 1) + 1; b = np.array([k.lo - (n * q - e) / 2, k.hi + (n * q - e) / 2]); ax = [b[0][i] + (np.arange(n[i]) + .5) * q for i in range(3)]; p = np.stack(np.meshgrid(*ax, indexing="ij"), -1).transpose(2, 1, 0, 3).reshape(-1, 3)
        near = s.study.body.tape(s.study.engine)(p)[:, 0] < 1.8 * q; v = np.zeros((len(p), comps), "f4"); known = np.zeros(len(p), "u1"); u = f(p[near]); ok = np.isfinite(u).all(1); i = np.where(near)[0][ok]; v[i] = u[ok]; known[i] = 1; v = np.ascontiguousarray(v); d = n.astype("i4"); L.fk_fill(N.ptr(d), comps, N.ptr(v), N.ptr(known)); r = volume(v.reshape(n[2], n[1], n[0], comps), b[0], b[1], name, bits=[13] * comps, sure=known.reshape(n[2], n[1], n[0]) > 0); return r[0] if comps == 1 else vector(*r)


class Result(_Fields):
    """What a study found. stress and displacement are fields; numbers are in MPa and mm."""
    def __init__(s, study, h, skin, grid, near, total, touched):
        s.study, s.h, s.skin, s.grid, s.info = study, h, skin, grid, grid.info; s.error, s.growth = {}, None; s._cache = {}; u, S = s._at(skin.p); vm = von_mises(S); s.surface = {"points": skin.p, "displacement": u, "stress": vm}
        ok = np.isfinite(vm); s._vm = np.where(ok, vm, 0); d = np.where(ok, np.linalg.norm(np.nan_to_num(u), axis=1), 0); i = int(np.argmax(d)); s.deflection, s.deflection_at = float(d[i]), skin.p[i].tolist()
        i = int(np.argmax(s._vm)); s.max_stress, s.max_stress_at = float(s._vm[i]), skin.p[i].tolist()
        from scipy.spatial import cKDTree
        away = cKDTree(np.concatenate(near + touched)).query(skin.p, distance_upper_bound=2.5 * h, workers=-1)[0] > 2 * h; away &= ok; j = int(np.argmax(np.where(away, s._vm, -1))) if away.any() else i; s.free_stress, s.free_stress_at = float(s._vm[j]), skin.p[j].tolist()
        o = np.argsort(s._vm); c = np.cumsum(skin.a[o]); s.p99 = float(s._vm[o][min(len(o) - 1, int(np.searchsorted(c, .99 * c[-1])))]); s.energy = grid.work(study._slot) / 2; s.applied = total
        s.reactions = list(grid.reactions([None if q[2] is None else np.c_[q[2], np.zeros((3, 3))] for q in study.supports], near, study._slot)); s.mass = (s.info["volume"] - s.info["loose_volume"]) * study.material.density * 1e-3 if len(study.parts) == 1 else s._mass()
        a = [m.strength for _, m in study.parts]; s.safety = min(a) / s.max_stress if all(a) and s.max_stress > 0 else None
    def _mass(s): c, f = s.grid.cells(); return float(sum((f * s.study._which(c, i)).sum() * m.density for i, (_, m) in enumerate(s.study.parts)) * np.prod(s.grid.h) * 1e-3)
    def _thermal(s, p):
        t = np.zeros(len(p))
        for l in s.study.loads:
            if l[0] == "heat": t += float(l[1]) if isinstance(l[1], (int, float)) else Body(lift(l[1]), values=s.study.body.values)(p)
        return t
    def _at(s, p):
        q = s.study; u, e = s.grid.eval(q._slot, p)[0], s.grid.strain(q._slot, p); hot = any(l[0] == "heat" for l in q.loads); T = s._thermal(p) if hot else None; S = np.empty_like(e)
        for i, (_, m) in enumerate(q.parts):
            k = slice(None) if len(q.parts) == 1 else q._which(p, i); x = e[k] - (T[k][:, None] * m.expansion * np.array([1, 1, 1, 0, 0, 0]) if hot else 0); S[k] = x @ m.stiffness
        if q.scale is not None: S *= np.maximum(Body(lift(q.scale), values=q.body.values)(p), 1e-6)[:, None]
        return u, S
    def at(s, points):
        """Values at points: {"displacement", "stress" (xx yy zz yz xz xy), "von_mises"}; NaN outside the material."""
        p = np.asarray(points, float).reshape(-1, 3); u, S = s._at(p); return {"displacement": u, "stress": S, "von_mises": von_mises(S)}
    def principal(s, points):
        """Directions of the strongest tension or compression at points, for fibres that follow the load: fk.fibres(part, along=result.principal). NaN outside the material."""
        p = np.asarray(points, float).reshape(-1, 3); S = s._at(p)[1]; ok = np.isfinite(S).all(1); T = np.zeros((len(p), 3, 3))
        for k, (i, j) in enumerate(VOIGT): T[:, i, j] = T[:, j, i] = np.where(ok, S[:, k], 0)
        w, v = np.linalg.eigh(T); d = v[np.arange(len(p)), :, np.abs(w).argmax(1)]; d[~ok] = np.nan; return d
    @property
    def stress(s):
        """Von Mises stress as a field"""
        if "stress" not in s._cache: s._cache["stress"] = s._sample(lambda p: von_mises(s._at(p)[1])[:, None], 1, "stress")
        return s._cache["stress"]
    @property
    def displacement(s):
        """Displacement as a vector field"""
        if "u" not in s._cache: s._cache["u"] = s._sample(lambda p: s._at(p)[0], 3, "displacement", 2 * s.h)
        return s._cache["u"]
    def deformed(s, times=None, top=None):
        """The body coloured by stress, with its displacement drawn `times` larger (default: 6 % of the size of the part). times can be a parameter. top: stress of the hottest colour."""
        size = float((s.skin.hi - s.skin.lo).max()); times = .06 * size / max(s.deflection, 1e-30) if times is None else times; t = stress_colour(s.stress / float(top or max(s.p99 * 1.25, 1e-9))); b = s.study.body.color(t)
        if isinstance(times, (int, float)) and times == 0: return b
        w = float(times) if isinstance(times, (int, float)) else float(G.param_info(times.node).get("max", 1e9)); return b.warp(s.displacement * times, w * s.deflection * 1.02)
    def preview(s, path=None, times=None, views=("iso", "front", "top", "right"), size=480, top=None, cut=None):
        """PNG with the stress as colour, grey (none) over orange to dark red (`top`, default a little above the 99 % value), and the displacement enlarged."""
        b = s.deformed(times, top); im = b.preview(None, views, size, cut=cut); from PIL import ImageDraw
        from .preview import _font; n = f"stress 0 to {float(top or s.p99 * 1.25):.3g} MPa, highest {s.max_stress:.3g} MPa    deflection {s.deflection:.3g} mm" + ("" if times == 0 else f", drawn {.06 * float((s.skin.hi - s.skin.lo).max()) / max(s.deflection, 1e-30) if times is None else float(times):.3g} x"); ImageDraw.Draw(im).text((im.width - 10, im.height - 18), n, (28, 30, 34), _font(13), "ra")
        if path: im.save(path)
        return im
    def summary(s):
        """Everything worth knowing as a dictionary of plain numbers and texts"""
        r = {"max_stress": s.max_stress, "max_stress_at": s.max_stress_at, "max_stress_away_from_supports_and_loads": s.free_stress, "stress_p99": s.p99, "deflection": s.deflection, "deflection_at": s.deflection_at, "safety": s.safety, "mass_g": s.mass, "reactions": [list(map(float, v)) for v in s.reactions], "error": s.error, "cell": s.h, "cells": s.info["cells"], "notes": s.notes}; return r
    @property
    def notes(s):
        n = []; b = s.study.body
        if s.growth is not None and s.growth > .12: n.append(f"the highest stress is still growing with resolution ({s.growth:+.0%}). A sharp inside corner or the rim of a support has no finite stress in this theory: judge by stress_p99, or add a fillet and use smaller cells")
        elif s.error.get("max_stress", 0) > .12: n.append("the highest stress is not settled; use smaller cells (h)")
        if s.error.get("deflection", 0) > .05: n.append("the deflection is not settled; use smaller cells (h)")
        if s.info["loose"]: n.append(f"{s.info['loose']} loose pieces ({s.info['loose_volume']:.3g} mm3) are not connected to a support and were left out")
        if s.deflection > .05 * float((s.skin.hi - s.skin.lo).max()): n.append("the deflection is large, so a theory for small deflections is only a rough guide")
        if s.safety is not None and s.safety < 1: n.append("the material yields: the part fails, and stresses above the strength are not real")
        return n
    def __repr__(s): return f"<{s.study.material.name}: stress up to {s.max_stress:.4g} MPa at ({', '.join(f'{v:.4g}' for v in s.max_stress_at)}), 99 % below {s.p99:.4g}" + (f", {s.free_stress:.4g} away from supports and loads" if s.free_stress < .9 * s.max_stress else "") + f"; deflection {s.deflection:.4g} mm" + (f"; safety {s.safety:.3g}" if s.safety else "") + (f"; settled within {s.error['max_stress']:.0%} and {s.error['deflection']:.0%}" if s.error else "") + f"; {s.info['cells']:,} cells of {s.h:.3g} mm>" + "".join(f"\n  note: {n}" for n in s.notes)


def study(part, material="AlSi10Mg", h=None, scale=None, engine=None):
    """Elastic stress study of a body.

    material   name (see fk.MATERIALS), fk.Material(...), or a list of (region body, material); the last one also takes what is left over
    h          cell size in mm. A wall or strut needs about 2 cells for its stiffness and 4 for its peak stress.
    scale      number or field that multiplies the stiffness, for graded material"""
    return Study(part, material, h, scale, engine)


class Heat(_Base):
    """Steady heat conduction in a body. See fk.heat."""
    def hold(s, where, temperature): """Surface kept at a temperature (see Study.fix for `where`)."""; s.supports.append((where, "T", float(temperature), None)); s._grid.clear(); return s
    def cool(s, where, coefficient, ambient=20.): """Heat goes to air or liquid at `ambient`: coefficient in W/m2 K, about 5 to 25 for still air, 50 to 250 for a fan, 500 to 10000 for water."""; s.supports.append((where, "h", float(ambient), float(coefficient) * 1e-6)); s._grid.clear(); return s
    def load(s, where, power): """Heat that enters through a part of the surface, in W."""; s.loads.append((where, float(power))); return s
    def source(s, power): """Heat made inside the material, in W for the whole part."""; s.loads.append((None, float(power))); return s
    def solve(s, h=None, tol=1e-4):
        h = float(h or s.h or _auto(s.body, s.engine)); bad = [m.name for _, m in s.parts if not m.k]
        if bad: raise ValueError(f"{bad[0]} has no heat conduction; give it with .but(k=...)")
        if not s.supports: raise ValueError("no surface has a temperature; call hold() or cool()")
        k, g = s._open(h, 1, [np.eye(3) * m.k * 1e-3 for _, m in s.parts]); base = min(q[2] for q in s.supports)
        for i, (w, kind, T, c) in enumerate(s.supports): m = s._pick(k, w); A = np.zeros((m.sum(), 6)); A[:, 0] = k.a[m] * (c if kind == "h" else 1); g.hold(k.p[m], A, k.n[m], i, kind == "h")
        g.anchor(); g.build(); g.clear()
        for i, q in enumerate(s.supports): g.move(i, [[q[2] - base, 0, 0, 0]])
        for w, W in s.loads:
            if w is None: g.fill(force=[[W / (g.info["volume"] - g.info["loose_volume"]), 0, 0, 0]])
            else: m = s._pick(k, w); a = k.a[m]; g.push(k.p[m], a[:, None] / a.sum() * W)
        g.solve(0, tol); return HeatResult(s, h, k, g, base)


class HeatResult(_Fields):
    """temperature is a field; hottest and coldest are values on the surface in the unit of the given temperatures"""
    def __init__(s, study, h, skin, grid, base):
        s.study, s.h, s.skin, s.grid, s.base, s.info = study, h, skin, grid, base, grid.info; t = s.at(skin.p); i, j = int(np.nanargmax(t)), int(np.nanargmin(t)); s.hottest, s.hottest_at, s.coldest, s.coldest_at = float(t[i]), skin.p[i].tolist(), float(t[j]), skin.p[j].tolist(); s._cache = {}
        s.flows = [float(-v[0]) for v in grid.reactions([[[q[2] - base, 0, 0, 0]] for q in study.supports], [skin.p[study._pick(skin, q[0])] for q in study.supports])]   # W that leave through each support
    def at(s, points): """Temperatures at points; NaN outside the material."""; return s.grid.eval(0, points)[0][:, 0] + s.base
    @property
    def temperature(s):
        if "t" not in s._cache: s._cache["t"] = s._sample(lambda p: s.at(p)[:, None], 1, "temperature")
        return s._cache["t"]
    def preview(s, path=None, **k): return s.study.body.preview(path, field=s.temperature, range=(s.coldest, max(s.hottest, s.coldest + 1e-6)), **k)
    def __repr__(s): return f"<{s.study.material.name}: {s.coldest:.4g} to {s.hottest:.4g} degrees, hottest at ({', '.join(f'{v:.4g}' for v in s.hottest_at)}); heat out {', '.join(f'{v:.4g} W' for v in s.flows)}; {s.info['cells']:,} cells of {s.h:.3g} mm>"


def heat(part, material="AlSi10Mg", h=None, scale=None, engine=None):
    """Steady temperatures in a body: heat(part, "AlSi10Mg").hold("-z", 20).load("+z", power=15).solve()"""
    return Heat(part, material, h, scale, engine)


class Effective:
    """Stiffness of a lattice as if it were solid material. matrix: 6 x 6 in MPa (xx yy zz yz xz xy). E, G, nu: along the axes. fill: share of the volume."""
    def __init__(s, matrix, fill, base, k=None):
        s.matrix, s.fill, s.base, s.k = matrix, fill, base, k; w, v = np.linalg.eigh(matrix); s.soft = bool(w[0] < 1e-6 * w[-1]); Q = v @ np.diag(1 / np.maximum(w, 1e-12 * w[-1])) @ v.T; s.compliance = Q; s.E = 1 / np.diag(Q)[:3]; s.G = 1 / np.diag(Q)[3:]; s.nu = {"xy": -Q[1, 0] / Q[0, 0], "xz": -Q[2, 0] / Q[0, 0], "yz": -Q[2, 1] / Q[1, 1]}
    def along(s, direction):
        """Stiffness (Young's modulus) in any direction"""
        n = np.asarray(direction, float); n = n / np.linalg.norm(n); v = np.array([n[0] ** 2, n[1] ** 2, n[2] ** 2, n[1] * n[2], n[0] * n[2], n[0] * n[1]]); return float(1 / (v @ s.compliance @ v))
    @property
    def anisotropy(s): """1: the same in all directions (Zener's ratio, for cubic cells)"""; A = s.matrix; return float(2 * A[3:, 3:].diagonal().mean() / (A.diagonal()[:3].mean() - (A[0, 1] + A[0, 2] + A[1, 2]) / 3))
    def material(s, name=None): """As a Material for fk.study, which can then treat a finely latticed part as solid. Its stresses are averages over cells, not those in the struts."""; return Material(name or f"lattice of {s.base.name}", float(np.mean(s.E)), .3, s.base.density * s.fill, None, s.k, s.base.expansion, tuple(map(float, s.matrix.ravel())))
    def __repr__(s): return f"<lattice of {s.base.name}, {s.fill:.1%} full: E {', '.join(f'{v:.4g}' for v in s.E)} MPa ({s.E.mean() / s.base.E:.2%} of solid), G {', '.join(f'{v:.4g}' for v in s.G)}, nu {s.nu['xy']:.3f}, anisotropy {s.anisotropy:.3g}>"


def effective(lattice, cell, material="AlSi10Mg", n=32, engine=None):
    """Effective stiffness (and heat conduction) of a lattice that repeats with `cell`: a number or (x, y, z) in mm.

    lattice   an endless lattice, such as fk.gyroid(8, 0.8)
    n         grid cells along each side of the unit cell: 16, 32, 64 or 128. 16 is usually within 2 %, 32 within 1 %."""
    b, m = body(lattice), globals()["material"](material); cell = np.broadcast_to(np.asarray(cell, float), 3).astype(float)
    if n not in (8, 16, 32, 64, 128): raise ValueError("n has to be 8, 16, 32, 64 or 128")
    q = np.random.default_rng(0).uniform(-.5, .5, (400, 3)) * cell; d = b(q, engine); off = max(float(np.abs(b(q + np.eye(3)[i] * cell[i], engine) - d).max()) for i in range(3))
    if off > 1e-2 * cell.max(): raise ValueError(f"this body does not repeat with a cell of {' x '.join(f'{c:g}' for c in cell)} mm")
    def run(comps, mats):
        k = 6 if comps == 3 else 3; g = Grid(b.tape(engine), comps, -cell / 2, cell / n, [n // 8] * 3, (1, 1, 1)); g.materials(mats); g.build(); e = np.eye(k)
        for i in range(k): g.clear(); g.fill(eigen=-e[i]); g.solve(i, 3e-4)
        A = np.zeros((k, k))
        for i in range(k):
            for j in range(i, k): A[i, j] = A[j, i] = g.energy(i, e[i], j, e[j]).sum() / np.prod(cell)
        return A, g.info["volume"] / float(np.prod(cell))
    A, fill = run(3, [m.stiffness]); K = None if not m.k else float(np.trace(run(1, [np.eye(3) * m.k])[0]) / 3); return Effective(A, fill, m, K)
