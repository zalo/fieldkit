"""One function for 27 lattices, each in four modes.

    part = shell | (fk.make_lattice("gyroid", 8, .8, "thin") & part)      # kind, cell, size, mode
    pads = fk.make_lattice("octet", 10, 1.2)                              # struts 1.2 mm thick
    for kind in fk.LATTICES: print(kind, fk.LATTICES[kind].what)

Every kind has one surface, and the modes say what is material: `solid` one side of it, `inverse` the other side, `thin` a wall along it, `twin` all but that wall."""
import functools, math
from typing import NamedTuple
import numpy as np
from . import graph as G
from .graph import lift, op, pos, sqrt, maximum, minimum, norm, vector, where, cos, sin, Function
from .body import Body, num
from .conform import CellMap
from .lattice import PI2, tpms, strut_lattice, _space, _thickness

MODES = ("solid", "inverse", "thin", "twin")


class Kind(NamedTuple):
    """family: sheet, noise, beam, sphere, honeycomb or foam;  usual: the mode in which it is mostly used;  size: default size in cells (None: has none);  wall: default wall of thin and twin in cells
    period: size of the repeating box in cells;  what: the shape in words;  same: another kind with the same shape
    up: how the cell stands when the usual mode prints best in filament without supports: flat, edge, corner or side (None: it does not)
    fdm: the largest cell tried that prints that way, in mm (5 or 10); see docs/printing.md"""
    family: str; usual: str; size: float; wall: float; period: tuple; what: str; same: str = None; up: str = None; fdm: float = 0.


_1, _3 = (1., 1., 1.), (1., 3 ** .5, 1.)
_sheet = lambda what, wall=.1: Kind("sheet", "thin", None, wall, _1, what)
_beam = lambda what, same=None: Kind("beam", "solid", .15, .05, _1, what, same)
_wall = lambda family, what, size, period=_1: Kind(family, "solid", size, size * .3, period, what)
LATTICES = {
    "gyroid": _sheet("Schoen's gyroid"), "schwarz": _sheet("Schwarz P"), "diamond": _sheet("Schwarz D; struts along a diamond lattice are strut_lattice('diamond')"), "lidinoid": _sheet("Lidin's surface", .06),
    "split_p": _sheet("Split P"), "neovius": _sheet("Neovius' surface"), "iwp": _sheet("Schoen's I-WP"),
    "spinoidal": Kind("noise", "solid", None, .1, (6., 6., 6.), "zero level of 36 waves of one length in random directions; repeats after 6 cells"),
    "cubic": _beam("edges of the cube"), "bcc": _beam("corners to the middle"), "fcc": _beam("corners to the middles of the faces"), "octet": _beam("fcc, and the octahedron between the middles of the faces"),
    "kelvin": _beam("edges of truncated octahedra that fill space"), "truncated_octahedral": _beam("the same network as kelvin", "kelvin"), "truncated_cubic": _beam("edges of truncated cubes, eight equal sides on each face"),
    "fluorite": _beam("bonds of CaF2: corners and middles of the faces to the middles of the eight small cubes"), "isotruss": _beam("bcc, cubic, and a second cubic through the middle"), "reentrant": _beam("columns linked by struts that lean back; gets wider when pulled along z"),
    "weaire_phelan": _beam("edges of the foam of Weaire and Phelan, with flat walls: cells of 12 and 14 sides, eight to a period, which is `cell`")._replace(size=.075, wall=.025),
    "cubic_double": _beam("two cubic networks, half a cell apart, that do not touch"),
    "cubic_sphere": Kind("sphere", "solid", 1.1, .08, _1, "a ball in every cell, larger than the cell, so that neighbours merge"),
    "hexagonal_honeycomb": _wall("honeycomb", "hexagonal tubes; cell: between opposite walls", .1, _3), "square_honeycomb": _wall("honeycomb", "square tubes", .1), "triangular_honeycomb": _wall("honeycomb", "triangular tubes; cell: side of a triangle", .1, _3),
    "square_reinforced_honeycomb": _wall("honeycomb", "square tubes with both diagonals", .07), "cubic_foam": _wall("foam", "closed boxes: walls in the three planes of the cube's faces", .08), "bcc_foam": _wall("foam", "closed tetrahedra: walls in the six planes through opposite edges of the cube", .05)}
for _up, _fdm, _k in (("flat", 10.0, "gyroid schwarz diamond split_p neovius octet kelvin truncated_octahedral truncated_cubic cubic_sphere hexagonal_honeycomb square_honeycomb triangular_honeycomb square_reinforced_honeycomb bcc_foam"), ("flat", 5.0, "weaire_phelan lidinoid iwp cubic cubic_double"), ("edge", 10.0, "bcc fluorite isotruss cubic_foam"), ("corner", 10.0, "fcc"), ("side", 10.0, "reentrant")):   # judged layer by layer, see docs/printing.md; tests/test_lattice_suite.py repeats it
    for _n in _k.split(): LATTICES[_n] = LATTICES[_n]._replace(up=_up, fdm=_fdm)
# walls that are whole planes: how often they come per cell along x, y and z
PLANES = {"square_honeycomb": [(1, 0, 0), (0, 1, 0)], "square_reinforced_honeycomb": [(1, 0, 0), (0, 1, 0), (1, 1, 0), (1, -1, 0)], "triangular_honeycomb": [(0, 2, 0), (1, 1, 0), (1, -1, 0)],
          "cubic_foam": [(1, 0, 0), (0, 1, 0), (0, 0, 1)], "bcc_foam": [(1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1)]}


class _Cells:
    """Positions counted in cells, and lengths there, for every form that `cell` can have. box: the repeating box for a cell of size 1"""
    def __init__(s, cell, space, box=_1):
        s.J = s.map = None
        if isinstance(cell, CellMap):
            if space is not None: raise ValueError("a cell map already says where the cells are; leave out space")
            s.map = cell; s.uvw, s.L = cell.uvw, list(cell.size)
        else:
            two = isinstance(cell, (tuple, list)); s.L = [lift(c) for c in cell] if two else [lift(cell) * b for b in box]; q = _space(space); s.uvw = q / vector(*s.L) if two or box != _1 else q / lift(cell)
            if space is not None or not two and not num(cell) and not (cell.node.op == "constant"): s.J = [G.gradient(c) for c in s.uvw]; s.L = [1 / maximum(norm(j), 1e-6) for j in s.J]
    def slope(s, g):
        """Length of the gradient in space of a function whose gradient per cell is g"""
        if s.map is not None: return s.map.slope(vector(g))
        return norm(s.J[0] * g[0] + s.J[1] * g[1] + s.J[2] * g[2]) if s.J else norm(vector(*[lift(a) / l for a, l in zip(g, s.L)]))


# --- noise like a mixture that separates: many waves of one length, as in Kumar et al., npj Comput. Mater. 6:73 (2020)
@functools.cache
def _waves(period=(6, 6, 6), seed=0, n=36):
    """Named function: value and gradient at a position in cells. All waves fit into the period, so the noise repeats."""
    r = np.random.default_rng(int(seed)); P = np.array(period); m = np.stack(np.meshgrid(*[np.arange(-math.ceil(1.3 * p), math.ceil(1.3 * p) + 1) for p in P], indexing="ij"), -1).reshape(-1, 3); m = m[[tuple(a) > (0, 0, 0) for a in m]]; k = m / P; off = np.abs(np.linalg.norm(k, axis=1) - 1)
    k = k[off <= max(.04, np.sort(off)[min(n, len(off)) - 1])]; u = k / np.linalg.norm(k, axis=1)[:, None]; i = [int(r.integers(len(k)))]; near = np.abs(u @ u[i[0]])   # directions spread as evenly as the period allows
    while len(i) < min(n, len(k)) // 3 * 3: near[i] = 2; i.append(int(np.argmin(near))); near = np.maximum(near, np.abs(u @ u[i[-1]]))
    k, f = k[i], r.random(len(i)); amp = (2 / len(i)) ** .5; v, g = lift(0.), lift((0., 0., 0.))
    for j in range(0, len(i), 3): M = np.eye(4); M[:3, :3], M[:3, 3] = k[j:j + 3], f[j:j + 3]; T = np.eye(4); T[:3, :3] = k[j:j + 3].T; a = op("matvecmultiplication", M.tolist(), pos) * PI2; c = cos(a); v = v + (c.x + c.y + c.z); g = g + op("matvecmultiplication", T.tolist(), sin(a))
    return Function("spinoidal", [("pos", G.V, None)], {"value": v * amp, "gradient": g * (-PI2 * amp)}, "Sum of waves of one length for a position in cells")
NOISE = 4.5, 2.   # as FIT in lattice.py: distance = atan(a x) / a, x = value / length of the gradient, and the shortest gradient that is believed


def _period(cell):
    """Cells after which the noise repeats: 6, or what fits a direction in which a cell map is closed"""
    if not isinstance(cell, CellMap) or cell.count is None: return 6, 6, 6
    return tuple(next((d for d in range(6, int(n) + 1) if n % d == 0), int(n)) if c else 6 for n, c in zip(cell.count, cell.closed))


def _distance(kind, cell, space, seed, half):
    """Distance to the surface of the solid, not cut to a cell map. half: how far that lies from the middle of the walls, the axes of the struts, the centres of the balls or the middle surface"""
    k = LATTICES[kind]; free = cell.unclipped() if isinstance(cell, CellMap) else cell
    if k.family == "sheet": return tpms(kind, free, solid=half, space=space).field
    if k.family == "beam": return strut_lattice(k.same or kind, free, half, space=space).field   # a cell map needs the radius, to split struts where it bends
    c = _Cells(free, space, k.period if k.family == "honeycomb" else _1); q = c.uvw
    if k.family == "sphere": return norm((q - G.floor(q) - .5) * vector(*c.L)) - half
    if k.family == "noise": r = _waves(_period(cell), seed)(q); (a, low), g = NOISE, r["gradient"]; n = maximum(norm(g), low); return G.atan(r["value"] / n * a) / a * (n / maximum(c.slope(tuple(g)), low / maximum(c.L[0], maximum(c.L[1], c.L[2])))) - half
    if kind == "hexagonal_honeycomb":   # as fk.honeycomb, but with even walls in stretched cells too: two rows of centres, and six walls around each
        r = []
        for o in (0., .5): a, b = (x - o - G.round_(x - o) for x in (q.x, q.y)); r.append(minimum((.5 - abs(a)) / maximum(c.slope([1., 0., 0.]), 1e-6), (.5 - abs(a) * .5 - abs(b) * 1.5) / maximum(c.slope([.5, where(a * b < 0, -1.5, 1.5), 0.]), 1e-6)))
        return maximum(*r) - half
    d = None
    for n in PLANES[kind]:
        p = None
        for x, w in zip(q, n): p = p if not w else x * float(w) if p is None else p + x * float(w)
        e = abs(p - G.round_(p)) / maximum(c.slope([float(w) for w in n]), 1e-6); d = e if d is None else minimum(d, e)
    return d - half


@functools.cache
def _samples(kind, shape):
    """Sorted distances in one period, for cells of the given proportions"""
    k = LATTICES[kind]; n = 80; b = np.array(k.period if shape == 1. else (6., 6., 6.) if k.family == "noise" else _1) * shape; g = (np.stack(np.meshgrid(*[np.arange(n)] * 3, indexing="ij"), -1).reshape(-1, 3) + np.random.default_rng(0).random((n ** 3, 3))) / n
    return np.sort(Body(_distance(kind, shape, None, 0, 0.))(g * b))


def _named(kind):
    k = "_".join(str(kind).lower().replace("-", " ").replace("_", " ").split())
    for end in ("", "_tpms", "_beam", "_cell_beam", "_noise"):
        if end and k.endswith(end) and k[:-len(end)] in LATTICES: return k[:-len(end)]
    if k not in LATTICES: raise ValueError(f"unknown lattice {kind!r}; choose from {', '.join(LATTICES)}")
    return k


def make_lattice(kind="gyroid", cell=10., size=None, mode="solid", wall=None, density=None, space=None, seed=0):
    """A lattice that fills all of space, to be intersected with a part. LATTICES lists the 27 kinds with their family, usual mode and shape.

    cell     size of the repeating cell: a number, (x, y, z), a parameter, a field, or a cell map (cells_on, cells_between)
    size     in mm, a number, parameter or field: diameter of struts and balls, thickness of the walls of honeycombs and foams. Minimal surfaces and noise have no size of their own: for them it is the
             thickness of the wall in the modes thin and twin, and in solid and inverse it has to be left out
    mode     solid     the struts, walls or balls; for minimal surfaces and noise one side of the surface, half of space
             inverse   everything else, exactly
             thin      a wall centred on the surface of the solid: hollow struts, double walls, or the usual sheet of a minimal surface
             twin      everything but that wall: the spaces on both sides of it
    wall     thickness of the wall in thin and twin; half of it lies on each side of the surface
    density  instead of a size: the fraction of space that is filled, 0..1. In thin and twin it sets the wall, and without a size both together. With a cell map or a field as cell it is met on average only
    space    a mapping of positions such as fk.cylindrical(24, 10);  seed: another noise"""
    kind = _named(kind); k = LATTICES[kind]; thin = mode in ("thin", "twin"); flat = k.size is None
    if mode not in MODES: raise ValueError(f"mode is one of {', '.join(MODES)}, not {mode!r}")
    if flat and size is not None:
        if not thin: raise ValueError(f"{kind} has no size as {mode}: use density= to move the surface, or mode='thin' for a wall of that thickness")
        if wall is not None: raise ValueError(f"for {kind} size and wall mean the same; give one of them")
        size, wall = None, size
    if wall is not None and not thin: raise ValueError("wall belongs to the modes thin and twin; the thickness of struts and walls is size")
    if density is not None and (wall is not None if thin else size is not None): raise ValueError("choose one of density and " + ("wall" if thin else "size"))
    if any(num(v) and not v > 0 for v in (size, wall)): raise ValueError("size and wall have to be larger than 0")
    many = isinstance(cell, (tuple, list))
    if num(cell): one = cell
    elif isinstance(cell, CellMap): L = cell.size; one = maximum(L.x, maximum(L.y, L.z)) if k.family == "sphere" else G.power(L.x * L.y * L.z, 1 / 3)
    elif many: one = float(max(cell) if k.family == "sphere" else np.prod([float(c) for c in cell]) ** (1 / 3))
    else: one = cell
    shift = 0. if flat else None
    if density is not None and not num(density):
        if k.family != "sheet" or not thin: raise ValueError("a density that varies is possible for the walls of minimal surfaces (thin and twin) only; let size vary instead")
        wall = _thickness(kind, density if mode == "thin" else 1 - lift(density)) * one
    elif density is not None:
        if not 0 < float(density) < 1: raise ValueError("density is a fraction between 0 and 1")
        s = _samples(kind, tuple(float(c) / one for c in cell) if many else 1.); fill = float(density) if mode in ("solid", "thin") else 1 - float(density)
        if not thin: r = float(np.quantile(s, fill)); shift = r * one if flat else None; size = None if flat else 2 * r * one
        else:
            if not flat and size is None:   # size and wall grow together
                a = k.wall / k.size; q = np.linspace(0, s[-1] / (1 + a), 2001); f = (np.searchsorted(s, q * (1 + a)) - np.searchsorted(s, q * (1 - a))) / len(s); i = int(np.argmax(f >= fill)); r = float(q[i]); t = 2 * a * r
                if f[i] < fill: raise ValueError(f"{kind} as {mode} cannot reach a density of {density:g} with a wall of {a:.2g} times the size; give size")
                size = 2 * r * one
            else:
                if not flat and not (num(size) and num(one)): raise ValueError("size and density together need numbers for cell and size")
                r = 0. if flat else size / one / 2; t = 2 * float(np.quantile(np.abs(s - r), fill))
                if not flat and t >= 2 * r: raise ValueError(f"{kind} of size {size:g} cannot reach a density of {density:g} as {mode}; change size")
            wall = t * one
    if shift is None: size = one * k.size if size is None else size; shift = lift(size) * .5
    d = _distance(kind, cell, space, seed, shift)
    if thin:
        if wall is None: wall = one * k.wall if flat else lift(size) * (k.wall / k.size)
        if not flat and num(size) and num(wall) and wall >= size: raise ValueError(f"a wall of {wall:g} fills {'balls' if k.family == 'sphere' else 'struts or walls'} of {size:g} completely; use a thinner wall, or mode='solid'")
        d = abs(d) - lift(wall) * .5
    b = Body(-d if mode in ("inverse", "twin") else d, name=f"{kind} {mode}"); return cell.clip(b) if isinstance(cell, CellMap) else b
