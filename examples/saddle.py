"""A bicycle saddle with a lattice that follows its top:   PYTHONPATH=python python examples/saddle.py saddle.3mf

mm; x points forward, y to the left, z up. The origin lies on top, in the middle between the sit bones. Calculated only: nobody has printed it or sat on it yet."""
import copy, sys
import numpy as np
import fieldkit as fk
from scipy.interpolate import CubicSpline, PchipInterpolator, make_interp_spline

NAME, SOFT, WARM, GREY, DARK = "Bicycle saddle, its lattice follows the top", "TPU 85A", (.90, .40, .14), (.42, .50, .58), (.16, .24, .34)
TAIL, NOSE = -72., 183.; ROWS, COLUMNS, LAYERS, OPEN = 24, 14, 2, (5, 17)   # cells from tail to nose, from right to left and downwards; the opening takes the two middle columns between these rows
_along = lambda *p, smooth=True: (lambda q: make_interp_spline(*q, k=3) if smooth else PchipInterpolator(*q))(np.array(p, float).T)
WIDE = _along((-72, 52), (-58, 63.5), (-40, 70), (-15, 72.5), (15, 67.5), (45, 50), (75, 33.5), (105, 25), (140, 21.5), (168, 19.5), (183, 15))   # half the width at x
HIGH = _along((-72, 7), (-40, 2.5), (0, 0), (50, .5), (110, 2), (150, 1), (183, -3)); DROP = _along((-72, 13), (-30, 17), (20, 20), (70, 22), (120, 20), (183, 15), smooth=False)   # height in the middle, and how much lower the border is
THICK = _along((-72, 7), (-55, 12), (-20, 19), (20, 18), (70, 14), (150, 12), (183, 7), smooth=False); SLOT = _along((-72, 5.6), (-40, 7.5), (-19, 7), (25, 10.5), (75, 8.5), (109, 4.2), (125, 3.3), (183, 2.2), smooth=False)   # thickness of the padding; half the width of the two middle columns


def surface(s, t, below=0.):
    """Points of the top, for s from 0 (tail) to 1 (nose) and t from -1 (right) to 1 (left). below: 0 for the top, 1 for the underside of the padding, 2 for that of the base"""
    x = TAIL + (NOSE - TAIL) * s; w, a, one = WIDE(x), np.abs(t), 2 / COLUMNS; y = np.sign(t) * w * (a + (SLOT(x) / w - one) * (a / one) * np.exp((1 - (a / one) ** 2) / 2)); r = np.abs(y) / w; q, p = np.clip((TAIL + 24 - x) / 24, 0, 1), np.clip((x - NOSE + 30) / 30, 0, 1)
    z = HIGH(x) - DROP(x) * r ** 3.4 - 9 * q ** 2.2 - 11 * p ** 2.2; pad, shell = min(below, 1), max(below - 1, 0); mid, edge = pad * THICK(x) + 3 * shell, 5 * pad + 3 * shell; steep = 3.4 * DROP(x) / w; k = np.sqrt(1 + steep ** 2)   # at the border, the layers lie square to the surface, or their edges would be as sharp as a knife
    return np.stack([x + 5 * r * r * (np.clip((-x - 30) / 42, 0, 1) ** 2 - np.clip((x - 150) / 33, 0, 1) ** 2) + .6 * edge * (q ** 2 - p ** 2), y * (1 - edge * steep / k / w), z - mid - (edge / k - mid) * r ** 3], -1)


def face(below=0.):
    import build123d as bd
    s, t = np.meshgrid(np.linspace(0, 1, 64), np.linspace(-1, 1, 45), indexing="ij"); return bd.Face.make_surface_from_array_of_points([[bd.Vector(*map(float, q)) for q in r] for r in surface(s, t, below)], tol=.02, max_deg=5)


def pressure():
    """What a mat between rider and saddle would report, in kPa, here made up: 60 under the sit bones, as measured by Potter and others at 100 W, and less at the front"""
    g = np.stack(np.meshgrid(np.arange(-70, 185, 8.), np.arange(-72, 73, 8.), indexing="ij"), -1).reshape(-1, 2); g = g[np.abs(g[:, 1]) < WIDE(g[:, 0]) - 2]; x, y = g.T
    kPa = 4 + sum(p * np.exp(-((x - a) / l) ** 2 - ((np.abs(y) - b) / w) ** 2) for a, b, l, w, p in [(-4, 50, 24, 17, 56), (95, 9, 38, 11, 26)]); return g, kPa * np.random.default_rng(1).normal(1, .04, len(g))


def lattice(cells, radius):
    """Kelvin cells: they give way alike in all directions. On the two faces of the padding short bars along the rows join the squares of the cells into a net"""
    half = [((0, .5), (.25, .5)), ((.75, .5), (1, .5)), ((.5, 0), (.5, .25)), ((.5, .75), (.5, 1))]; bars = [((*a, w), (*b, w)) for a, b in half for w in (0, 1)]; ends = copy.copy(cells); ends.count, ends.forward = (ROWS, COLUMNS, 1), lambda q: cells.forward(q * [1, 1, LAYERS])   # the same map as a single layer
    return fk.strut_lattice("kelvin", cells, radius) | fk.strut_lattice(([p for b in bars for p in b], [(2 * i, 2 * i + 1) for i in range(len(bars))]), ends, radius)


def padding(parts=False):
    """What the rider sits on, for a soft material"""
    cells = fk.cells_between(face(), face(1), count=(ROWS, COLUMNS), layers=LAYERS, tol=.12).unclipped(); (u, v, w), hull, size = cells.uvw, cells.solid, cells.size; box = hull.extent()
    border = fk.minimum(fk.minimum(u, ROWS - u) * size.x, fk.minimum(v, COLUMNS - v) * size.y); gap = fk.maximum(fk.maximum(OPEN[0] - u, u - OPEN[1]) * size.x, (abs(v - COLUMNS / 2) - 1) * size.y); deep, thick = w * size.z, LAYERS * size.z   # distances along the top to the border and to the opening, and downwards
    soft, firm = fk.param("soft", .65, min=.5, max=1., unit="mm"), fk.param("firm", .95, min=.6, max=1.3, unit="mm"); g, kPa = pressure(); need = fk.ramp(fk.field_from_points(np.c_[g, 0 * g[:, 0]], kPa, "average", near=6, smooth=6, name="pressure"), 8, 42, smooth=True) * fk.ramp(border, 3, 15, smooth=True)   # the border stays firm
    r = fk.maximum((firm + (soft - firm) * need) * (size.x * size.y * size.z) ** (1 / 3) / 10, .5)   # struts get thinner with the cells, which keeps the stiffness: soft and firm hold for cells of 10 mm
    rim = fk.Body(fk.minimum(border - 1.2, fk.maximum(gap - 1.4, fk.minimum(deep, thick - deep) - 1.4)), *box)   # a closed band around the outside, and a hem at both ends of the opening
    b = ((lattice(cells, r) | rim) - fk.Body(gap, *box)) & hull; b = b.color(fk.where(rim.field < .02, DARK, fk.lift(GREY) + (fk.lift(WARM) - fk.lift(GREY)) * need)).named(NAME); return (b, dict(hull=hull, need=need, deep=deep, thick=thick, gap=gap)) if parts else b


def tube(points, radius, n=60):
    """A round bar along a smooth curve through the points, and its mirror image on the other side"""
    q = np.asarray(points, float); t = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1) ** .5)]; c = CubicSpline(t, q)(np.linspace(0, t[-1], n)); i = np.arange(n - 1); return fk.beams(np.r_[c, c * [1, -1, 1]], np.r_[np.c_[i, i + 1], np.c_[i, i + 1] + n], radius)


def opening():
    """The opening in the middle, straight down"""
    q = surface(np.linspace(*OPEN, 13) / ROWS, 2 / COLUMNS)[:, :2]; return fk.polygon(np.r_[q, q[::-1] * [1, -1]])


def between(a, b, n=80, m=49):
    """The space between two of the surfaces, as a closed mesh"""
    s, t = np.meshgrid(np.linspace(0, 1, n), np.linspace(-1, 1, m), indexing="ij"); i = np.arange(n * m).reshape(n, m); four = lambda a, b, c, d: np.r_[np.stack([a, b, c], -1).reshape(-1, 3), np.stack([a, c, d], -1).reshape(-1, 3)]
    ring = np.r_[i[0], i[1:, -1], i[-1, -2::-1], i[-2:0:-1, 0]]; nxt = np.roll(ring, -1); top = four(i[:-1, :-1], i[1:, :-1], i[1:, 1:], i[:-1, 1:]); return fk.mesh(np.r_[surface(s, t, a).reshape(-1, 3), surface(s, t, b).reshape(-1, 3)], np.r_[top, top[:, ::-1] + n * m, four(ring, nxt, nxt + n * m, ring + n * m)])


def outline():
    """The space of the padding, as one solid"""
    return between(0, 1) - opening()


def base():
    """The shell that carries the padding, for a stiff material, on two steel rails of 7 mm that lie 44 mm apart"""
    plate, above = between(1, 2), between(0, 1)
    rail = tube([(-50, 28, -19), (-38, 25, -30), (-20, 22.3, -42), (0, 22, -44.5), (35, 22, -44.5), (70, 22, -44.5), (92, 20, -41), (115, 14, -31), (135, 8.5, -20)], 3.5); feet = fk.capsule((-50, 28, -14), (-44, 26.5, -25), 6.5) | fk.capsule((136, 8, -14), (126, 10.8, -25), 5.5)
    both = lambda q: q.mirror("y", both=True); return (((plate - opening()).union(both(feet) - above, smooth=5) - above).color(DARK) | rail.color((.55, .57, .6))).named("Base and rails")


if __name__ == "__main__":
    to = sys.argv[1] if len(sys.argv) > 1 else "saddle.3mf"; b, k = padding(), base(); print(f"{b.save(to, h=.3, simplify=.15, title=NAME, metadata={'material': SOFT}, fittings=k):,} bytes, {b.measure(.3)['volume'] / 1e3:.1f} cm3"); k.save(to.replace(".3mf", "_base.3mf"), h=.5)   # the base with its rails, as a part of its own
