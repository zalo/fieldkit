"""A shoe in one piece, from struts only:   PYTHONPATH=python python examples/shoe.py shoe.3mf

mm; x points to the toes, y to the outside of a left foot, z up; the foot stands on z = 0. The last is drawn here with a few curves: put in a scan or a real one with fk.mesh("last.stl"). A sketch: calculated and printed by nobody, for elastic resin or powder."""
import sys
import numpy as np
import fieldkit as fk
from scipy.interpolate import PchipInterpolator

NAME, SOFT, GREY = "Lattice shoe in one piece", (.95, .36, .12), (.30, .34, .40); LONG = 268.
_along = lambda *p: PchipInterpolator(*np.array(p, float).T)
WIDE = _along((0, 30), (30, 33), (80, 34), (120, 37), (165, 45), (195, 48.5), (225, 45), (268, 38)); SIDE = _along((0, 0), (80, 3), (140, 0), (200, -2), (268, -9))   # half the width; the toes point inwards
TOP = _along((0, 112), (60, 114), (85, 108), (110, 93), (150, 73), (190, 58), (230, 46), (268, 38)); LOW = _along((0, 3), (30, 0), (90, 5), (130, 6), (190, 0), (230, 2), (268, 8))
COLLAR = _along((-20, 73), (0, 70), (35, 56), (65, 51), (92, 62), (112, 88), (125, 130), (300, 140))   # height of the opening
GROUND = _along((-20, -24), (15, -29), (80, -28), (185, -22), (235, -19), (290, -7))   # underside of the sole, which rolls up at the toes


def last(n=150, m=120):
    """The space of the foot, as a closed mesh"""
    q = (1 - np.cos(np.linspace(0, np.pi, n + 2)[1:-1])) / 2; x = q * LONG; a = np.linspace(0, 2 * np.pi, m, endpoint=False); X, A = np.meshgrid(x, a, indexing="ij"); round_ = lambda d, r, p=2.4: np.maximum(1 - np.clip(1 - d / r, 0, 1) ** p, 0) ** (1 / p)
    w = WIDE(X) * round_(X, 34) * round_(LONG - X, 62); lo, hi = LOW(X), TOP(X); up = round_(X, 14, 3) * round_(LONG - X, 48); mid = lo + .36 * (hi - lo); c, s = np.cos(A), np.sin(A); soft = lambda v, e: np.sign(v) * np.abs(v) ** e
    p = np.stack([X, SIDE(X) + w * soft(c, .8), mid + up * np.where(s < 0, mid - lo, hi - mid) * soft(s, np.where(s < 0, .55, .9))], -1).reshape(-1, 3); i = np.arange(n * m).reshape(n, m); j = np.roll(i, -1, 1); t = np.r_[np.stack([i[:-1], i[1:], j[1:]], -1).reshape(-1, 3), np.stack([i[:-1], j[1:], j[:-1]], -1).reshape(-1, 3)]
    ends = np.array([p[i[0]].mean(0), p[i[-1]].mean(0)]); k = n * m; t = np.r_[t, np.c_[np.full(m, k), i[0], j[0]], np.c_[np.full(m, k + 1), j[-1], i[-1]]]; return fk.mesh(np.r_[p, ends], t[:, ::-1])


def outside(foot):
    """The outer shape: 3 mm around the foot, and a sole that rolls up at the toes"""
    x = np.linspace(-4, LONG + 4, 90); w = (WIDE(x) + 4) * (1 - np.clip(1 - (x + 4) / 40, 0, 1) ** 2.4) ** .42 * (1 - np.clip(1 - (LONG + 4 - x) / 66, 0, 1) ** 2.4) ** .42; w = np.maximum(w, .1); plan = fk.polygon(np.r_[np.c_[x, SIDE(x) + w], np.c_[x, SIDE(x) - w][::-1]]).extrude(120); q = np.linspace(-20, 300, 90); above = fk.polygon(np.r_[np.c_[q, GROUND(q)], [[300, 14], [-20, 14]]]).extrude(300).rotate(90, "x")
    return foot.offset(3).union(plan.intersect(above, round=7), smooth=14)


def pressure(p):
    """Where a foot presses, 0 to 1; made up"""
    x, y = p[:, 0], p[:, 1] - SIDE(p[:, 0]); return np.exp(-((x - 32) / 24) ** 2 - (y / 24) ** 2) + .8 * np.exp(-((x - 190) / 24) ** 2 - (y / 36) ** 2)


def shoe(size=7.5):
    """The net lies on the outside; its other surface is the nearest point of the foot. The sole has up to three layers of cells that give way, the upper a double net"""
    foot = last(); net = fk.wrap(outside(foot), size).pick(_heights()); room = lambda p: np.asarray(foot(p), float); inner = lambda p, n: p - foot.normals(p) * room(p)[:, None]
    deep = room(net.verts)[net.quads].mean(1) > 6.5; part = lambda q: net.pick(lambda p: q); layers = lambda p, n: np.clip(np.rint(room(p) / 7), 1, 3)
    sole = part(deep).lattice(inner, lambda p, w: 0.9 - .22 * pressure(p) * (w > .02) * (w < .98), unit="bcc", layers=layers, skin="grid"); upper = part(~deep).lattice(inner, .6, unit=None, skin="x", posts=True)
    return (sole | upper | fk.beams((net.verts + net.outer(inner)) / 2, net.border, 2.)).offset(fk.param("thicker", 0., min=-.15, max=.4, unit="mm")).color(SOFT).named(NAME)


def _heights():
    """What lies below the edge of the opening, as a body"""
    x = np.linspace(-20, 300, 120); return fk.polygon(np.r_[np.c_[x, COLLAR(x)], [[300, -60], [-20, -60]]]).extrude(400).rotate(90, "x")


if __name__ == "__main__": b = shoe(); b.save(sys.argv[1] if len(sys.argv) > 1 else "shoe.3mf", h=.6)
