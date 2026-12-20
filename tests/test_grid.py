"""Faces at round numbers, and faces that lie exactly on the samples of the mesher. Samples there are zero up to rounding, and neighbouring blocks have to agree on their sign, or the mesh has holes."""
import numpy as np, pytest
import fieldkit as fk

ENGINES = "mesh", "exact"
SHIFT = np.array([.3819, .4271, .3463])   # of the samples from multiples of h, as in native/fk/surface.h: a body that is moved by this has its faces exactly on samples


def _notched():
    bd = pytest.importorskip("build123d")
    with bd.BuildPart() as part:
        bd.Box(30, 20, 10); bd.Cylinder(4, 20, mode=bd.Mode.SUBTRACT); bd.fillet(part.edges().filter_by(bd.Axis.Z)[:1], 2)
    return fk.cad(part.part)


def _rail():
    bd = pytest.importorskip("build123d"); return fk.cad(bd.Box(16, 12, 8) - bd.Pos(0, 0, 2) * bd.Box(16, 4, 4))


BODIES = {   # body, volume or None
    "box": lambda: (fk.box(12, 8, 6), 576.),
    "shell of a box": lambda: (fk.box(16, 12, 8).shell(2), 1536. - 12 * 8 * 4),
    "stairs": lambda: (fk.polygon([(0, 0), (12, 0), (12, 4), (8, 4), (8, 8), (4, 8), (4, 12), (0, 12)]).extrude(8), 768.),
    "lattice cut by a box": lambda: (fk.strut_lattice("octet", 8, .8) & fk.box(16), None),
    "beams on the grid": lambda: (fk.strut_lattice("cubic", 8, 1.) & fk.box(20), None),
    "gyroid cut by a box": lambda: (fk.gyroid(8, 1.6) & fk.box(14), None),
}
CAD = {
    "imported": lambda: (_rail(), 1536. - 256),
    "shell of imported": lambda: (_rail().shell(1), None),
    "shell, lattice and a cut": lambda: ((lambda b: (b.shell(1.2) | (fk.strut_lattice("octet", 5, .5) & b)) - fk.box(4, 40, 4).move(0, 0, 5))(_notched()), None),
}


def check(b, volume, h, engine=None):
    m = b.mesh(h, engine=engine); assert m.closed() and m.pieces() == 1 and not m.crumbs(), (h, m.closed(), m.pieces(), m.crumbs())
    if volume: assert m.volume == pytest.approx(volume, rel=2e-3)


@pytest.mark.parametrize("name", BODIES)
@pytest.mark.parametrize("h", (.2, .25, .4, .5))
def test_faces_on_the_grid(name, h):
    b, v = BODIES[name]()
    for d in (0, .5, SHIFT, SHIFT + .5, SHIFT * (1, 0, 1)): check(b.move(*(np.ones(3) * d * h)), v, h)


@pytest.mark.parametrize("name", CAD)
@pytest.mark.parametrize("engine", ENGINES)
def test_imported_faces_on_the_grid(name, engine):
    b, v = CAD[name]()
    for h in (.2, .4):
        for d in (0, .5, SHIFT): check(b.move(*(np.ones(3) * d * h)), v, h, engine)


@pytest.mark.parametrize("h", (None, .2, .25, .5))
def test_bodies_that_touch_are_one(h):
    """A boss that stands on a plate has a face in common with it, where the field is zero; a pocket that ends flush with a face must not leave a skin."""
    for b, v in ((fk.box(10).move(-5) | fk.box(10).move(5), 2000.), (fk.box(10).move(0, 0, 5) | fk.box(6, 6, 8).move(0, 0, -4), 1288.), (fk.box(20).move(0, 0, -10) - fk.box(6, 6, 4).move(0, 0, -2), 8000. - 144)):
        check(b, v, h); assert b.connections().whole


@pytest.mark.parametrize("h", (.2, .3, .4))
def test_points_beside_edges_lie_on_the_surface(h):
    """A sample just beside a face sees almost the same small value along a whole cell, and a gradient taken across an edge mixes two faces; both used to push points off by a tenth of a cell."""
    ring = fk.cylinder(10, 4) - fk.cylinder(6, 4)
    for d in (0, -SHIFT): b = ring.move(*(np.ones(3) * d * h)); m = b.mesh(h); assert m.closed() and np.abs(b(m.verts)).max() < .015 * h + h * h / (8 * 6)
