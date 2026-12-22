"""fieldkit: implicit modelling on 3MF. Solids are fields, designs are compute graphs, and the file is the graph.

    import fieldkit as fk
    wall = fk.param("wall", 0.8, min=0.4, max=2, unit="mm")
    part = fk.step("bracket.step")
    light = part.shell(1.5) | (fk.gyroid(8, wall) & part)
    light.preview("light.png"); print(light.measure()["volume"]); light.save("light.3mf")

Three levels, which mix freely:
    bodies   box, step, gyroid, |, &, -, offset, shell ...            body.py shapes.py lattice.py cad.py
    fields   any arithmetic on fk.pos, bodies and parameters          ramp, noise, np.sin, torch.sin, fk.where ...
    graph    @fk.function, fk.op("fmod", a, b), fk.from_torch         graph.py; nodes are 3MF implicit nodes, one to one
"""
from .graph import (pos, param, function, op, lift, const, vector, Function, Value, GraphError, Vec3, Scalar, Mat4, gradient, at, from_torch, to_torch, to_python, sin, cos, tan, asin, acos, atan, atan2, sqrt, exp, log, log2, log10, sinh, cosh, tanh, round_, ceil, floor, sign, fract, fmod, mod, power,
                    minimum, maximum, clip, where, mix, dot, cross, norm)
from .body import Body, body, set_engine
from .shapes import box, sphere, cylinder, cone, capsule, torus, ellipsoid, plane, slab, circle, rectangle, polygon, ngon
from .lattice import tpms, gyroid, schwarz, diamond, strut_lattice, honeycomb, auxetic, auxetic_ratio, pivot, cylindrical, spherical, ramp, zones, noise, colormap, TPMS, FOLDED
from .suite import make_lattice, LATTICES
from .cad import step, cad, mesh, beams, faces, sources
from .points import field_from_points, field_from_grid
from .adaptive import adaptive_surface
from .pattern import openings, ribs
from .sweep import sweep
from .stochastic import voronoi
from .foam import foam
from .printing import printable, orient, struts, Struts
from .supports import supports, Supports
from .quads import wrap, Quads
from .fit import anchors, morph, from_points, edges
from . import foot, photos
from .phasor import oriented_cells, fibres
from .directions import steer
from .conform import CellMap, cells_on, cells_between
from .file import save, load, Document
from .study import study, heat, effective, stress_colour, Material, material, MATERIALS
from .tets import fea_mesh, SolidMesh
from .joints import split, swing
from .fluids import flow, permeability, Fluid, FLUIDS
from .optimize import topology, grade
from .gpu import use_gpu, graphics
from .mesh import Mesh
from .native import FieldkitError

x, y, z = pos
from ._version import version as __version__   # noqa: E402
