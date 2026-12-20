"""Does an installed fieldkit work? Run from an empty folder: python smoke.py. Leaves smoke.3mf there. Not a pytest file, so that it needs nothing but fieldkit."""
import math
from pathlib import Path
import numpy as np
import fieldkit as fk

where = Path(fk.__file__).parent; assert (where / "libfieldkit.so").exists() or (where.parents[1] / "native/libfieldkit.so").exists(); print("fieldkit", fk.__version__, "in", where.parent.name)
ball = fk.sphere(10); assert abs(ball.measure(.25)["volume"] / (4 / 3 * math.pi * 1000) - 1) < 1e-3
wall = fk.param("wall", 1.2, min=.6, max=3, unit="mm"); case = fk.box(40, 30, 16, round=3); part = (case.shell(wall) | (fk.gyroid(8, .8) & case)).named("case"); part.save("smoke.3mf")
back = fk.load("smoke.3mf")[0]; p = np.random.default_rng(0).uniform(-25, 25, (20000, 3)); assert np.abs(back(p) - part(p)).max() < 1e-4 and back.set(wall=2).measure()["volume"] > part.measure()["volume"]
net = fk.voronoi(fk.sphere(15), 8, .8, seed=1).connected(); assert net.print_mesh().closed(); ribs = fk.sphere(30).shell(3) & fk.ribs(fk.sphere(30), 14, 1.5, 3, "in", kind="triangles"); assert ribs.print_mesh().pieces() == 1   # these use SciPy
r = fk.study(fk.box(60, 10, 10), "PLA").fix("-x").load("+x", force=(0, 0, -10)).solve(h=2); want = 10 * 60 ** 3 / (3 * fk.material("PLA").E * 10 ** 4 / 12); assert abs(r.deflection / want - 1) < .08, (r.deflection, want)
part.preview("smoke.png", size=200); assert Path("smoke.png").stat().st_size > 2000; print("distances, meshes, files, lattices, stress and pictures work")
