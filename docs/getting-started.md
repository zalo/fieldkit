# Getting started

## Install

You need Python 3.12 or newer.

```bash
pip install "fieldkit[cad] @ git+https://github.com/zalo/fieldkit"
```

This compiles the C++ core, which takes one to two minutes. Any C++20 compiler will do (g++ 11, clang 16 or newer). Without one, pip downloads [zig](https://ziglang.org) for the build and removes it afterwards, so nothing else has to be installed.

Leave out `[cad]` if you do not need STEP files or build123d. With `[torch]`, designs turn into PyTorch modules. With `[gpu]`, large stress studies and optimisations use the graphics card, through Vulkan, Metal or Direct3D 12.

## A first part

```python
import fieldkit as fk

wall = fk.param("wall", 1.2, min=.6, max=3, unit="mm")
cell = fk.param("cell", 9, min=5, max=16, unit="mm")
case = fk.box(60, 40, 20, round=4)
part = case.shell(wall) | (fk.gyroid(cell, .8) & case)
part = part.subtract(fk.cylinder(5, 30), round=1).named("Cooler")

part.preview("cooler.png", cut="y")       # look inside
print(part.measure())                     # volume, area, centroid, inertia, box, and an error estimate
print(part.thickness()["p1"])             # 99 % of the walls are at least this thick
part.save("cooler.3mf")                   # opens in any slicer, and in fieldkit with its parameters
```

![The part, cut open](images/cooler.webp)

`|` joins, `&` keeps what two bodies share, and `-` cuts away. Nothing is meshed until you ask for a picture, a number or a file.

The file keeps the design, not only its surface. Open it later, or on another machine, and change a parameter:

```python
import fieldkit as fk

fk.box(20, 20, 10).shell(fk.param("wall", 1.2, min=.6, max=3)).save("cooler.3mf")

again = fk.load("cooler.3mf")[0]
again.set(wall=2).save("cooler_thick.3mf")
```

## The same from a shell

```bash
fieldkit info cooler.3mf
fieldkit measure cooler.3mf wall=2
fieldkit preview cooler.3mf cut.png --cut y
fieldkit convert cooler.3mf cooler.stl wall=1.5
fieldkit source cooler.3mf
```

`fieldkit source` prints the design as Python code.

## Start from CAD

```python
import build123d as bd
import fieldkit as fk

plate = bd.Box(80, 50, 12) - bd.Pos(25, 0, 0) * bd.Cylinder(8, 12)
part = fk.cad(plate, name="plate")                         # or fk.step("plate.step")
light = (part.shell(1.5) | (fk.gyroid(8, .8) & part)).named("Light plate")
print(light.measure()["volume"] / part.measure()["volume"])
light.save("plate.3mf")                                    # the STEP file travels along inside
```

## Is it strong enough?

```python
import fieldkit as fk

beam = fk.box(80, 12, 12)
light = beam.shell(1.2) | (fk.gyroid(8, .8) & beam)
result = fk.study(light, "PLA").fix("-x").load("+x", force=(0, 0, -20)).solve()
print(result)                                              # highest stress and where, deflection, safety
result.preview("stress.png")
```

## See it

Open the [viewer](https://zalo.github.io/fieldkit/design.html) and drop a 3MF file on it. It draws the design itself, so sliders for its parameters move without a delay. The file stays in your browser: nothing is uploaded.

## Where to go next

* [Modelling](modelling.md) explains bodies, fields and parameters.
* [examples/web_samples.py](../examples/web_samples.py) builds every sample of the viewer.
* [Limits](limits.md) says what to check yourself before you rely on a part.
