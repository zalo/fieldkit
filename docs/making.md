# Making parts

[Documentation](README.md)

![A pod comes apart into two prints with a tongue and a groove, and closes again](images/seam.webp)

## Prints in several parts

```python
import fieldkit as fk

skin = fk.ellipsoid(60, 45, 45).shell(8)
light = skin & fk.gyroid(10, .8)
s = fk.split(light, fk.plane("x", 0), within=skin, clearance=.15, pins=(3, 6), spacing=50)
print(s, s.check(h=1))                       # do the pieces fit, and does the seam open with a straight pull?
s.save("halves.3mf", h=1)                    # each piece and each pin is an object of its own
s.exploded(20).preview("halves.png", h=1)

plates = fk.split(fk.box(300, 100, 20), bed=(220, 220, 250))      # as many pieces as the printer needs
```

* `within` is the space that the lattice fills, without the openings of the part: `within=wall - holes`. If a seam crosses an opening that `within` still contains, the solid edge would close it; `split` warns about that, except for openings that are hardly wider than the cells. Along the seam it becomes solid for `rim` mm on both sides, so full faces meet instead of foam on foam. The cells on both sides belong to the same lattice and run on across the seam.
* `key="tongue"` (the default) puts a tongue into the middle third of the wall, all along the seam, and a groove opposite. For flat cuts it points straight in the direction in which the pieces are pulled apart, also where the wall leans. `key="puzzle"` makes round knobs for sheets, `key=None` leaves plain faces. `magnets=(5, 2)` makes pockets for magnets.
* A cut can be any body, also a curved one. `check()` then tells you whether the pieces can still be pulled apart.
* `clearance` depends on your printer: print a short piece of the seam first. For the strength of a glued seam there is no calculation here.

## Printing without supports

```python
import fieldkit as fk

part = fk.strut_lattice("bcc", 10, .6) & fk.box(30)
print(fk.printable(part))                                   # what would fail, and where
best = fk.orient(part)[0]; print(best.up, best.ok)          # the direction in which it prints best

foam = fk.foam(fk.box(30), cell=9, radius=.6)               # irregular, and carries itself while it grows
assert foam.check.ok
```

* `printable` judges the struts of a lattice one by one, in milliseconds, or compares every layer with the one below (`how="layers"`), which works for any body. `angle`, `bridge` and `width` describe your printer.
* The two do not see the same things: struts alone miss closed ceilings and level struts that run close beside each other. Run `how="layers"` on the finished part before you print it.
* [This page](printing.md) has the rules behind this, with sources, and a table of which lattice prints in which direction and up to which cell size. It is all geometry: nothing in it has been printed yet.

### Organic tree supports (beta)

```python
import fieldkit as fk

part = fk.box(40, 20, 6).move(0, 0, 27) | fk.box(8, 20, 30).move(-16, 0, 15)
trees = fk.supports(part, wall=.45); print(trees)           # hollow, with a wall of one line; without wall= they are solid
print(trees.check())                                        # what would still not print
fk.save("part.3mf", part, trees.body)
```

* These are what slicers call organic supports: round branches with smooth forks. A sample is in the viewer: `trees` in [examples/web_samples.py](../examples/web_samples.py).
* Branches start in small pads under everything that leans further than `angle`, run around the part, and merge on the way down. The part can be CAD, a mesh or a lattice, because only its distance is asked for.
* `wall` makes the supports hollow. It can be a parameter. They are open at the plate, and closed by a `roof` under the part. Twigs thinner than two walls stay solid. Leave `h` out when you save: thin walls need small cells, and `supports` has chosen them.
* `gap` lies between supports and part: about one layer. `pad=0` leaves the pads out, which is easier to remove but holds less. `plate=True` drops trees that would stand on the part or be locked in inside it; what they held then hangs free. `within=` limits supports to a region.
* The part prints along +z and stands on its lowest point, so turn it before. The branches are laid out for the present values of the parameters: call `supports` again after a change.
* In the slicer the supports are an object of their own; switch the supports of the slicer off. For filament, take solid ones and print them with one wall and no filling: the slicer then makes them hollow itself, with less material (23 g against 32 g with `wall=.45` in one test). `wall` is for resin and powder, and for files that must hold the final shape.
* This is a beta feature: names and defaults may change, and nothing was printed yet. Slicers also give their own supports slower first layers, special contact layers and other speeds, which these do not have. For plain filament prints they are the safer choice.

## Export for CAD programs and machines

```python
import fieldkit as fk

part = fk.box(30, 20, 10) - fk.cylinder(4, 20)
part.save("part.step", simplify=.02)                        # a true solid with flat faces
part.save("part.3mf", simplify=.02)                         # a smaller stored mesh; the design stays exact
layers = part.slices(.1)
layers.save("part.cli"); layers.save("part.svg")            # contours straight from the field; also .3mf and PNG masks
```

* In a STEP file, flat areas become single faces with holes. Curved surfaces stay facets. Up to about 50,000 faces build123d imports such a file in 5 to 15 s as one valid solid; send larger lattices as 3MF.
* `slices` needs no mesh: 1,200 layers of a lattice take about 1.2 s.
