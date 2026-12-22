# Lattices and foams that print without supports

[Documentation](README.md)

Rules for parts made by extrusion of filament (FDM, FFF), most important first. Supports inside a lattice cannot be removed, so the lattice has to carry itself while it grows.

Every number says where it comes from:

- **published**: read in the source that is linked
- **summary**: from an abstract, a search result or a vendor's page, not checked further
- **measured**: with `fk.printable` on the geometry, for layers of 0.2 mm, lines of 0.42 mm, a limit of 45 degrees and bridges up to 8 mm. This is geometry, not a print. **Nothing here has been printed yet.**
- **rule of thumb**: common practice, to be tested on your printer

All angles are measured **from upright**: 0 is a column, 90 is level. Many sources measure from the bed instead, so their 30 is 60 here.

## The rules in short

1. Nothing may start in the air.
2. A strut or wall stands within 45 degrees of upright, or it lies exactly level.
3. A level strut is a bridge: straight, short, and held from below at both ends.
4. Between 45 degrees and level is the forbidden range. Almost level is the worst.
5. Size counts more than angle: what hangs over by no more than a line width prints at any angle.
6. Struts are at least 2.5 lines thick, walls a whole number of lines.
7. Prefer walls and tubes to struts.
8. Turn the lattice the right way up. The table below says which.
9. Look at the places where the lattice is cut: most struts that start in the air are there.
10. Pull across the layers as little as possible.
11. Give the first layer enough contact, and closed ceilings enough to rest on.
12. Leave openings, and check before printing.

```python
import fieldkit as fk

part = fk.strut_lattice("kelvin", 10, .6) & fk.box(30)
print(fk.printable(part))                              # what fails, and where
print(fk.orient(part)[0])                              # the best direction of printing
foam = fk.foam(fk.box(30), cell=9, radius=.6)          # an irregular foam that keeps the rules
assert foam.check.ok
```

## 1. Nothing may start in the air

Each new piece of a layer needs material below it. Follow every node downwards: at least one strut has to lead down from it, and so on to the plate. A node from which all struts go up or level is a local lowest point, and the printer starts it in empty space.

- A Voronoi foam has no such nodes inside. The struts at each node pull in all directions, so at least one leads down. They appear only where the foam is cut (measured: 164 of the 165 in a foam of 1,766 struts).
- In fieldkit: `fk.printable(part)` lists them as "starts in the air". For a lattice of struts, `.node` holds the class of every node.

## 2. At most 45 degrees from upright

Each layer reaches out beyond the one below by `layer x tan(lean)`:

| lean from upright | 30 | 45 | 55 | 60 | 70 | 80 | 85 |
|---|---|---|---|---|---|---|---|
| reach per layer of 0.2 mm | 0.12 | 0.20 | 0.29 | 0.35 | 0.55 | 1.13 | 2.29 mm |

At 45 degrees half of a line still rests on the line below. At 65 degrees a whole line is in the air.

- Published: 45 degrees is the usual limit, https://pmc.ncbi.nlm.nih.gov/articles/PMC13100138/
- Published: Prusa gives 45 to 60 degrees, up to 75 with strong cooling, and less than 45 for a nozzle of 0.25 mm, https://help.prusa3d.com/article/modeling-with-3d-printing-in-mind_164135
- Published: single struts of 1.2 to 2.4 mm in PLA, PETG and PA6 with carbon fibre came out within about 10 % of their size up to 60 degrees from upright, with a nozzle of 0.4 mm. The angle mattered most, then the thickness; thin and long struts deviated more. https://doi.org/10.1007/s00170-025-16003-x (free copy: https://d-nb.info/1375912534/34)

So 45 is safe, and 55 to 60 often works with PLA, good cooling and struts of a few millimetres. Test it, then pass it: `fk.printable(part, angle=55)`.

## 3. Level only as a short, straight bridge

A level strut prints when the nozzle can draw a straight line from one held end to the other. Both ends need support **from below**. A level strut that ends in the air is a cantilever, and a bent one is two of them.

How far bridges reach depends on material, cooling and speed. Sources disagree widely:

| material | bridge | source |
|---|---|---|
| PLA | 20 mm | summary, https://www.rigidprints.co.uk/design-guide/overhangs-and-supports |
| PLA | about 10 mm | summary, https://www.additiveinn.com/wiki/bridging |
| PETG | 12 mm, or nearer 5 | summary, the same two |
| ABS, ASA | 8 mm, or nearer 5 | summary, the same two |
| nylon with carbon fibre | 6 mm | summary, first source |
| TPU | 4 mm | summary, first source |
| any, for the struts of a foam | 2 mm | published, a cautious choice, https://www.mdpi.com/2411-5134/11/4/73 |

Those tables mean wide bridges of many lines. A single strut has fewer lines that hold each other, so stay well below. fieldkit assumes 8 mm; set `bridge=` for your material.

- The free length counts, from the surface of one support to the next, not from node to node. In a Kelvin lattice with cells of 10 mm and struts of 1.2 mm it is 2.9 mm of 3.5.
- **Does a round level strut need a flat bottom?** It is often said so. The check finds no fault in round level struts up to 6 mm thick; from 7 mm on it depends on where the layers fall, so give thicker ones a flat bottom.
- A **level hole** is another matter: its roof leans too far. Measured: round up to 6 mm passes, from 7 mm on it fails. Give larger ones a pointed roof (a teardrop).

## 4. The forbidden range

From 45 degrees to level a strut neither rests on itself nor spans a gap. A lean of 80 degrees is worse than 90: each layer sticks out by more than a millimetre with nothing at the far end. Move such a strut to one side or the other: make it steeper, or make it exactly level. "Exactly" means that the ends differ by less than a layer.

If neither works, bend it: up at 45 degrees from the lower node, then level to the upper one. That is always printable as long as the level part is short and the upper node is held by another strut. `fk.foam` calls this a knee.

## 5. Size counts more than angle

What sags is the distance to the nearest support. A ledge of half a millimetre prints at any angle; the same angle over 10 mm fails. This is why small cells forgive so much: a cubic lattice fails at 10 mm because its bridges are 8.8 mm long, and passes at 6 mm (measured).

- The checks allow one line width of overhang beyond the angle, added up along a slope (`local=`).
- When a lattice fails, try smaller cells with thinner walls at the same weight before anything else, down to the limit of rule 6.

## 6. Thickness in line widths

- Published: walls thinner than one line are not printed at all. With a nozzle of 0.4 mm lines are 0.45 mm wide, and walls of 0.45, 0.9, 1.35 or 1.8 mm come out clean. https://help.prusa3d.com/article/modeling-with-3d-printing-in-mind_164135
- Published, quoted there as a recommendation: struts of 1 mm or more. https://doi.org/10.1007/s00170-025-16003-x
- Rule of thumb: struts of at least 2.5 lines (about 1.1 mm), so that each layer is a closed ring with something inside. The check reports struts below 1.5 lines as too thin.

## 7. Walls and tubes before struts

A strut lattice makes the nozzle start and stop at every strut in every layer. A wall is one long line.

- Summary: starts and stops at nodes leave gaps, and travel over a lattice leaves defects, https://pmc.ncbi.nlm.nih.gov/articles/PMC13709180/ and https://arxiv.org/pdf/2209.09899
- Summary: one continuous path gave about 20 % more compressive strength, https://link.springer.com/article/10.1007/s11665-026-15658-1

In fieldkit, best first: upright tubes (`fk.honeycomb`), tubes along a direction field (`fk.fibres`, whose diamond profile prints lying down too), the Schwarz D wall (`fk.diamond`), the gyroid (`fk.gyroid`). Keep the cells of the last two at 10 mm or below: with 20 mm they hang over (measured, section 8).

## 8. Which way up

Measured on lattices with round struts (1.2 mm, or 2 mm for cells of 20 mm), judged inside, away from the cut. "Flat" is the cell standing on its face, "edge" on its edge ([110] up), "corner" on its corner ([111] up). Numbers are the share of strut length that prints.

| lattice | flat | edge | corner | longest bridge at 6 / 10 / 20 mm | best |
|---|---|---|---|---|---|
| kelvin | **100 %** | 22 % | **100 %** | 1.5 / 2.9 / 6.0 | flat, up to 24 mm |
| octet | **100 %** | 35 % | **100 %** | 3.0 / 5.9 / too long | flat, up to 13 mm |
| octahedron | **100 %** | 35 % | **100 %** | 3.0 / 5.9 / too long | flat, up to 13 mm |
| fcc | 73 % | 35 % | **100 %** | 3.0 / 5.9 / too long | corner, up to 13 mm; flat only up to 7 |
| diamond | 0 % | **100 %** | 24 % | 1.8 / 3.5 / 7.3 | edge, up to 20 mm |
| rhombic | 0 % | **100 %** | 24 % | 1.6 / 3.3 / 7.0 | edge, up to 20 mm |
| bcc | 0 % | **100 %** | 22 % | 3.7 / 7.2 / too long | edge, up to 10 mm |
| cubic | 33 % | 76 % | 0 % | 4.8 / too long | flat, up to 9 mm |
| bcc_cubic | 13 % | 96 % | 15 % | 4.2 / 7.7 / too long | edge, up to 10 mm |
| fcc_bcc | 44 % | 62 % | 66 % | none passes | use another |

(Shares are for cells of 10 mm. The largest cells are for struts of 1.2 mm and bridges of 8 mm, tried in steps of 1 mm; with shorter bridges they shrink in proportion.) Walls and irregular structures, in cubes of three cells, wall 1 mm:

| structure | 6 mm | 10 mm | 20 mm |
|---|---|---|---|
| upright tubes, `honeycomb` | prints | prints | prints |
| tubes lying down, `fibres` with diamonds | prints | prints | prints |
| Schwarz D wall, flat | prints | prints | ledges of up to 0.9 mm |
| gyroid, flat | prints | prints | hangs over by up to 3.8 mm |
| gyroid on its edge | prints | by up to 1.8 mm | by up to 8.4 mm |
| Schwarz P wall, flat | prints | prints | by up to 3.5 mm |
| irregular minimal surface, `adaptive_surface` | by up to 2.1 mm | by up to 2.9 mm | by up to 17.5 mm |
| plain Voronoi foam, `voronoi` | half of the length leans too far | 6 of 10 | 6 to 7 of 10 |
| `foam` | prints | prints | prints, see section 10 for larger blocks |

"Prints" is about the inside. A gyroid cut flush has small ledges on its cut faces, up to 1.7 mm with cells of 10 mm.

### All lattices of `make_lattice`

Every kind in every mode, in blocks of 4 x 4 x 3 cells on the plate, judged layer by layer with the default limits (45 degrees, bridges of 8 mm, a line of 0.42 mm). Struts and walls had the default size for the cell, but at least 0.9 mm (walls of `thin` and `twin` 0.5 mm). Counted is what lies inside, 0.8 cells or more from the cut sides. The table names the directions that print with cells of 10 mm and of 5 mm; "5 mm:" stands before those that need the small cells. **Bold** is the usual mode of the kind.

| kind | solid | inverse | thin | twin |
|---|---|---|---|---|
| `gyroid` | flat, corner; 5 mm: edge | flat, corner; 5 mm: edge | **flat, corner; 5 mm: edge** | flat; 5 mm: edge, corner |
| `schwarz` | flat; 5 mm: corner | flat; 5 mm: edge, corner | **flat; 5 mm: edge, corner** | flat; 5 mm: corner |
| `diamond` | any | any | **any** | any |
| `lidinoid` | 5 mm: flat, corner | flat, corner; 5 mm: edge | **5 mm: flat, edge, corner** | no (2.2 mm) |
| `split_p` | flat, corner; 5 mm: edge | flat, corner; 5 mm: edge | **flat, corner; 5 mm: edge** | flat; 5 mm: edge, corner |
| `neovius` | flat, edge; 5 mm: corner | any | **any** | any |
| `iwp` | edge; 5 mm: flat, corner | flat, edge; 5 mm: corner | **5 mm: flat, edge, corner** | edge; 5 mm: flat, corner |
| `spinoidal` | **no (1.2 mm)** | no (2.7 mm) | no (1.4 mm) | no (2.4 mm) |
| `cubic` | **5 mm: flat, edge** | any | flat; 5 mm: edge | 5 mm: flat, edge, corner |
| `bcc` | **edge** | any | edge | edge; 5 mm: flat, corner |
| `fcc` | **corner; 5 mm: flat** | any | corner; 5 mm: flat | flat; 5 mm: corner |
| `octet` | **flat, corner; 5 mm: edge** | any | flat, corner; 5 mm: edge | flat; 5 mm: edge, corner |
| `kelvin` | **flat, corner; 5 mm: edge** | any | flat, corner; 5 mm: edge | flat; 5 mm: edge, corner |
| `truncated_octahedral` | **flat, corner; 5 mm: edge** | any | flat, corner; 5 mm: edge | flat; 5 mm: edge, corner |
| `truncated_cubic` | **flat; 5 mm: corner** | any | flat; 5 mm: edge, corner | flat |
| `weaire_phelan` | **5 mm: any** | any | 5 mm: any | flat |
| `fluorite` | **edge; 5 mm: flat** | any | edge; 5 mm: flat, corner | edge; 5 mm: flat |
| `isotruss` | **edge; 5 mm: flat** | any | edge; 5 mm: flat | 5 mm: flat, edge |
| `reentrant` | **side** | any | side; 5 mm: corner | side; 5 mm: flat, edge |
| `cubic_double` | **5 mm: flat, edge** | any | flat; 5 mm: edge | 5 mm: flat, edge, corner |
| `cubic_sphere` | **flat; 5 mm: edge, corner** | flat; 5 mm: edge, corner | 5 mm: flat, corner | no (1.7 mm) |
| `hexagonal_honeycomb` | **flat, edge, side; 5 mm: corner** | flat, edge, side | flat, edge, side; 5 mm: corner | flat, edge, side |
| `square_honeycomb` | **any** | flat, edge, side | any | any |
| `triangular_honeycomb` | **flat, edge, side** | flat, edge, side | flat, edge, side; 5 mm: corner | flat, edge, side |
| `square_reinforced_honeycomb` | **flat, edge, side; 5 mm: corner** | flat, edge, side | flat, edge, side; 5 mm: corner | flat, edge, side |
| `cubic_foam` | **edge, corner; 5 mm: flat** | no (1.2 mm) | edge, corner | corner |
| `bcc_foam` | **flat, edge; 5 mm: corner** | no (1.3 mm) | flat | 5 mm: flat, edge, corner |

"Flat", "edge" and "corner" are as above; "side" is a cell lying on its side, for kinds whose z differs from x, so honeycomb tubes lie down there. "No" gives the smallest overhang found at 5 mm.

* **No worries in filament:** the honeycombs with upright tubes, `gyroid`, `diamond`, `schwarz`, `split_p`, `neovius`, `kelvin`, `octet`, `truncated_cubic`.
* **Only when turned:** `bcc`, `fluorite` and `isotruss` on the edge, `fcc` on the corner, `reentrant` on its side, `cubic_foam` on edge or corner.
* **Only with small cells:** `cubic` and `cubic_double`, because their level struts are bridges (up to 9 mm cells); `weaire_phelan`, with overhangs of 2 mm at 10 mm (its cell holds eight bubbles); `iwp` and `lidinoid`, whose ledges at 10 mm are 0.8 to 1.4 mm.
* **Not without supports:** `spinoidal`. Its random surface lies flat somewhere at any size. Use powder or resin, or `foam`, which is made to carry itself.
* Printable is not the same as useful: `inverse` and `thin` of honeycombs and foams are loose pieces, both foams are closed chambers, and `cubic_double` is two pieces.
* `fk.LATTICES[kind].up` holds the best direction of the usual mode, and `.fdm` the larger of the two cell sizes that prints that way (0: none). Turn the part to match, or let `fk.orient` look for one. Check the finished part with `fk.printable(part, how="layers")`: at a cut face or with other sizes the answer can differ.

### Common mistakes

- **"A cube on its corner has struts at 35 degrees."** 35 from the *bed*: that is 55 from upright, beyond the limit. All of it leans too far, and where it is cut, nodes start in the air as well.
- **"bcc is self-supporting."** Flat, its struts lean 54.7 degrees. That is accepted where the limit is about 60, as in metal powder beds or PLA with strong cooling, not at 45. The same holds for diamond and rhombic cells. Stand them on their edge, or draw the cells out upwards by 1.45, which brings every strut to 44 degrees: `fk.strut_lattice("bcc", (10, 10, 14.5), .6)`.
- **"Stretch the foam and it will print."** In a random foam 62 % of the struts lie in the forbidden range. Drawn out to twice the height it is still 40 %, to three times 29 % (calculated for struts in all directions alike). The nodes have to move.

## 9. Where the lattice is cut

Cutting makes free ends. Those that point down start in the air, at every side face, whatever the lattice. A Kelvin lattice on its corner is perfect inside and has 60 such ends in a block of 40 mm. Choose one:

- cut along the planes of the cells, with the cells standing flat: no strut is cut
- end the lattice on a closed skin: `lattice | body.shell(1.2)`. Check the inside with `fk.printable(lattice, skin=True)`
- leave the hanging struts out, as `fk.foam` does

The report counts them apart ("of these where the lattice is cut"). The report of layers needs to be told what cut the body: `fk.printable(part, within=body)`.

## 10. Irregular foams

`fk.foam` starts from a Voronoi foam and

1. draws the cells out upwards (`stretch`, 1.25 by default)
2. picks for every node the strut below it that needs the least moving, and moves nodes until all of these stand within the angle. Struts that are nearly level become exactly level
3. gives knees to struts that still lean too far
4. at the cut, leaves out what would start in the air, and carries the nodes above with new struts where it can

```python
import fieldkit as fk
block = fk.cylinder(18, 24)
f = fk.foam(block, cell=fk.ramp(fk.pos.x, -18, 18, 5, 9), radius=.5, seed=1)      # smaller cells on one side
print(f.check, f.report)
g = fk.foam(block, cell=8, radius=.6, ends="closed", bridge=5)                    # no loose ends, bridges short enough for more materials
h = fk.foam(block, cell=7, radius=.6, skin=1.2)                                   # inside a closed skin
k = fk.foam(block, cell=7, radius=.6, skin="net")                                 # struts in the surface as well: the foam still looks like a cylinder
```

How well it keeps the rules, measured on twelve cubes of 40 mm with cells of 9 mm, about 1,200 struts each: the check of struts passes all twelve. The check of layers passes six; the other six have one to four small ledges, the longest 1.25 mm and none larger than 2.1 mm2, where a level strut runs close beside another. They stay when the pixels are made finer, so they are real. Whether they matter shows only in a print. About a tenth of the strut length is left out at the cut.

With `skin="net"` struts also follow the surface, under the same rules, so the outline of the part stays visible and no strut ends free. All twelve cubes pass the check of struts, but only one the check of layers; the others have one to four small ledges. So try a few values of `seed` and keep one that passes: of 24 arrangements for the sample `foot` one did. The net makes the cube below 1.5 times as heavy, 2 times as stiff upwards and 3 times sideways. Surfaces that lean out further than the angle, such as the lower half of a ball, cannot carry a net: there the foam narrows to a cone.

What it costs, measured on cubes of 36 mm, cells of 9 mm, struts of 1.2 mm, all with 6.2 % solid. Stiffness from `fk.study` in PLA between two plates, mean of two arrangements:

| | upwards | sideways |
|---|---|---|
| plain Voronoi foam (does not print) | 15 MPa | 15 MPa |
| `foam`, as it comes | 24 MPa | 6 MPa |
| `foam(stretch=1.5)` | 32 MPa | 5 MPa |
| `foam(stretch=1, jitter=.1)`, nearly regular | 17 MPa | 10 MPa |

So it is stiffer upwards and clearly softer sideways. Part of the loss is at the side faces, where hanging struts are left out; a skin avoids that. If the part is loaded sideways, print it standing the other way, or use walls.

Related work: https://dl.acm.org/doi/10.1145/3197517.3201343 (polyhedral Voronoi diagrams that print by construction) and https://dl.acm.org/doi/10.1145/2897824.2925922 (procedural Voronoi foams), both summary.

## 11. Layers are the weak direction

- Published: tensile strength across the layers is commonly 50 to 75 % lower than along them, https://www.osti.gov/servlets/purl/1808415

An upright strut has all its layers across its axis, so it is weak in tension and in bending, and it is the only kind that prints best. Load upright struts in compression. For tension, choose lattices with level struts along the load, or walls.

## 12. First layer and closed ceilings

- Rule of thumb: a lattice that stands on the plate with the tips of its struts comes loose. Cut it flat, so that each foot is a full disc, or put a plate of two or three layers under it, or print a brim.
- A closed ceiling over a lattice is one wide bridge from strut to strut. In a foam with cells of 9 mm the widest gap under a level ceiling is about 10 mm (measured). Keep cells below 0.7 times the bridge length, or slope the ceiling. The check of struts does not see this; `fk.printable(part, how="layers")` does.
- Do not print a lid's rim over nothing: taper it at 45 degrees from the edge of the lattice outwards.

## 13. Cleaning, strings and air

- Rule of thumb: threads between struts are normal. Cells need openings through which tweezers or hot air reach them, about 5 mm or more.
- Closed cells trap air and moisture, and cannot be inspected. The strut lattices, tubes, gyroid and `foam` are open.

## 14. Flexible filament

- TPU pulls threads, sags more and does not like short retractions. Walls and tubes with long lines print far better than struts (rule of thumb).
- Bridges: 4 mm in one table (https://www.rigidprints.co.uk/design-guide/overhangs-and-supports), 20 mm in a maker's data sheet (https://store.bblcdn.com/s6/default/a6ca55f14aa54ddb92679d06df4700ae/Bambu_TPU_95A_HF_Technical_Data_Sheet.pdf), both summary. Start with `bridge=5`.
- Dry it first: the same data sheet asks for 8 hours at 70 degrees Celsius.
- Lattices with cells of 3 to 12 mm have been printed in TPU (summary), https://www.researchgate.net/publication/361451973_Insights_into_the_printing_parameters_and_characterization_of_thermoplastic_polyurethane_soft_triply_periodic_minimal_surface_and_honeycomb_lattices_for_broadening_material_extrusion_applicability

## 15. Before printing

1. `fk.printable(part)`: no faults, or only ones you accept
2. `part.print_mesh().pieces() == 1`: nothing loose
3. Look at the layers in the slicer, mainly the first ones and those where a ceiling closes
4. Print a cube of three cells first, with the same settings and the same way up

Use supports, or another process, when the outside needs them (they come off there), when the load demands struts in the forbidden range, or when the lattice must be equally stiff in all directions with struts below 1 mm. Powder processes (SLS, MJF) need no supports at all; resin needs few, but closed cells trap it.

## How the two checks work

**Struts** (`how="struts"`, the default when a body consists only of struts). For every strut: lean, whether it is level, free length between supports, thickness. For every node: is there a way down to the plate through struts that print? Level struts that run straight on through an unsupported node count as one bridge. It works for `voronoi`, `foam`, `beams`, `strut_lattice` with even cells, cell maps and files with a beam lattice, after moving, turning, scaling and cutting. It takes about 1 millisecond for 1,800 struts and 3 to 4 for 7,100, so an optimiser can call it in a loop: take `s = fk.struts(part)` once, then `s.printable(...)`.

**Layers** (`how="layers"`, any body). Each layer is drawn in pixels of 2/5 of a line and compared with the one below. How far material hangs over beyond the angle is added up from layer to layer, so a long slope of 50 degrees is found although each step is tiny. A piece with no contact is an island; held at one side, an overhang; at opposite ends, a bridge. A block of 30 mm takes up to a second, and memory does not grow with height.

For cubic, bcc, fcc, octet, kelvin, octahedron, rhombic and diamond cells of 10 mm they agree on which pass. For `foam` they do not always: layers find a few ledges that struts miss (section 10). The numbers differ, for five reasons:

- Layers count a slope that runs on through a node once, struts count each strut.
- A strut that is almost level is thicker than its rise, so its lower end meets its neighbour within a layer or two. Struts report a node in the air, layers an overhang.
- Bridges measured in layers are the largest distance to material below, times two. Where several struts meet, that is up to 1 mm less than along one strut.
- Layers see what is not a strut: ceilings, skins, flanges.
- Struts are judged one by one. Two of them side by side can make a ledge that belongs to neither.

The check of layers leaves out what is thinner than half a line, what is held one layer further up, and overhangs less than a pixel beyond the limit. It was tried on walls and struts of 45 to 80 degrees, cones, domes, holes and tables of known size. It finds a lean of 48 degrees, but not always one of 46.

```python
import fieldkit as fk
r = fk.printable(fk.voronoi(fk.box(30), 8, .5))
print(r.number, r.share, r.score)      # counts, shares of length, and one number to minimise
print(r.faults[0])                     # kind, x, y, z, length, area, at the cut?
r.struts().save("faults.3mf")          # the lattice, coloured by what is wrong with each strut
```
