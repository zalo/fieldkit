# Notes for agents

[Documentation](README.md)

fieldkit is made to be used without a screen: every result is also a number or a picture file, and errors say what to do.

1. Start with `python -m fieldkit info file` on an existing file, or `fk.step(...)` and `.preview()` on a new part.
2. Name every number a person may want to change with `fk.param`, and give it `min`, `max` and `unit`.
3. Look at a cut (`preview(cut="y")`), then read `measure()` and `thickness()`. A preview alone hides thin walls.
4. Iterate with the default mesh engine and a coarse `h`. Repeat the final measurement with `engine="exact"` and a finer `h`.
5. Ask for lattice walls by the thickness you want: for gyroid, diamond, Schwarz P and I-WP the median wall is within 2 % of it up to about a sixth of the cell. Check graded or stretched cells with `thickness()`.
6. Leave powder and fluid paths open: a shell around a lattice encloses its cavities unless you cut holes.
7. Let `fk.study` judge a design before you call it light or strong, and repeat it on the finished lattice, not on the solid part.
8. An error that says a field value has no truth value means `if`, `min()` or `max()` was used on a graph value; use `fk.where`, `fk.minimum`, `fk.maximum`.
