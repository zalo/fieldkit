# CAD BReps to SDFs: storage, transmission and rendering

Benchmark: 30 STEP parts made with build123d 0.15 (five each: freeform, multiscale, periodic, prismatic, thin-walled, turned). Machine: 32 threads, RTX 4090, Chrome 159, three.js r187. Averages are geometric means over the 30 parts. **D** is the diagonal of a part's bounding box, and errors are given relative to it: 1e-5 D is 1 µm on a 100 mm part.

## Conclusions

1. **Send the STEP file and a mesh, and build bricks on the client.** No voxel encoding we tested, in JPEG XL or otherwise, beats a compressed mesh on size at equal accuracy, and the STEP file is smaller than most voxel files and exact.
2. **Query and render bricks.** On the GPU they answer about 50 times more queries per second than a triangle BVH, and 3 to 4 times more than NanoVDB.
3. **Keep the BRep as the source of truth.** Meshes and bricks are caches. Assemblies, thin walls, face IDs and exact measurement all need the BRep.
4. **3MF can carry all of this**, with one catch: most readers will drop the STEP file when they re-save (see "3MF").
5. **JPEG XL works as a brick cache, but it is not the best coder for it.** Brotli makes the same data 16% smaller on average.

![Size and speed against error](tradeoff.png)

## Size against accuracy

Surface error is the RMS distance between the true surface and the encoded one.

| Encoding | Size | RMS error / D |
|---|---:|---:|
| STEP, brotli | 127 KB | exact |
| Mesh, tolerance 2e-3, Draco | 8 KB | 2.4e-4 |
| Mesh, tolerance 5e-4, Draco | 21 KB | 6.4e-5 |
| Mesh, tolerance 1e-4, Draco | 77 KB | 1.2e-5 |
| Mesh, tolerance 2.5e-5, Draco | 241 KB | 4.1e-6 |
| Feature bricks N=128, JPEG XL | 119 KB | 3.5e-4 |
| Feature bricks N=256, JPEG XL | 395 KB | 9.8e-5 |
| Feature bricks N=512, JPEG XL | 837 KB | 2.7e-5 |
| Plain octree bricks N=512, JPEG XL | 977 KB | 4.7e-5 |
| NanoVDB Fp8 N=128, zstd | 64 KB | 8.9e-4 |
| NanoVDB Fp8 N=256, zstd | 209 KB | 3.3e-4 |
| NanoVDB Fp8 N=512, zstd | 696 KB | 1.5e-4 |

One of the four Draco meshes is both smaller than and at least as accurate as the N=256 bricks on all 30 parts, and as the N=512 bricks on 28 of 30.

## GPU queries, memory and load time

One million points per dispatch in random order. Error is the mean near the surface, measured in the browser against the exact engine.

| Structure | Billion queries/s | Mean error / D | GPU memory |
|---|---:|---:|---:|
| Bricks N=128 | 16.5 | 2.1e-4 | 1.4 MB |
| Bricks N=256 | 14.5 | 4.2e-5 | 4.5 MB |
| Bricks N=512 | 13.8 | 1.1e-5 | 11.1 MB |
| Bricks built in the browser, N=256 | 15.3 | 9.5e-5 | 6.1 MB |
| Bricks built in the browser, N=512 | 13.7 | 4.1e-5 | 22.3 MB |
| NanoVDB Fp8 N=256 | 4.3 | 2.3e-4 | 4.3 MB |
| three-mesh-bvh, 5e-4 mesh | 0.23 to 0.29 | 3e-5 | 0.8 MB |

- **Loading JPEG XL bricks** takes a median of 68, 160 and 301 ms for N=128, 256 and 512 (decode plus rebuild).
- **Building bricks in the browser** from the 77 KB Draco mesh takes a median of 254 ms (N=256) or 529 ms (N=512). The strut lattice is the slowest, at 3.7 s for N=512.
- **Frame time** at 1280×723 has a median of 0.7, 1.3 and 2.3 ms for the three brick sizes and 3.2 ms for NanoVDB. An earlier run gave up to twice these values, so use them only as a rough guide.
- **WASM JPEG XL decoding** takes about 4 times longer than Chrome's own decoder (median 223 against 54 ms over all 90 files) and gives identical bricks. It is used when the browser has no decoder or its pixels fail the checksum.

## Exact BRep distance engine

`native/brep.h` uses a coarse mesh only to find candidate faces, then solves for the distance to the true surfaces and edge curves. It needs flattened surfaces and curves, not OpenCascade, at query time.

- **Accuracy:** 14,400 points chosen to be difficult, checked against OpenCascade, gave a largest distance error of 2.6e-6 D and two inside/outside disagreements.
- **Speed:** 8 million queries/s over the box and 12 million near the surface, on 32 threads. The strainer, with its many holes, is slowest at 0.4 million.
- **Native brick build:** median 0.6, 1.7 and 3.8 s for N=128, 256 and 512, and 42 s at worst (herringbone gear, N=512).
- **A compact exact form looks possible.** The surfaces and edge curves alone take 32 KB with brotli. The trimming data the engine also needs brings that to 164 KB before any quantisation.

## Brick format

An octree of 9³-sample bricks. A brick can hold up to three smooth distance channels and a rule for combining them, so sharp edges stay sharp. Planes, cylinders and similar are stored as formulas instead of samples. At N=512 this gives 43% less surface error than a plain octree in a 14% smaller file.

## JPEG XL findings

The first four rows come from three or four parts and an earlier version of the codec. The last comes from the shipped N=512 files of all 30 parts.

| Question | Result |
|---|---|
| Morton or raster order of tiles | 1% apart |
| Tile layout (tiles, strips, folded, planes) | within 7% |
| Encoder effort 9 with the largest group size | 21% smaller than the default |
| Lossy modes, against quantising and then coding losslessly | 1.5 to 7 times larger at equal error |
| Brotli 11 on the same residuals | 16% smaller on average; brotli wins on 21 parts, JPEG XL on 9 |

JPEG XL wins on curved parts (the threaded bolt is 23% smaller) and loses on repetitive prismatic ones (the T-slot extrusion is 2.1 times larger). Choosing per file would save 21%. Chrome 159 does not offer brotli to scripts, so brotli would need HTTP compression or a WASM decoder.

**A browser's JPEG XL decoder is not a safe way to load data.** The pixels can only be read back through a canvas, and browsers may change them on the way, through colour management or anti-fingerprinting noise. On an iPhone the bricks rendered with random inside-out patches, because one step in the high byte of a sample moves the distance by 256 steps. Each image in a `.bsdf` file now has a checksum, and a mismatch switches to the WASM decoder, which does not use a canvas. The iPhone takes that path, so it gains nothing from its built-in JPEG XL support.

## 3MF

**Can it carry a STEP file?** Yes, as an attachment, but not as something other software understands. The [core specification](https://github.com/3MFConsortium/spec_core/blob/master/3MF%20Core%20Specification.md) allows custom parts, and a "MustPreserve" relationship asks other programs to keep them when saving. We found no standard BRep part in it.

**Can it carry face IDs?** Yes. Triangle sets are named groups of triangles, so each BRep face can have one.

We wrote all 30 parts with lib3mf 2.5.0, read them back and saved them again (`python/threemf_study.py`):

| After a read and re-save | Kept |
|---|---|
| One triangle set per BRep face | 30 of 30 |
| STEP attachment, reader using default settings | **0 of 30** |
| STEP attachment, reader that asks for the relationship | 30 of 30, byte for byte |

| Contents of the 3MF | Mesh at 5e-4 | Mesh at 1e-4 |
|---|---:|---:|
| Mesh | 298 KB | 954 KB |
| Mesh and face sets | 362 KB | 1,145 KB |
| Mesh, face sets and STEP | 736 KB | 1,635 KB |

3MF stores meshes as zipped XML, about 12 times larger than Draco. A coarse mesh with the STEP file is therefore smaller than a fine mesh alone, and it is exact.

**Existing tools**

- **3MF implicit files** already combine meshes and functions: a function graph can include a "signed distance to mesh" node ([volumetric extension](https://github.com/3MFConsortium/spec_volumetric)). The file holds the mesh and leaves the acceleration structure to the reader, which is the split recommended here.
- **[Gladius](https://github.com/3MFConsortium/gladius)** does have a fast structure. Its source (October 2025) builds NanoVDB grids from meshes: distances near the surface at 0.2 mm, and grids that store the nearest triangle. The voxel sizes are fixed, and we saw no adaptive refinement, sharp-edge handling or STEP import. We did not benchmark it.
- **[Spherene](https://spherene.io/)** is closed source and computes in the cloud. It imports STEP, but we found nothing public about its internal field format.

## Recommended design

1. **File:** a 3MF with a coarse mesh, one triangle set per BRep face, the STEP file as a MustPreserve attachment, and a hash of both the STEP file and the mesh. If the mesh hash no longer matches, another program has edited the mesh and the STEP file is out of date.
2. **On opening:** build bricks from the mesh for immediate display.
3. **In the background:** parse the STEP file, then rebuild the bricks from exact distances.
4. **Queries:** bricks for rendering, lattices and booleans; the exact engine for measurement and final output.
5. **Without a STEP file:** mesh to bricks, as with any 3MF.

STEP does not guarantee stable face numbers when a file is exported again, so persistent IDs need their own scheme, such as matching faces by geometry.

## Limits

- **Assemblies and thin walls:** bricks built from a mesh get inside and outside wrong in places. The worst case is the needle (8% of points at N=512, against 3% for bricks from the BRep), whose wall is thinner than a voxel. Assemblies need a sign per solid.
- **three-mesh-bvh** returned NaN for 36 of 65,536 points on the planetary gear set, which has zero-area triangles.
- **Not done:** the exact engine in WASM, STEP parsing in the browser, face IDs stored in bricks, and tests of STEP-carrying 3MF files in slicers.
- **Parts:** all 30 are synthetic, and their STEP files come from one exporter.
