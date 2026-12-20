"""web/public/assets/<part>.drc: Draco meshes tessellated at 1e-4 of the part diagonal (16-bit positions), for the build-on-the-client route."""
import sys, json, numpy as np, DracoPy
from cadsdf.flatten import flatten; from cadsdf_codec import ROOT
for n in sys.argv[1:] or [m["name"] for m in json.loads((ROOT / "bench/manifest.json").read_text())]:
    F = flatten(ROOT / f"bench/step/{n}.step", 1e-4, .12); V, T = np.asarray(F["verts"], "f8"), np.asarray(F["tris"]); A = np.linalg.norm(np.cross(V[T[:, 1]] - V[T[:, 0]], V[T[:, 2]] - V[T[:, 0]]), axis=1); T = T[A > 0]
    (ROOT / f"web/public/assets/{n}.drc").write_bytes(DracoPy.encode(V.astype("f4"), T.astype("u4"), quantization_bits=16, compression_level=10))
print("DONE")
