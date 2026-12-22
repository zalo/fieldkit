"""A foot, a hand or a part from photos (beta). Needs two more packages:   pip install pycolmap-cuda12 opencv-contrib-python-headless

    fk.photos.sheet("sheet.png")                       # print on A3 at 100 %, check the 100 mm line with a ruler
    foot = fk.photos.solid("photos/")                  # 30 to 60 sharp photos all around, at two or three heights, zoom untouched; mm, z up, the sheet is z = 0

The markers of the sheet give the size and the floor. COLMAP finds the cameras and the points (https://colmap.github.io); dense points need an NVIDIA card. What no photo shows, such as the sole of a standing foot, is closed flat on the sheet. Smooth bare skin gives few points: draw on it with a washable pen, or put on a patterned sock.
Checked with calculated pictures only, not with a camera."""
import shutil, tempfile
from pathlib import Path
import numpy as np

SIDE, STEP, GRID, PAGE = 32., 40., (10, 7), (420., 297.)   # mm: a marker, their distance, how many, the page (A3)


def _need():
    try: import cv2, pycolmap; return cv2, pycolmap
    except ImportError as e: raise ImportError("photos need two more packages: pip install pycolmap-cuda12 opencv-contrib-python-headless") from e
def _dict(cv2): return cv2.aruco.getPredefinedDictionary(cv2.aruco.DICT_4X4_100)
def _corners(i): x, y = i % GRID[0], i // GRID[0]; o = np.array([(x - (GRID[0] - 1) / 2) * STEP, ((GRID[1] - 1) / 2 - y) * STEP]); h = SIDE / 2; return np.c_[o + np.array([[-h, h], [h, h], [h, -h], [-h, -h]]), np.zeros(4)]   # as OpenCV lists them, from the top left clockwise


def sheet(path=None, dpi=300):
    """The page of markers as a picture (PNG or PDF by the name): A3, to be printed at 100 %"""
    cv2, _ = _need(); from PIL import Image, ImageDraw; k = dpi / 25.4; p = Image.new("L", [round(s * k) for s in PAGE], 255); at = lambda q: ((q[0] + PAGE[0] / 2) * k, (PAGE[1] / 2 - q[1]) * k)
    for i in range(GRID[0] * GRID[1]): x, y = at(_corners(i)[0]); n = round(SIDE * k); p.paste(Image.fromarray(cv2.aruco.generateImageMarker(_dict(cv2), i, n)), (round(x), round(y)))
    y = -PAGE[1] / 2 + 5; ImageDraw.Draw(p).line([at((-50, y)), at((50, y))], fill=0, width=max(round(.4 * k), 1))   # 100 mm, for the ruler
    if path: p.save(path, dpi=(dpi, dpi))
    return p


def _similar(a, b):
    """scale, turn and shift that bring points a to b (least squares)"""
    ma, mb = a.mean(0), b.mean(0); u, s, v = np.linalg.svd((b - mb).T @ (a - ma)); f = np.array([1, 1, np.sign(np.linalg.det(u @ v))]); R = u @ np.diag(f) @ v; k = (s * f).sum() / ((a - ma) ** 2).sum(); return k, R, mb - k * R @ ma


def read(folder, work=None, size=1000, height=130., floor=2., log=print):
    """(points, normals) of what stands on the sheet, in mm.

    folder   JPG or PNG files of one camera;  work: folder for files in between (default: a temporary one)
    size     longest side in pixels that is used;  height: leave out all that is higher above the sheet;  floor: and all that is lower"""
    cv2, col = _need(); folder = Path(folder); names = sorted(p for p in folder.iterdir() if p.suffix.lower() in (".jpg", ".jpeg", ".png"))
    if len(names) < 8: raise ValueError(f"{len(names)} photos are too few; take 30 to 60")
    with tempfile.TemporaryDirectory() as t:
        w = Path(work or t); w.mkdir(parents=True, exist_ok=True); db = w / "photos.db"; db.unlink(missing_ok=True); r = col.ImageReaderOptions(); r.camera_model = "OPENCV"; e = col.FeatureExtractionOptions(); e.max_image_size = max(size, 1600)
        col.extract_features(db, folder, camera_mode=col.CameraMode.SINGLE, reader_options=r, extraction_options=e); col.match_exhaustive(db); (w / "sparse").mkdir(exist_ok=True); maps = col.incremental_mapping(db, folder, w / "sparse")
        if not maps: raise ValueError("the photos do not fit together: take more, sharper ones, each showing much of the one before")
        m = max(maps.values(), key=lambda q: q.num_reg_images()); log(f"{m.num_reg_images()} of {len(names)} photos placed, {m.num_points3D()} points"); see = {}; find = cv2.aruco.ArucoDetector(_dict(cv2)); find.setDetectorParameters(_careful(cv2))
        for im in m.images.values():
            if not im.has_pose: continue
            c, ids, _ = find.detectMarkers(cv2.imread(str(folder / im.name), cv2.IMREAD_GRAYSCALE)); cam = m.cameras[im.camera_id]; T = im.cam_from_world() if callable(im.cam_from_world) else im.cam_from_world; R, o = T.rotation.matrix(), T.translation
            for q, i in zip(c, [] if ids is None else ids.ravel()):
                if i < GRID[0] * GRID[1]:
                    for j, x in enumerate(cam.cam_from_img(q.reshape(-1, 2).astype(float) + .5)): see.setdefault((int(i), j), []).append((R, o, x))
        A, B = [], []
        for (i, j), v in see.items():   # each corner from all photos that show it
            if len(v) < 3: continue
            M = np.concatenate([np.array([x[0] * R[2] - R[0], x[1] * R[2] - R[1]]) for R, _, x in v]); y = np.concatenate([[o[0] - x[0] * o[2], o[1] - x[1] * o[2]] for _, o, x in v]); A.append(np.linalg.lstsq(M, y, rcond=None)[0]); B.append(_corners(i)[j])
        if len(A) < 12: raise ValueError("too few markers of the sheet were found; leave more of it uncovered and in the picture")
        A, B = np.array(A), np.array(B); k, R, s = _similar(A, B); d = np.linalg.norm(k * A @ R.T + s - B, axis=1); ok = d < 3 * np.median(d) + .05; k, R, s = _similar(A[ok], B[ok]); d = np.linalg.norm(k * A[ok] @ R.T + s - B[ok], axis=1); log(f"{ok.sum()} corners of markers, off by {d.mean():.2f} mm on average")
        dense = w / "dense"; shutil.rmtree(dense, ignore_errors=True); best = max(maps, key=lambda q: maps[q].num_reg_images()); u = col.UndistortCameraOptions(); u.max_image_size = size; col.undistort_images(dense, w / "sparse" / str(best), folder, undistort_options=u)
        if not col.has_cuda: raise RuntimeError(f"dense points need an NVIDIA card; the cameras are in {w}")
        c = dense / "stereo/patch-match.cfg"; c.write_text(c.read_text().replace("__auto__, 20", "__auto__, 8"))   # eight neighbours each, one pass at fewer samples: a tenth of the usual time
        o = col.PatchMatchOptions(); o.max_image_size = size; o.window_radius = 5; o.window_step = 2; o.num_iterations = 3; o.num_samples = 8; o.geom_consistency = False; o.filter = True; o.filter_min_ncc = .2; o.filter_min_num_consistent = 2; col.patch_match_stereo(dense, options=o); f = col.StereoFusionOptions(); f.max_image_size = size; f.min_num_pixels = 4; f.max_reproj_error = 1.5; col.stereo_fusion(dense / "fused.ply", dense, input_type="photometric", options=f, output_type="ply")
        from .fit import read_points
        P, N = read_points(dense / "fused.ply")
    return clean(k * P @ R.T + s, N @ R.T, height, floor)


def _careful(cv2): p = cv2.aruco.DetectorParameters(); p.cornerRefinementMethod = cv2.aruco.CORNER_REFINE_SUBPIX; return p


def clean(P, N, height=130., floor=2., gap=6.):
    """What stands on the sheet: the largest cluster above it, closed flat at the bottom"""
    from scipy.ndimage import label, binary_fill_holes, binary_closing, binary_erosion
    ok = (P[:, 2] > floor) & (P[:, 2] < height) & (np.abs(P[:, :2]) < np.array(PAGE) / 2 + 40).all(1); P, N = P[ok], N[ok]
    if len(P) < 500: raise ValueError("next to nothing stands on the sheet")
    lo = P.min(0); c = ((P - lo) / (gap / 2)).astype(int) + 1; g = np.zeros(c.max(0) + 2, int); np.add.at(g, tuple(c.T), 1); l, n = label(g > 0, np.ones((3, 3, 3))); v = l[tuple(c.T)]; keep = v == np.argmax(np.bincount(v)); P, N = P[keep], N[keep]
    q = P[P[:, 2] < 15, :2]; m = 24; lo = q.min(0) - m; c = (q - lo).astype(int); f = np.zeros(c.max(0) + m, bool); f[tuple(c.T)] = True; f = binary_erosion(binary_fill_holes(binary_closing(f, np.ones((3, 3)), 10)), iterations=2); b = np.argwhere(f) + lo + .5   # the outline near the sheet, filled: a point for each mm2
    return np.r_[P, np.c_[b, np.zeros(len(b))]], np.r_[N, np.tile([0., 0, -1], (len(b), 1))]


def solid(folder, detail=1.6, **k):
    """What stands on the sheet, as a body with a flat bottom at z = 0; see read"""
    from .fit import from_points
    from .shapes import plane
    from .cad import mesh
    b = from_points(*read(folder, **k), detail=detail); return mesh((b - plane("z", 0)).mesh(detail / 1.5), name="scan")
