"""Builds the whole website into the folder site/: the start page, the viewer with its samples, and the JavaScript library with the compiled core.

    python tools/site.py            everything; samples that exist already in web/public/designs are kept
    python tools/site.py --fresh    makes all samples again
    python tools/site.py --serve    shows the result at http://localhost:8000/fieldkit/, the way GitHub Pages does

Needs the packages of the extras cad and wasm, and Node.js. The site works in any folder of any server, as all its addresses are relative."""
import functools, http.server, json, os, re, shutil, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]; SITE = ROOT / "site"; WEB = ROOT / "web"; DESIGNS = WEB / "public/designs"


def run(*cmd, cwd=ROOT): print("$", *cmd, flush=True); subprocess.run([shutil.which(str(cmd[0])) or cmd[0], *map(str, cmd[1:])], cwd=cwd, check=True, env=os.environ | {"PYTHONPATH": str(ROOT / "python")})


def samples(): return [v for v in re.findall(r'<option value="([a-z]+)">', (WEB / "design.html").read_text(encoding="utf-8"))]


def build(fresh):
    if not (ROOT / "js/fieldkit.wasm").exists(): run(sys.executable, "native/make.py", "wasm")
    want = [n for n in samples() if fresh or not (DESIGNS / f"{n}.3mf").exists()]
    if want: run(sys.executable, "examples/web_samples.py", DESIGNS, *want)
    lost = [n for n in samples() if not (DESIGNS / f"{n}.3mf").exists()]
    if lost: raise SystemExit(f"examples/web_samples.py made no {', '.join(lost)}")
    pictures = WEB / "public/pictures"; shutil.rmtree(pictures, ignore_errors=True); shutil.copytree(ROOT / "docs/images", pictures)
    if not (WEB / "node_modules/three").exists(): run("npm", "ci" if (WEB / "package-lock.json").exists() else "install", cwd=WEB)
    run("npm", "run", "build", "--", "--outDir", SITE, "--emptyOutDir", cwd=WEB)
    (SITE / "js").mkdir()
    for f in (*(ROOT / "js").glob("*.js"), ROOT / "js/fieldkit.wasm", ROOT / "js/package.json", ROOT / "LICENSE", ROOT / "THIRD_PARTY.md"): shutil.copy(f, SITE / "js")
    (SITE / ".nojekyll").touch()   # GitHub would otherwise leave out names that start with _
    v = json.loads((ROOT / "js/package.json").read_text())["version"]; n = [f for f in SITE.rglob("*") if f.is_file()]; print(f"site/: version {v}, {len(n)} files, {sum(f.stat().st_size for f in n) / 1e6:.0f} MB, {len(samples())} samples")


def serve(port=8000):
    class H(http.server.SimpleHTTPRequestHandler):
        def translate_path(self, p): return super().translate_path(p.removeprefix("/fieldkit")) if p.startswith("/fieldkit/") else str(SITE / "nothing-outside-the-folder")
    print(f"http://localhost:{port}/fieldkit/", flush=True); http.server.ThreadingHTTPServer(("127.0.0.1", port), functools.partial(H, directory=SITE)).serve_forever()


if __name__ == "__main__":
    if "--serve" in sys.argv: serve(int(os.environ.get("PORT", 8000)))
    else: build("--fresh" in sys.argv)
