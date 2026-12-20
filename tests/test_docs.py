"""Everything the README and the guide show is run, and everything they link to exists."""
import os, re, shutil, subprocess, sys
from pathlib import Path
import pytest

ROOT = Path(__file__).resolve().parents[1]; PAGES = [ROOT / "README.md", *(p for p in sorted((ROOT / "docs").glob("*.md")) if p.name != "api.md")]; TEXT = {p: p.read_text(encoding="utf-8") for p in [*PAGES, ROOT / "CONTRIBUTING.md"]}
blocks = lambda lang: [pytest.param(b, id=f"{p.stem}-{k}") for p in PAGES for k, b in enumerate(re.findall(rf"```{lang}\n(.*?)```", TEXT[p], re.S))]


@pytest.fixture
def folder(tmp_path, monkeypatch): shutil.copytree(ROOT / "examples/step", tmp_path / "examples/step"); monkeypatch.chdir(tmp_path); return tmp_path


@pytest.mark.parametrize("code", blocks("python"))
def test_python_blocks(code, folder): exec(compile(code, "block", "exec"), {"__name__": "block"})


@pytest.mark.skipif(not shutil.which("node") or not (ROOT / "js/fieldkit.wasm").exists(), reason="needs node and js/fieldkit.wasm")
@pytest.mark.parametrize("code", blocks("js"))
def test_javascript_blocks(code, tmp_path):
    """Blocks for a browser only (GPU, DOM) are drawn by tools/pictures.py and tests of js/gpu.js; here they have to parse."""
    import fieldkit as fk
    fk.box(20, 12, 8).shell(fk.param("wall", 1.)).save(tmp_path / "a.3mf"); browser = "navigator" in code or "device" in code; code = re.sub(r"(['\"])(?:\./js|https://zalo\.github\.io/fieldkit/js)/(\w+\.js)\1", lambda m: f"'{(ROOT / 'js' / m[2]).as_uri()}'", code)
    f = tmp_path / "block.mjs"; f.write_text(("" if browser else f"import {{ readFileSync as _r }} from 'node:fs'; const bytes = _r({str(tmp_path / 'a.3mf')!r});\n") + code, encoding="utf-8")
    r = subprocess.run(["node", *(["--check"] if browser else []), f], capture_output=True, text=True, cwd=tmp_path); assert r.returncode == 0, r.stderr


def test_shell_lines(tmp_path):
    """`fieldkit ...` is run, the rest has to be a line that the workflows on GitHub run too, or a plain install"""
    import fieldkit as fk
    fk.box(20, 20, 10).shell(fk.param("wall", 1.2, min=.6, max=3)).save(tmp_path / "cooler.3mf"); known = "".join(p.read_text(encoding="utf-8") for p in (ROOT / ".github/workflows").glob("*.yml")); n = 0
    for p, t in TEXT.items():
        for line in (l.split("  #")[0].strip() for b in re.findall(r"```bash\n(.*?)```", t, re.S) for l in b.splitlines()):
            if not line: continue
            if line.startswith("fieldkit "): r = subprocess.run([sys.executable, "-m", *line.split()], cwd=tmp_path, capture_output=True, text=True, env=os.environ | {"PYTHONPATH": str(Path(fk.__file__).parents[1])}); assert r.returncode == 0, (line, r.stderr); n += 1
            else: assert line in known or re.match(r"(python -m )?pip install |git clone |python -m venv |npm |cd |python -m http\.server|python tools/\w+\.py", line), f"{p.name}: nothing runs {line!r}"
            if m := re.match(r"python (tools/\w+\.py|native/make\.py|examples/\w+\.py)", line): assert (ROOT / m[1]).exists(), line
    assert n >= 5


def _anchors(t): return {re.sub(r"[^\w -]", "", h.lower()).replace(" ", "-") for h in re.findall(r"^#+ (.+)$", t, re.M)}


def test_links():
    every = {**TEXT, **{p: p.read_text(encoding="utf-8") for p in (ROOT / "docs/api.md", ROOT / "CHANGELOG.md", ROOT / "SECURITY.md", ROOT / "THIRD_PARTY.md", ROOT / "research/README.md") if p.exists()}}; menu = set(re.findall(r'<option value="([a-z]+)">', (ROOT / "web/design.html").read_text(encoding="utf-8"))); bad = []
    page = ROOT / "web/index.html"; every[page] = page.read_text(encoding="utf-8")
    for p, t in every.items():
        plain = re.sub(r"```.*?```|`[^`\n]*`", "", t, flags=re.S)
        for u in re.findall(r"\]\(([^)\s]+)\)|(?:src|srcset|href)=\"([^\"]+)\"", plain):
            u = u[0] or u[1]
            if m := re.search(r"design\.html\?sample=(\w+)", u): bad += [(p.name, u)] * (m[1] not in menu); continue
            if re.match(r"https?:|mailto:|data:", u): continue
            f, _, a = u.partition("#"); q = (ROOT / "docs/images" / f.removeprefix("./pictures/")) if p == page and "pictures/" in f else (p.parent / f if f else p)
            if q.is_dir() and p == page or p == page and f.startswith(("./js", "./design")): continue
            if q.name != "api.md" and not q.exists() or a and q.suffix == ".md" and q.exists() and a not in _anchors(q.read_text(encoding="utf-8")): bad.append((p.name, u))
    assert not bad, bad
