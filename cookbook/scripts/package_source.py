"""Make a portable source download; generated inputs are recreated on render."""
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

root = Path(__file__).resolve().parents[1]
out = root / "dist"
out.mkdir(exist_ok=True)
archive = out / "gmoq-cookbook-source.zip"
folders = ("templates", "assets", "figures", "scripts", "recipes")
sources = [root / f for f in ("README.md", "AGENTS.md", ".gitignore", "index.qmd", "decisions.qmd", "methods.qmd", "resources.qmd", "_quarto.yml")]
for folder in folders:
    sources += [p for p in (root / folder).rglob("*") if p.is_file() and "__pycache__" not in p.parts
                and p.name != "catalog.js" and p.suffix != ".pyc"]
with ZipFile(archive, "w", compression=ZIP_DEFLATED) as bundle:
    for path in sorted(sources):
        bundle.write(path, Path("gmoq-cookbook") / path.relative_to(root))
(out / ".nojekyll").touch()
