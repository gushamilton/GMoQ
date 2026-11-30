"""Validate a portable static build without fetching any external websites."""
from html.parser import HTMLParser
from pathlib import Path
import re
import sys
from urllib.parse import unquote, urlsplit


class Page(HTMLParser):
    def __init__(self, content):
        super().__init__()
        self.ids = set()
        self.references = []
        self.feed(content)

    def handle_starttag(self, tag, attrs):
        values = dict(attrs)
        if values.get("id"):
            self.ids.add(values["id"])
        for key in ("href", "src"):
            if values.get(key):
                self.references.append((key, values[key]))


def check(directory, expected=()):
    directory = directory.resolve()
    pages = {p.resolve(): Page(p.read_text(encoding="utf-8"))
             for p in directory.rglob("*.html")}
    errors = []
    if not (directory / "index.html").is_file():
        errors.append("Missing rendered index.html")
    for rel in expected:
        if not (directory / rel).is_file():
            errors.append(f"Missing rendered page: {rel}")

    def inspect(source, value, asset=False):
        url = urlsplit(value)
        if url.scheme or url.netloc:
            if asset and url.scheme != "data":
                errors.append(f"{source.relative_to(directory)}: remote asset {value}")
            return
        if url.path.startswith("/"):
            errors.append(f"{source.relative_to(directory)}: root-relative link breaks /GMoQ/: {value}")
            return
        target = (source.parent / unquote(url.path)).resolve() if url.path else source
        if not target.is_relative_to(directory):
            errors.append(f"{source.relative_to(directory)}: link leaves site: {value}")
        elif not target.exists():
            errors.append(f"{source.relative_to(directory)}: missing file: {value}")
        elif url.fragment and target in pages and unquote(url.fragment) not in pages[target].ids:
            errors.append(f"{source.relative_to(directory)}: missing anchor: {value}")

    for path, page in pages.items():
        for kind, value in page.references:
            inspect(path, value, asset=kind == "src")
    for path in directory.rglob("*.css"):
        for value in re.findall(r"url\(\s*['\"]?([^)'\"]+)", path.read_text(encoding="utf-8")):
            inspect(path.resolve(), value.strip(), asset=True)
    return errors


def main():
    source = Path(__file__).resolve().parents[1]
    expected = [str(p.relative_to(source).with_suffix(".html"))
                for p in [*source.glob("*.qmd"), *(source / "recipes").glob("*.qmd")]]
    errors = check(source / "dist", expected)
    if errors:
        print("\n".join(errors), file=sys.stderr)
        return 1
    print(f"Checked {len(expected)} pages, internal links, anchors, images and CSS assets.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
