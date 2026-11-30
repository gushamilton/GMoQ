"""Reject tracked cookbook build output, even when added with git add --force."""
from pathlib import Path, PurePosixPath
import subprocess
import sys


def generated(path):
    p = PurePosixPath(path)
    if not p.parts or p.parts[0] != "cookbook":
        return False
    rel = p.relative_to("cookbook")
    return (
        any(part in {"dist", "_site", ".quarto", "_includes", "__pycache__"}
            for part in rel.parts)
        or str(rel) == "assets/catalog.js"
        or rel.suffix in {".zip", ".pyc", ".quarto_ipynb"}
        or (rel.suffix.lower() == ".html" and rel.parts[0] != "templates")
    )


def check(repo):
    paths = subprocess.check_output(
        ["git", "ls-files", "-z", "--", "cookbook/"], cwd=repo
    ).decode().split("\0")
    return [p for p in paths if p and generated(p)]


def main():
    repo = Path(__file__).resolve().parents[2]
    try:
        bad = check(repo)
    except subprocess.CalledProcessError:
        print("Run this check in the GMoQ Git checkout; see cookbook/README.md.", file=sys.stderr)
        return 1
    if bad:
        print("Generated cookbook files are tracked. Edit the source and remove these from Git:",
              file=sys.stderr)
        for path in bad:
            print("  " + path, file=sys.stderr)
        print("Why: generated edits are overwritten by the next build; see cookbook/README.md.",
              file=sys.stderr)
        return 1
    print("Cookbook source-only check passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
