"""Exercise the guard against forced generated files and broken preview links."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check_source import check as check_source
from check_site import check as check_site


class SourcePolicyTests(unittest.TestCase):
    def test_rejects_force_added_outputs_but_accepts_source_assets(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            subprocess.run(["git", "init", "-q"], cwd=root, check=True)
            (root / ".gitignore").write_text("cookbook/dist/\n")
            good = ["cookbook/index.qmd", "cookbook/templates/book.html",
                    "cookbook/figures/example.svg"]
            bad = ["cookbook/dist/index.html", "cookbook/_includes/model-index.qmd",
                   "cookbook/assets/catalog.js", "cookbook/recipes/exported.html",
                   "cookbook/download.zip"]
            for name in good + bad:
                path = root / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("example")
            subprocess.run(["git", "add", "--", *good], cwd=root, check=True)
            self.assertEqual(check_source(root), [])
            subprocess.run(["git", "add", "--force", "--", *bad], cwd=root, check=True)
            self.assertEqual(set(check_source(root)), set(bad))


class SiteTests(unittest.TestCase):
    def test_relative_pages_and_assets_work_under_a_project_subpath(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "recipes").mkdir()
            (root / "index.html").write_text('<h1 id="models">Models</h1><a href="recipes/demo.html">Demo</a>')
            (root / "recipes/demo.html").write_text('<a href="../index.html#models">Back</a><img src="../plot.svg">')
            (root / "plot.svg").write_text('<svg xmlns="http://www.w3.org/2000/svg"/>')
            self.assertEqual(check_site(root, ["recipes/demo.html"]), [])

    def test_reports_missing_assets_anchors_and_absolute_project_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "index.html").write_text('<img src="missing.svg"><a href="#absent">Anchor</a><a href="/methods.html">Bad path</a>')
            failures = check_site(root, ["new-model.html"])
            self.assertEqual(len(failures), 4)
            self.assertTrue(any("missing file" in item for item in failures))
            self.assertTrue(any("missing anchor" in item for item in failures))
            self.assertTrue(any("root-relative" in item for item in failures))
            self.assertTrue(any("new-model.html" in item for item in failures))


if __name__ == "__main__":
    unittest.main()
