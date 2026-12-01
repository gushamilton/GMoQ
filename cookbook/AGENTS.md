# Editing the cookbook

Read `README.md` here for the publishing workflow and the reason for the source-only rule.

- Edit `index.qmd` for homepage copy, the other root `.qmd` files for the guides, and
  `recipes/*.qmd` for models. Recipe front matter supplies index cards and search metadata.
- Do not edit or commit `dist/`, `_site/`, `.quarto/`, `_includes/`, `assets/catalog.js`,
  source ZIPs, or rendered page HTML. CI recreates them. Hand-authored HTML in `templates/`
  is source and may be edited; curated SVG figures and thumbnail assets are build inputs.
- Keep the R examples non-executing. Preserve the distinction between simulations, released
  aggregate results and explanatory schematics. Do not import individual-level data or
  non-public results. Regenerating a scientific figure is separate from publishing the text.
- At first use on each page, explain project-specific functions, the arguments used, input
  structure and outputs. Distinguish installed `gmoq` functions from sourced paper helpers;
  do not explain general R functions. Keep the model pages focused on their own narrative;
  the fuller PCA-to-hypothesis walkthrough belongs in 101 and the decision guide. A prior-model
  analysis, such as the testosterone mixture, need not start with PCA. Make clear when code
  loads saved results of a new GWAS rather than performing that GWAS, and explain what the
  follow-up evidence supports.
- Stage intended source changes, then run from the repository root:
  `python3 cookbook/scripts/check_source.py`,
  `python3 -m unittest discover -s cookbook/scripts/tests -v`,
  `quarto render cookbook`, and `python3 cookbook/scripts/check_site.py`.
- Do not use `quarto publish gh-pages`, create a generated-output branch, upload a rendered
  folder, or commit a downloaded site ZIP. The `Cookbook` workflow is the publishing route.
  A local render is for inspection only. To roll back, revert the source commit and let CI build.
- Keep `docs/` and the package source unchanged unless the task requires them to change.
  Cookbook copy/layout edits do not change package versions or require statistical reruns.
