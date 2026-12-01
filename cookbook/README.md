# G-MoQ Cookbook

The cookbook is the GitHub Pages site for [gushamilton/GMoQ](https://github.com/gushamilton/GMoQ):
**https://gushamilton.github.io/GMoQ/**. Its editable source lives in this folder. The existing
package documentation stays in `docs/` on GitHub.

This edition accompanies Hamilton et al., *Dissecting complex genetic effects and phenotype
scale with the Genomic Method of Quantiles*, manuscript v7.2. The scientific examples identify
the [GMoQ](https://github.com/gushamilton/GMoQ/tree/166635d49527e27f8a714247d551c17093e02a55) and
[paper-code](https://github.com/gushamilton/gmoq-paper-code/tree/031aae98736aeffd4ab1da8d457d2a9ac5c367bd)
revisions used. Figures are labelled as released aggregate results, simulations or schematics.

## Edit a page — no local installation required

1. Open the relevant `.qmd` file on GitHub and click **Edit** (the pencil).
2. Change the text, captions or code examples. Keep the page's YAML metadata and figure paths.
3. Commit to a branch and open a pull request. The **Cookbook / Build and check cookbook** job
   renders the complete site and checks its internal links, assets and source-only policy.
4. To inspect it, open that workflow run and download **cookbook-preview** under **Artifacts**.
   Unzip the entire download and open `index.html`. A GitHub sign-in may be required to download
   artifacts. Preview downloads are retained for 14 days; rerun the build if one has expired.
5. Merge the pull request into `main`. The same workflow builds and publishes the site. A direct
   source commit to `main` also triggers publishing, but a pull request makes review easier.

The workflow runs when cookbook files or its build configuration change. It can also be run
manually from **Actions → Cookbook → Run workflow**, selecting `main` to publish.

| What you want to change | Source to edit |
|---|---|
| Homepage text and its worked example | `index.qmd` (the HTML block is editable source) |
| G-MoQ 101 | `methods.qmd` |
| Analytical decision guide | `decisions.qmd` |
| A model page, its title, summary or index card | `recipes/<model>.qmd` |
| Sources and editing information | `resources.qmd` |
| Scientific illustrations and thumbnail inputs | `figures/` and `assets/` |
| Shared layout, model-index shell and styling | `templates/` and `assets/book.css` |
| Rendering options | `_quarto.yml` |
| Automatic build and deployment | `../.github/workflows/cookbook.yml` |

Recipe metadata automatically supplies the model cards, family filters and search entries.
The homepage's editorial text is in `index.qmd`; do not edit generated includes to change it.

## Why source files are authoritative

The published HTML is **generated from** the `.qmd` files, templates, scripts and source assets.
A change made only to rendered HTML is lost the next time Quarto runs. Committing both the
source and rendered site creates two copies that can disagree: readers may see a correction
that is absent from the source, and a later build can silently undo it. Generated markup also
makes reviews and merge conflicts much larger, obscuring the actual scientific or copy edit.

Therefore **edit and commit the source; never upload or commit the rendered site**. GitHub
Actions renders the reviewed source in a clean environment with a fixed Quarto version,
checks the result, and deploys that exact build artifact. Git history records the substantive
changes, and reverting a source commit lets the workflow reproduce the earlier site.

Specifically, do not commit `dist/`, `_site/`, `.quarto/`, `_includes/`, `assets/catalog.js`,
rendered page `.html` files, or build/source-download ZIPs. `.gitignore` avoids accidental
adds, and `scripts/check_source.py` rejects them even if force-added. Hand-authored templates
in `templates/` are source and are allowed. Curated SVG figures and thumbnail assets are also
intentional inputs: a website build uses them without rerunning the scientific analyses.

Do not run `quarto publish gh-pages` or maintain a generated-output branch for this repository.
The **Cookbook** workflow publishes directly to Pages using an artifact. Downloads and the
previous internal Sites edition are snapshots; accepted edits belong here before publishing.

## First-time Pages setup — repository owner or maintainer

The workflow is ready before Pages is enabled: builds and preview downloads still work, but
publishing will fail at the Pages configuration step until this setting is made.

1. Open [Settings → Pages](https://github.com/gushamilton/GMoQ/settings/pages).
2. Under **Build and deployment → Source**, choose **GitHub Actions**. Do not choose a branch
   or the existing `docs/` folder. No separate `gh-pages` branch is needed.
3. If GitHub asks about the `github-pages` environment, allow deployments from `main`.
4. Open [Actions → Cookbook](https://github.com/gushamilton/GMoQ/actions/workflows/cookbook.yml)
   and choose **Run workflow → main**. Alternatively, rerun the failed deployment job of the
   most recent successful build while its artifact is still available.
5. Confirm **Publish cookbook to Pages** succeeds and open the URL in that job.

The workflow uses GitHub's short-lived `GITHUB_TOKEN`; no personal access token or repository
secret is needed. The build has read-only repository access. Only the deployment job gets
`pages: write` and `id-token: write`, and pull requests cannot run that job.

## Build and inspect locally

Install **Quarto 1.8.27** (the CI version) and Python 3. CI uses Python 3.12; the build scripts
use its standard library. From the repository root:

```sh
python3 cookbook/scripts/check_source.py
python3 -m unittest discover -s cookbook/scripts/tests -v
quarto render cookbook
python3 cookbook/scripts/check_site.py
quarto preview cookbook
```

Stage new source files before running `check_source.py`: it inspects the Git index, just as CI
inspects the committed checkout. `check_site.py` checks every rendered page, relative link,
fragment, image and CSS asset, including portability beneath `/GMoQ/`.

For the standalone source ZIP downloaded from the website, run `quarto render` and
`python3 scripts/check_site.py` from the extracted folder; the Git-index check is only for a
repository checkout. Open `dist/index.html` to inspect the result. Keep the entire `dist/`
folder together when sharing a local preview; never commit that folder to the repository.

The R examples and recorded console output are displayed without execution. No R install,
GMoQ install, cohort access or scientific data download is required for a website build.
The pre-render script generates the index and search catalogue. The post-render script makes
`dist/gmoq-cookbook-source.zip` for readers; generated files are excluded from that source ZIP.
All fonts and images are local. DM Sans and STIX Two Text licences are in `assets/fonts/`.

## Add a model

1. Copy `recipes/variance-qtl.qmd` to `recipes/my-model.qmd`. Keep the front matter, set `slug`
   to the filename stem and choose an integer `order`. Update `title`, `family`, `example`,
   `summary` and `keywords`. Keep these values on one line, with double-quoted text and an
   unquoted integer. Retain `basepath: ".."` and `recipe: true`.
2. Explain the phenotype and statistical model before the implementation. Show quantile
   placement, expected genetic profiles, the core analysis and how to interpret its output.
   Label simulated illustrations and quote the source of empirical results. R examples use
   fenced `r` blocks (not executable `{r}` chunks), followed where useful by `text` output.
   Explain each project-specific function at its first use on the page: its purpose, the
   arguments used, input structure and returned object. Distinguish installed-package functions
   from sourced paper helpers; do not add tutorials for general R functions. Keep the fuller
   PCA-to-hypothesis walkthrough in 101 and the decision guide, without adding it to every recipe.
   Distinguish loading saved output from running a new analysis, particularly a subgroup GWAS,
   and explain what a follow-up supports without treating it as independent replication.
3. Add figures in `figures/` and update relative image paths, alt text and captions. Add an
   `assets/my-model-thumb.svg` if needed; otherwise the index uses its generic schematic.
4. Render and run the checks above, then submit the source files. The `recipes/*.qmd` render
   pattern and index builder discover the page automatically; do not hand-edit a page list.

## Regenerate scientific figures separately

The checked-in figures are sufficient to render the book. To regenerate them, obtain the
paper-code revision linked above and install numpy, scipy, pandas and matplotlib. From this
folder, with the path adjusted to your checkout:

```sh
python scripts/plot_continuous.py --paper /path/to/gmoq-paper-code
python scripts/plot_discrete.py /path/to/gmoq-paper-code
python scripts/plot_index.py
quarto render
```

Inspect changed figures and update the relevant page captions and provenance. This is a
separate scientific update, not a prerequisite for copy editing. Do not commit individual
participant data or non-public results.

## If a build or publication fails

- **Source-only check:** unstage/remove the reported generated files from Git; keep the edits
  in their `.qmd`, template or asset source. Rendering locally does not make outputs source.
- **Render/link check:** read the failing step, correct the source path or markup, and push a
  source fix. A failed build never reaches publication, so the last successful site remains.
- **Pages configuration error:** complete the one-time setup above, then rerun on `main`.
- **Environment approval required:** have an authorised maintainer review the deployment in
  GitHub. Do not bypass the environment's protections.
- **Rollback:** revert the source commit and merge/push that revert to `main`; the workflow
  republishes the corresponding source. Do not patch or upload an old rendered folder.

References: [Quarto CI](https://quarto.org/docs/publishing/ci.html) and
[GitHub Pages custom workflows](https://docs.github.com/en/pages/getting-started-with-github-pages/using-custom-workflows-with-github-pages).
