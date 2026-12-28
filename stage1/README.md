# Stage 1: RIF quantile GWAS (`gmoq-stage1`)

For every SNP in a BGEN or PLINK 2 fileset, Stage 1 estimates its effect on 45 quantiles of the phenotype
(unconditional quantile regression via the recentered influence function, RIF) and the
covariance of those effects across quantiles. Stage 2 reads the output.

## Install

```bash
conda env create -f environment.yml && conda activate gmoq
pip install .
```

Without conda, or if something goes wrong: [../docs/BUILD.md](../docs/BUILD.md).

## Run

```bash
gmoq-stage1 \
    --bgen data/chr22.bgen \
    --pheno pheno.txt --pheno-col bmi \
    --covar covar.txt \
    --out results/chr22 \
    --threads 8
```

### Inputs

- **`--bgen`**: BGEN v1.2 dosages. Effects are per copy of allele 1 (`effect_allele` in the
  output). Index it with `bgenix -index` and pass `--snps`: Stage 1 then reads only those
  variants and decodes them in parallel, which is much faster.
- **`--pfile`** accepts a PLINK 2 prefix. See [PLINK 2 filesets](#plink-2-filesets).
- **`--pheno`**: space- or tab-delimited, header `FID IID <columns>`, the raw phenotype (Stage 1
  builds the RIF itself). FID must match BGEN sample IDs or the unique PSAM IIDs. Only `NA` means
  missing.
- **`--covar`** (optional): same layout. All non-ID columns are used unless you pass
  `--covar-col`. Covariates are projected out of the RIF and the genotypes, not out of Y.
- **`--sample`**: only if the BGEN does not embed sample IDs.

The log reports the samples loaded, the rows dropped and why, and the samples matched to the
genotype file. Read it.

### Options you are likely to use

| option | default | what it does |
|---|---|---|
| `--pheno-col` / `--pheno-cols a,b` | | one phenotype, or several in one genotype pass (samples complete for all of them) |
| `--covar-col` | all | which covariates to use |
| `--snps FILE` | all | restrict to these rsIDs (one per line) |
| `--keep FILE` | all | restrict to these FIDs (one per line) |
| `--threads` | 1 | set to the number of physical cores |
| `--blocks` | 1000 | jackknife blocks; use fewer (e.g. 100) below N of about 5,000 |
| `--taus` | 45 from 0.02 to 0.98 | comma-separated quantile grid |
| `--output-format` | `gzip` | `pcodec` stores the pooled-only table in a lossless archive |
| `--loco-preds FILE` | | REGENIE step 1 `.loco` or `_pred.list`; added to the covariate basis |

`gmoq-stage1 --help` lists every option.

### Several phenotypes in one pass

For continuous traits measured on the **same participants** with the same
covariates, group columns in a single analysis.

```bash
gmoq-stage1 --pfile data/chr22 --pheno pheno.txt --pheno-cols height,weight \
  --covar covar.txt --cov-mode pooled-only --threads 2 --out results/chr22
```

The binned pooled kernel computes the genotype mean, filters, residual
sum of squares and covariate projection once per variant. Each trait keeps
its own quantile cutpoints, densities, bin sums and covariance. The two
output prefixes in this example are `results/chr22.height` and
`results/chr22.weight`.

**By default, all requested columns must be observed on a row for that
row to enter the fit.** To retain the eligible participants for each
trait when measurements are missing, add `--per-trait-samples`.

```bash
gmoq-stage1 --bgen data/chr22.bgen --bgen-decoder native \
  --pheno pheno.txt --pheno-cols height,weight,bmi --per-trait-samples \
  --covar covar.txt --cov-mode pooled-only --threads 4 --out results/chr22
```

Stage 1 applies the shared keep list and covariate exclusions, then groups
traits with exactly the same observed rows. Equal sample counts alone do
not establish a match. The groups share a genotype pass. Each group matches
its own participants to the genotype file and fits its own covariate basis.
Check the matched counts in the log or each trait's `.sigma0.meta.json`.
For comparisons that require identical participants, keep the default.

This option uses the numeric table reader. Use unique phenotype FIDs,
numeric traits and covariates, and `NA` for missing values. It requires
`--cov-mode pooled-only` and indexed native BGEN or `--pfile`. For LOCO
or separate covariates and keep lists, use `--jobs` instead.

Each distinct sample needs a worker and a separate covariate basis. Each
trait also needs its own buffers. Start with a small panel and measure peak
memory. Stage 1 stops before allocating group designs if the number of
groups exceeds the larger of 8 and `--threads`. Split the panel or set
`--max-sample-groups` to an explicit limit for your machine.

### Separate analysis options in one pass

Each phenotype can have its own sample list, covariates and LOCO file. Put one analysis per
line in a text file, with the options that differ, and give the shared options once:

```text
--pheno pheno.txt --pheno-col bmi --keep keep_bmi.txt --covar covar.txt --out results/bmi_chr22
--pheno pheno.txt --pheno-col ldl --keep keep_ldl.txt --covar covar.txt --out results/ldl_chr22
```

```bash
gmoq-stage1 --jobs jobs.txt --bgen data/chr22.bgen --snps hm3_chr22.txt --threads 8
```

Stage 1 reads each variant once and stores dosages only for samples matched to at least one
analysis. Each line uses its own matched samples and produces the same output as running it alone.

### Full sample and two halves in one pass

For the same phenotype, reuse the same input paths and column selections on
the command line. Put the following three lines in `split.txt`.

```text
--out results/full
--keep A.txt --out results/A
--keep B.txt --out results/B
```

```bash
gmoq-stage1 --pfile data/chr22 --jobs split.txt --pheno pheno.txt \
  --pheno-col bmi --covar covar.txt --fast-inputs --threads 3 \
  --batch-size 32 --min-sample-match 1 --cov-mode pooled-only
```

For an indexed BGEN, replace `--pfile data/chr22` with
`--bgen data/chr22.bgen --bgen-decoder native`. To run only the halves,
omit the first line of `split.txt`. Each job fits its own quantiles, density,
covariate basis and covariance. Each fit needs additional time and memory.
For smaller pooled output add `--output-format pcodec` with the Pcodec extra installed.

Prepare the keep lists in advance. Check that the two lists are disjoint
and cover the intended sample after exclusions. Stage 1 allows overlapping
jobs and does not enforce a partition. For prediction, keep related
participants together and fit any training-dependent adjustments within
each training fold. A full-sample fit includes both halves.

For the fastest pooled scans keep phenotype rows in genotype file order.
On CPUs with AVX2 and FMA, Stage 1 can calculate bin sums for four variants
at a time. Each variant keeps its own dosage mean, missing counts and sample
order. The scalar loop handles other processors, shuffled samples and
remaining variants. No extra compiler flags are required. The numeric
reader also shares missing-value and covariate ID checks across jobs.
The pooled kernel keeps its own copy of the covariate basis, so Stage 1
can release the original matrix before decoding.

With `--cov-mode pooled-only`, add `--gmoq-store` to produce an optional
`.gmoq` bundle at 0.01 Z precision. Each bundle uses the fitted cutpoints
and matched sample count for that job. The bundle holds one covariance
per trait, so use one chromosome per LOCO invocation. This extra conversion
holds the score table in memory. Keep the original output for lossless use.

### Outputs

| file | contents |
|---|---|
| `{out}.stage1.tsv.gz` | per SNP: `snp_id chr bp effect_allele other_allele`, `beta_tau_*` and `se_tau_*` for each quantile, and `d_resid`. With `--cov-mode pooled-only`, `z_tau_*` instead (`se_tau = sqrt(diag(Sigma_0) / d_resid)`, `beta_tau = z_tau * se_tau`; Stage 2 does this for you) |
| `{out}.stage1.pco` | with `--output-format pcodec --cov-mode pooled-only`, a lossless archive of the same table, including variant identifiers, alleles, all printed Z scores and `d_resid` |
| `{out}.sigma0.tsv.gz`, `{out}.sigma0.meta.json` | pooled cross-quantile covariance, used by Stage 2 by default |
| `{out}.cov.gz`, `{out}.cov.scale.gz`, `{out}.cov.ids.tsv.gz`, `{out}.cov.meta.json` | per-SNP jackknife covariance, for Stage 2's `cov_source = "jackknife"` |

Keep these files together; Stage 2 reads the sidecars next to the file you give it. Variants
with more than two alleles, rsIDs with several BGEN records, and SNPs with minor allele count
below 5 are skipped.

To enable Pcodec, run `pip install '.[pcodec]'` from the `stage1` directory.
Use a separate output prefix for each scan so that its table stays paired with
its covariance files. Stage 2 accepts the archive directly when `gmoq-unpack`
is on the R session's `PATH`. To extract a plain TSV yourself, run
`gmoq-unpack results/chr22.stage1.pco results/chr22.stage1.tsv`.

## Python API

For small in-memory data:

```python
import numpy as np
from gmoq import run_stage1

G = np.random.binomial(2, 0.3, (5000, 100)).astype(float)   # N x M dosages
Y = np.random.randn(5000)                                    # raw phenotype
res = run_stage1(G, Y, taus=np.round(np.linspace(0.02, 0.98, 45), 3), n_threads=4)
res["betas"].shape, res["se"].shape, res["covariances"][0].shape   # (M, T), (M, T), (T, T)
```

## Tests

From the repository root (so the installed package, not the source tree, is imported):

```bash
python -m pytest stage1/tests -q
```

How the method works: [../docs/METHOD.md](../docs/METHOD.md).

## PLINK 2 filesets

Install the optional input reader with `python -m pip install './stage1[pgen]'`
from the repository root. Supply a prefix with .pgen, .psam and either .pvar
or .pvar.zst. This reads dosages directly without a BGEN conversion.

```bash
gmoq-stage1 --pfile data/chr22 --pheno pheno.txt --pheno-col bmi \
  --covar covar.txt --out results/chr22 --threads 2 --batch-size 32 \
  --min-sample-match 1 --cov-mode pooled-only
```

- **Identity.** Match the phenotype FID column to unique PSAM IID strings.
  Family IDs alone are insufficient. Check the matched count. This example
  requires every retained phenotype row to match.
- **Allele.** Count PVAR REF copies, using stored dosages where present and
  hard calls otherwise. The output names REF as effect allele. The reader
  maps missing genotype calls to missing dosages. For cross-format checks,
  align the BGEN first allele to REF and account for dosage quantisation.
  The pooled bin kernel handles the pgenlib missing code directly. A shared
  scan uses this path only when all jobs support it. If any job needs the
  exact or jackknife kernel the reader converts missing values to NaN for all jobs.
- **Variants.** Use stable PVAR IDs. Repeated IDs are excluded unless
  `--allow-multiallelic-rsids` is supplied. Multiallelic records are skipped.
  This reader supports diploid autosomes 1–22. Use `--snps` for a subset or
  omit it for a full scan. Use `--jobs` for distinct sample sets sharing one
  pass or `--pheno-cols` for a complete-case panel.
- **Memory.** Only selected samples are decoded. With N samples and width B,
  two float64 buffers use 16 × N × B bytes (one with `--no-pipeline`, three
  for `--jobs` on the union of samples). Default PGEN width is at most 500
  and targets at most 256 MiB per buffer. Sample metadata, PVAR metadata,
  duplicate checks and model state use additional memory. Use one chromosome
  per fileset.

## Reading large phenotype and covariate tables

Add `--fast-inputs` with either genotype format to read selected numeric
columns with NumPy. This can reduce start-up time and memory when many
samples share one covariate file. It changes neither the genotype decoder
nor the estimator. String FIDs retain leading zeroes. Keep lists, complete
case selection and warnings about numeric -9 values still apply. LOCO and
tables the numeric reader cannot parse use the general reader. Compare
matched counts and outputs on a subset before adopting a new input path.

Within one `--jobs` run the numeric reader parses each distinct combination
of path, table type and ordered column selection once. It retains those
source columns through sample matching. Each job applies its own filters.
The reader releases the shared tables before allocating the genotype buffers.

## Scanning a complete indexed BGEN

For a diploid layout 2 BGEN and its matching .bgi, explicitly request the
native decoder to avoid constructing a chromosome-length SNP list.

```bash
gmoq-stage1 --bgen data/chr22.bgen --bgen-decoder native \
  --pheno pheno.txt --pheno-col bmi --covar covar.txt --fast-inputs \
  --out results/chr22 --threads 2 --batch-size 32 \
  --min-sample-match 1 --cov-mode pooled-only
```

Use `--sample` if required for the sample IDs. Without `--snps`, the native
reader processes the index in file order, 4,096 retained records at a time.
SQLite may need temporary space for sorting and duplicate ID checks. Use
local temporary storage within the approved analysis environment. The
default batch width for an explicit native scan targets at most 256 MiB
of float64 dosages per buffer. Compressed records, decoder scratch, sample
metadata and analysis state need additional space.

Both phased and unphased diploid biallelic records count the first allele.
For phased records the decoder sums its two haplotype probabilities.
Use a freshly generated index. The reader checks record counts, offsets
and decoded identities, and stops on discrepancies. Discard partial results
from failed runs. Mixed ploidy is unsupported. Zstd needs libzstd at build
time. The automatic whole-file mode continues to use the general reader.
It can round fractional dosages differently from the native decoder. Use
the same decoder for both sides of a performance comparison.
