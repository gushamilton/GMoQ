# Stage 1: RIF quantile GWAS (`gmoq-stage1`)

For every SNP in a BGEN file, Stage 1 estimates its effect on 45 quantiles of the phenotype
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
- **`--pheno`**: space- or tab-delimited, header `FID IID <columns>`, the raw phenotype (Stage 1
  builds the RIF itself). The first column (FID) must equal the BGEN sample IDs. Only `NA` means
  missing.
- **`--covar`** (optional): same layout. All non-ID columns are used unless you pass
  `--covar-col`. Covariates are projected out of the RIF and the genotypes, not out of Y.
- **`--sample`**: only if the BGEN does not embed sample IDs.

The log reports the samples loaded, the rows dropped and why, and the samples matched to the
BGEN. Read it.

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

## Optional Blood scan (experimental branch)

For pooled-only analyses, the native extension can use Blood for the per-SNP
pass over genotypes that counts observations, accumulates shifted dosage
sums and sums of squares, and records sums and missing counts by phenotype
quantile bin. C++ still handles genotype decoding, QC decisions, prefix sums,
covariate projection and final slopes. Python still builds the plan and writes
the output. The default build needs no Blood compiler.

To try it on Linux x86-64 with AVX2/BMI2, use an isolated environment with
the [usual dependencies](../docs/BUILD.md) and [Blood 0.0.25](https://github.com/anomalyco/blood/releases/tag/v0.0.25)
on PATH. Check the release checksum. The following commands start in the
repository root. Run the same pooled command with and without `--blood`
using separate output prefixes.

```bash
(cd stage1/blood && blood check && blood test --engine vm && blood lint)
GMOQ_BUILD_BLOOD=1 python -m pip install --no-cache-dir ./stage1
python -c 'from gmoq import core; assert core.cpp_ext.HAVE_BLOOD'
python -m pytest -q stage1/tests
gmoq-stage1 --bgen data/chr22.bgen --pheno pheno.txt --pheno-col bmi \
  --covar covar.txt --out results/trial --threads 4 --cov-mode pooled-only --blood
```

The static library is linked at build time. The flag requires a Blood-enabled
build and rejects `--exact-kernel` and `--no-bin-kernel`. It does not implement
jackknife covariance. For Python, pass `blood=True` to `compute_pooled_binned`
in `gmoq.core`. Remove the option to use C++ in the same build. Use a fresh
build directory or force a rebuild to switch build configurations. Keep the
compiler and development build outside production environments until verified.

## PLINK 2 filesets

Install the optional input reader with `python -m pip install './stage1[pgen]'`
from the repository root. Supply a prefix with .pgen, .psam and either .pvar
or .pvar.zst. No BGEN conversion or Blood compiler is needed.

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
  per fileset. The optional `--blood` flag uses the same PGEN reader.

### Reading large phenotype and covariate tables

Add `--fast-inputs` with either genotype format to read selected numeric
columns with NumPy. This can reduce start-up time and memory when many
samples share one covariate file. It changes neither the genotype decoder
nor the estimator. String FIDs retain leading zeroes. Keep lists, complete
case selection and warnings about numeric -9 values still apply. LOCO and
tables the numeric reader cannot parse use the general reader. Compare
matched counts and outputs on a subset before adopting a new input path.

The pooled bin kernel reads the pgenlib missing code directly for both C++
and Blood. Other kernels and mixed jobs receive a NaN-converted buffer.
No precision reduction or hard-call threshold is applied by this reader.

### Scanning a complete indexed BGEN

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
