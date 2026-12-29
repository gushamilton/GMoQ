# Running Stage 1 in Restricted Trusted Research Environments (TREs)

Restricted Trusted Research Environments (such as Our Future Health, UK Biobank RAP, or air-gapped institutional clusters) often prohibit outbound internet access, binary uploads, or non-allowlisted system libraries. G-MoQ Stage 1 supports two deployment routes for these environments.

## 1. Zero-Armadillo C++ build (fastest, when a C++ compiler is available)

Stage 1 (`gmoq._stage1_cpp`) has **no Armadillo, BLAS, or LAPACK dependency**. Building from source requires only:

- Python >= 3.10
- a C++14 compiler (`g++` or `clang++`)
- `pybind11` headers
- `zlib` headers (`zlib1g-dev` on Debian/Ubuntu)

`libdeflate`, `libzstd`, and OpenMP are optional and auto-detected at build time.

```bash
pip install --no-build-isolation --no-deps ./stage1
```

## 2. Pure-Python + Numba pooled backend (no C++ compiler or `bgen` package)

When a C++ compiler or binary extension upload is unavailable, `--cov-mode pooled-only` can run entirely in pure Python using NumPy, `scipy`, and the optional `numba` package:

- **Compute kernel (`--backend numba`):** implements the same $O(N)$ bin-prefix pooled Stage 1 estimator as the C++ `PooledBinPlan` path, including shared multi-trait projection (`--pheno-cols`) and trait-specific sample masks (`--per-trait-samples`).
- **Indexed BGEN reader (`--bgen-decoder numba`):** decodes layout-2 biallelic diploid BGEN files directly from `.bgen` + `.bgi` using Python's standard `sqlite3` and `zlib` modules plus Numba bit-unpacking (and optional `zstandard` for zstd-compressed BGEN). It does not require the `bgen` package or `cbgen`.
- **PLINK 2 PGEN reader (`--pfile`):** uses `pgenlib` with direct `-9` missing-sentinel handling.

Example pooled-only scan with zero compiled G-MoQ extensions:

```bash
gmoq-stage1 \
  --bgen chr22.bgen --sample chr22.sample \
  --pheno pheno.txt --pheno-cols trait1,trait2 \
  --covar covar.txt \
  --cov-mode pooled-only \
  --backend numba \
  --bgen-decoder numba \
  --fast-inputs \
  --threads 2 \
  --out results/chr22
```

When `_stage1_cpp` is absent and `numba` is installed, `--backend auto` and `--bgen-decoder auto` select the Numba pooled path automatically for `--cov-mode pooled-only`.

## 3. Compact `.gmoq` storage without `pcodec`

`pcodec` is a Rust library (not C++) and is not currently on `ourfuturehealth/tre-package-access`. When `--gmoq-store` is passed without `pcodec` installed (or with `--gmoq-store-codec zlib`), Stage 1 automatically uses a pure-stdlib **`zlib-shuffle`** codec on the same `0.01` Z-score quantile-delta `int16` arrays (`chr{cc}.ztau.zlib` + `manifest.json`), which `GmoqStore` reads transparently:

- **Size (45 quantiles, 10M variants, realistic correlated null Z-scores):** ~0.48 GB (`8.57 bits/val`), within **1.16×** of `pcodec` (~0.42 GB) and **~3.5× smaller** than `.stage1.tsv.gz`.
- Decoded arrays are bit-identical to `pcodec` (including `.exc.npz` float32 overflow patching).

## Notes for Our Future Health (OFH)

As of December 2026, restricted OFH workspaces allowlist `numba`, `Pgenlib`, and `pybind11` via the OFH PyPI proxy and permit plain-text `.py` scripts through Airlock review, while blocking external `dx upload` directly into restricted projects and not yet allowlisting `gmoq`, `bgen`, `libdeflate`, or `pcodec`:

- Prefer `--bgen-decoder numba` (or `--pfile` via `Pgenlib`) over `cbgen` / `bgen-reader` for whole-genome scans.
- Use `--gmoq-store` (automatic `zlib-shuffle` fallback) for compact storage when `pcodec` is unavailable.
- Always verify live BGEN compression (`zlib` vs `zstd`), bit depth, ploidy, and cold storage I/O inside an approved workspace before budgeting a full scan.
- Stage 2 (`gmoq` R package) uses standard CRAN packages (`Rcpp`, `RcppArmadillo`, `data.table`) and runs on Stage 1 summary statistics.
