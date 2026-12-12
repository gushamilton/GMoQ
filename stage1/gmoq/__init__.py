"""G-MoQ (Genomic Method of Quantiles), Stage 1: RIF quantile GWAS."""

__version__ = "0.9.0"

from .core import (
    run_stage1,
    compute_rif,
    compute_cdf,
    compute_cdf_nuisance,
    compute_block_scores,
    RESPONSE_MODE_RIF,
    RESPONSE_MODE_CDF,
    RESPONSE_MODES,
)
from .store import open_store, convert_stage1_to_gmoq
