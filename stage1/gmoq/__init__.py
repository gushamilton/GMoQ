"""G-MoQ (Genomic Method of Quantiles), Stage 1: RIF quantile GWAS."""

__version__ = "0.9.0.9005"

from .core import run_stage1, compute_rif, compute_block_scores
from .store import open_store, convert_stage1_to_gmoq
