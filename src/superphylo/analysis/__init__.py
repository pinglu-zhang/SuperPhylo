"""Downstream phylogenetic diagnostics, taxonomy evaluation, benchmarking, and reporting."""

from .benchmark import evaluate_against_reference
from .convergence import convergence_curve
from .diagnostics import export_itol_annotations, run_diagnostics
from .report import generate_markdown_report, write_tsv
from .rogue import summarize_ensemble_splits
from .taxonomy import evaluate_monophyly, evaluate_taxonomy_multi_rank
from .topology import inspect_tree, normalized_rf

__all__ = [
    "convergence_curve",
    "evaluate_against_reference",
    "evaluate_monophyly",
    "evaluate_taxonomy_multi_rank",
    "export_itol_annotations",
    "generate_markdown_report",
    "inspect_tree",
    "normalized_rf",
    "run_diagnostics",
    "summarize_ensemble_splits",
    "write_tsv",
]
