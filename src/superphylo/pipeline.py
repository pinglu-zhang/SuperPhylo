"""End-to-end SuperPhylo workflow orchestrator (QC -> MSA -> Trim -> Tree -> Consensus -> Analysis)."""

from __future__ import annotations

from dataclasses import asdict
from pathlib import Path
from typing import Dict

from .config import RunConfig, stratified_replicates
from .consensus import build_consensus, refit_branch_lengths
from .msa import run_msa_ensemble
from .qc import run_input_qc
from .runner import write_json_atomic
from .tree import run_tree_ensemble
from .trim import run_msa_trimming


def run_pipeline(cfg: RunConfig) -> Dict:
    """Execute the full six-stage SuperPhylo workflow."""
    out = cfg.output_dir
    out.mkdir(parents=True, exist_ok=True)
    reps = stratified_replicates(cfg.replicates)

    write_json_atomic(
        out / "run_config.json",
        {
            "input_fasta": str(cfg.input_fasta),
            "output_dir": str(cfg.output_dir),
            "replicates": [asdict(r) for r in reps],
            "msa_mode": cfg.msa_mode,
            "max_gap_fraction": cfg.max_gap_fraction,
            "tree_engine": cfg.tree_engine,
            "tree_model": cfg.tree_model,
            "tree_gamma": cfg.tree_gamma,
            "double_precision": cfg.double_precision,
            "tree_ext": cfg.tree_ext,
            "threads": cfg.threads,
            "workers": cfg.workers,
            "tools": cfg.tools.as_dict(),
        },
    )

    qc_summary = run_input_qc(cfg.input_fasta, out / "qc")
    msa_files = run_msa_ensemble(cfg.input_fasta, out / "msa" / "raw", reps, cfg)
    trimmed_files = run_msa_trimming(msa_files, out / "msa" / "trimmed", cfg)
    tree_files = run_tree_ensemble(trimmed_files, out / "trees" / "replicates", cfg)

    consensus_nwk = out / "trees" / "consensus_topo.nwk"
    cons_stats = build_consensus(
        tree_files,
        consensus_nwk,
        supermre_bin=cfg.tools.supermre,
        threads=cfg.threads,
        stats_json=out / "trees" / "consensus_stats.json",
    )

    refit_meta = None
    if cfg.refit_branch_lengths:
        tree_bin = cfg.tools.superfasttree if cfg.tree_engine == "superfasttree" else cfg.tools.veryfasttree
        if tree_bin is None:
            raise FileNotFoundError(f"Tree binary for engine '{cfg.tree_engine}' not found.")
        refit_meta = refit_branch_lengths(
            consensus_nwk,
            trimmed_files[0],
            out / "trees" / "consensus_mllen.nwk",
            tree_bin=tree_bin,
            model=cfg.tree_model,
            gamma=cfg.tree_gamma,
            double_precision=cfg.double_precision,
            threads=cfg.threads,
            ext=cfg.tree_ext,
        )

    return {
        "qc": qc_summary,
        "consensus": cons_stats,
        "consensus_nwk": str(consensus_nwk),
        "refit": refit_meta,
    }
