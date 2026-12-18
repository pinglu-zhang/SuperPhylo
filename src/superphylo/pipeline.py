"""End-to-end SuperPhylo workflow orchestrator (QC -> MSA -> Trim -> Tree -> SuperMRE -> Analysis)."""

from __future__ import annotations

import shutil
from dataclasses import asdict
from pathlib import Path
from typing import Dict, List

from .analysis.rogue import summarize_ensemble_splits
from .analysis.taxonomy import evaluate_monophyly
from .analysis.topology import inspect_tree
from .config import RunConfig, stratified_replicates
from .consensus import build_consensus, refit_branch_lengths
from .msa import run_msa_ensemble
from .qc import run_input_qc
from .runner import write_json_atomic
from .tree import run_tree_ensemble
from .trim import run_msa_trimming


def _resolve_msa_inputs(inputs: List[Path]) -> List[Path]:
    files: List[Path] = []
    for p in inputs:
        if p.is_dir():
            files.extend(sorted(x for x in p.iterdir() if x.is_file() and x.suffix in (".afa", ".fa", ".fasta", ".zst")))
        else:
            files.append(p)
    return files


def run_pipeline(cfg: RunConfig) -> Dict:
    """Execute the SuperPhylo workflow from FASTA or existing MSA(s)."""
    out = cfg.output_dir
    work = out / "work"
    work.mkdir(parents=True, exist_ok=True)
    reps = stratified_replicates(cfg.replicates)

    write_json_atomic(
        work / "run_config.json",
        {
            "input_fasta": str(cfg.input_fasta) if cfg.input_fasta else None,
            "msa_inputs": [str(p) for p in cfg.msa_inputs] if cfg.msa_inputs else None,
            "output_dir": str(cfg.output_dir),
            "replicates": [asdict(r) for r in reps],
            "until": cfg.until,
            "msa_mode": cfg.msa_mode,
            "max_gap_fraction": cfg.max_gap_fraction,
            "tree_engine": cfg.tree_engine,
            "tree_model": cfg.tree_model,
            "tree_gamma": cfg.tree_gamma,
            "double_precision": cfg.double_precision,
            "tree_ext": cfg.tree_ext,
            "gpus": cfg.gpus,
            "threads": cfg.threads,
            "workers": cfg.workers,
            "tools": cfg.tools.as_dict(),
        },
    )

    summary: Dict = {}
    if cfg.msa_inputs:
        trimmed_files = _resolve_msa_inputs(cfg.msa_inputs)
    else:
        assert cfg.input_fasta is not None
        summary["qc"] = run_input_qc(cfg.input_fasta, work / "qc")
        if cfg.until == "qc":
            return summary
        msa_files = run_msa_ensemble(cfg.input_fasta, work / "msa" / "raw", reps, cfg)
        if cfg.until == "align":
            summary["msa_files"] = [str(p) for p in msa_files]
            return summary
        trimmed_files = run_msa_trimming(msa_files, work / "msa" / "trimmed", cfg)
        if cfg.until == "trim":
            summary["trimmed_files"] = [str(p) for p in trimmed_files]
            return summary

    tree_files = run_tree_ensemble(trimmed_files, work / "trees", cfg)
    if cfg.until == "tree":
        summary["tree_files"] = [str(p) for p in tree_files]
        return summary

    consensus_nwk = out / "superphylo.nwk"
    summary["supermre"] = build_consensus(
        tree_files,
        consensus_nwk,
        supermre_bin=cfg.tools.supermre,
        threads=cfg.threads,
        stats_json=work / "supermre_stats.json",
    )

    if cfg.refit_branch_lengths:
        tree_bin = cfg.tools.superfasttree if cfg.tree_engine == "superfasttree" else cfg.tools.veryfasttree
        if tree_bin is None:
            raise FileNotFoundError(f"Tree binary for engine '{cfg.tree_engine}' not found.")
        refit_nwk = work / "consensus_mllen.nwk"
        summary["refit"] = refit_branch_lengths(
            consensus_nwk,
            trimmed_files[0],
            refit_nwk,
            tree_bin=tree_bin,
            model=cfg.tree_model,
            gamma=cfg.tree_gamma,
            double_precision=cfg.double_precision,
            threads=cfg.threads,
            ext=None if cfg.tree_ext == "AUTO" else cfg.tree_ext,
        )
        shutil.copyfile(refit_nwk, consensus_nwk)

    summary["output_tree"] = str(consensus_nwk)
    if cfg.until == "supermre":
        return summary

    summary["topology"] = inspect_tree(consensus_nwk)
    summary["ensemble"] = summarize_ensemble_splits(tree_files)
    if cfg.taxonomy_path is not None:
        summary["taxonomy"] = evaluate_monophyly(consensus_nwk, cfg.taxonomy_path)
    write_json_atomic(out / "summary.json", summary)
    return summary
