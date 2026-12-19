"""End-to-end SuperPhylo workflow orchestrator (QC -> MSA -> Trim -> Tree -> SuperMRE -> Analysis)."""

from __future__ import annotations

import shutil
from dataclasses import asdict
from pathlib import Path
from typing import Dict, List, Optional

from .analysis.diagnostics import export_itol_annotations, run_diagnostics
from .analysis.report import generate_markdown_report
from .analysis.taxonomy import evaluate_taxonomy_multi_rank
from .analysis.topology import inspect_tree
from .config import RunConfig, parse_gpu_ids, stratified_replicates
from .consensus import build_consensus, refit_branch_lengths, restore_leaf_ids
from .msa import run_msa_ensemble
from .qc import run_input_qc
from .runner import write_json_atomic
from .tree import detect_msa_alphabet, run_tree_ensemble
from .trim import run_msa_trimming


def _resolve_msa_inputs(inputs: List[Path]) -> List[Path]:
    files: List[Path] = []
    exts = (".afa", ".fa", ".fasta", ".zst", ".gz")
    for p in inputs:
        if p.is_dir():
            files.extend(
                sorted(
                    x for x in p.iterdir()
                    if x.is_file() and x.suffix.lower() in exts
                )
            )
        else:
            files.append(p)
    if not files:
        raise FileNotFoundError(f"No MSA files found in: {[str(p) for p in inputs]}")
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
            "sanitize_ids": cfg.sanitize_ids,
            "dedup": cfg.dedup,
            "tree_engine": cfg.tree_engine,
            "tree_model": cfg.tree_model,
            "tree_gamma": cfg.tree_gamma,
            "double_precision": cfg.double_precision,
            "tree_ext": cfg.tree_ext,
            "gpus": cfg.gpus,
            "threads": cfg.threads,
            "workers": cfg.workers,
            "use_shm": cfg.use_shm,
            "strict_binary": cfg.strict_binary,
            "collapse_exact": cfg.collapse_exact,
            "collapse_proj": cfg.collapse_proj,
            "refit_branch_lengths": cfg.refit_branch_lengths,
            "keep_work": cfg.keep_work,
            "force": cfg.force,
            "tools": cfg.tools.as_dict(),
        },
    )

    summary: Dict = {}
    id_map_tsv: Optional[Path] = None
    alphabet: str = "protein"

    if cfg.msa_inputs:
        trimmed_files = _resolve_msa_inputs(cfg.msa_inputs)
        alphabet = detect_msa_alphabet(trimmed_files[0], zstd_bin=cfg.tools.zstd)
        summary["alphabet"] = alphabet
    else:
        assert cfg.input_fasta is not None
        qc_res = run_input_qc(
            cfg.input_fasta,
            work / "qc",
            sanitize_ids=cfg.sanitize_ids,
            dedup=cfg.dedup,
            zstd_bin=cfg.tools.zstd,
            force=cfg.force,
        )
        summary["qc"] = qc_res
        alphabet = qc_res["alphabet"]
        if qc_res.get("id_map_tsv"):
            id_map_tsv = Path(qc_res["id_map_tsv"])
        if cfg.until == "qc":
            return summary

        effective_fa = Path(qc_res["effective_fasta"])
        msa_files = run_msa_ensemble(effective_fa, work / "msa" / "raw", reps, cfg)
        if cfg.until == "align":
            summary["msa_files"] = [str(p) for p in msa_files]
            return summary

        trimmed_files = run_msa_trimming(msa_files, work / "msa" / "trimmed", cfg)
        if not cfg.keep_work:
            for raw_msa in msa_files:
                raw_msa.unlink(missing_ok=True)
        if cfg.until == "trim":
            summary["trimmed_files"] = [str(p) for p in trimmed_files]
            return summary

    tree_files = run_tree_ensemble(trimmed_files, work / "trees", cfg, alphabet=alphabet)
    if cfg.until == "tree":
        summary["tree_files"] = [str(p) for p in tree_files]
        return summary

    consensus_raw_nwk = work / "consensus_raw.nwk"
    consensus_nwk = out / "superphylo.nwk"
    summary["supermre"] = build_consensus(
        tree_files,
        consensus_raw_nwk,
        supermre_bin=cfg.tools.supermre,
        threads=cfg.threads,
        stats_json=work / "supermre_stats.json",
        edge_table=work / "supermre_edges.tsv",
        strict_binary=cfg.strict_binary,
        collapse_exact=cfg.collapse_exact,
        collapse_proj=cfg.collapse_proj,
    )

    working_final = consensus_raw_nwk
    if cfg.refit_branch_lengths:
        tree_bin = cfg.tools.superfasttree if cfg.tree_engine == "superfasttree" else cfg.tools.veryfasttree
        if tree_bin is None:
            raise FileNotFoundError(f"Tree binary for engine '{cfg.tree_engine}' not found.")
        gpu_ids = parse_gpu_ids(cfg.gpus)
        refit_nwk = work / "consensus_mllen_ebc.nwk"
        summary["refit"] = refit_branch_lengths(
            consensus_raw_nwk,
            trimmed_files[0],
            refit_nwk,
            tree_bin=tree_bin,
            model=cfg.tree_model,
            alphabet=alphabet,
            gamma=cfg.tree_gamma,
            double_precision=cfg.double_precision,
            threads=cfg.threads,
            ext=None if cfg.tree_ext == "AUTO" else cfg.tree_ext,
            gpu_id=gpu_ids[0] if gpu_ids else None,
            diag_bin=cfg.tools.superphylo_diag,
            zstd_bin=cfg.tools.zstd,
            use_shm=cfg.use_shm,
        )
        working_final = refit_nwk

    if id_map_tsv is not None and id_map_tsv.is_file():
        n_restored = restore_leaf_ids(working_final, id_map_tsv, consensus_nwk)
        summary["restored_leaf_ids"] = n_restored
    else:
        shutil.copyfile(working_final, consensus_nwk)

    summary["output_tree"] = str(consensus_nwk)
    if cfg.until == "supermre":
        write_json_atomic(out / "summary.json", summary)
        return summary

    # Stage 6: Downstream diagnostics, iTOL annotations, multi-rank taxonomy, and Markdown report
    cons_diag_dir = out / "diagnostics" / "consensus"
    single_diag_dir = out / "diagnostics" / "single_tree"
    diag_target = working_final if id_map_tsv is not None else consensus_nwk

    if len(tree_files) >= 2:
        summary["diagnostics_consensus"] = run_diagnostics(
            diag_target,
            tree_files,
            out_dir=cons_diag_dir,
            threads=cfg.threads,
            diag_bin=cfg.tools.superphylo_diag,
        )
        summary["diagnostics_single_tree"] = run_diagnostics(
            tree_files[0],
            tree_files,
            out_dir=single_diag_dir,
            threads=cfg.threads,
            diag_bin=cfg.tools.superphylo_diag,
        )
        n_leaves = summary["diagnostics_consensus"]["n_leaves"]
        itol_exports = export_itol_annotations(cons_diag_dir, out / "itol", n_leaves=n_leaves)
        if itol_exports:
            summary["itol"] = itol_exports
    else:
        summary["topology"] = inspect_tree(consensus_nwk)

    if cfg.taxonomy_path is not None:
        rep_for_tax = None if id_map_tsv is not None else tree_files
        summary["taxonomy"] = evaluate_taxonomy_multi_rank(
            consensus_nwk,
            cfg.taxonomy_path,
            tax_col="all",
            replicate_trees=rep_for_tax,
            out_dir=out / "taxonomy",
            threads=cfg.threads,
            diag_bin=cfg.tools.superphylo_diag,
        )

    report_md = generate_markdown_report(
        summary,
        out / "report.md",
        diag_dir=cons_diag_dir if cons_diag_dir.is_dir() else None,
        single_diag_dir=single_diag_dir if single_diag_dir.is_dir() else None,
    )
    summary["report_md"] = str(report_md)
    write_json_atomic(out / "summary.json", summary)
    return summary
