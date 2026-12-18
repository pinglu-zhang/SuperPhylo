"""Unified command-line interface for SuperPhylo."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import List, Optional

from . import __version__
from .analysis.benchmark import evaluate_against_reference
from .analysis.taxonomy import evaluate_monophyly
from .analysis.topology import inspect_tree
from .config import RunConfig, ToolPaths
from .consensus import build_consensus
from .pipeline import run_pipeline
from .qc import run_input_qc


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="superphylo",
        description="SuperPhylo: perturbation-ensemble phylogenetics, rogue-resistant MRE consensus, and analysis.",
    )
    ap.add_argument("--version", action="version", version=f"superphylo {__version__}")
    sub = ap.add_subparsers(dest="command", required=True)

    # doctor
    sub.add_parser("doctor", help="Verify external engines (SuperMUSCLE, SuperFastTree, VeryFastTree, mre_consensus)")

    # qc
    p_qc = sub.add_parser("qc", help="Inspect FASTA input quality, alphabet, lengths, and ID hygiene")
    p_qc.add_argument("-i", "--input", type=Path, required=True, help="Input FASTA file")
    p_qc.add_argument("-o", "--output-dir", type=Path, required=True, help="Output directory for QC summary")

    # consensus
    p_con = sub.add_parser("consensus", help="Build strictly binary MRE v2.0 consensus tree from replicate Newicks")
    p_con.add_argument("-o", "--output", type=Path, required=True, help="Output consensus Newick path")
    p_con.add_argument("--threads", type=int, default=None, help="OpenMP threads for mre_consensus")
    p_con.add_argument("--stats", type=Path, default=None, help="Optional JSON path for consensus statistics")
    p_con.add_argument("trees", nargs="+", type=Path, help="Input replicate Newick tree files")

    # eval
    p_ev = sub.add_parser("eval", help="Evaluate predicted tree against a reference tree and optional taxonomy")
    p_ev.add_argument("--pred", type=Path, required=True, help="Predicted Newick tree")
    p_ev.add_argument("--truth", type=Path, required=True, help="Reference / true Newick tree")
    p_ev.add_argument("--taxonomy", type=Path, default=None, help="Optional 2-column TSV (leaf_id<TAB>taxon)")
    p_ev.add_argument("--mid-cut", type=int, default=50, help="Split-size boundary between shallow and mid")
    p_ev.add_argument("--deep-cut", type=int, default=250, help="Split-size boundary between mid and deep")

    # inspect
    p_ins = sub.add_parser("inspect", help="Inspect Newick topology (leaf count, internal splits, max degree)")
    p_ins.add_argument("tree", type=Path, help="Input Newick tree")

    # run
    p_run = sub.add_parser("run", help="Execute full end-to-end SuperPhylo workflow")
    p_run.add_argument("-i", "--input", type=Path, required=True, help="Input FASTA file")
    p_run.add_argument("-o", "--output-dir", type=Path, required=True, help="Output run directory")
    p_run.add_argument("-k", "--replicates", type=int, default=25, help="Number of perturbation replicates")
    p_run.add_argument("--msa-mode", choices=["super5", "align"], default="super5")
    p_run.add_argument("--max-gap", type=float, default=0.90, help="Maximum gap fraction kept during trimming")
    p_run.add_argument("--tree-engine", choices=["superfasttree", "veryfasttree"], default="superfasttree")
    p_run.add_argument("--tree-ext", default="CUDA", help="Tree engine SIMD/GPU extension (CUDA, AVX512, AVX2)")
    p_run.add_argument("--threads", type=int, default=16, help="Threads per worker")
    p_run.add_argument("--workers", type=int, default=1, help="Concurrent tree workers")
    p_run.add_argument("--refit-branch-lengths", action="store_true", help="Refit ML branch lengths on consensus")
    p_run.add_argument("--taxonomy", type=Path, default=None, help="Optional taxonomy TSV for monophyly evaluation")

    return ap


def main(argv: Optional[List[str]] = None) -> int:
    args = build_parser().parse_args(argv)

    if args.command == "doctor":
        print(json.dumps(ToolPaths.discover().as_dict(), indent=2))
        return 0

    if args.command == "qc":
        res = run_input_qc(args.input, args.output_dir)
        print(json.dumps(res, indent=2))
        return 0

    if args.command == "consensus":
        res = build_consensus(args.trees, args.output, threads=args.threads, stats_json=args.stats)
        print(json.dumps(res, indent=2))
        return 0

    if args.command == "inspect":
        print(json.dumps(inspect_tree(args.tree), indent=2))
        return 0

    if args.command == "eval":
        res = evaluate_against_reference(
            args.pred,
            args.truth,
            mid_cut=args.mid_cut,
            deep_cut=args.deep_cut,
        )
        if args.taxonomy is not None:
            res["taxonomy"] = evaluate_monophyly(args.pred, args.taxonomy)
        print(json.dumps(res, indent=2))
        return 0

    if args.command == "run":
        cfg = RunConfig(
            input_fasta=args.input,
            output_dir=args.output_dir,
            replicates=args.replicates,
            msa_mode=args.msa_mode,
            max_gap_fraction=args.max_gap,
            tree_engine=args.tree_engine,
            tree_ext=args.tree_ext,
            threads=args.threads,
            workers=args.workers,
            refit_branch_lengths=args.refit_branch_lengths,
            taxonomy_path=args.taxonomy,
        )
        res = run_pipeline(cfg)
        print(json.dumps(res, indent=2))
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
