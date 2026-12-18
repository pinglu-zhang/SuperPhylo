"""Unified command-line interface for SuperPhylo (run, supermre, analyze, check)."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
from pathlib import Path
from typing import Dict, List, Optional

from . import __version__
from .analysis.benchmark import evaluate_against_reference
from .analysis.rogue import summarize_ensemble_splits
from .analysis.taxonomy import evaluate_monophyly
from .analysis.topology import inspect_tree
from .config import PRESETS, RunConfig, ToolPaths
from .consensus import build_consensus, refit_branch_lengths
from .pipeline import run_pipeline
from .runner import write_json_atomic


def _expand_tree_args(raw: List[str]) -> List[Path]:
    """Expand positional Newick paths, supporting `@list.txt` files (one path per line)."""
    paths: List[Path] = []
    for item in raw:
        if item.startswith("@"):
            list_file = Path(item[1:])
            for line in list_file.read_text(encoding="utf-8").splitlines():
                s = line.strip()
                if s and not s.startswith("#"):
                    paths.append(Path(s))
        else:
            paths.append(Path(item))
    return paths


def _detect_environment() -> Dict:
    """Inspect tools, CPU count, and NVIDIA GPU availability."""
    gpus: List[str] = []
    if shutil.which("nvidia-smi"):
        try:
            out = subprocess.check_output(
                ["nvidia-smi", "--query-gpu=name,memory.total", "--format=csv,noheader"],
                text=True,
                stderr=subprocess.DEVNULL,
                timeout=5,
            )
            gpus = [line.strip() for line in out.splitlines() if line.strip()]
        except Exception:
            gpus = []
    return {
        "superphylo_version": __version__,
        "tools": ToolPaths.discover().as_dict(),
        "hardware": {
            "cpu_threads": os.cpu_count() or 1,
            "gpu_count": len(gpus),
            "gpus": gpus,
        },
    }


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="superphylo",
        description=(
            "SuperPhylo: perturbation-ensemble phylogenetics "
            "(SuperMUSCLE + SuperFastTree + SuperMRE) and downstream analysis."
        ),
    )
    ap.add_argument("--version", action="version", version=f"superphylo {__version__}")
    sub = ap.add_subparsers(dest="command", required=True)

    # 1. run
    p_run = sub.add_parser(
        "run",
        help="Run end-to-end SuperPhylo workflow (FASTA or --msa -> SuperFastTree -> SuperMRE -> analysis)",
    )
    inp = p_run.add_mutually_exclusive_group(required=True)
    inp.add_argument("-i", "--input", type=Path, help="Input FASTA file (.fa/.fasta/.gz/.zst)")
    inp.add_argument("--msa", nargs="+", type=Path, help="Start from existing trimmed MSA file(s) or directory")
    p_run.add_argument("-o", "--output", type=Path, required=True, help="Output directory (resumes by default)")
    p_run.add_argument(
        "--preset",
        choices=list(PRESETS.keys()),
        default="balanced",
        help="Speed/accuracy preset: fast (K=9), balanced (K=13), accurate (K=25 + refit)",
    )
    p_run.add_argument("-k", "--replicates", type=int, default=None, help="Override perturbation replicate count")
    p_run.add_argument(
        "--until",
        choices=["qc", "align", "trim", "tree", "supermre", "analyze"],
        default="analyze",
        help="Stop cleanly after a specific pipeline stage",
    )
    p_run.add_argument("--tax", type=Path, default=None, help="Optional taxonomy TSV for monophyly/Clade F1")
    p_run.add_argument("--refit", action="store_true", help="Refit ML branch lengths on final SuperMRE topology")
    p_run.add_argument("--device", choices=["auto", "gpu", "cpu"], default="auto", help="Compute device mode")
    p_run.add_argument("--gpus", type=str, default=None, help="Comma-separated GPU IDs (e.g. 0,1,2)")
    p_run.add_argument("-t", "--threads", type=int, default=None, help="CPU threads per worker (default: auto)")
    p_run.add_argument(
        "--engine",
        choices=["superfasttree", "veryfasttree"],
        default="superfasttree",
        help="ML tree inference engine",
    )
    p_run.add_argument("--max-gap", type=float, default=0.90, help="Max column gap fraction kept (1.0 = no trim)")
    p_run.add_argument("--keep-work", action="store_true", help="Keep uncompressed intermediate alignments")
    p_run.add_argument("--force", action="store_true", help="Ignore checkpoints and rerun from scratch")

    # 2. supermre
    p_mre = sub.add_parser(
        "supermre",
        aliases=["SuperMRE"],
        help="Merge replicate Newick trees into a strictly binary SuperMRE consensus tree",
    )
    p_mre.add_argument("-o", "--output", type=Path, required=True, help="Output consensus Newick file")
    p_mre.add_argument("-t", "--threads", type=int, default=None, help="OpenMP threads for supermre")
    p_mre.add_argument("--msa", type=Path, default=None, help="Optional MSA for ML branch-length refitting")
    p_mre.add_argument("--refit", action="store_true", help="Refit ML branch lengths on consensus (requires --msa)")
    p_mre.add_argument("--engine", choices=["superfasttree", "veryfasttree"], default="superfasttree")
    p_mre.add_argument("--stats", type=Path, default=None, help="Optional JSON path for SuperMRE summary stats")
    p_mre.add_argument("trees", nargs="+", help="Input Newick tree files (or @trees.list)")

    # 3. analyze
    p_ana = sub.add_parser(
        "analyze",
        help="Downstream phylogenetic analysis (auto-triggered by --replicates, --tax, --truth)",
    )
    p_ana.add_argument("--tree", type=Path, required=True, help="Target Newick tree to inspect/analyze")
    p_ana.add_argument("--replicates", nargs="+", default=None, help="Replicate trees (or @trees.list) for stability")
    p_ana.add_argument("--tax", type=Path, default=None, help="Taxonomy TSV (leaf_id<TAB>taxon) for monophyly/F1")
    p_ana.add_argument("--truth", type=Path, default=None, help="Reference truth Newick for stratified RF accuracy")
    p_ana.add_argument("--mid-cut", type=int, default=50, help="Shallow/mid split-size boundary for --truth eval")
    p_ana.add_argument("--deep-cut", type=int, default=250, help="Mid/deep split-size boundary for --truth eval")
    p_ana.add_argument("-o", "--output", type=Path, default=None, help="Optional output directory for reports")

    # 4. check
    sub.add_parser("check", help="Inspect SuperMUSCLE, SuperFastTree, SuperMRE, GPU/CUDA, and CPU readiness")

    return ap


def main(argv: Optional[List[str]] = None) -> int:
    args = build_parser().parse_args(argv)

    if args.command == "check":
        print(json.dumps(_detect_environment(), indent=2))
        return 0

    if args.command in ("supermre", "SuperMRE"):
        tree_paths = _expand_tree_args(args.trees)
        meta = build_consensus(tree_paths, args.output, threads=args.threads, stats_json=args.stats)
        if args.refit:
            if args.msa is None:
                raise SystemExit("--refit requires --msa <trimmed.afa>")
            tools = ToolPaths.discover()
            tree_bin = tools.superfasttree if args.engine == "superfasttree" else tools.veryfasttree
            if tree_bin is None:
                raise FileNotFoundError(f"Tree engine '{args.engine}' not found for --refit.")
            refit_out = args.output.with_suffix(".mllen.nwk")
            meta["refit"] = refit_branch_lengths(
                args.output,
                args.msa,
                refit_out,
                tree_bin=tree_bin,
                threads=args.threads or (os.cpu_count() or 1),
            )
        print(json.dumps(meta, indent=2))
        return 0

    if args.command == "analyze":
        result: Dict = {"topology": inspect_tree(args.tree)}
        if args.replicates is not None:
            rep_paths = _expand_tree_args(args.replicates)
            result["ensemble"] = summarize_ensemble_splits(rep_paths)
        if args.truth is not None:
            result["benchmark"] = evaluate_against_reference(
                args.tree,
                args.truth,
                mid_cut=args.mid_cut,
                deep_cut=args.deep_cut,
            )
        if args.tax is not None:
            result["taxonomy"] = evaluate_monophyly(args.tree, args.tax)
        if args.output is not None:
            write_json_atomic(args.output / "summary.json", result)
        print(json.dumps(result, indent=2))
        return 0

    if args.command == "run":
        preset = PRESETS[args.preset]
        replicates = args.replicates if args.replicates is not None else preset["replicates"]
        refit = args.refit or preset["refit_branch_lengths"]
        threads = args.threads if args.threads is not None else min(16, os.cpu_count() or 1)
        tree_ext = "CUDA" if args.device == "gpu" else ("AVX2" if args.device == "cpu" else "AUTO")
        cfg = RunConfig(
            input_fasta=args.input,
            msa_inputs=args.msa,
            output_dir=args.output,
            replicates=replicates,
            until=args.until,
            max_gap_fraction=args.max_gap,
            tree_engine=args.engine,
            tree_ext=tree_ext,
            gpus=args.gpus,
            threads=threads,
            refit_branch_lengths=refit,
            taxonomy_path=args.tax,
            keep_work=args.keep_work,
            force=args.force,
        )
        res = run_pipeline(cfg)
        print(json.dumps(res, indent=2))
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
