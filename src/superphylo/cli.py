"""Unified command-line interface for SuperPhylo (run, analyze, check)."""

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
from .analysis.convergence import convergence_curve
from .analysis.diagnostics import export_itol_annotations, run_diagnostics
from .analysis.report import generate_markdown_report
from .analysis.taxonomy import evaluate_taxonomy_multi_rank
from .analysis.topology import inspect_tree
from .config import PRESETS, RunConfig, ToolPaths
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
        help="Speed/accuracy preset: fast (K=9), balanced (K=25, default), accurate (K=25 + refit)",
    )
    p_run.add_argument("-k", "--replicates", type=int, default=None, help="Override perturbation replicate count")
    p_run.add_argument(
        "--until",
        choices=["qc", "align", "trim", "tree", "supermre", "analyze"],
        default="analyze",
        help="Stop cleanly after a specific pipeline stage",
    )
    p_run.add_argument("--tax", type=Path, default=None, help="Optional taxonomy TSV for monophyly/Clade F1")
    p_run.add_argument(
        "--sanitize-ids",
        choices=["auto", "always", "never"],
        default="auto",
        help="Reversibly sanitize Newick-unsafe sequence IDs (default: auto)",
    )
    p_run.add_argument("--dedup", action="store_true", help="Deduplicate identical sequences during QC")
    p_run.add_argument("--refit", action="store_true", help="Refit ML branch lengths on final SuperMRE topology")
    p_run.add_argument(
        "--model",
        type=str,
        default="auto",
        help="Substitution model: auto (lg for protein, gtr for nucleotide) or explicit (lg/wag/jtt/gtr/jc)",
    )
    p_run.add_argument("--device", choices=["auto", "gpu", "cpu"], default="auto", help="Compute device mode")
    p_run.add_argument("--gpus", type=str, default=None, help="Comma-separated GPU IDs (e.g. 0,1,2)")
    p_run.add_argument("-t", "--threads", type=int, default=None, help="CPU threads per worker (default: auto)")
    p_run.add_argument("--workers", type=int, default=1, help="Concurrent CPU replicate workers when --gpus is unset")
    p_run.add_argument("--no-shm", action="store_true", help="Disable /dev/shm staging for compressed MSAs")
    p_run.add_argument(
        "--engine",
        choices=["superfasttree", "veryfasttree"],
        default="superfasttree",
        help="ML tree inference engine",
    )
    p_run.add_argument("--max-gap", type=float, default=0.90, help="Max column gap fraction kept (1.0 = no trim)")
    p_run.add_argument("--strict-binary", action="store_true", help="Disable SuperMRE Proj20 unsupported collapse")
    p_run.add_argument(
        "--collapse-proj",
        type=float,
        default=0.20,
        help="SuperMRE projection support threshold for unsupported collapse (default: 0.20)",
    )
    p_run.add_argument(
        "--collapse-exact",
        type=int,
        default=1,
        help="Max exact replicate count eligible for SuperMRE collapse (default: 1)",
    )
    p_run.add_argument("--keep-work", action="store_true", help="Keep uncompressed intermediate raw MSAs")
    p_run.add_argument("--force", action="store_true", help="Ignore checkpoints and rerun from scratch")

    # 2. analyze
    p_ana = sub.add_parser(
        "analyze",
        help="Downstream phylogenetic diagnostics, taxonomy anatomy, benchmark, convergence & iTOL export",
    )
    p_ana.add_argument("--tree", type=Path, required=True, help="Target Newick tree to inspect/analyze")
    p_ana.add_argument("--replicates", nargs="+", default=None, help="Replicate trees (or @trees.list) for diagnostics")
    p_ana.add_argument("--tax", type=Path, default=None, help="Taxonomy TSV (2-col or multi-rank) for monophyly/F1")
    p_ana.add_argument(
        "--tax-col",
        type=str,
        default="all",
        help="Rank column name/index in --tax TSV, or 'all' to evaluate every rank (default: all)",
    )
    p_ana.add_argument("--min-clade-size", type=int, default=2, help="Min leaves per taxon in --tax evaluation")
    p_ana.add_argument("--shattered-cut", type=float, default=0.80, help="Best-F1 threshold for shattered-clade anatomy")
    p_ana.add_argument("--truth", type=Path, default=None, help="Reference truth Newick for stratified RF accuracy")
    p_ana.add_argument("--mid-frac", type=float, default=0.01, help="Shallow/mid relative depth boundary (default: 0.01)")
    p_ana.add_argument("--deep-frac", type=float, default=0.05, help="Mid/deep relative depth boundary (default: 0.05)")
    p_ana.add_argument("--mid-cut", type=int, default=None, help="Optional absolute shallow/mid split-size boundary")
    p_ana.add_argument("--deep-cut", type=int, default=None, help="Optional absolute mid/deep split-size boundary")
    p_ana.add_argument("--no-tbe", action="store_true", help="Skip Perturbation-TBE rogue-leaf check on mid/deep splits")
    p_ana.add_argument("--convergence", action="store_true", help="Compute K-replicate subsampling convergence curve")
    p_ana.add_argument("--no-itol", action="store_true", help="Skip exporting iTOL visualization annotation files")
    p_ana.add_argument(
        "--itol-scope",
        choices=["auto", "all", "mid_deep_and_red"],
        default="auto",
        help="Branch scope for iTOL traffic-light export (default: auto)",
    )
    p_ana.add_argument("-t", "--threads", type=int, default=None, help="Threads for native C++ diagnostics")
    p_ana.add_argument("-o", "--output", type=Path, default=None, help="Output directory for TSVs, iTOL & report.md")

    # 3. check
    sub.add_parser("check", help="Inspect SuperMUSCLE, SuperFastTree, SuperMRE, superphylo-diag, GPU, and CPU readiness")

    return ap


def main(argv: Optional[List[str]] = None) -> int:
    args = build_parser().parse_args(argv)

    if args.command == "check":
        print(json.dumps(_detect_environment(), indent=2))
        return 0

    if args.command == "analyze":
        tools = ToolPaths.discover()
        out_dir: Optional[Path] = args.output
        if out_dir is not None:
            out_dir.mkdir(parents=True, exist_ok=True)

        result: Dict = {"output_tree": str(args.tree)}
        rep_paths: Optional[List[Path]] = None
        if args.replicates is not None:
            rep_paths = _expand_tree_args(args.replicates)
            diag_out = (out_dir / "diagnostics") if out_dir is not None else None
            result["diagnostics"] = run_diagnostics(
                args.tree,
                rep_paths,
                out_dir=diag_out,
                mid_frac=args.mid_frac,
                deep_frac=args.deep_frac,
                compute_tbe=not args.no_tbe,
                threads=args.threads,
                diag_bin=tools.superphylo_diag,
            )
            if out_dir is not None and not args.no_itol and diag_out is not None:
                itol_files = export_itol_annotations(
                    diag_out,
                    out_dir / "itol",
                    n_leaves=result["diagnostics"]["n_leaves"],
                    scope=args.itol_scope,
                )
                if itol_files:
                    result["itol"] = itol_files
            if args.convergence:
                conv_work = (out_dir / "work_convergence") if out_dir is not None else Path("work_convergence")
                conv_tsv = (out_dir / "convergence.tsv") if out_dir is not None else None
                result["convergence"] = convergence_curve(
                    rep_paths,
                    conv_work,
                    threads=args.threads,
                    out_tsv=conv_tsv,
                )
        else:
            result["topology"] = inspect_tree(args.tree)

        if args.truth is not None:
            result["benchmark"] = evaluate_against_reference(
                args.tree,
                args.truth,
                mid_frac=args.mid_frac,
                deep_frac=args.deep_frac,
                mid_cut=args.mid_cut,
                deep_cut=args.deep_cut,
                diag_bin=tools.superphylo_diag,
            )
        if args.tax is not None:
            result["taxonomy"] = evaluate_taxonomy_multi_rank(
                args.tree,
                args.tax,
                tax_col=args.tax_col,
                min_clade_size=args.min_clade_size,
                shattered_cut=args.shattered_cut,
                replicate_trees=rep_paths,
                out_dir=(out_dir / "taxonomy") if out_dir is not None else None,
                threads=args.threads,
                diag_bin=tools.superphylo_diag,
            )

        if out_dir is not None:
            diag_dir = (out_dir / "diagnostics") if (out_dir / "diagnostics").is_dir() else None
            report_md = generate_markdown_report(result, out_dir / "report.md", diag_dir=diag_dir)
            result["report_md"] = str(report_md)
            write_json_atomic(out_dir / "summary.json", result)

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
            sanitize_ids=args.sanitize_ids,
            dedup=args.dedup,
            tree_engine=args.engine,
            tree_model=args.model,
            tree_ext=tree_ext,
            gpus=args.gpus,
            threads=threads,
            workers=args.workers,
            use_shm=not args.no_shm,
            strict_binary=args.strict_binary,
            collapse_exact=args.collapse_exact,
            collapse_proj=args.collapse_proj,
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
