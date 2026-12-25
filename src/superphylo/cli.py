# SPDX-License-Identifier: GPL-3.0-or-later
"""Unified command-line interface for SuperPhylo (run, analyze, check)."""

from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional

from . import __version__
from .analysis.benchmark import evaluate_against_reference
from .analysis.convergence import convergence_curve
from .analysis.diagnostics import export_itol_annotations, export_nhx_tree, run_diagnostics
from .analysis.report import generate_markdown_report
from .analysis.taxonomy import evaluate_taxonomy_multi_rank
from .analysis.topology import inspect_tree
from .config import PRESETS, RunConfig, ToolPaths, available_cpu_count, parse_gpu_ids
from .pipeline import RUN_STAGES, run_pipeline
from .runner import log_progress, log_warning, write_json_atomic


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


def _detect_environment(engine: str = "superfasttree") -> Dict:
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
    tools = ToolPaths.discover()
    tdict = tools.as_dict()
    hints: Dict[str, str] = {}
    if not tools.supermre or not tools.superphylo_diag:
        hints["native_kernels"] = "Run `make` (or `make PORTABLE=1`) in the SuperPhylo root to build bin/supermre & bin/superphylo-diag."
    if not tools.supermuscle:
        hints["supermuscle"] = "Install SuperMUSCLE (https://github.com/pinglu-zhang/SuperMUSCLE) or set SUPERPHYLO_SUPERMUSCLE."
    if not tools.superfasttree and not tools.veryfasttree:
        hints["tree_engine"] = "Install SuperFastTree (https://github.com/pinglu-zhang/SuperFastTree) or set SUPERPHYLO_SUPERFASTTREE."
    probes = {name: tools.probe(name) for name in tdict}
    core = all(probes[name]["ok"] for name in ("supermre", "superphylo_diag"))
    cpu = core and probes["supermuscle"]["ok"] and probes[engine]["ok"]
    gpu = cpu and probes["supermuscle"]["gpu"] and probes[engine]["gpu"] and bool(gpus)
    for name in ("supermre", "superphylo_diag", "supermuscle", engine):
        if not probes[name]["ok"]:
            hints.setdefault(name, probes[name]["error"])
    return {
        "superphylo_version": __version__,
        "engine": engine,
        "ready_core": core,
        "ready_cpu": cpu,
        "ready_gpu": gpu,
        "ready_end_to_end": cpu,
        "probes": probes,
        "errors": tools.errors,
        "tools": tdict,
        "install_hints": hints,
        "hardware": {
            "cpu_threads": available_cpu_count(),
            "gpu_count": len(gpus),
            "gpus": gpus,
        },
    }


class _Parser(argparse.ArgumentParser):
    def error(self, message):
        raise ValueError(message)


def build_parser() -> argparse.ArgumentParser:
    ap = _Parser(
        prog="superphylo",
        description=(
            "SuperPhylo: perturbation-ensemble phylogenetics "
            "(SuperMUSCLE + SuperFastTree + SuperMRE) and downstream analysis."
        ),
    )
    ap.add_argument("--version", action="version", version=f"superphylo {__version__}")
    ap.add_argument("--debug", action="store_true", help="Show Python tracebacks on errors")
    sub = ap.add_subparsers(dest="command", required=True)

    # 1. run
    p_run = sub.add_parser(
        "run",
        help="Build a consensus tree from sequences or alignments",
    )
    inp = p_run.add_mutually_exclusive_group(required=True)
    inp.add_argument("-i", "--input", type=Path, help="Input FASTA file (.fa/.fasta/.gz/.zst)")
    inp.add_argument("--msa", nargs="+", type=Path, help="Start from existing MSAs or a directory, using one replicate per file")
    p_run.add_argument("-o", "--output", type=Path, required=True, help="Output directory (resumes by default)")
    p_run.add_argument(
        "--preset",
        choices=list(PRESETS.keys()),
        default="balanced",
        help="Speed/accuracy preset: fast (K=9), balanced (K=25, default), accurate (K=25 + refit)",
    )
    p_run.add_argument("--msa-mode", choices=["super5", "align"], default="super5",
                       help="SuperMUSCLE command for FASTA input (default super5)")
    p_run.add_argument("--alphabet", choices=["auto", "protein", "nucleotide"], default="auto",
                       help="QC and tree alphabet. Only super5 accepts an explicit alignment alphabet.")
    p_run.add_argument("-k", "--replicates", type=int, default=None, help="Override perturbation replicate count")
    p_run.add_argument(
        "--replicate",
        type=str,
        default=None,
        help="Shard mode (e.g. SLURM job array): run only the selected 0-based index, range (0-4), or replicate name up to tree inference",
    )
    p_run.add_argument(
        "--until",
        choices=RUN_STAGES,
        default="analyze",
        help="Stop after the selected pipeline stage",
    )
    p_run.add_argument("--tax", type=Path, default=None, help="Optional taxonomy TSV for monophyly/Clade F1")
    p_run.add_argument(
        "--sanitize-ids",
        choices=["auto", "always", "never"],
        default="auto",
        help="Reversibly sanitize Newick-unsafe sequence IDs (default: auto)",
    )
    p_run.add_argument("--dedup", action="store_true", help="Keep one leaf per identical sequence and record membership in work/qc/dedup_map.tsv")
    p_run.add_argument("--restore-duplicates", action="store_true",
                       help="With --dedup, graft identical sequences back onto superphylo.nwk as zero-length sister tips")
    p_run.add_argument("--outgroup", type=str, default=None,
                       help="Comma-separated outgroup leaf ID(s) to root the output tree before diagnostics and iTOL export")
    p_run.add_argument("--refit", action="store_true",
                       help="Refit ML branch lengths on consensus tree (fits binary pre-collapse topology and restores Proj20 polytomies)")
    p_run.add_argument(
        "--model",
        type=str.lower, choices=["auto", "lg", "wag", "jtt", "gtr", "jc"],
        default="auto",
        help="Substitution model: auto (lg for protein, gtr for nucleotide) or explicit (lg/wag/jtt/gtr/jc)",
    )
    p_run.add_argument("--device", choices=["auto", "gpu", "cpu"], default="auto", help="Compute device mode")
    p_run.add_argument("--gpus", type=str, default=None, help="Comma-separated GPU IDs (e.g. 0,1,2)")
    p_run.add_argument("-t", "--threads", type=int, default=None,
                       help="CPU threads per worker (default: auto, divided across concurrent workers)")
    p_run.add_argument("--workers", type=int, default=1, help="Concurrent CPU replicate workers when --gpus is unset")
    p_run.add_argument("--no-shm", action="store_true", help="Disable /dev/shm staging for compressed MSAs")
    p_run.add_argument(
        "--engine",
        choices=["superfasttree", "veryfasttree"],
        default="superfasttree",
        help="ML tree inference engine",
    )
    p_run.add_argument("--max-gap", type=float, default=0.90, help="Maximum column gap fraction in [0, 1] (1 disables filtering)")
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
    p_run.add_argument(
        "--compact-work",
        action="store_true",
        help="Remove intermediate trimmed MSAs after consensus/refit completes (keeps checkpoints and trees)",
    )
    p_run.add_argument("--dry-run", action="store_true",
                       help="Print the JSON plan without writing files or running external tools")
    p_run.add_argument("--force", action="store_true", help="Ignore checkpoints and rerun from scratch")
    p_run.add_argument("-q", "--quiet", action="store_true", help="Suppress stage progress messages on stderr")

    # 2. analyze
    p_ana = sub.add_parser(
        "analyze",
        help="Inspect a tree, compare replicates and export diagnostics",
    )
    p_ana.add_argument("--support-kind", choices=["sh", "ebc", "bootstrap", "unknown"], default="sh",
                       help="Internal label type. Use ebc for SuperMRE trees.")
    p_ana.add_argument("--tree", type=Path, required=True, help="Target Newick tree to inspect/analyze")
    p_ana.add_argument("--replicates", nargs="+", default=None, help="Replicate trees (or @trees.list) for diagnostics")
    p_ana.add_argument("--tax", type=Path, default=None, help="Taxonomy TSV (2-col or multi-rank) for monophyly/F1")
    p_ana.add_argument(
        "--tax-col",
        type=str,
        default="all",
        help="Rank name or 0-based column (0=leaf_id, 1=first rank), or 'all' to evaluate every rank (default: all)",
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
    p_ana.add_argument("-q", "--quiet", action="store_true", help="Suppress non-JSON progress messages on stderr")

    # 3. check
    check = sub.add_parser("check", help="Inspect tool identities and CPU and GPU readiness")
    check.add_argument("--strict", action="store_true", help="Fail if required tools are unavailable")
    check.add_argument("--engine", choices=["superfasttree", "veryfasttree"], default="superfasttree")

    for command in (p_run, p_ana, check):
        command.add_argument("--debug", action="store_true", default=argparse.SUPPRESS,
                             help="Show Python tracebacks on errors")
    return ap


def main(argv: Optional[List[str]] = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    try:
        args = build_parser().parse_args(argv)
        if getattr(args, "threads", None) is not None and args.threads < 1:
            raise ValueError("-t/--threads must be at least 1")
        return _dispatch(args)
    except KeyboardInterrupt:
        print("superphylo: interrupted", file=sys.stderr)
        return 130
    except Exception as exc:
        if "--debug" in argv or os.environ.get("SUPERPHYLO_DEBUG") == "1":
            raise
        print(f"superphylo: error: {exc}", file=sys.stderr)
        return 1


def _warn_if_consensus_analyzed_as_sh(target_tree: Path, diag_dir: Optional[Path], quiet: bool) -> None:
    """Warn if `analyze` is run with default `--support-kind sh` on a consensus tree carrying EBC labels."""
    if quiet:
        return
    looks_ebc = False
    edges_tsv = (diag_dir / "edges_diagnostics.tsv") if diag_dir is not None else None
    if edges_tsv is not None and edges_tsv.is_file():
        labeled = 0
        matched = 0
        with edges_tsv.open("r", encoding="utf-8", errors="replace") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                try:
                    sh = float(row.get("sh_support", "-1"))
                    ebc = float(row.get("ebc", "-1"))
                except ValueError:
                    continue
                if sh >= 0.0 and ebc >= 0.0:
                    labeled += 1
                    if abs(sh - ebc) <= 1e-3:
                        matched += 1
        if labeled >= 3 and matched / labeled >= 0.90:
            looks_ebc = True
    elif target_tree.name.lower() in ("superphylo.nwk", "consensus.nwk", "consensus_raw.nwk", "consensus_mllen_ebc.nwk"):
        looks_ebc = True
    if looks_ebc:
        log_warning(
            f"Internal labels in {target_tree.name} appear to be consensus EBC frequencies rather than "
            "independent SH supports. Re-run with --support-kind ebc to avoid misleading Gold/Red-SH counts.",
            quiet=quiet,
        )


def _dispatch(args: argparse.Namespace) -> int:

    if args.command == "check":
        info = _detect_environment(args.engine)
        print(json.dumps(info, indent=2))
        return int(args.strict and (not info["ready_end_to_end"] or bool(info["errors"])))

    if args.command == "analyze":
        if not 0 <= args.mid_frac < args.deep_frac <= 1:
            raise ValueError("Require 0 <= --mid-frac < --deep-frac <= 1")
        if (args.mid_cut is not None or args.deep_cut is not None) and not (
                args.mid_cut is not None and args.deep_cut is not None and 0 < args.mid_cut < args.deep_cut):
            raise ValueError("Supply both --mid-cut and --deep-cut with 0 < mid < deep")
        if args.min_clade_size < 1 or not 0 <= args.shattered_cut <= 1:
            raise ValueError("Require --min-clade-size >= 1 and --shattered-cut in [0, 1]")
        tools = ToolPaths.discover()
        if tools.errors:
            raise ValueError(", ".join(tools.errors.values()))
        out_dir: Optional[Path] = args.output
        if out_dir is not None:
            out_dir.mkdir(parents=True, exist_ok=True)

        def progress(message):
            log_progress(f"[analyze] {message}", quiet=args.quiet)

        progress(f"Reading {args.tree}")
        result: Dict = {"output_tree": str(args.tree), "support_kind": args.support_kind}
        rep_paths: Optional[List[Path]] = None
        if args.replicates is not None:
            rep_paths = _expand_tree_args(args.replicates)
            diag_out = (out_dir / "diagnostics") if out_dir is not None else None
            progress(f"Checking {len(rep_paths)} replicate trees")
            result["diagnostics"] = run_diagnostics(
                args.tree,
                rep_paths,
                out_dir=diag_out,
                support_kind=args.support_kind,
                mid_frac=args.mid_frac,
                deep_frac=args.deep_frac,
                compute_tbe=not args.no_tbe,
                threads=args.threads,
                diag_bin=tools.superphylo_diag,
            )
            if args.support_kind == "sh":
                _warn_if_consensus_analyzed_as_sh(args.tree, diag_out, args.quiet)
            if out_dir is not None and not args.no_itol and diag_out is not None:
                itol_files = export_itol_annotations(
                    diag_out,
                    out_dir / "itol",
                    n_leaves=result["diagnostics"]["n_leaves"],
                    scope=args.itol_scope,
                    support_kind=args.support_kind,
                )
                if itol_files:
                    result["itol"] = itol_files
                nhx_path = export_nhx_tree(args.tree, diag_out, out_dir / "nhx" / "annotated.nhx")
                if nhx_path is not None:
                    result["nhx"] = str(nhx_path)
            if args.convergence:
                conv_work = (out_dir / "work_convergence") if out_dir is not None else Path("work_convergence")
                conv_tsv = (out_dir / "convergence.tsv") if out_dir is not None else None
                progress("Computing convergence")
                result["convergence"] = convergence_curve(
                    rep_paths,
                    conv_work,
                    threads=args.threads,
                    out_tsv=conv_tsv,
                )
        else:
            result["topology"] = inspect_tree(args.tree)

        if args.truth is not None:
            progress("Comparing reference tree")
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
            progress("Evaluating taxonomy")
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
            progress(f"Writing report to {out_dir}")
            diag_dir = (out_dir / "diagnostics") if rep_paths else None
            report_md = generate_markdown_report(result, out_dir / "report.md", diag_dir=diag_dir)
            result["report_md"] = str(report_md)
            write_json_atomic(out_dir / "summary.json", result)

        print(json.dumps(result, indent=2))
        return 0

    if args.command == "run":
        if args.msa and args.replicates is not None:
            raise ValueError("--msa uses one replicate per resolved file. Omit -k/--replicates.")
        preset = PRESETS[args.preset]
        replicates = args.replicates if args.replicates is not None else preset["replicates"]
        refit = args.refit or preset["refit_branch_lengths"]
        n_workers = len(parse_gpu_ids(args.gpus)) or max(1, args.workers)
        threads = args.threads if args.threads is not None else max(1, min(16, available_cpu_count() // n_workers))
        outgroup = ([tok.strip() for tok in args.outgroup.split(",")]
                    if args.outgroup is not None else None)
        cfg = RunConfig(
            input_fasta=args.input,
            msa_inputs=args.msa,
            output_dir=args.output,
            replicates=replicates,
            replicate_filter=args.replicate,
            until=args.until,
            max_gap_fraction=args.max_gap,
            sanitize_ids=args.sanitize_ids,
            dedup=args.dedup,
            restore_duplicates=args.restore_duplicates,
            outgroup=outgroup,
            tree_engine=args.engine,
            tree_model=args.model,
            requested_device=args.device,
            msa_mode=args.msa_mode,
            alphabet=args.alphabet,
            gpus=args.gpus,
            threads=threads,
            workers=args.workers,
            use_shm=not args.no_shm,
            strict_binary=args.strict_binary,
            collapse_exact=args.collapse_exact,
            collapse_proj=args.collapse_proj,
            refit_branch_lengths=refit,
            taxonomy_path=args.tax,
            compact_work=args.compact_work,
            keep_work=args.keep_work,
            force=args.force,
            quiet=args.quiet,
        )
        res = run_pipeline(cfg, dry_run=args.dry_run)
        print(json.dumps(res, indent=2))
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
