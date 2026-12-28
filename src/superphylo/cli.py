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
import tempfile
from pathlib import Path
from typing import Dict, List, Optional

from . import __version__
from .analysis.benchmark import evaluate_against_reference
from .analysis.convergence import convergence_curve
from .analysis.diagnostics import (export_dual_support_tree, export_itol_annotations,
                                   export_itol_taxonomy_colorstrips, export_nhx_tree,
                                   run_diagnostics, summarize_edges_taxonomy, tsv_has_data_rows)
from .analysis.placement import evaluate_novel_placement_multi_rank
from .analysis.report import generate_markdown_report
from .analysis.taxonomy import evaluate_taxonomy_multi_rank
from .analysis.topology import build_leaf_hash_map, inspect_tree
from .config import PRESETS, RunConfig, ToolPaths, available_cpu_count, available_gpu_ids, parse_gpu_ids
from .consensus import build_consensus, restore_leaf_ids
from .pipeline import RUN_STAGES, run_pipeline
from .qc import compute_fasta_seq_stats, load_seq_stats_tsv
from .runner import log_progress, log_warning, read_json, write_json_atomic


_CONSENSUS_FILENAMES = frozenset({
    "superphylo.nwk",
    "consensus.nwk",
    "consensus_raw.nwk",
    "consensus_mllen_ebc.nwk",
})


_TREE_EXTENSIONS = (".nwk", ".newick", ".tree", ".tre")


def _expand_tree_args(raw: List[str]) -> List[Path]:
    """Expand positional or -r tree paths, supporting directories and `@list.txt` files."""
    paths: List[Path] = []
    for item in raw:
        item_s = str(item)
        if item_s.startswith("@"):
            list_file = Path(item_s[1:])
            for line in list_file.read_text(encoding="utf-8").splitlines():
                s = line.strip()
                if s and not s.startswith("#"):
                    paths.append(Path(s))
        else:
            p = Path(item_s)
            if p.is_dir():
                found = sorted(
                    child for child in p.iterdir()
                    if child.is_file() and child.suffix.lower() in _TREE_EXTENSIONS
                )
                if not found:
                    raise ValueError(f"No Newick tree files (*.nwk/*.tre/*.tree) found in directory: {p}")
                paths.extend(found)
            else:
                paths.append(p)
    return paths


def _detect_environment(engine: str = "superfasttree") -> Dict:
    """Inspect tools, CPU count, and NVIDIA GPU availability."""
    gpus: List[str] = []
    if available_gpu_ids() and shutil.which("nvidia-smi"):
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
        hints["native_kernels"] = (
            "Install via Conda (`conda install -c malab -c conda-forge superphylo`) or "
            "build from source (`make && make install` in the SuperPhylo repo)."
        )
    if not tools.supermuscle:
        hints["supermuscle"] = (
            "Install via Conda (`conda install -c malab -c conda-forge supermuscle`), "
            "from https://github.com/pinglu-zhang/SuperMUSCLE, or set SUPERPHYLO_SUPERMUSCLE."
        )
    if not tools.superfasttree and not tools.veryfasttree:
        hints["tree_engine"] = (
            "Install via Conda (`conda install -c malab -c conda-forge superfasttree`), "
            "from https://github.com/pinglu-zhang/SuperFastTree, or set SUPERPHYLO_SUPERFASTTREE."
        )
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
        help="Build a consensus tree and diagnostic report from sequences or alignments",
    )
    g_run_core = p_run.add_argument_group("Core options")
    inp = g_run_core.add_mutually_exclusive_group(required=True)
    inp.add_argument("-i", "--input", type=Path, help="Input FASTA file (.fa/.fasta/.gz/.zst)")
    inp.add_argument("--msa", nargs="+", type=Path, help="Start from existing MSAs or a directory, using one replicate per file")
    g_run_core.add_argument("-o", "--output", type=Path, required=True, help="Output directory (resumes by default)")
    g_run_core.add_argument(
        "--preset",
        choices=list(PRESETS.keys()),
        default="balanced",
        help="Speed/accuracy preset: fast (K=9), balanced (K=25, default), accurate (K=25 + refit)",
    )
    g_run_core.add_argument("--tax", type=Path, default=None,
                            help="Taxonomy TSV/CSV for monophyly/Clade F1 and automatic novel-sequence placement")

    g_run_opt = p_run.add_argument_group("Rooting & optional exports")
    g_run_opt.add_argument(
        "--root",
        choices=["none", "midpoint", "minvar", "outgroup", "outgroup-tolerant"],
        default="none",
        help="Tree rooting method applied before diagnostics and NHX export (default: none; implied outgroup when --outgroup is set)",
    )
    g_run_opt.add_argument("--outgroup", type=str, default=None,
                           help="Comma-separated outgroup leaf ID(s) to root output trees")
    g_run_opt.add_argument("--refit", action="store_true",
                           help="Refit ML branch lengths on consensus tree (fits binary pre-collapse topology and restores Proj20 polytomies)")
    g_run_opt.add_argument("--itol", action="store_true",
                           help="Export optional iTOL v5 overlay files into visualization/itol/")
    g_run_opt.add_argument("--dual-support", action="store_true",
                           help="Export optional dual EBC/TBE branch-labeled tree into visualization/")
    g_run_opt.add_argument("--export-single-tree", action="store_true",
                           help="Also copy the restored first-replicate ML tree to supplementary/single_tree.nwk")

    g_run_adv = p_run.add_argument_group("Advanced & compute options")
    g_run_adv.add_argument("-k", "--replicates", type=int, default=None, help="Override perturbation replicate count")
    g_run_adv.add_argument(
        "--replicate",
        type=str,
        default=None,
        help="Shard mode (e.g. SLURM job array): run only the selected 0-based index, range (0-4), or replicate name up to tree inference",
    )
    g_run_adv.add_argument(
        "--until",
        choices=RUN_STAGES,
        default="analyze",
        help="Stop after the selected pipeline stage",
    )
    g_run_adv.add_argument("--msa-mode", choices=["super5", "align"], default="super5",
                           help="SuperMUSCLE command for FASTA input (default super5)")
    g_run_adv.add_argument("--alphabet", choices=["auto", "protein", "nucleotide"], default="auto",
                           help="QC and tree alphabet. Only super5 accepts an explicit alignment alphabet.")
    g_run_adv.add_argument(
        "--model",
        type=str.lower, choices=["auto", "lg", "wag", "jtt", "gtr", "jc"],
        default="auto",
        help="Substitution model: auto (lg for protein, gtr for nucleotide) or explicit (lg/wag/jtt/gtr/jc)",
    )
    g_run_adv.add_argument("-gpu", "--gpu", action="store_true",
                           help="Enable CUDA GPU acceleration (default: CPU; automatically falls back to CPU if no compatible GPU is available)")
    g_run_adv.add_argument("--gpus", type=str, default=None,
                           help="Comma-separated GPU IDs (e.g. 0,1,2); enables GPU with automatic CPU fallback if unavailable")
    g_run_adv.add_argument("--device", choices=["cpu", "gpu", "auto"], default=None,
                           help="Compute device mode (default: cpu; gpu/auto fall back to cpu if no compatible GPU is available)")
    g_run_adv.add_argument("-t", "--threads", type=int, default=None,
                           help="CPU threads per worker (default: auto, divided across concurrent workers)")
    g_run_adv.add_argument("--workers", type=int, default=1, help="Concurrent CPU replicate workers when --gpus is unset")
    g_run_adv.add_argument("--no-shm", action="store_true", help="Disable /dev/shm staging for compressed MSAs")
    g_run_adv.add_argument(
        "--engine",
        choices=["superfasttree", "veryfasttree"],
        default="superfasttree",
        help="ML tree inference engine",
    )
    g_run_adv.add_argument("--max-gap", type=float, default=0.90, help="Maximum column gap fraction in [0, 1] (1 disables filtering)")
    g_run_adv.add_argument(
        "--sanitize-ids",
        choices=["auto", "always", "never"],
        default="auto",
        help="Reversibly sanitize Newick-unsafe sequence IDs (default: auto)",
    )
    g_run_adv.add_argument("--dedup", action="store_true", help="Keep one leaf per identical sequence and record membership in work/qc/dedup_map.tsv")
    g_run_adv.add_argument("--restore-duplicates", action="store_true",
                           help="With --dedup, graft identical sequences back onto superphylo.nwk as zero-length sister tips")
    g_run_adv.add_argument("--strict-binary", action="store_true", help="Disable SuperMRE Proj20 unsupported collapse")
    g_run_adv.add_argument(
        "--collapse-proj",
        type=float,
        default=0.20,
        help="SuperMRE projection support threshold for unsupported collapse (default: 0.20)",
    )
    g_run_adv.add_argument(
        "--collapse-exact",
        type=int,
        default=1,
        help="Max exact replicate count eligible for SuperMRE collapse (default: 1)",
    )
    g_run_adv.add_argument("--keep-work", action="store_true", help="Keep uncompressed intermediate raw MSAs")
    g_run_adv.add_argument(
        "--compact-work",
        action="store_true",
        help="Remove intermediate trimmed MSAs after consensus/refit completes (keeps checkpoints and trees)",
    )
    g_run_adv.add_argument("--dry-run", action="store_true",
                           help="Print the JSON plan without writing files or running external tools")
    g_run_adv.add_argument("--force", action="store_true", help="Ignore checkpoints and rerun from scratch")
    g_run_adv.add_argument("-q", "--quiet", action="store_true", help="Suppress stage progress messages on stderr")
    g_run_adv.add_argument("--json", action="store_true",
                           help="Print machine-readable JSON summary to stdout (default when stdout is redirected)")

    # 2. analyze
    p_ana = sub.add_parser(
        "analyze",
        help="Analyze a run directory, tree directory, or Newick tree(s)",
    )
    g_ana_core = p_ana.add_argument_group("Core options")
    g_ana_core.add_argument(
        "target",
        nargs="*",
        type=Path,
        default=[],
        help="Completed `superphylo run` directory, directory of trees, or Newick tree file(s)",
    )
    g_ana_core.add_argument("--tree", type=Path, default=None, help=argparse.SUPPRESS)
    g_ana_core.add_argument("--tax", type=Path, default=None,
                            help="Taxonomy TSV/CSV for monophyly/Clade F1, shattered-clade anatomy & novel placement")
    g_ana_core.add_argument("-r", "--replicates", nargs="+", default=None,
                            help="Replicate trees or directory (auto-loaded for run directories or multi-tree inputs)")
    g_ana_core.add_argument("-o", "--output", type=Path, default=None,
                            help="Output directory (default: <run_dir>/analysis or <name>_analysis; omitted with --json)")

    g_ana_opt = p_ana.add_argument_group("Optional diagnostics & exports")
    g_ana_opt.add_argument("--truth", type=Path, default=None, help="Reference truth Newick for stratified RF accuracy")
    g_ana_opt.add_argument("--convergence", action="store_true", help="Compute K-replicate subsampling convergence curve")
    g_ana_opt.add_argument("--fasta", type=Path, default=None,
                           help="Optional FASTA file to cross-attribute rogue taxa with length & ambiguity QC flags")
    g_ana_opt.add_argument("--itol", action="store_true", help="Export optional iTOL v5 overlay files into visualization/itol/")
    g_ana_opt.add_argument("--no-itol", action="store_true", help=argparse.SUPPRESS)
    g_ana_opt.add_argument("--dual-support", action="store_true",
                           help="Export optional dual EBC/TBE branch-labeled tree into visualization/")

    g_ana_adv = p_ana.add_argument_group("Advanced options")
    g_ana_adv.add_argument(
        "--support-kind",
        choices=["auto", "sh", "ebc", "bootstrap", "unknown"],
        default="auto",
        help="Internal label type (default: auto-detect ebc vs sh)",
    )
    g_ana_adv.add_argument(
        "--tax-col",
        type=str,
        default="all",
        help="Rank name or 0-based column (0=leaf_id, 1=first rank), or 'all' (default: all)",
    )
    g_ana_adv.add_argument("--min-clade-size", type=int, default=2, help="Min leaves per taxon in --tax evaluation")
    g_ana_adv.add_argument("--shattered-cut", type=float, default=0.80, help="Best-F1 threshold for shattered-clade anatomy")
    g_ana_adv.add_argument("--min-novel-size", type=int, default=3,
                           help="Min unclassified leaves to call a candidate novel clade (default: 3)")
    g_ana_adv.add_argument("--mid-frac", type=float, default=0.01, help="Shallow/mid relative depth boundary (default: 0.01)")
    g_ana_adv.add_argument("--deep-frac", type=float, default=0.05, help="Mid/deep relative depth boundary (default: 0.05)")
    g_ana_adv.add_argument("--mid-cut", type=int, default=None, help="Optional absolute shallow/mid split-size boundary")
    g_ana_adv.add_argument("--deep-cut", type=int, default=None, help="Optional absolute mid/deep split-size boundary")
    g_ana_adv.add_argument("--tbe-max-ebc", type=float, default=None,
                           help="Max EBC threshold for Perturbation-TBE on mid/deep splits (default: < ebc_green)")
    g_ana_adv.add_argument("--no-tbe", action="store_true", help="Skip Perturbation-TBE rogue-leaf check on mid/deep splits")
    g_ana_adv.add_argument(
        "--itol-scope",
        choices=["auto", "all", "mid_deep_and_red"],
        default="auto",
        help="Branch scope when --itol is enabled (default: auto)",
    )
    g_ana_adv.add_argument("-t", "--threads", type=int, default=None, help="Threads for native C++ diagnostics")
    g_ana_adv.add_argument("-q", "--quiet", action="store_true", help="Suppress non-JSON progress messages on stderr")
    g_ana_adv.add_argument("--json", action="store_true",
                           help="Print machine-readable JSON summary to stdout (default when stdout is redirected)")

    # 3. check
    check = sub.add_parser("check", help="Inspect tool identities and CPU and GPU readiness")
    check.add_argument("--strict", action="store_true", help="Fail if required tools are unavailable")
    check.add_argument("--engine", choices=["superfasttree", "veryfasttree"], default="superfasttree")
    check.add_argument("--json", action="store_true",
                       help="Print machine-readable JSON to stdout (default when stdout is redirected)")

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


def _looks_like_ebc(target_tree: Path, diag_dir: Optional[Path]) -> bool:
    """Return True if target tree internal labels match replicate EBC frequencies rather than SH supports."""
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
            return True
    return target_tree.name.lower() in _CONSENSUS_FILENAMES


def _warn_if_consensus_analyzed_as_sh(target_tree: Path, diag_dir: Optional[Path], quiet: bool) -> None:
    """Warn if `analyze` is run with explicit `--support-kind sh` on a consensus tree carrying EBC labels."""
    if not quiet and _looks_like_ebc(target_tree, diag_dir):
        log_warning(
            f"Internal labels in {target_tree.name} appear to be consensus EBC frequencies rather than "
            "independent SH supports. Re-run with --support-kind ebc (or auto) to avoid misleading Gold/Red-SH counts.",
            quiet=quiet,
        )


def _format_completion_summary(command: str, payload: Dict, *, out_dir: Optional[Path] = None) -> str:
    """Format a concise human-readable summary for interactive terminal sessions."""
    if command == "check":
        hw = payload.get("hardware", {})
        gpus = hw.get("gpus") or []
        gpu_str = f"{len(gpus)} ({', '.join(gpus[:2])})" if gpus else "0"
        probes = payload.get("probes") or {}
        bins_cuda = bool((probes.get("supermuscle") or {}).get("gpu")
                         and (probes.get(payload.get("engine", "superfasttree")) or {}).get("gpu"))
        if payload.get("ready_gpu"):
            gpu_status = "READY (pass --gpu or --gpus 0 to enable)"
        elif bins_cuda and payload.get("ready_cpu"):
            gpu_status = "STANDBY (unified CUDA binaries installed; no GPU on this host, --gpu falls back to CPU)"
        else:
            gpu_status = "UNAVAILABLE (CPU-only binaries; --gpu falls back to CPU)"
        lines = [
            f"SuperPhylo {payload.get('superphylo_version', __version__)} environment check",
            f"  Core engines (supermre, superphylo-diag) : {'READY' if payload.get('ready_core') else 'MISSING'}",
            f"  End-to-end CPU pipeline ({payload.get('engine', 'superfasttree')}) : {'READY' if payload.get('ready_cpu') else 'MISSING'}",
            f"  End-to-end GPU pipeline                  : {gpu_status}",
            f"  Hardware                                 : {hw.get('cpu_threads', 0)} CPU threads, {gpu_str} GPU(s)",
            "  Tools:",
        ]
        for name in ("supermuscle", "superfasttree", "veryfasttree", "supermre", "superphylo_diag", "zstd"):
            pr = probes.get(name)
            if not pr:
                continue
            label = "superphylo-diag" if name == "superphylo_diag" else name
            if pr.get("ok"):
                mode = " [CUDA]" if pr.get("gpu") else ""
                ver = pr.get("version") or ""
                lines.append(f"    {label:<16}: {pr.get('path')} (v{ver}{mode})")
            elif name in ("veryfasttree", "zstd"):
                lines.append(f"    {label:<16}: not installed (optional)")
            else:
                lines.append(f"    {label:<16}: MISSING")
        hints = payload.get("install_hints") or {}
        if hints:
            lines.append("  Next steps:")
            for k, v in hints.items():
                lines.append(f"    - {k}: {v}")
        return "\n".join(lines)

    if payload.get("mode") == "shard":
        sel = payload.get("selected_replicates") or []
        return (
            f"SuperPhylo shard complete ({len(sel)} replicate(s): {', '.join(sel[:5])})\n"
            f"  Stage reached : {payload.get('until', 'tree')}\n"
            f"  Output dir    : {out_dir}"
        )

    lines: List[str] = [f"SuperPhylo {command} complete"]
    if payload.get("output_tree"):
        n_leaves = (
            payload.get("output_tree_leaves")
            or (payload.get("supermre") or {}).get("n_leaves")
            or (payload.get("diagnostics") or {}).get("n_leaves")
            or (payload.get("topology") or {}).get("n_leaves")
        )
        rt = payload.get("rooting") or {}
        if rt.get("rooted"):
            root_note = f"rooted: {rt.get('method', 'outgroup')}"
        elif payload.get("root_method") == "none":
            root_note = "unrooted"
        else:
            root_note = ""
        meta_parts = []
        if n_leaves:
            meta_parts.append(f"{n_leaves:,} leaves")
        if root_note:
            meta_parts.append(root_note)
        meta_s = f" ({', '.join(meta_parts)})" if meta_parts else ""
        lbl = "Primary tree" if (command == "run" or payload.get("supermre")) else "Target tree"
        lines.append(f"  {lbl:<14}: {payload['output_tree']}{meta_s}")
    if payload.get("report_md"):
        lines.append(f"  {'Report':<14}: {payload['report_md']}")
    nhx = payload.get("nhx")
    if isinstance(nhx, str):
        lines.append(f"  {'Viewing tree':<14}: {nhx}  (open in FigTree / Dendroscope / ggtree)")

    diag = payload.get("diagnostics_consensus") or payload.get("diagnostics")
    if diag:
        deep = (diag.get("tiers") or {}).get("deep", {})
        d_tot = deep.get("total", 0)
        d_grn = deep.get("green", 0)
        if d_tot > 0:
            pct = 100.0 * d_grn / d_tot
            lines.append(
                f"  {'Deep backbone':<14}: {d_grn:,}/{d_tot:,} ({pct:.1f}%) Green  |  "
                f"Mean EBC = {deep.get('mean_ebc', 0.0):.4f}  |  "
                f"TBE true-conflict = {deep.get('tbe_true_conflict', 0):,}"
            )
    sh_diag = payload.get("diagnostics_single_tree") or (diag if (diag and diag.get("support_kind") == "sh") else None)
    if sh_diag and sh_diag.get("support_kind") == "sh":
        tiers = sh_diag.get("tiers") or {}
        red = tiers.get("deep", {}).get("red_sh", 0) + tiers.get("mid", {}).get("red_sh", 0)
        rogue_hint = " (see supplementary/rogue_taxa.tsv)" if payload.get("rogue_taxa_tsv") else ""
        lines.append(f"  {'Risk audit':<14}: {red:,} mid/deep Red-SH false-confidence split(s){rogue_hint}")

    tax = payload.get("taxonomy")
    if tax and tax.get("ranks"):
        rname, rinfo = next(iter(tax["ranks"].items()))
        ov = tax.get("id_overlap") or {}
        if ov and ov.get("n_matched_leaves") == 0:
            lines.append(f"  {'Taxonomy':<14}: WARNING 0/{ov.get('n_tree_leaves', 0):,} tree leaves matched taxonomy IDs")
        else:
            lines.append(
                f"  {'Taxonomy':<14}: {rname}: {rinfo.get('monophyletic', 0):,}/{rinfo.get('n_taxa', 0):,} "
                f"monophyletic ({rinfo.get('monophyly_rate', 0.0):.1f}%, Mean F1 = {rinfo.get('mean_f1', 0.0):.2f}%)"
            )
    placement = payload.get("placement")
    if placement and placement.get("ranks"):
        pname, pinfo = next(iter(placement["ranks"].items()))
        lines.append(
            f"  {'Novel clades':<14}: {pname}: {pinfo.get('n_query_leaves', 0):,} unclassified leaf/leaves, "
            f"{pinfo.get('n_novel_clades', 0):,} candidate novel clade(s)"
        )
    if out_dir is not None and (out_dir / "supplementary" / "summary.json").is_file():
        lines.append(f"  {'Full JSON':<14}: {out_dir / 'supplementary' / 'summary.json'}")
    elif command == "run" and not payload.get("output_tree"):
        lines.append(f"  {'Output dir':<14}: {out_dir}")
    return "\n".join(lines)


def _emit_cli_output(command: str, payload: Dict, *, as_json: bool = False, out_dir: Optional[Path] = None) -> None:
    """Print JSON for pipes/scripts/`--json`/`--dry-run`, or a concise human card on an interactive TTY."""
    if as_json or payload.get("dry_run") or not sys.stdout.isatty():
        print(json.dumps(payload, indent=2))
    else:
        print(_format_completion_summary(command, payload, out_dir=out_dir))


def _dispatch(args: argparse.Namespace) -> int:

    if args.command == "check":
        info = _detect_environment(args.engine)
        _emit_cli_output("check", info, as_json=args.json)
        return int(args.strict and (not info["ready_end_to_end"] or bool(info["errors"])))

    if args.command == "analyze":
        raw_targets: List[Path] = list(args.target or [])
        if raw_targets and args.tree is not None:
            raise ValueError("Provide either positional target(s) or --tree, not both")
        if not raw_targets and args.tree is None:
            raise ValueError("`superphylo analyze` requires a run directory, a directory of trees, or Newick tree file(s)")
        if not 0 <= args.mid_frac < args.deep_frac <= 1:
            raise ValueError("Require 0 <= --mid-frac < --deep-frac <= 1")
        if (args.mid_cut is not None or args.deep_cut is not None) and not (
                args.mid_cut is not None and args.deep_cut is not None and 0 < args.mid_cut < args.deep_cut):
            raise ValueError("Supply both --mid-cut and --deep-cut with 0 < mid < deep")
        if args.min_clade_size < 1 or not 0 <= args.shattered_cut <= 1:
            raise ValueError("Require --min-clade-size >= 1 and --shattered-cut in [0, 1]")
        if args.min_novel_size < 2:
            raise ValueError("Require --min-novel-size >= 2")
        if args.tbe_max_ebc is not None and not 0 <= args.tbe_max_ebc <= 1:
            raise ValueError("Require --tbe-max-ebc in [0, 1]")
        tools = ToolPaths.discover()
        if tools.errors:
            raise ValueError(", ".join(tools.errors.values()))

        def progress(message):
            log_progress(f"[analyze] {message}", quiet=args.quiet)

        # Resolve input mode:
        # 1) Completed `superphylo run` directory (contains superphylo.nwk)
        # 2) Directory of replicate trees or multiple positional tree files (auto-build SuperMRE consensus)
        # 3) Single Newick tree file
        run_dir: Optional[Path] = None
        target_tree: Optional[Path] = None
        id_map_tsv: Optional[Path] = None
        seq_stats: Optional[Dict[str, Dict]] = None
        auto_reps: Optional[List[Path]] = None
        auto_consensus_inputs: Optional[List[Path]] = None
        default_out_dir: Path

        if args.tree is not None:
            target_tree = args.tree
            default_out_dir = Path(f"{args.tree.stem}_analysis")
        elif len(raw_targets) == 1 and raw_targets[0].is_dir():
            cand_dir = raw_targets[0]
            cons_cand = cand_dir / "superphylo.nwk"
            if cons_cand.is_file():
                run_dir = cand_dir
                target_tree = cons_cand
                default_out_dir = run_dir / "analysis"
                if args.replicates is None:
                    prev_sum = (
                        read_json(run_dir / "supplementary" / "summary.json")
                        or read_json(run_dir / "summary.json")
                    )
                    tfiles = [Path(p) for p in (prev_sum.get("tree_files") or []) if Path(p).is_file()]
                    if not tfiles:
                        tfiles = sorted((run_dir / "work" / "trees").glob("*.nwk"))
                    if tfiles:
                        auto_reps = tfiles
                id_cand = run_dir / "work" / "qc" / "id_map.tsv"
                if id_cand.is_file():
                    id_map_tsv = id_cand
                stats_cand = run_dir / "work" / "qc" / "seq_stats.tsv"
                if stats_cand.is_file() and args.fasta is None:
                    seq_stats = load_seq_stats_tsv(stats_cand) or None
            else:
                dir_trees = _expand_tree_args([str(cand_dir)])
                dir_label = cand_dir.resolve().name or "superphylo"
                default_out_dir = Path(f"{dir_label}_analysis")
                if len(dir_trees) == 1:
                    target_tree = dir_trees[0]
                else:
                    if args.replicates is not None:
                        raise ValueError("Cannot combine a directory of multiple trees with -r/--replicates")
                    auto_consensus_inputs = dir_trees
        else:
            expanded = _expand_tree_args([str(p) for p in raw_targets])
            if len(expanded) == 1:
                target_tree = expanded[0]
                default_out_dir = Path(f"{expanded[0].stem}_analysis")
            else:
                if args.replicates is not None:
                    raise ValueError("Cannot combine multiple positional tree files with -r/--replicates")
                auto_consensus_inputs = expanded
                default_out_dir = Path("superphylo_analysis")

        # Validate input paths before creating any output directory
        explicit_reps: Optional[List[Path]] = None
        if args.replicates is not None:
            explicit_reps = _expand_tree_args(args.replicates)
            for rp in explicit_reps:
                if not rp.is_file():
                    raise FileNotFoundError(f"Replicate tree file not found: {rp}")
        if auto_consensus_inputs is not None:
            for tp in auto_consensus_inputs:
                if not tp.is_file():
                    raise FileNotFoundError(f"Tree file not found: {tp}")
            if tools.supermre is None:
                raise FileNotFoundError(
                    "supermre binary is required to build a consensus from multiple trees (run `superphylo check`)"
                )
        elif target_tree is None or not target_tree.is_file():
            raise FileNotFoundError(f"Tree file not found: {target_tree}")
        for label, opt_path in (("--tax", args.tax), ("--truth", args.truth), ("--fasta", args.fasta)):
            if opt_path is not None and not opt_path.is_file():
                raise FileNotFoundError(f"{label} file not found: {opt_path}")

        out_dir: Optional[Path] = args.output
        if out_dir is None and not args.json:
            out_dir = default_out_dir
        if out_dir is not None:
            out_dir.mkdir(parents=True, exist_ok=True)

        viz_dir = (out_dir / "visualization") if out_dir is not None else None
        supp_dir = (out_dir / "supplementary") if out_dir is not None else None
        do_itol = bool(args.itol and not args.no_itol)

        result: Dict = {}
        rep_paths: Optional[List[Path]] = None

        with tempfile.TemporaryDirectory(prefix="sp_ana_stage_") as tmp_td:
            tmp_root = Path(tmp_td)
            if auto_consensus_inputs is not None:
                progress(f"Building SuperMRE consensus from {len(auto_consensus_inputs)} trees")
                cons_dest = (out_dir / "superphylo.nwk") if out_dir is not None else (tmp_root / "superphylo.nwk")
                mre_stats = tmp_root / "supermre_stats.json"
                build_consensus(
                    auto_consensus_inputs,
                    cons_dest,
                    supermre_bin=tools.supermre,
                    threads=args.threads or 1,
                    stats_json=mre_stats,
                )
                target_tree = cons_dest
                rep_paths = auto_consensus_inputs
                result["tree_files"] = [str(p.resolve()) for p in auto_consensus_inputs]
                if mre_stats.is_file():
                    result["supermre"] = read_json(mre_stats)
            else:
                assert target_tree is not None
                progress(f"Reading {target_tree}")
                if explicit_reps is not None:
                    rep_paths = explicit_reps
                elif auto_reps is not None:
                    if id_map_tsv is not None:
                        restored_dir = tmp_root / "reps_restored"
                        restored_dir.mkdir(parents=True, exist_ok=True)
                        rep_paths = []
                        for idx, rp in enumerate(auto_reps):
                            dst = restored_dir / f"{idx:03d}_{rp.name}"
                            restore_leaf_ids(rp, id_map_tsv, dst)
                            rep_paths.append(dst)
                    else:
                        rep_paths = auto_reps

            assert target_tree is not None
            eff_support_kind = args.support_kind
            if eff_support_kind == "auto":
                is_cons = (
                    run_dir is not None
                    or auto_consensus_inputs is not None
                    or target_tree.name.lower() in _CONSENSUS_FILENAMES
                )
                eff_support_kind = "ebc" if is_cons else "sh"

            result["output_tree"] = str(target_tree)
            result["support_kind"] = eff_support_kind

            diag_stage = (tmp_root / "diag") if rep_paths is not None else None

            if rep_paths is not None:
                progress(f"Checking {len(rep_paths)} replicate trees")
                diag_res = run_diagnostics(
                    target_tree,
                    rep_paths,
                    out_dir=diag_stage,
                    support_kind=eff_support_kind,
                    mid_frac=args.mid_frac,
                    deep_frac=args.deep_frac,
                    tbe_max_ebc=args.tbe_max_ebc,
                    compute_tbe=not args.no_tbe,
                    threads=args.threads,
                    diag_bin=tools.superphylo_diag,
                )
                # Under `--support-kind auto`, detect EBC-labeled consensus trees regardless of filename
                if args.support_kind == "auto" and eff_support_kind == "sh" and _looks_like_ebc(target_tree, diag_stage):
                    eff_support_kind = "ebc"
                    result["support_kind"] = "ebc"
                    diag_res = run_diagnostics(
                        target_tree,
                        rep_paths,
                        out_dir=diag_stage,
                        support_kind="ebc",
                        mid_frac=args.mid_frac,
                        deep_frac=args.deep_frac,
                        tbe_max_ebc=args.tbe_max_ebc,
                        compute_tbe=not args.no_tbe,
                        threads=args.threads,
                        diag_bin=tools.superphylo_diag,
                    )
                elif args.support_kind == "sh":
                    _warn_if_consensus_analyzed_as_sh(target_tree, diag_stage, args.quiet)

                result["diagnostics"] = diag_res
                if supp_dir is not None and diag_stage is not None:
                    supp_dir.mkdir(parents=True, exist_ok=True)
                    edges_out = supp_dir / "edges.tsv"
                    shutil.copyfile(diag_stage / "edges_diagnostics.tsv", edges_out)
                    result["edges_tsv"] = str(edges_out)
                    if tsv_has_data_rows(diag_stage / "red_flags.tsv"):
                        rf_out = supp_dir / "red_flags.tsv"
                        shutil.copyfile(diag_stage / "red_flags.tsv", rf_out)
                        result["red_flags_tsv"] = str(rf_out)
                    if tsv_has_data_rows(diag_stage / "rogue_taxa.tsv"):
                        rog_out = supp_dir / "rogue_taxa.tsv"
                        shutil.copyfile(diag_stage / "rogue_taxa.tsv", rog_out)
                        result["rogue_taxa_tsv"] = str(rog_out)
                if viz_dir is not None and diag_stage is not None:
                    nhx_path = export_nhx_tree(target_tree, diag_stage, viz_dir / "annotated.nhx")
                    if nhx_path is not None:
                        result["nhx"] = str(nhx_path)
                    if args.dual_support:
                        dual_nwk = export_dual_support_tree(target_tree, diag_stage, viz_dir / "annotated_ebc_tbe.nwk")
                        if dual_nwk is not None:
                            result["dual_support_tree"] = str(dual_nwk)
                    if do_itol:
                        itol_files = export_itol_annotations(
                            diag_stage,
                            viz_dir / "itol",
                            n_leaves=result["diagnostics"]["n_leaves"],
                            scope=args.itol_scope,
                            support_kind=eff_support_kind,
                            diag_meta=result["diagnostics"],
                        )
                        if itol_files:
                            result["itol"] = itol_files
                if args.convergence:
                    conv_work = tmp_root / "work_convergence"
                    conv_tsv = (supp_dir / "convergence.tsv") if supp_dir is not None else None
                    progress("Computing convergence")
                    result["convergence"] = convergence_curve(
                        rep_paths,
                        conv_work,
                        threads=args.threads,
                        out_tsv=conv_tsv,
                    )
            else:
                result["topology"] = inspect_tree(target_tree)

            if args.truth is not None:
                progress("Comparing reference tree")
                result["benchmark"] = evaluate_against_reference(
                    target_tree,
                    args.truth,
                    mid_frac=args.mid_frac,
                    deep_frac=args.deep_frac,
                    mid_cut=args.mid_cut,
                    deep_cut=args.deep_cut,
                    diag_bin=tools.superphylo_diag,
                )
            edge_taxa = None
            if args.tax is not None:
                progress("Evaluating taxonomy")
                tax_out = (supp_dir / "taxonomy") if supp_dir is not None else None
                result["taxonomy"] = evaluate_taxonomy_multi_rank(
                    target_tree,
                    args.tax,
                    tax_col=args.tax_col,
                    min_clade_size=args.min_clade_size,
                    shattered_cut=args.shattered_cut,
                    replicate_trees=rep_paths,
                    out_dir=tax_out,
                    threads=args.threads,
                    diag_bin=tools.superphylo_diag,
                    quiet=args.quiet,
                )
                placement = evaluate_novel_placement_multi_rank(
                    target_tree,
                    args.tax,
                    tax_col=args.tax_col,
                    diag_dir=diag_stage,
                    min_novel_size=args.min_novel_size,
                    out_dir=tax_out,
                )
                if placement is not None:
                    result["placement"] = placement
                if viz_dir is not None and do_itol:
                    leaf_names = set(build_leaf_hash_map(target_tree)[0].keys())
                    colorstrips = export_itol_taxonomy_colorstrips(
                        args.tax, viz_dir / "itol", tax_col=args.tax_col, leaf_filter=leaf_names,
                    )
                    if colorstrips:
                        result.setdefault("itol", {}).update(colorstrips)
                if diag_stage is not None:
                    edge_taxa = summarize_edges_taxonomy(target_tree, diag_stage, args.tax)

            if args.fasta is not None:
                seq_stats = compute_fasta_seq_stats(args.fasta, zstd_bin=tools.zstd) or None

            if out_dir is not None:
                progress(f"Writing report to {out_dir}")
                report_md = generate_markdown_report(
                    result, out_dir / "report.md",
                    diag_dir=diag_stage,
                    edge_taxa=edge_taxa,
                    consensus_edge_taxa=edge_taxa,
                    seq_stats=seq_stats,
                    output_root=out_dir,
                )
                result["report_md"] = str(report_md)
                assert supp_dir is not None
                write_json_atomic(supp_dir / "summary.json", result)

        _emit_cli_output("analyze", result, as_json=args.json, out_dir=out_dir)
        return 0

    if args.command == "run":
        if args.msa and args.replicates is not None:
            raise ValueError("--msa uses one replicate per resolved file. Omit -k/--replicates.")
        if args.device == "cpu" and (args.gpu or args.gpus is not None):
            raise ValueError("--device cpu cannot be combined with --gpu or --gpus")
        requested_device = args.device or ("gpu" if (args.gpu or args.gpus is not None) else "cpu")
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
            root_method=args.root,
            outgroup=outgroup,
            tree_engine=args.engine,
            tree_model=args.model,
            requested_device=requested_device,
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
            export_itol=args.itol,
            export_dual_support=args.dual_support,
            export_single_tree=args.export_single_tree,
            compact_work=args.compact_work,
            keep_work=args.keep_work,
            force=args.force,
            quiet=args.quiet,
        )
        res = run_pipeline(cfg, dry_run=args.dry_run)
        _emit_cli_output("run", res, as_json=args.json, out_dir=args.output)
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
