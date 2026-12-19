"""Structured TSV/JSON exports and publication-ready Markdown diagnostic report generator."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Dict, Iterable, List, Optional


def write_tsv(path: Path, rows: Iterable[Dict], fieldnames: List[str]) -> None:
    """Write a clean tab-separated table with explicit column order."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _read_tsv_rows(path: Path, limit: Optional[int] = None) -> List[Dict[str, str]]:
    if not path.is_file():
        return []
    rows: List[Dict[str, str]] = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            rows.append(row)
            if limit is not None and len(rows) >= limit:
                break
    return rows


def _tbe_verdict(pert_tbe_tol: float) -> str:
    if pert_tbe_tol < 0.0:
        return "n/a"
    if pert_tbe_tol <= 0.20 + 1e-9:
        return "True Deep Conflict"
    if pert_tbe_tol >= 0.80 - 1e-9:
        return "Rogue-Leaf Jitter"
    return "Partial / Mixed"


def _render_diag_table(title: str, diag: Dict) -> List[str]:
    lines = [
        f"### {title}",
        "",
        f"- Leaves: `{diag.get('n_leaves', 0):,}` | Replicates: `{diag.get('n_replicates', 0)}` | Target Splits: `{diag.get('n_target_splits', 0):,}`",
        "",
        "| Depth Tier | Total | Gold (EBC≥90%&SH≥90%) | Green (EBC≥90%) | Yellow (20–90%) | Red-SH (SH≥95%&EBC<20%) | Red% among SH≥95% | Mean EBC | Pert-TBE Eval / True Conflict |",
        "| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    tiers = diag.get("tiers", {})
    labels = {
        "shallow": "Shallow (<1%)",
        "mid": "Mid (1%–5%)",
        "deep": "Deep (≥5%)",
    }
    for key in ("shallow", "mid", "deep"):
        t = tiers.get(key, {})
        lines.append(
            f"| {labels[key]} | {t.get('total', 0):,} | {t.get('gold', 0):,} | "
            f"{t.get('green', 0):,} | {t.get('yellow', 0):,} | **{t.get('red_sh', 0):,}** | "
            f"{t.get('red_pct_among_sh95', 0.0):.2f}% | {t.get('mean_ebc', 0.0):.4f} | "
            f"{t.get('tbe_evaluated', 0):,} / {t.get('tbe_true_conflict', 0):,} |"
        )
    lines.append("")
    return lines


def generate_markdown_report(
    summary: Dict,
    out_path: Path,
    *,
    diag_dir: Optional[Path] = None,
    single_diag_dir: Optional[Path] = None,
) -> Path:
    """Render a comprehensive, self-contained `report.md` from SuperPhylo analysis results."""
    lines: List[str] = ["# SuperPhylo Diagnostic Report", ""]

    # 1. Overview
    lines.append("## 1. Overview")
    lines.append("")
    if "output_tree" in summary:
        lines.append(f"- **Output Tree**: `{summary['output_tree']}`")
    if "topology" in summary:
        tp = summary["topology"]
        lines.append(
            f"- **Topology**: `{tp.get('n_leaves', 0):,}` leaves, "
            f"`{tp.get('n_internal_splits', 0):,}` / `{tp.get('target_binary_splits', 0):,}` internal splits "
            f"(strictly binary: `{tp.get('is_strictly_binary')}`, max degree: `{tp.get('max_children_degree')}`)"
        )
    if "supermre" in summary:
        sm = summary["supermre"]
        lines.append(
            f"- **SuperMRE Consensus**: `R = {sm.get('n_trees')}` replicates, "
            f"`MRC = {sm.get('mrc_splits', 0):,}`, `Final = {sm.get('mre_splits', 0):,}`, "
            f"`Collapsed (Proj20) = {sm.get('collapsed_splits', 0):,}` in `{sm.get('elapsed_s', 0.0):.3f} s`"
        )
    if "refit" in summary:
        rf = summary["refit"]
        lines.append(
            f"- **ML Branch-Length Refit**: `{rf.get('matched_supports', 0):,}` / "
            f"`{rf.get('internal_nodes', 0):,}` EBC supports preserved (`{rf.get('wall_seconds', 0.0):.2f} s`)"
        )
    lines.append("")

    # 2. Depth-Stratified EBC vs SH Diagnostics
    diag_cons = summary.get("diagnostics_consensus") or summary.get("diagnostics")
    diag_single = summary.get("diagnostics_single_tree")
    if diag_cons or diag_single:
        lines.append("## 2. Depth-Stratified Ensemble Diagnostics (EBC vs SH-like)")
        lines.append("")
        lines.append(
            "> Calibrated on 38 simulated datasets (1.54M edges): **Gold** (`EBC ≥ 90% & SH ≥ 90%`, deep precision ~98.4%), "
            "**Green** (`EBC ≥ 90%`, deep precision ~95.9%), **Red-SH** (`SH ≥ 95% & EBC < 20%`, deep observed FDP ~95.1%–97.6%)."
        )
        lines.append("")
        if diag_single:
            lines.extend(_render_diag_table("Single-Tree Representative (T*)", diag_single))
        if diag_cons:
            title = "SuperMRE Consensus Tree" if diag_single else "Target Tree"
            lines.extend(_render_diag_table(title, diag_cons))

        # Top Red Flags from single tree (most informative) or target tree
        rf_dir = single_diag_dir if (single_diag_dir and (single_diag_dir / "red_flags.tsv").is_file()) else diag_dir
        if rf_dir is not None:
            red_rows = _read_tsv_rows(rf_dir / "red_flags.tsv")
            mid_deep_red = [r for r in red_rows if r.get("depth_tier") in ("deep", "mid")]
            mid_deep_red.sort(key=lambda r: (-int(r.get("clade_size", "0")), float(r.get("ebc", "1"))))
            if mid_deep_red:
                lines.append("### Top Mid/Deep Red-Flag Splits (`SH ≥ 95% & EBC < 20%`)")
                lines.append("")
                lines.append("| Edge | Tier | Clade Size | Rel Depth | SH | Exact EBC | Pert-TBE | Pert-TBE (≤5% rogue) | Verdict |")
                lines.append("| ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |")
                for r in mid_deep_red[:20]:
                    ptol = float(r.get("pert_tbe_tol", "-1"))
                    ptbe = float(r.get("pert_tbe", "-1"))
                    ptbe_s = f"{ptbe:.3f}" if ptbe >= 0 else "n/a"
                    ptol_s = f"{ptol*100:.1f}%" if ptol >= 0 else "n/a"
                    lines.append(
                        f"| {r['edge_id']} | {r['depth_tier']} | {int(r['clade_size']):,} | "
                        f"{float(r['rel_depth'])*100:.2f}% | {float(r['sh_support']):.3f} | "
                        f"{float(r['ebc'])*100:.1f}% | {ptbe_s} | {ptol_s} | {_tbe_verdict(ptol)} |"
                    )
                lines.append("")

            rogue_rows = _read_tsv_rows(rf_dir / "rogue_taxa.tsv", limit=15)
            if rogue_rows:
                lines.append("### Top Rogue Taxa (Mid/Deep Low-EBC Transfer Attribution)")
                lines.append("")
                lines.append("| Rank | Leaf ID | Transfer Hits | Affected Mid/Deep Edges |")
                lines.append("| ---: | :--- | ---: | ---: |")
                for r in rogue_rows:
                    lines.append(
                        f"| {r['rank']} | `{r['leaf_id']}` | {int(r['transfer_hits']):,} | {int(r['affected_edges']):,} |"
                    )
                lines.append("")

    # 3. Taxonomy Monophyly & Clade Anatomy
    tax = summary.get("taxonomy")
    if tax:
        lines.append("## 3. Taxonomic Monophyly & Clade Anatomy")
        lines.append("")
        ranks = tax.get("ranks") or {"taxon": tax}
        lines.append("| Rank | Taxa (N≥min) | Monophyletic | Monophyly% | F1 ≥ 99% | Mean F1 | Median F1 |")
        lines.append("| :--- | ---: | ---: | ---: | ---: | ---: | ---: |")
        for rname, rinfo in ranks.items():
            lines.append(
                f"| `{rname}` | {rinfo.get('n_taxa', 0):,} | {rinfo.get('monophyletic', 0):,} | "
                f"{rinfo.get('monophyly_rate', 0.0):.2f}% | {rinfo.get('f1_ge_99', 0):,} | "
                f"**{rinfo.get('mean_f1', 0.0):.2f}%** | {rinfo.get('median_f1', 0.0):.2f}% |"
            )
        lines.append("")

        for rname, rinfo in ranks.items():
            det_path_s = rinfo.get("details_tsv")
            if not det_path_s:
                continue
            det_rows = _read_tsv_rows(Path(det_path_s))
            shattered = [r for r in det_rows if float(r.get("best_f1", "100")) < 80.0]
            shattered.sort(key=lambda r: float(r.get("best_f1", "100")))
            if shattered:
                lines.append(f"### Shattered Clades in `{rname}` (`Best F1 < 80%`)")
                lines.append("")
                lines.append("| Taxon | N | Best F1 | Core | Split-Off | Interleaved | Ens Mono% | Top Interleaved Taxa |")
                lines.append("| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |")
                for r in shattered[:20]:
                    ens_m = float(r.get("ensemble_mono_rate", "-1"))
                    ens_s = f"{ens_m:.1f}%" if ens_m >= 0 else "n/a"
                    lines.append(
                        f"| `{r['taxon']}` | {int(r['n_leaves']):,} | {float(r['best_f1']):.2f}% | "
                        f"{int(r['core']):,} | {int(r['split_off']):,} | {int(r['interleaved']):,} | "
                        f"{ens_s} | `{r.get('top_interleaved_taxa', '')}` |"
                    )
                lines.append("")

    # 4. Reference-Tree Benchmark
    bench = summary.get("benchmark")
    if bench:
        lines.append("## 4. Reference-Tree Accuracy Benchmark")
        lines.append("")
        lines.append(
            f"- **Overall**: `RF = {bench.get('rf', 0):,}`, `nRF = {bench.get('nrf', 0.0):.4f}`, "
            f"`Recall (TreeAcc) = {bench.get('tree_acc', 0.0):.2f}%`, "
            f"`Precision = {bench.get('precision', 0.0):.2f}%`, `F1 = {bench.get('f1', 0.0):.2f}%` "
            f"(stratification: `{bench.get('stratification', 'relative')}`)"
        )
        lines.append("")
        tiers = bench.get("tiers", {})
        if tiers:
            lines.append("| Depth Tier | Truth Splits | Pred Splits | Shared | Recall | Precision | F1 |")
            lines.append("| :--- | ---: | ---: | ---: | ---: | ---: | ---: |")
            for k in ("shallow", "mid", "deep"):
                t = tiers.get(k, {})
                lines.append(
                    f"| {k} | {t.get('truth', 0):,} | {t.get('pred', 0):,} | {t.get('shared', 0):,} | "
                    f"{t.get('recall', 0.0):.2f}% | {t.get('precision', 0.0):.2f}% | **{t.get('f1', 0.0):.2f}%** |"
                )
            lines.append("")

    # 5. Replicate Convergence Curve
    conv = summary.get("convergence")
    if conv:
        lines.append("## 5. Replicate Convergence Curve (Subsampling K)")
        lines.append("")
        lines.append("| Replicates (K) | nRF vs Full Ensemble |")
        lines.append("| ---: | ---: |")
        for row in conv:
            lines.append(f"| {row['k']} | {row['nrf_vs_full']:.6f} |")
        lines.append("")

    # 6. iTOL Exports
    itol = summary.get("itol")
    if itol:
        lines.append("## 6. iTOL Visualization Annotations")
        lines.append("")
        lines.append("Drag and drop your Newick tree and the files below directly into [iTOL](https://itol.embl.de/):")
        for k, v in itol.items():
            lines.append(f"- **{k}**: `{v}`")
        lines.append("")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_suffix(out_path.suffix + ".tmp")
    tmp.write_text("\n".join(lines), encoding="utf-8")
    tmp.replace(out_path)
    return out_path
