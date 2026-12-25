# SPDX-License-Identifier: GPL-3.0-or-later
"""Write analysis results to TSV, JSON, and Markdown."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Dict, Iterable, List, Optional


def write_tsv(path: Path, rows: Iterable[Dict], fieldnames: List[str]) -> None:
    """Write a tab-separated table with explicit column order."""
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


def _tbe_band(pert_tbe_tol: float) -> str:
    if pert_tbe_tol < 0.0:
        return "n/a"
    if pert_tbe_tol <= 0.20 + 1e-9:
        return "Low (≤20%)"
    if pert_tbe_tol >= 0.80 - 1e-9:
        return "High (≥80%)"
    return "Intermediate"


def _pct(value: float) -> str:
    return f"{100 * value:g}%"


def _render_diag_table(title: str, diag: Dict) -> List[str]:
    thresholds = diag.get("thresholds", {})
    mid = _pct(thresholds.get("mid_frac", 0.01))
    deep = _pct(thresholds.get("deep_frac", 0.05))
    green = _pct(thresholds.get("ebc_green", 0.90))
    red = _pct(thresholds.get("ebc_red", 0.20))
    sh_gold = _pct(thresholds.get("sh_gold", 0.90))
    sh_red = _pct(thresholds.get("sh_red", 0.95))
    kind = diag.get("support_kind", "sh")
    lines = [
        f"### {title}", "",
        f"{diag.get('n_leaves', 0):,} leaves, {diag.get('n_replicates', 0)} replicates, "
        f"{diag.get('n_target_splits', 0):,} target splits. Internal support kind is `{kind}`.", "",
        f"Green includes EBC ≥ {green}. Yellow covers {red} ≤ EBC < {green}.",
    ]
    if diag.get("unavailable_metrics"):
        lines.append("Unavailable with the Python backend: " + ", ".join(diag["unavailable_metrics"]))
    if kind == "sh":
        lines.append(f"Gold is the subset of green with SH ≥ {sh_gold}. "
                     f"Red-SH requires SH ≥ {sh_red} and EBC < {red}.")
    else:
        lines.append("These labels supply no independent SH-like support. Gold and Red-SH are unavailable.")
    lines.extend([
        "",
        "| Depth tier | Total | Gold | Green (incl. Gold) | Yellow | Red-SH | Red among high SH | Mean EBC | TBE evaluated / tolerance frequency ≤20% |",
        "| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ])
    labels = {"shallow": f"Shallow (<{mid})", "mid": f"Mid ({mid}–<{deep})", "deep": f"Deep (≥{deep})"}
    for key, label in labels.items():
        t = diag.get("tiers", {}).get(key, {})
        gold = f"{t.get('gold', 0):,}" if kind == "sh" else "n/a"
        flags = f"{t.get('red_sh', 0):,}" if kind == "sh" else "n/a"
        rate = f"{t.get('red_pct_among_sh95', 0.0):.2f}%" if kind == "sh" and t.get("sh_ge_95") else "n/a"
        lines.append(
            f"| {label} | {t.get('total', 0):,} | {gold} | {t.get('green', 0):,} | "
            f"{t.get('yellow', 0):,} | {flags} | {rate} | {t.get('mean_ebc', 0.0):.4f} | "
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
    """Render the Markdown analysis report."""
    lines: List[str] = ["# SuperPhylo Diagnostic Report", ""]

    # 1. Overview
    lines.append("## 1. Overview")
    lines.append("")
    if "input_sequences" in summary:
        lines.extend([
            "| Input sequences | Representative sequences | Duplicate sequences removed | Output tree leaves | Leaf set |",
            "| ---: | ---: | ---: | ---: | :--- |",
            f"| {summary['input_sequences']:,} | {summary['representative_sequences']:,} | "
            f"{summary['duplicate_sequences_removed']:,} | {summary['output_tree_leaves']:,} | {summary['leaf_set']} |",
            "",
        ])
        if summary["leaf_set"] == "representatives":
            lines.append("Only representatives appear in the tree. See `work/qc/dedup_map.tsv` for membership.")
        elif summary["leaf_set"] == "all_restored":
            lines.append(
                f"Identical sequences ({summary.get('restored_duplicate_leaves', 0):,}) were grafted back "
                "onto `superphylo.nwk` as zero-length sister tips. See `work/qc/dedup_map.tsv`."
            )
    if "output_tree" in summary:
        lines.append(f"- Tree file `{summary['output_tree']}`")
    if "single_tree" in summary:
        lines.append(f"- Single-tree representative `{summary['single_tree']}`")
    if summary.get("rooting", {}).get("rooted"):
        og = ", ".join(summary["rooting"].get("outgroup", []))
        lines.append(f"- Outgroup rooting: `{og}`")
    if summary.get("trim_warnings"):
        n_rep_warn = len(summary["trim_warnings"])
        sample_ids = []
        for item in summary["trim_warnings"]:
            for sid in item.get("all_gap_ids", []):
                if sid not in sample_ids:
                    sample_ids.append(sid)
                if len(sample_ids) >= 5:
                    break
        lines.append(
            f"- **Trimming warning**: All-gap sequences remained after gap filtering in {n_rep_warn} "
            f"replicate(s) (e.g. {', '.join(f'`{s}`' for s in sample_ids)})."
        )
    if "support_kind" in summary:
        lines.append(f"- Target tree support type `{summary['support_kind']}`")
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
            f"`Collapsed = {sm.get('collapsed_splits', 0):,}` in `{sm.get('elapsed_s', 0.0):.3f} s`"
        )
    if "refit" in summary:
        rf = summary["refit"]
        if rf.get("status") == "skipped":
            lines.append(f"- ML branch-length refit was skipped. {rf['reason']}")
        else:
            lines.append(f"- ML branch-length refit preserved {rf['matched_supports']:,} of "
                         f"{rf['internal_nodes']:,} EBC supports with unchanged topology.")
    lines.append("")

    # 2. Depth-Stratified EBC vs SH Diagnostics
    diag_cons = summary.get("diagnostics_consensus") or summary.get("diagnostics")
    diag_single = summary.get("diagnostics_single_tree")
    if diag_cons or diag_single:
        lines.extend(["## 2. Depth-Stratified Ensemble Diagnostics", ""])
        if diag_single:
            lines.extend(_render_diag_table("Single-Tree Representative (T*)", diag_single))
        if diag_cons:
            title = "SuperMRE Consensus Tree" if diag_single else "Target Tree"
            lines.extend(_render_diag_table(title, diag_cons))

        lines.extend([
            "EBC measures exact split recurrence in these replicates. Transfer frequencies count "
            "matches within the specified tolerance. Neither is a probability of biological correctness.",
            "",
        ])
        # Prefer the single tree for flags that require independent SH-like support.
        rf_dir = single_diag_dir if (single_diag_dir and (single_diag_dir / "red_flags.tsv").is_file()) else diag_dir
        flag_diag = diag_single if rf_dir == single_diag_dir and diag_single else diag_cons
        if rf_dir is not None and flag_diag:
            thresholds = flag_diag.get("thresholds", {})
            red_rows = _read_tsv_rows(rf_dir / "red_flags.tsv")
            mid_deep_red = [r for r in red_rows if r.get("depth_tier") in ("deep", "mid")]
            mid_deep_red.sort(key=lambda r: (-int(r.get("clade_size", "0")), float(r.get("ebc", "1"))))
            if mid_deep_red and flag_diag.get("support_kind", "sh") == "sh":
                sh = _pct(thresholds.get("sh_red", 0.95))
                ebc = _pct(thresholds.get("ebc_red", 0.20))
                tol = _pct(thresholds.get("tbe_max_frac", 0.05))
                lines.append(f"### Top Mid/Deep Red-Flag Splits (SH ≥ {sh} and EBC < {ebc})")
                lines.append("")
                lines.append(f"| Edge | Tier | Clade Size | Rel Depth | SH | Exact EBC | Pert-TBE | Within {tol} transfer tolerance | Frequency band | LCA Leaf Pair |")
                lines.append("| ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- | :--- |")
                for r in mid_deep_red[:20]:
                    ptol = float(r.get("pert_tbe_tol", "-1"))
                    ptbe = float(r.get("pert_tbe", "-1"))
                    ptbe_s = f"{ptbe:.3f}" if ptbe >= 0 else "n/a"
                    ptol_s = f"{ptol*100:.1f}%" if ptol >= 0 else "n/a"
                    la = (r.get("lca_leaf_a") or "").strip()
                    lb = (r.get("lca_leaf_b") or "").strip()
                    lca_s = f"`{la}` \\| `{lb}`" if la and lb else "n/a"
                    lines.append(
                        f"| {r['edge_id']} | {r['depth_tier']} | {int(r['clade_size']):,} | "
                        f"{float(r['rel_depth'])*100:.2f}% | {float(r['sh_support']):.3f} | "
                        f"{float(r['ebc'])*100:.1f}% | {ptbe_s} | {ptol_s} | {_tbe_band(ptol)} | {lca_s} |"
                    )
                lines.append("")

            rogue_rows = (_read_tsv_rows(rf_dir / "rogue_taxa.tsv", limit=15)
                          if flag_diag.get("compute_tbe", True) else [])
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
                f"{rinfo.get('mean_f1', 0.0):.2f}% | {rinfo.get('median_f1', 0.0):.2f}% |"
            )
        lines.append("")

        for rname, rinfo in ranks.items():
            cutoff = rinfo.get("shattered_cut", tax.get("shattered_cut", summary.get("shattered_cut", 0.80)))
            lines.append(f"Shattered clades in {rname} have best F1 < {_pct(cutoff)}.")
            lines.append("")
            det_path_s = rinfo.get("details_tsv")
            if not det_path_s:
                continue
            det_rows = _read_tsv_rows(Path(det_path_s))
            shattered = [r for r in det_rows if float(r.get("best_f1", "100")) < 100 * cutoff]
            shattered.sort(key=lambda r: float(r.get("best_f1", "100")))
            if shattered:
                lines.append(f"### Shattered Clades in `{rname}` (`Best F1 < {_pct(cutoff)}`)")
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
        limits = bench.get("thresholds", {})
        if "mid_cut" in limits and "deep_cut" in limits:
            lines.append(f"Mid and deep tiers begin at {limits['mid_cut']} and {limits['deep_cut']} leaves.")
            lines.append("")
        elif "mid_frac" in limits and "deep_frac" in limits:
            lines.append(f"Mid and deep tiers begin at {_pct(limits['mid_frac'])} and "
                         f"{_pct(limits['deep_frac'])} of leaves.")
            lines.append("")
        tiers = bench.get("tiers", {})
        if tiers:
            lines.append("| Depth Tier | Truth Splits | Pred Splits | Shared | Recall | Precision | F1 |")
            lines.append("| :--- | ---: | ---: | ---: | ---: | ---: | ---: |")
            for k in ("shallow", "mid", "deep"):
                t = tiers.get(k, {})
                lines.append(
                    f"| {k} | {t.get('truth', 0):,} | {t.get('pred', 0):,} | {t.get('shared', 0):,} | "
                    f"{t.get('recall', 0.0):.2f}% | {t.get('precision', 0.0):.2f}% | {t.get('f1', 0.0):.2f}% |"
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
    itol_single = summary.get("itol_single_tree")
    if itol or itol_single:
        lines.append("## 6. iTOL Visualization Annotations")
        lines.append("")
        lines.append("Load the following annotation files with the corresponding tree in [iTOL](https://itol.embl.de/).")
        if itol:
            if itol_single:
                lines.append("")
                lines.append("### Consensus Tree (`superphylo.nwk`)")
            for k, v in itol.items():
                lines.append(f"- **{k}**: `{v}`")
        if itol_single:
            lines.append("")
            lines.append("### Single-Tree Representative (`single_tree.nwk`, Gold & Red-SH)")
            for k, v in itol_single.items():
                lines.append(f"- **{k}**: `{v}`")
        lines.append("")

    # 7. Offline NHX Exports
    nhx = summary.get("nhx")
    if nhx:
        lines.append("## 7. Offline NHX Annotated Trees")
        lines.append("")
        lines.append("Open directly in FigTree, Dendroscope, or R (`treeio::read.nhx()` / `ggtree`) without uploading to iTOL.")
        if isinstance(nhx, dict):
            for k, v in nhx.items():
                lines.append(f"- **{k}**: `{v}`")
        else:
            lines.append(f"- **annotated**: `{nhx}`")
        lines.append("")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_suffix(out_path.suffix + ".tmp")
    tmp.write_text("\n".join(lines), encoding="utf-8")
    tmp.replace(out_path)
    return out_path
