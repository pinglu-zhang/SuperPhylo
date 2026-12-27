# SPDX-License-Identifier: GPL-3.0-or-later
"""Write analysis results to TSV, JSON, and a pyramid-structured Markdown report."""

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


def _qc_flags_for(stat: Optional[Dict]) -> str:
    if not stat:
        return ""
    flags: List[str] = []
    if stat.get("is_short_fragment"):
        flags.append("SHORT_FRAGMENT")
    if stat.get("ambig_frac", 0.0) >= 0.05:
        flags.append("HIGH_AMBIG")
    if stat.get("has_internal_stop"):
        flags.append("INTERNAL_STOP")
    return ",".join(flags) or "OK"


def _rel(path_str: str, root: Optional[Path]) -> str:
    if not path_str:
        return ""
    if root is None:
        return path_str
    try:
        return Path(path_str).resolve().relative_to(root.resolve()).as_posix()
    except ValueError:
        return path_str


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


def _build_executive_summary(
    summary: Dict,
    *,
    diag_cons: Optional[Dict],
    diag_single: Optional[Dict],
    rogue_rows: List[Dict[str, str]],
    output_root: Optional[Path],
) -> List[str]:
    lines: List[str] = ["## Executive Summary", ""]

    # 1. Key Takeaway Bullets
    bullets: List[str] = []
    primary_diag = diag_cons or diag_single
    if primary_diag:
        deep = (primary_diag.get("tiers") or {}).get("deep", {})
        d_tot = deep.get("total", 0)
        d_grn = deep.get("green", 0)
        d_ebc = deep.get("mean_ebc", 0.0)
        if d_tot > 0:
            pct_g = 100.0 * d_grn / d_tot
            tree_lbl = "Consensus deep backbone" if diag_cons and diag_single else "Deep backbone"
            bullets.append(
                f"**{tree_lbl}**: `{d_grn:,}/{d_tot:,}` ({pct_g:.1f}%) splits are high-confidence Green "
                f"(Mean EBC = `{d_ebc:.4f}`; TBE true-conflict splits = `{deep.get('tbe_true_conflict', 0):,}`)."
            )

    tax = summary.get("taxonomy")
    if tax:
        ranks = tax.get("ranks") or {}
        if ranks:
            first_rank, first_info = next(iter(ranks.items()))
            bullets.append(
                f"**Taxonomy (`{first_rank}`)**: `{first_info.get('monophyletic', 0):,}/{first_info.get('n_taxa', 0):,}` "
                f"monophyletic ({first_info.get('monophyly_rate', 0.0):.1f}%, Mean F1 = `{first_info.get('mean_f1', 0.0):.2f}%`)."
            )

    placement = summary.get("placement")
    if placement and placement.get("ranks"):
        p_rank, p_info = next(iter(placement["ranks"].items()))
        cnts = p_info.get("counts", {})
        bullets.append(
            f"**Novel / unclassified placement (`{p_rank}`)**: `{p_info.get('n_query_leaves', 0):,}` query leaves "
            f"(`{cnts.get('crown_nested', 0):,}` crown-nested, `{cnts.get('sister_to_taxon', 0):,}` sister, "
            f"`{cnts.get('novel_clade', 0):,}` in `{p_info.get('n_novel_clades', 0):,}` candidate novel clade(s), "
            f"`{p_info.get('high_conf_novel_clades', 0):,}` high-confidence)."
        )

    sh_diag = diag_single if (diag_single and diag_single.get("support_kind") == "sh") else (
        diag_cons if (diag_cons and diag_cons.get("support_kind") == "sh") else None
    )
    if sh_diag:
        sh_tiers = sh_diag.get("tiers") or {}
        md_red = sh_tiers.get("deep", {}).get("red_sh", 0) + sh_tiers.get("mid", {}).get("red_sh", 0)
        bullets.append(
            f"**Risk audit**: `{md_red:,}` mid/deep high-SH false-confidence red-flag split(s) "
            f"and `{len(rogue_rows):,}` top rogue transfer candidate(s) identified."
        )
    elif rogue_rows:
        bullets.append(f"**Risk audit**: `{len(rogue_rows):,}` rogue transfer candidate(s) identified (top leaf: `{rogue_rows[0]['leaf_id']}`).")

    if bullets:
        for b in bullets:
            lines.append(f"- {b}")
        lines.append("")

    # 2. Primary vs. Visualization vs. Supplementary File Guide (only files actually written)
    guide_rows: List[tuple] = []
    if summary.get("output_tree"):
        out_t = _rel(summary["output_tree"], output_root)
        is_primary_tree = output_root is None or "/" not in out_t
        if is_primary_tree:
            guide_rows.append(("**Primary**", f"`{out_t}`", "Main consensus tree for downstream analyses and publication (standard Newick with EBC labels)"))
        else:
            guide_rows.append(("**Target**", f"`{out_t}`", "Analyzed input tree"))
    guide_rows.append(("**Primary**", "`report.md`", "This diagnostic report"))

    nhx = summary.get("nhx")
    if isinstance(nhx, str):
        guide_rows.append(("Visualization", f"`{_rel(nhx, output_root)}`", "Offline NHX tree with tier/EBC/TBE/light tags (FigTree, Dendroscope, R `ggtree`)"))
    elif isinstance(nhx, dict) and nhx.get("consensus"):
        guide_rows.append(("Visualization", f"`{_rel(nhx['consensus'], output_root)}`", "Offline NHX tree with tier/EBC/TBE/light tags (FigTree, Dendroscope, R `ggtree`)"))
    if summary.get("dual_support_tree"):
        guide_rows.append(("Visualization", f"`{_rel(summary['dual_support_tree'], output_root)}`", "Optional dual `EBC/TBE` branch-labeled tree (`--dual-support`)"))
    if summary.get("itol"):
        first_itol = next(iter(summary["itol"].values()))
        itol_folder = _rel(str(Path(first_itol).parent), output_root)
        guide_rows.append(("Visualization", f"`{itol_folder}/`", "Optional iTOL v5 drag-and-drop overlays (`--itol`)"))

    if output_root is not None:
        if summary.get("edges_tsv"):
            guide_rows.append(("Supplementary", f"`{_rel(summary['edges_tsv'], output_root)}`", "Per-edge EBC, Perturbation-TBE, depth tier, branch length & LCA leaf pair"))
        if summary.get("rogue_taxa_tsv"):
            guide_rows.append(("Supplementary", f"`{_rel(summary['rogue_taxa_tsv'], output_root)}`", "Ranked rogue transfer taxa contributing to mid/deep split instability"))
        if summary.get("red_flags_tsv"):
            guide_rows.append(("Supplementary", f"`{_rel(summary['red_flags_tsv'], output_root)}`", "High-SH false-confidence red-flag splits from single-tree audit"))
        if summary.get("single_tree"):
            guide_rows.append(("Supplementary", f"`{_rel(summary['single_tree'], output_root)}`", "Optional first-replicate ML tree (`--export-single-tree`)"))
        if tax or placement:
            guide_rows.append(("Supplementary", "`supplementary/taxonomy/`", "Per-rank monophyly/F1, shattered clades & novel sequence placement"))
        if summary.get("convergence"):
            guide_rows.append(("Supplementary", "`supplementary/convergence.tsv`", "Subsampling replicate convergence curve"))
        guide_rows.append(("Supplementary", "`supplementary/summary.json`", "Complete machine-readable JSON summary"))

    if guide_rows:
        lines.extend([
            "### Output File Guide", "",
            "| Priority | Path | What It Is For |",
            "| :--- | :--- | :--- |",
        ])
        for prio, path_c, desc in guide_rows:
            lines.append(f"| {prio} | {path_c} | {desc} |")
        lines.append("")

    # 3. Actionable Next Steps
    tips: List[str] = []
    if rogue_rows and output_root is not None and summary.get("rogue_taxa_tsv"):
        tips.append(
            f"Inspect `{_rel(summary['rogue_taxa_tsv'], output_root)}` (top transfer leaf: `{rogue_rows[0]['leaf_id']}`) "
            "to review unstable or fragmentary sequences affecting mid/deep splits."
        )
    if summary.get("qc", {}).get("n_short_fragments", 0) > 0:
        tips.append(
            f"Inspect `{summary['qc']['n_short_fragments']:,}` short sequence fragment(s) in `work/qc/seq_stats.tsv`."
        )
    if placement and placement.get("ranks"):
        for rname, pinfo in placement["ranks"].items():
            if pinfo.get("novel_clades_tsv"):
                tips.append(
                    f"Inspect `{pinfo['n_novel_clades']:,}` candidate novel `{rname}` clade(s) in "
                    f"`{_rel(pinfo['novel_clades_tsv'], output_root)}`."
                )
    if tips:
        lines.append("### Recommended Next Steps")
        lines.append("")
        for tip in tips:
            lines.append(f"- {tip}")
        lines.append("")

    return lines


def generate_markdown_report(
    summary: Dict,
    out_path: Path,
    *,
    diag_dir: Optional[Path] = None,
    single_diag_dir: Optional[Path] = None,
    edge_taxa: Optional[Dict[str, str]] = None,
    consensus_edge_taxa: Optional[Dict[str, str]] = None,
    seq_stats: Optional[Dict[str, Dict]] = None,
    output_root: Optional[Path] = None,
) -> Path:
    """Render the pyramid-structured Markdown analysis report (Primary -> Biology -> Risk Audit -> Supplementary)."""
    lines: List[str] = ["# SuperPhylo Diagnostic Report", ""]

    diag_cons = summary.get("diagnostics_consensus") or summary.get("diagnostics")
    diag_single = summary.get("diagnostics_single_tree")
    rf_dir = single_diag_dir if (single_diag_dir and (single_diag_dir / "red_flags.tsv").is_file()) else diag_dir
    flag_diag = diag_single if rf_dir == single_diag_dir and diag_single else diag_cons

    rogue_rows: List[Dict[str, str]] = []
    if rf_dir is not None and flag_diag and flag_diag.get("compute_tbe", True):
        rogue_rows = _read_tsv_rows(rf_dir / "rogue_taxa.tsv", limit=15)
    if not rogue_rows and diag_dir is not None and diag_dir != rf_dir and (diag_cons or {}).get("compute_tbe", True):
        rogue_rows = _read_tsv_rows(diag_dir / "rogue_taxa.tsv", limit=15)

    # 0. Executive Summary (only when we have actual outputs/diagnostics to summarize)
    if diag_cons or diag_single or summary.get("output_tree") or summary.get("taxonomy"):
        lines.extend(_build_executive_summary(
            summary,
            diag_cons=diag_cons,
            diag_single=diag_single,
            rogue_rows=rogue_rows,
            output_root=output_root,
        ))

    # 1. Primary Result: SuperMRE Consensus Tree (or Target Tree)
    primary_heading = (
        "## 1. Primary Result: SuperMRE Consensus Tree"
        if (diag_single or summary.get("supermre"))
        else "## 1. Overview & Target Tree Diagnostics"
    )
    lines.extend([primary_heading, ""])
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
    if summary.get("rooting", {}).get("rooted"):
        rt = summary["rooting"]
        method = rt.get("method", "outgroup")
        if method in ("midpoint", "minvar"):
            extra = (f" (diameter={rt['diameter']:.4g})" if method == "midpoint" and "diameter" in rt
                     else (f" (variance={rt['root_to_tip_variance']:.4g})" if "root_to_tip_variance" in rt else ""))
            lines.append(f"- Rooting method: `{method}`{extra}")
        else:
            og = ", ".join(rt.get("outgroup", []))
            if rt.get("monophyletic", True):
                lines.append(f"- Outgroup rooting: `{og}`")
            else:
                lines.append(
                    f"- Tolerant outgroup rooting (`{og}`, non-monophyletic; "
                    f"best-edge F1={rt.get('outgroup_f1', 0.0)*100:.1f}%, "
                    f"core={rt.get('core_outgroup', 0)}/{rt.get('outgroup_size', 0)})"
                )
    elif summary.get("root_method") == "none":
        lines.append(
            "- **Rooting**: `none` (unrooted tree — viewers such as FigTree/iTOL display an arbitrary root "
            "placement; re-run with `--root minvar`, `--root midpoint`, or `--outgroup` for a directed root)."
        )
    if summary.get("qc", {}).get("n_short_fragments", 0) > 0:
        qc = summary["qc"]
        lines.append(
            f"- **Sequence QC notice**: {qc['n_short_fragments']:,} short fragment(s) (<50% of median length "
            f"{qc.get('median_len', 0):.0f}) and {qc.get('n_high_ambig_seqs', 0):,} high-ambiguity sequence(s) "
            "(≥5% ambiguous residues). See `work/qc/seq_stats.tsv`."
        )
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

    # Primary tree depth-stratified diagnostics (Consensus FIRST!)
    if diag_cons:
        title = "SuperMRE Consensus Tree (Primary)" if diag_single else "Target Tree"
        lines.extend(_render_diag_table(title, diag_cons))
        lines.extend([
            "EBC measures exact split recurrence in these replicates. Transfer frequencies count "
            "matches within the specified tolerance. Neither is a probability of biological correctness.",
            "",
        ])

    # Mid/Deep Yellow splits with Perturbation-TBE on primary tree
    yellow_dir = diag_dir if (diag_dir and (diag_dir / "edges_diagnostics.tsv").is_file()) else rf_dir
    yellow_diag = diag_cons if yellow_dir == diag_dir and diag_cons else flag_diag
    yellow_taxa = consensus_edge_taxa if (yellow_dir == diag_dir and consensus_edge_taxa) else edge_taxa
    if yellow_dir is not None and yellow_diag and yellow_diag.get("compute_tbe", True):
        all_edges = _read_tsv_rows(yellow_dir / "edges_diagnostics.tsv")
        mid_deep_yellow = [
            r for r in all_edges
            if r.get("depth_tier") in ("deep", "mid")
            and r.get("traffic_light") == "YELLOW"
            and float(r.get("pert_tbe", "-1")) >= 0.0
        ]
        mid_deep_yellow.sort(key=lambda r: (-int(r.get("clade_size", "0")), float(r.get("ebc", "1"))))
        if mid_deep_yellow:
            y_thresh = yellow_diag.get("thresholds", {})
            y_tol = _pct(y_thresh.get("tbe_max_frac", 0.05))
            has_yt = bool(yellow_taxa)
            lines.append("### Top Mid/Deep Yellow Splits with Perturbation-TBE (Backbone Uncertainty Breakdown)")
            lines.append("")
            if has_yt:
                lines.append(f"| Edge | Tier | Clade Size | Rel Depth | Exact EBC | Pert-TBE | Within {y_tol} transfer tolerance | Frequency band | LCA Leaf Pair | Minor-Clade Taxa |")
                lines.append("| ---: | :--- | ---: | ---: | ---: | ---: | ---: | :--- | :--- | :--- |")
            else:
                lines.append(f"| Edge | Tier | Clade Size | Rel Depth | Exact EBC | Pert-TBE | Within {y_tol} transfer tolerance | Frequency band | LCA Leaf Pair |")
                lines.append("| ---: | :--- | ---: | ---: | ---: | ---: | ---: | :--- | :--- |")
            for r in mid_deep_yellow[:20]:
                ptol = float(r.get("pert_tbe_tol", "-1"))
                ptbe = float(r.get("pert_tbe", "-1"))
                la = (r.get("lca_leaf_a") or "").strip()
                lb = (r.get("lca_leaf_b") or "").strip()
                lca_s = f"`{la}` \\| `{lb}`" if la and lb else "n/a"
                row_s = (
                    f"| {r['edge_id']} | {r['depth_tier']} | {int(r['clade_size']):,} | "
                    f"{float(r['rel_depth'])*100:.2f}% | {float(r['ebc'])*100:.1f}% | "
                    f"{ptbe:.3f} | {ptol*100:.1f}% | {_tbe_band(ptol)} | {lca_s} |"
                )
                if has_yt:
                    ct = (yellow_taxa or {}).get(r["edge_id"], "")
                    row_s += f" {ct} |"
                lines.append(row_s)
            lines.append("")

    # 2. Biological Findings: Taxonomy & Novel Clades
    tax = summary.get("taxonomy")
    placement = summary.get("placement")
    if tax or (placement and placement.get("ranks")):
        lines.extend(["## 2. Biological Findings: Taxonomy & Novel Clades", ""])
    if tax:
        overlap = tax.get("id_overlap")
        if overlap:
            n_m = overlap.get("n_matched_leaves", 0)
            n_t = overlap.get("n_tree_leaves", 0)
            pct_m = overlap.get("match_rate", 0.0)
            if n_m == 0:
                lines.extend([
                    f"> **Taxonomy ID warning**: 0/{n_t:,} tree leaves matched the taxonomy table. "
                    "Verify that leaf IDs match exactly (for example, accession version suffixes like `.1`) "
                    "and that the table is tab- or comma-separated.",
                    "",
                ])
            elif pct_m < 5.0 and overlap.get("n_tax_rows", 0) >= 4:
                lines.extend([
                    f"> **Taxonomy ID warning**: Only {n_m:,}/{n_t:,} ({pct_m:.1f}%) tree leaves matched the taxonomy table. "
                    "Verify leaf ID formatting between the sequences and taxonomy file.",
                    "",
                ])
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
        default_cut = tax.get("shattered_cut", summary.get("shattered_cut", 0.80))
        lines.append(f"Clades with best F1 < {_pct(default_cut)} are flagged as shattered.")
        lines.append("")

        for rname, rinfo in ranks.items():
            cutoff = rinfo.get("shattered_cut", default_cut)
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

    if placement and placement.get("ranks"):
        lines.append("### Novel / Unclassified Sequence Phylogenetic Placement")
        lines.append("")
        lines.append(
            "| Rank | Known | Query | Crown Nested | Sister to Taxon | Novel Clade | Ambiguous Backbone | Candidate Novel Clades (High Conf) |"
        )
        lines.append("| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
        for rname, pinfo in placement["ranks"].items():
            cnts = pinfo.get("counts", {})
            lines.append(
                f"| `{rname}` | {pinfo.get('n_known_leaves', 0):,} | {pinfo.get('n_query_leaves', 0):,} | "
                f"{cnts.get('crown_nested', 0):,} | {cnts.get('sister_to_taxon', 0):,} | "
                f"{cnts.get('novel_clade', 0):,} | {cnts.get('ambiguous_backbone', 0):,} | "
                f"{pinfo.get('n_novel_clades', 0):,} ({pinfo.get('high_conf_novel_clades', 0):,}) |"
            )
        lines.append("")
        for rname, pinfo in placement["ranks"].items():
            nc_path = pinfo.get("novel_clades_tsv")
            if not nc_path:
                continue
            nc_rows = _read_tsv_rows(Path(nc_path), limit=20)
            if nc_rows:
                lines.append(f"#### Candidate Novel Clades in `{rname}` (size ≥ {placement.get('min_novel_size', 3)})")
                lines.append("")
                lines.append("| Novel Clade ID | Leaves | Stem EBC | Confidence | Context | Nearest Known Taxa | LCA Leaf Pair |")
                lines.append("| :--- | ---: | ---: | :--- | :--- | :--- | :--- |")
                for r in nc_rows:
                    se = float(r.get("stem_ebc", "-1"))
                    se_s = f"{se*100:.1f}%" if se >= 0 else "n/a"
                    lca_s = f"`{r.get('lca_leaf_a', '')}` \\| `{r.get('lca_leaf_b', '')}`"
                    lines.append(
                        f"| `{r['novel_clade_id']}` | {int(r['n_leaves']):,} | {se_s} | "
                        f"{r.get('confidence', 'N/A')} | `{r.get('context', '')}` | "
                        f"{r.get('nearest_known_taxa', '')} | {lca_s} |"
                    )
                lines.append("")

    # 3. Risk Audit: Rogue Taxa & Single-Tree False-Confidence Reference
    mid_deep_red: List[Dict[str, str]] = []
    if rf_dir is not None and flag_diag and flag_diag.get("support_kind", "sh") == "sh":
        red_rows = _read_tsv_rows(rf_dir / "red_flags.tsv")
        mid_deep_red = [r for r in red_rows if r.get("depth_tier") in ("deep", "mid")]
        mid_deep_red.sort(key=lambda r: (-int(r.get("clade_size", "0")), float(r.get("ebc", "1"))))

    if rogue_rows or diag_single or mid_deep_red:
        lines.extend(["## 3. Risk Audit: Rogue Taxa & Single-Tree Reference", ""])

    if rogue_rows:
        has_qc = bool(seq_stats)
        lines.append("### Top Rogue Taxa (Mid/Deep Transfer Attribution)")
        lines.append("")
        if has_qc:
            lines.append("| Rank | Leaf ID | Transfer Hits | Affected Mid/Deep Edges | Seq Len | Rel Median | Ambig% | QC Flag |")
            lines.append("| ---: | :--- | ---: | ---: | ---: | ---: | ---: | :--- |")
        else:
            lines.append("| Rank | Leaf ID | Transfer Hits | Affected Mid/Deep Edges |")
            lines.append("| ---: | :--- | ---: | ---: |")
        for r in rogue_rows:
            lid = r["leaf_id"]
            base_s = f"| {r['rank']} | `{lid}` | {int(r['transfer_hits']):,} | {int(r['affected_edges']):,} |"
            if has_qc:
                st = (seq_stats or {}).get(lid)
                if st:
                    base_s += (
                        f" {st['length']:,} | {st['rel_median_len']*100:.1f}% | "
                        f"{st['ambig_frac']*100:.2f}% | `{_qc_flags_for(st)}` |"
                    )
                else:
                    base_s += " n/a | n/a | n/a | n/a |"
            lines.append(base_s)
        lines.append("")

    if diag_single:
        lines.append(
            "> **Diagnostic reference**: The first-replicate ML tree (`work/trees/none_0.nwk`) is audited here "
            "solely to expose alignment-sensitive SH false confidence. Use the root consensus tree as your primary result."
        )
        lines.append("")
        lines.extend(_render_diag_table("Single-Tree Representative Reference (T*)", diag_single))

    if mid_deep_red and flag_diag:
        thresholds = flag_diag.get("thresholds", {})
        sh = _pct(thresholds.get("sh_red", 0.95))
        ebc = _pct(thresholds.get("ebc_red", 0.20))
        tol = _pct(thresholds.get("tbe_max_frac", 0.05))
        has_et = bool(edge_taxa)
        lines.append(f"### Top Mid/Deep Red-Flag Splits (SH ≥ {sh} and EBC < {ebc})")
        lines.append("")
        if has_et:
            lines.append(f"| Edge | Tier | Clade Size | Rel Depth | SH | Exact EBC | Pert-TBE | Within {tol} transfer tolerance | Frequency band | LCA Leaf Pair | Minor-Clade Taxa |")
            lines.append("| ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- | :--- | :--- |")
        else:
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
            row_s = (
                f"| {r['edge_id']} | {r['depth_tier']} | {int(r['clade_size']):,} | "
                f"{float(r['rel_depth'])*100:.2f}% | {float(r['sh_support']):.3f} | "
                f"{float(r['ebc'])*100:.1f}% | {ptbe_s} | {ptol_s} | {_tbe_band(ptol)} | {lca_s} |"
            )
            if has_et:
                ct = (edge_taxa or {}).get(r["edge_id"], "")
                row_s += f" {ct} |"
            lines.append(row_s)
        lines.append("")

    # 4. Supplementary: Benchmark, Convergence & Optional iTOL Overlays
    bench = summary.get("benchmark")
    conv = summary.get("convergence")
    itol = summary.get("itol")
    itol_single = summary.get("itol_single_tree")
    if bench or conv or itol or itol_single:
        lines.extend(["## 4. Supplementary: Benchmark, Convergence & Optional Overlays", ""])

    if bench:
        lines.append("### Reference-Tree Accuracy Benchmark")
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

    if conv:
        lines.append("### Replicate Convergence Curve (Subsampling K)")
        lines.append("")
        lines.append("| Replicates (K) | nRF vs Full Ensemble |")
        lines.append("| ---: | ---: |")
        for row in conv:
            lines.append(f"| {row['k']} | {row['nrf_vs_full']:.6f} |")
        lines.append("")

    if itol or itol_single:
        lines.append("### iTOL Visualization Annotations")
        lines.append("")
        lines.append("Load the following annotation files with the corresponding tree in [iTOL](https://itol.embl.de/).")
        if itol:
            if itol_single:
                lines.append("")
                lines.append("#### Primary Consensus Tree (`superphylo.nwk`)")
            for k, v in itol.items():
                lines.append(f"- **{k}**: `{_rel(v, output_root)}`")
        if itol_single:
            lines.append("")
            lines.append("#### Single-Tree Reference (Gold & Red-SH)")
            for k, v in itol_single.items():
                lines.append(f"- **{k}**: `{_rel(v, output_root)}`")
        lines.append("")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_suffix(out_path.suffix + ".tmp")
    tmp.write_text("\n".join(lines), encoding="utf-8")
    tmp.replace(out_path)
    return out_path
