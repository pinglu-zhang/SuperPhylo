"""Depth-stratified EBC vs SH diagnostics, Perturbation-TBE rogue checks, and iTOL annotation export."""

from __future__ import annotations

import csv
import json
import os
import threading
from pathlib import Path
from typing import Dict, List, Optional

from ..config import ToolPaths
from ..runner import parse_native_json, run_command, write_json_atomic
from .topology import build_leaf_hash_map, extract_splits, parse_newick_full

TRAFFIC_LIGHT_COLORS = {
    "GOLD": "#1B7837",        # Deep forest green: EBC >= 90% & SH >= 90%
    "GREEN": "#5AAE61",       # Emerald: EBC >= 90%
    "YELLOW": "#E6AB02",      # Amber: 20% <= EBC < 90%
    "RED_SH": "#D73027",      # Crimson red: SH >= 95% & EBC < 20% (high-risk false confidence)
    "UNSUPPORTED": "#999999", # Neutral gray: EBC < 20% & SH < 95%
}


def _parse_float(tok: Optional[str]) -> float:
    if not tok:
        return -1.0
    head = tok.split("/", 1)[0].strip()
    try:
        return float(head)
    except ValueError:
        return -1.0


def _diagnose_python_fallback(
    target_nwk: Path,
    rep_trees: List[Path],
    out_dir: Optional[Path],
    *,
    support_kind: str = "sh",
    mid_frac: float = 0.01,
    deep_frac: float = 0.05,
    sh_red: float = 0.95,
    ebc_red: float = 0.20,
    ebc_green: float = 0.90,
    sh_gold: float = 0.90,
) -> Dict:
    """Pure-Python depth-stratified EBC vs SH diagnostic fallback without transfer distances."""
    hmap, h_all, n_leaves = build_leaf_hash_map(target_nwk)
    root, children, labels, supports, lengths = parse_newick_full(target_nwk)

    order: List[int] = []
    st = [root]
    while st:
        u = st.pop()
        order.append(u)
        st.extend(children[u])

    nn = len(children)
    xors = [0] * nn
    cnts = [0] * nn
    first_leaf = [""] * nn
    last_leaf = [""] * nn
    raw_sups = [-1.0] * nn
    max_sup = -1.0

    for u in reversed(order):
        if not children[u]:
            lbl = labels[u]
            xors[u] = hmap[lbl]
            cnts[u] = 1
            first_leaf[u] = lbl
            last_leaf[u] = lbl
        else:
            x, c = 0, 0
            fl, ll = "", ""
            for v in children[u]:
                x ^= xors[v]
                c += cnts[v]
                if first_leaf[v]:
                    if not fl:
                        fl = first_leaf[v]
                    ll = last_leaf[v]
            xors[u] = x
            cnts[u] = c
            first_leaf[u] = fl
            last_leaf[u] = ll
            if u != root:
                sv = _parse_float(supports[u]) if support_kind == "sh" else -1.0
                raw_sups[u] = sv
                if sv > max_sup:
                    max_sup = sv

    sup_is_pct = max_sup > 1.0 + 1e-6
    splits: Dict[int, Dict] = {}
    for u in reversed(order):
        if u == root or not children[u]:
            continue
        c = cnts[u]
        if c <= 1 or c >= n_leaves - 1:
            continue
        x = xors[u]
        comp = h_all ^ x
        key = x if x < comp else comp
        sh = raw_sups[u] / 100.0 if (raw_sups[u] >= 0.0 and sup_is_pct) else raw_sups[u]
        bl = _parse_float(lengths[u])
        if key not in splits:
            splits[key] = {
                "minor_size": min(c, n_leaves - c),
                "sh": sh,
                "bl": bl,
                "lca_a": first_leaf[u],
                "lca_b": last_leaf[u],
                "count": 0,
            }
        else:
            if sh > splits[key]["sh"]:
                splits[key]["sh"] = sh

    r = len(rep_trees)
    for rp in rep_trees:
        rep_sp = extract_splits(rp, hmap, h_all, n_leaves)
        for k in rep_sp:
            if k in splits:
                splits[k]["count"] += 1

    tier_stats = {
        t: {
            "total": 0,
            "gold": 0,
            "green": 0,
            "yellow": 0,
            "red_sh": 0,
            "unsupported": 0,
            "sh_ge_95": 0,
            "sh_ge_95_red": 0,
            "sum_ebc": 0.0,
            "tbe_evaluated": 0,
            "tbe_true_conflict": 0,
        }
        for t in ("shallow", "mid", "deep")
    }

    rows: List[Dict] = []
    red_rows: List[Dict] = []
    for idx, sp in enumerate(splits.values(), start=1):
        rel = sp["minor_size"] / max(1, n_leaves)
        tier = "deep" if rel >= deep_frac else ("mid" if rel >= mid_frac else "shallow")
        ebc = sp["count"] / max(1, r)
        sh = sp["sh"]
        has_sh = sh >= 0.0
        if ebc >= ebc_green:
            light = "GOLD" if (has_sh and sh >= sh_gold) else "GREEN"
        elif has_sh and sh >= sh_red and ebc < ebc_red:
            light = "RED_SH"
        elif ebc >= ebc_red:
            light = "YELLOW"
        else:
            light = "UNSUPPORTED"

        ts = tier_stats[tier]
        ts["total"] += 1
        ts["sum_ebc"] += ebc
        if light == "GOLD":
            ts["gold"] += 1
            ts["green"] += 1
        elif light == "GREEN":
            ts["green"] += 1
        elif light == "YELLOW":
            ts["yellow"] += 1
        elif light == "RED_SH":
            ts["red_sh"] += 1
        else:
            ts["unsupported"] += 1
        if has_sh and sh >= sh_red:
            ts["sh_ge_95"] += 1
            if ebc < ebc_red:
                ts["sh_ge_95_red"] += 1

        row = {
            "edge_id": idx,
            "clade_size": sp["minor_size"],
            "rel_depth": f"{rel:.6f}",
            "depth_tier": tier,
            "sh_support": f"{sh:.4f}",
            "exact_count": sp["count"],
            "ebc": f"{ebc:.6f}",
            "traffic_light": light,
            "pert_tbe": "-1.0000",
            "pert_tbe_tol": "-1.0000",
            "mean_transfer": "-1.000",
            "branch_length": f"{sp['bl']:.6g}",
            "lca_leaf_a": sp["lca_a"],
            "lca_leaf_b": sp["lca_b"],
        }
        rows.append(row)
        if light == "RED_SH":
            red_rows.append(row)

    tiers_out = {}
    for t in ("shallow", "mid", "deep"):
        ts = tier_stats[t]
        tiers_out[t] = {
            "total": ts["total"],
            "gold": ts["gold"],
            "green": ts["green"],
            "yellow": ts["yellow"],
            "red_sh": ts["red_sh"],
            "unsupported": ts["unsupported"],
            "sh_ge_95": ts["sh_ge_95"],
            "sh_ge_95_red": ts["sh_ge_95_red"],
            "red_pct_among_sh95": round(100.0 * ts["sh_ge_95_red"] / ts["sh_ge_95"], 4) if ts["sh_ge_95"] else 0.0,
            "mean_ebc": round(ts["sum_ebc"] / ts["total"], 4) if ts["total"] else 0.0,
            "tbe_evaluated": 0,
            "tbe_true_conflict": 0,
        }

    summary = {
        "n_leaves": n_leaves,
        "n_replicates": r,
        "n_target_splits": len(splits),
        "support_kind": support_kind,
        "thresholds": {
            "mid_frac": mid_frac,
            "deep_frac": deep_frac,
            "sh_red": sh_red,
            "ebc_red": ebc_red,
            "ebc_green": ebc_green,
            "sh_gold": sh_gold,
        },
        "tiers": tiers_out,
        "backend": "python",
        "compute_tbe": False,
        "unavailable_metrics": ["pert_tbe", "pert_tbe_tol", "mean_transfer", "rogue_taxa",
                                "tbe_evaluated", "tbe_true_conflict"],
    }

    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        fieldnames = [
            "edge_id", "clade_size", "rel_depth", "depth_tier", "sh_support",
            "exact_count", "ebc", "traffic_light", "pert_tbe", "pert_tbe_tol",
            "mean_transfer", "branch_length", "lca_leaf_a", "lca_leaf_b",
        ]
        for fname, data_rows in (("edges_diagnostics.tsv", rows), ("red_flags.tsv", red_rows)):
            with (out_dir / fname).open("w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
                w.writeheader()
                w.writerows(data_rows)
        with (out_dir / "depth_summary.tsv").open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow([
                "depth_tier", "total_splits", "gold", "green_total", "yellow",
                "red_sh", "unsupported", "sh_ge_95", "sh_ge_95_red",
                "red_rate_among_sh95", "mean_ebc", "tbe_evaluated", "tbe_true_conflict",
            ])
            for t in ("shallow", "mid", "deep"):
                st_t = tiers_out[t]
                w.writerow([
                    t, st_t["total"], st_t["gold"], st_t["green"], st_t["yellow"],
                    st_t["red_sh"], st_t["unsupported"], st_t["sh_ge_95"],
                    st_t["sh_ge_95_red"], f"{st_t['red_pct_among_sh95']:.2f}",
                    f"{st_t['mean_ebc']:.4f}", 0, 0,
                ])
        write_json_atomic(out_dir / "diagnostics_summary.json", summary)
    return summary


def run_diagnostics(
    target_nwk: Path,
    rep_trees: List[Path],
    out_dir: Optional[Path] = None,
    *,
    support_kind: str = "sh",
    mid_frac: float = 0.01,
    deep_frac: float = 0.05,
    sh_red: float = 0.95,
    ebc_red: float = 0.20,
    ebc_green: float = 0.90,
    sh_gold: float = 0.90,
    compute_tbe: bool = True,
    threads: Optional[int] = None,
    diag_bin: Optional[Path] = None,
) -> Dict:
    """Run depth-stratified EBC vs SH (+ Perturbation-TBE) diagnostics using C++ kernel or Python fallback."""
    if support_kind not in {"sh", "ebc", "bootstrap", "unknown"}:
        raise ValueError("Invalid support kind. Use sh, ebc, bootstrap or unknown.")
    if not rep_trees:
        raise ValueError("run_diagnostics requires at least 1 replicate tree.")
    binary = diag_bin or ToolPaths.discover().superphylo_diag
    if binary is not None and binary.is_file():
        cmd = [
            str(binary),
            "diagnose",
            "--support-kind", support_kind,
            "--tree",
            str(target_nwk),
            "--mid-frac",
            str(mid_frac),
            "--deep-frac",
            str(deep_frac),
            "--sh-red",
            str(sh_red),
            "--ebc-red",
            str(ebc_red),
            "--ebc-green",
            str(ebc_green),
            "--sh-gold",
            str(sh_gold),
        ]
        if not compute_tbe:
            cmd.append("--no-tbe")
        if threads is not None and threads > 0:
            cmd += ["--threads", str(threads)]
        if out_dir is not None:
            out_dir.mkdir(parents=True, exist_ok=True)
            list_file = out_dir / "replicates.list"
            list_file.write_text("\n".join(str(p) for p in rep_trees) + "\n", encoding="utf-8")
            cmd += ["--out-dir", str(out_dir), "--replicates", f"@{list_file}"]
        else:
            cmd += ["--replicates"] + [str(p) for p in rep_trees]
        res = run_command(cmd, check=True)
        summary = parse_native_json(res.stdout)
        summary["backend"] = "cpp"
        return summary

    return _diagnose_python_fallback(
        target_nwk,
        rep_trees,
        out_dir,
        support_kind=support_kind,
        mid_frac=mid_frac,
        deep_frac=deep_frac,
        sh_red=sh_red,
        ebc_red=ebc_red,
        ebc_green=ebc_green,
        sh_gold=sh_gold,
    )


def export_itol_annotations(
    diag_dir: Path,
    itol_dir: Path,
    *,
    n_leaves: int,
    scope: str = "auto",
    support_kind: Optional[str] = None,
) -> Dict[str, str]:
    """Generate drag-and-drop iTOL v5 annotation files from `edges_diagnostics.tsv` & `rogue_taxa.tsv`."""
    edges_tsv = diag_dir / "edges_diagnostics.tsv"
    if not edges_tsv.is_file():
        return {}
    itol_dir.mkdir(parents=True, exist_ok=True)
    eff_scope = ("mid_deep_and_red" if n_leaves > 2000 else "all") if scope == "auto" else scope

    exported: Dict[str, str] = {}
    meta_path = diag_dir / "diagnostics_summary.json"
    meta = json.loads(meta_path.read_text(encoding="utf-8")) if meta_path.is_file() else {}
    kind = support_kind or meta.get("support_kind", "sh")
    header = f"# SuperPhylo support_kind={kind}"
    thresholds = meta.get("thresholds", {})
    legend = "# " + " ".join(f"{k}={v:g}" for k, v in thresholds.items()
                              if kind == "sh" or not k.startswith("sh_"))

    # 1. TREE_COLORS: branch color by traffic light (Gold / Green / Yellow / Red-SH / Unsupported)
    color_path = itol_dir / "itol_traffic_light.txt"
    label_path = itol_dir / "itol_ebc_labels.txt"
    color_lines = [
        "TREE_COLORS",
        "SEPARATOR TAB",
        "DATA",
        header,
        legend,
    ]
    label_lines = [
        "DATASET_TEXT",
        "SEPARATOR TAB",
        "DATASET_LABEL\tSuperPhylo_EBC_Flags",
        "COLOR\t#D73027",
        "MARGIN\t0",
        "SHOW_INTERNAL\t1",
        "DATA",
        header,
    ]
    n_colored = 0
    n_labeled = 0
    with edges_tsv.open("r", encoding="utf-8", errors="replace") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            la = (row.get("lca_leaf_a") or "").strip()
            lb = (row.get("lca_leaf_b") or "").strip()
            if not la or not lb or la == lb:
                continue
            tier = row["depth_tier"]
            light = row["traffic_light"]
            if eff_scope == "mid_deep_and_red" and tier == "shallow" and light != "RED_SH":
                continue
            col = TRAFFIC_LIGHT_COLORS.get(light, "#999999")
            width = "3" if (light == "RED_SH" and tier in ("mid", "deep")) else ("2" if tier == "deep" else "1")
            separator = "---" if "|" in la or "|" in lb else "|"
            node_spec = f"{la}{separator}{lb}"
            color_lines.append(f"{node_spec}\tbranch\t{col}\tnormal\t{width}")
            n_colored += 1
            if tier in ("mid", "deep") or light == "RED_SH":
                ebc_pct = float(row["ebc"]) * 100.0
                sh_val = float(row["sh_support"]) if kind == "sh" else -1.0
                tag = f"EBC={ebc_pct:.0f}%" if sh_val < 0 else f"EBC={ebc_pct:.0f}%/SH={sh_val*100:.0f}%"
                if light == "RED_SH":
                    tag = "RED:" + tag
                label_lines.append(f"{node_spec}\t{tag}\t0.5\t{col}\tbold\t0.8\t0")
                n_labeled += 1

    color_path.write_text("\n".join(color_lines) + "\n", encoding="utf-8")
    exported["traffic_light"] = str(color_path)
    if n_labeled > 0:
        label_path.write_text("\n".join(label_lines) + "\n", encoding="utf-8")
        exported["ebc_labels"] = str(label_path)

    # 2. DATASET_SIMPLEBAR: Top rogue taxa transfer hits
    rogue_tsv = diag_dir / "rogue_taxa.tsv"
    if meta.get("compute_tbe", True) and rogue_tsv.is_file():
        rogue_lines = [
            "DATASET_SIMPLEBAR",
            "SEPARATOR TAB",
            "DATASET_LABEL\tSuperPhylo_Rogue_Transfers",
            "COLOR\t#D95F02",
            "WIDTH\t120",
            "DATA",
            header,
        ]
        n_rog = 0
        with rogue_tsv.open("r", encoding="utf-8", errors="replace") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                lid = (row.get("leaf_id") or "").strip()
                hits = (row.get("transfer_hits") or "").strip()
                if lid and hits:
                    rogue_lines.append(f"{lid}\t{hits}")
                    n_rog += 1
                    if n_rog >= 200:
                        break
        if n_rog > 0:
            rog_path = itol_dir / "itol_rogue_bars.txt"
            rog_path.write_text("\n".join(rogue_lines) + "\n", encoding="utf-8")
            exported["rogue_bars"] = str(rog_path)

    return exported


_NEWICK_META_NHX = set(" \t\r\n(),:;[]'\"")


def _quote_nhx_label(label: str) -> str:
    if not any(ch in _NEWICK_META_NHX for ch in label):
        return label
    return "'" + label.replace("'", "''") + "'"


def export_nhx_tree(
    target_nwk: Path,
    diag_dir: Path,
    out_nhx: Path,
) -> Optional[Path]:
    """Export an offline NHX-annotated Newick tree (for FigTree, Dendroscope, ggtree::read.nhx)."""
    edges_tsv = diag_dir / "edges_diagnostics.tsv"
    if not target_nwk.is_file() or not edges_tsv.is_file():
        return None
    root, children, labels, supports, lengths = parse_newick_full(target_nwk)
    n_nodes = len(children)

    # Iterative parent, depth, and leaf lookup
    parent = [-1] * n_nodes
    depth = [0] * n_nodes
    leaf_node: Dict[str, int] = {}
    stack = [root]
    while stack:
        u = stack.pop()
        if not children[u]:
            leaf_node[labels[u]] = u
        else:
            for v in children[u]:
                parent[v] = u
                depth[v] = depth[u] + 1
                stack.append(v)

    def lca(a: int, b: int) -> int:
        while depth[a] > depth[b]:
            a = parent[a]
        while depth[b] > depth[a]:
            b = parent[b]
        while a != b:
            a = parent[a]
            b = parent[b]
        return a

    nhx_comments: List[Optional[str]] = [None] * n_nodes
    n_annotated = 0
    with edges_tsv.open("r", encoding="utf-8", errors="replace") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            la = (row.get("lca_leaf_a") or "").strip()
            lb = (row.get("lca_leaf_b") or "").strip()
            na = leaf_node.get(la)
            nb = leaf_node.get(lb)
            if na is None or nb is None or na == nb:
                continue
            u = lca(na, nb)
            if u == root or not children[u]:
                continue
            fields = [
                f"tier={row.get('depth_tier', '')}",
                f"ebc={float(row.get('ebc', '0')):.4f}",
                f"light={row.get('traffic_light', '')}",
            ]
            sh_v = float(row.get("sh_support", "-1"))
            if sh_v >= 0.0:
                fields.append(f"sh={sh_v:.4f}")
            tbe_v = float(row.get("pert_tbe", "-1"))
            if tbe_v >= 0.0:
                fields.append(f"tbe={tbe_v:.4f}")
            nhx_comments[u] = "[&&NHX:" + ":".join(fields) + "]"
            n_annotated += 1

    if n_annotated == 0:
        return None

    parts: List[str] = []
    wstack: List[List[int]] = [[root, 0]]
    while wstack:
        top = wstack[-1]
        u, idx = top[0], top[1]
        if not children[u]:
            parts.append(_quote_nhx_label(labels[u]))
            if lengths[u] is not None:
                parts.append(":" + lengths[u])
            wstack.pop()
        elif idx == len(children[u]):
            parts.append(")")
            if u != root:
                if supports[u] is not None:
                    parts.append(supports[u])
                if lengths[u] is not None:
                    parts.append(":" + lengths[u])
                if nhx_comments[u] is not None:
                    parts.append(nhx_comments[u])
            wstack.pop()
        else:
            parts.append("(" if idx == 0 else ",")
            top[1] += 1
            wstack.append([children[u][idx], 0])
    parts.append(";\n")
    out_nhx.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_nhx.with_suffix(f"{out_nhx.suffix}.tmp.{os.getpid()}.{threading.get_ident()}")
    tmp.write_text("".join(parts), encoding="utf-8")
    tmp.replace(out_nhx)
    return out_nhx
