"""Taxonomic monophyly and single-edge maximum clade F1 evaluation."""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Dict, List

from .topology import parse_newick


def load_taxonomy_tsv(path: Path) -> Dict[str, str]:
    """Load a 2-column TSV (`leaf_id<TAB>taxon_label`) into a dictionary."""
    mapping: Dict[str, str] = {}
    with path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[0] and parts[1]:
                mapping[parts[0]] = parts[1]
    return mapping


def evaluate_monophyly(nwk_path: Path, taxonomy_tsv: Path, min_clade_size: int = 2) -> Dict:
    """Compute per-taxon single-edge best F1 and exact monophyly recovery."""
    leaf_to_tax = load_taxonomy_tsv(taxonomy_tsv)
    root, children, labels = parse_newick(nwk_path)

    order: List[int] = []
    st = [root]
    while st:
        u = st.pop()
        order.append(u)
        st.extend(children[u])

    tax_tot: Counter = Counter()
    n_leaves = 0
    for u in order:
        if not children[u]:
            n_leaves += 1
            t = leaf_to_tax.get(labels[u])
            if t is not None:
                tax_tot[t] += 1

    active_taxa = sorted([t for t, c in tax_tot.items() if c >= min_clade_size])
    if not active_taxa:
        return {"n_taxa": 0, "mean_f1": None, "monophyletic": 0, "per_taxon_f1": {}}

    t_idx = {t: i for i, t in enumerate(active_taxa)}
    k = len(active_taxa)
    totals = [tax_tot[t] for t in active_taxa]
    best_f1 = [0.0] * k

    cnts = [0] * len(children)
    t_cnts = [[0] * k for _ in range(len(children))]

    for u in reversed(order):
        if not children[u]:
            cnts[u] = 1
            t = leaf_to_tax.get(labels[u])
            if t in t_idx:
                t_cnts[u][t_idx[t]] = 1
        else:
            c = 0
            row = t_cnts[u]
            for v in children[u]:
                c += cnts[v]
                vrow = t_cnts[v]
                for i in range(k):
                    row[i] += vrow[i]
            cnts[u] = c
            if 0 < c < n_leaves:
                for i in range(k):
                    tot = totals[i]
                    tp_a = row[i]
                    f1_a = (2.0 * tp_a) / (c + tot)
                    tp_b = tot - tp_a
                    f1_b = (2.0 * tp_b) / ((n_leaves - c) + tot)
                    if f1_a > best_f1[i]:
                        best_f1[i] = f1_a
                    if f1_b > best_f1[i]:
                        best_f1[i] = f1_b

    per_taxon = {active_taxa[i]: round(100.0 * best_f1[i], 4) for i in range(k)}
    monophyletic = sum(1 for v in best_f1 if v >= 1.0 - 1e-12)
    return {
        "n_taxa": k,
        "monophyletic": monophyletic,
        "monophyly_rate": round(100.0 * monophyletic / k, 4),
        "mean_f1": round(100.0 * sum(best_f1) / k, 4),
        "per_taxon_f1": per_taxon,
    }
