"""Reference-tree phylogenetic accuracy evaluation (TreeAcc, Shallow, Mid, Deep)."""

from __future__ import annotations

from pathlib import Path
from typing import Dict

from .topology import build_leaf_hash_map, extract_splits


def evaluate_against_reference(
    pred_nwk: Path,
    truth_nwk: Path,
    *,
    mid_cut: int = 50,
    deep_cut: int = 250,
) -> Dict:
    """Score predicted Newick topology against a reference truth tree."""
    hmap, h_all, n_leaves = build_leaf_hash_map(truth_nwk)
    truth_splits = extract_splits(truth_nwk, hmap, h_all, n_leaves)
    pred_splits = extract_splits(pred_nwk, hmap, h_all, n_leaves)

    def recall(keys):
        if not keys:
            return None
        hit = sum(1 for k in keys if k in pred_splits)
        return round(100.0 * hit / len(keys), 4)

    sh_keys = [k for k, sz in truth_splits.items() if 2 <= sz < mid_cut]
    md_keys = [k for k, sz in truth_splits.items() if mid_cut <= sz < deep_cut]
    dp_keys = [k for k, sz in truth_splits.items() if sz >= deep_cut]

    hit_all = sum(1 for k in truth_splits if k in pred_splits)
    precision = 100.0 * hit_all / max(1, len(pred_splits))
    tree_acc = 100.0 * hit_all / max(1, len(truth_splits))

    return {
        "n_leaves": n_leaves,
        "truth_splits": len(truth_splits),
        "pred_splits": len(pred_splits),
        "shared_splits": hit_all,
        "tree_acc": round(tree_acc, 4),
        "precision": round(precision, 4),
        "shallow": recall(sh_keys),
        "mid": recall(md_keys),
        "deep": recall(dp_keys),
    }
