# SPDX-License-Identifier: GPL-3.0-or-later
"""Summarize split frequencies across replicate trees."""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Dict, List

from .topology import build_leaf_hash_map, extract_splits


def summarize_ensemble_splits(replicate_trees: List[Path]) -> Dict:
    """Compute exact split frequency histogram across `R` replicate trees."""
    if not replicate_trees:
        return {"n_trees": 0, "n_leaves": 0}
    hmap, h_all, n_leaves = build_leaf_hash_map(replicate_trees[0])
    freq: Counter = Counter()
    for p in replicate_trees:
        for k in extract_splits(p, hmap, h_all, n_leaves):
            freq[k] += 1
    r = len(replicate_trees)
    strict_maj = sum(1 for c in freq.values() if c * 2 > r)
    unanimous = sum(1 for c in freq.values() if c == r)
    singletons = sum(1 for c in freq.values() if c == 1)
    return {
        "n_trees": r,
        "n_leaves": n_leaves,
        "unique_splits": len(freq),
        "unanimous_splits": unanimous,
        "strict_majority_splits": strict_maj,
        "strict_majority_coverage": round(100.0 * strict_maj / max(1, n_leaves - 3), 4),
        "singleton_splits": singletons,
    }
