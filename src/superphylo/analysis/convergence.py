"""Ensemble convergence curves across increasing replicate counts K."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional

from ..consensus import build_consensus
from .report import write_tsv
from .topology import normalized_rf


def convergence_curve(
    replicate_trees: List[Path],
    work_dir: Path,
    k_values: Optional[List[int]] = None,
    *,
    threads: Optional[int] = None,
    strict_binary: bool = False,
    out_tsv: Optional[Path] = None,
) -> List[Dict]:
    """Compute consensus stability (nRF vs full-ensemble consensus) across replicate counts K."""
    r = len(replicate_trees)
    if r == 0:
        return []
    ks = list(k_values) if k_values else [k for k in (1, 3, 5, 9, 13, 17, 21, 25) if k <= r]
    if r not in ks:
        ks.append(r)

    work_dir.mkdir(parents=True, exist_ok=True)
    full_nwk = work_dir / f"cons_k{r}.nwk"
    build_consensus(replicate_trees, full_nwk, threads=threads, strict_binary=strict_binary)

    rows: List[Dict] = []
    for k in ks:
        if k == 1:
            sub_nwk = replicate_trees[0]
        elif k == r:
            sub_nwk = full_nwk
        else:
            sub_nwk = work_dir / f"cons_k{k}.nwk"
            build_consensus(replicate_trees[:k], sub_nwk, threads=threads, strict_binary=strict_binary)
        rows.append({"k": k, "nrf_vs_full": round(normalized_rf(sub_nwk, full_nwk), 6)})

    if out_tsv is not None:
        write_tsv(out_tsv, rows, ["k", "nrf_vs_full"])
    return rows
