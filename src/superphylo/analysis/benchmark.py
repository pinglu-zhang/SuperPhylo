"""Reference-tree phylogenetic accuracy evaluation stratified by relative or absolute split depth."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, Optional

from ..config import ToolPaths
from ..runner import parse_native_json, run_command
from .topology import build_leaf_hash_map, extract_splits


def _f1_pct(prec: float, rec: float) -> float:
    return 0.0 if (prec + rec) == 0.0 else 2.0 * prec * rec / (prec + rec)


def evaluate_against_reference(
    pred_nwk: Path,
    truth_nwk: Path,
    *,
    mid_frac: float = 0.01,
    deep_frac: float = 0.05,
    mid_cut: Optional[int] = None,
    deep_cut: Optional[int] = None,
    diag_bin: Optional[Path] = None,
) -> Dict:
    """Score predicted Newick topology against a reference truth tree (relative 1%/5% default)."""
    use_abs = mid_cut is not None and deep_cut is not None
    thresholds = ({"mid_cut": mid_cut, "deep_cut": deep_cut} if use_abs else
                  {"mid_frac": mid_frac, "deep_frac": deep_frac})
    binary = diag_bin or ToolPaths.discover().superphylo_diag
    if binary is not None and binary.is_file():
        cmd = [str(binary), "benchmark", "--tree", str(pred_nwk), "--truth", str(truth_nwk)]
        if use_abs:
            cmd += ["--mid-cut", str(mid_cut), "--deep-cut", str(deep_cut)]
        else:
            cmd += ["--mid-frac", str(mid_frac), "--deep-frac", str(deep_frac)]
        res = run_command(cmd, check=True)
        return {**parse_native_json(res.stdout), "thresholds": thresholds, "backend": "cpp"}

    hmap, h_all, n_leaves = build_leaf_hash_map(truth_nwk)
    truth_splits = extract_splits(truth_nwk, hmap, h_all, n_leaves)
    pred_splits = extract_splits(pred_nwk, hmap, h_all, n_leaves)

    def tier_of(sz: int) -> str:
        if use_abs:
            assert mid_cut is not None and deep_cut is not None
            return "deep" if sz >= deep_cut else ("mid" if sz >= mid_cut else "shallow")
        rel = sz / max(1, n_leaves)
        return "deep" if rel >= deep_frac else ("mid" if rel >= mid_frac else "shallow")

    t_cnt = {"shallow": 0, "mid": 0, "deep": 0}
    p_cnt = {"shallow": 0, "mid": 0, "deep": 0}
    h_cnt = {"shallow": 0, "mid": 0, "deep": 0}

    hit_all = 0
    for k, sz in truth_splits.items():
        ti = tier_of(sz)
        t_cnt[ti] += 1
        if k in pred_splits:
            h_cnt[ti] += 1
            hit_all += 1
    for sz in pred_splits.values():
        p_cnt[tier_of(sz)] += 1

    nt = len(truth_splits)
    np_ = len(pred_splits)
    rf = (nt - hit_all) + (np_ - hit_all)
    nrf = 0.0 if (nt + np_) == 0 else rf / (nt + np_)
    rec = 100.0 * hit_all / max(1, nt)
    prec = 100.0 * hit_all / max(1, np_)
    f1 = _f1_pct(prec, rec)

    tiers = {}
    for ti in ("shallow", "mid", "deep"):
        tr = 100.0 * h_cnt[ti] / t_cnt[ti] if t_cnt[ti] else 0.0
        tp = 100.0 * h_cnt[ti] / p_cnt[ti] if p_cnt[ti] else 0.0
        tiers[ti] = {
            "truth": t_cnt[ti],
            "pred": p_cnt[ti],
            "shared": h_cnt[ti],
            "recall": round(tr, 4),
            "precision": round(tp, 4),
            "f1": round(_f1_pct(tp, tr), 4),
        }

    return {
        "backend": "python",
        "unavailable_metrics": ["elapsed_s"],
        "n_leaves": n_leaves,
        "truth_splits": nt,
        "pred_splits": np_,
        "shared_splits": hit_all,
        "rf": rf,
        "nrf": round(nrf, 6),
        "tree_acc": round(rec, 4),
        "recall": round(rec, 4),
        "precision": round(prec, 4),
        "f1": round(f1, 4),
        "stratification": "absolute" if use_abs else "relative",
        "thresholds": thresholds,
        "tiers": tiers,
        "shallow": tiers["shallow"]["recall"],
        "mid": tiers["mid"]["recall"],
        "deep": tiers["deep"]["recall"],
    }
