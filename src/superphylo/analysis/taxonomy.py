"""Multi-rank taxonomic monophyly, ensemble stability, and shattered-clade anatomy."""

from __future__ import annotations

import csv
import statistics
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from ..config import ToolPaths
from ..runner import parse_native_json, run_command
from .topology import parse_newick

_HEADER_SENTINELS = {"leaf_id", "id", "seq_id", "taxon_id", "taxon", "tip", "name", "sequence"}

_DETAIL_COLUMNS = [
    "taxon", "n_leaves", "best_f1", "precision", "recall", "monophyletic",
    "best_edge_support", "core", "split_off", "interleaved",
    "ensemble_mono_rate", "ensemble_mean_f1", "top_interleaved_taxa",
]


def _inspect_taxonomy_columns(path: Path) -> Tuple[bool, List[str]]:
    """Inspect whether `path` has a header row and return rank column names (excluding col 0)."""
    with path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.rstrip("\r\n")
            if not s:
                continue
            cols = s.split("\t")
            if len(cols) < 2:
                return False, []
            if cols[0].strip().lower() in _HEADER_SENTINELS:
                names = [c.strip() or f"rank_{i}" for i, c in enumerate(cols[1:], start=1)]
                if len(set(names)) != len(names):
                    raise ValueError(f"Duplicate taxonomy rank names in {path}")
                return True, names
            if len(cols) == 2:
                return False, ["taxon"]
            return False, [f"rank_{i}" for i in range(1, len(cols))]
    return False, []


def _rank_index(col: str, names: List[str]) -> int:
    if col.isascii() and col.isdigit():
        idx = int(col)
        if 1 <= idx <= len(names):
            return idx
    elif col in names:
        return names.index(col) + 1
    raise ValueError(f"Unknown --tax-col {col!r}. Choose a rank name or index 1..{len(names)}.")


def load_taxonomy_tsv(path: Path, col_index: int = 1, skip_header: bool = False) -> Dict[str, str]:
    """Load `leaf_id -> taxon_label` from column `col_index` of a TSV file."""
    mapping: Dict[str, str] = {}
    with path.open("r", encoding="utf-8", errors="replace") as f:
        first = True
        for line in f:
            s = line.rstrip("\r\n")
            if not s:
                continue
            parts = s.split("\t")
            if first:
                first = False
                if skip_header or (parts and parts[0].strip().lower() in _HEADER_SENTINELS):
                    continue
            if len(parts) > col_index and parts[0] and parts[col_index]:
                mapping[parts[0]] = parts[col_index]
    return mapping


def _evaluate_monophyly_python(
    nwk_path: Path,
    taxonomy_tsv: Path,
    *,
    col_index: int = 1,
    skip_header: bool = False,
    min_clade_size: int = 2,
    shattered_cut: float = 0.80,
    details_tsv: Optional[Path] = None,
) -> Dict:
    """Pure-Python exact unrooted single-edge best F1 fallback."""
    leaf_to_tax = load_taxonomy_tsv(taxonomy_tsv, col_index=col_index, skip_header=skip_header)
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
        if details_tsv is not None:
            details_tsv.parent.mkdir(parents=True, exist_ok=True)
            with details_tsv.open("w", newline="", encoding="utf-8") as fh:
                csv.writer(fh, delimiter="\t").writerow(_DETAIL_COLUMNS)
        return {
            "n_leaves": n_leaves,
            "n_taxa": 0,
            "monophyletic": 0,
            "monophyly_rate": 0.0,
            "f1_ge_99": 0,
            "mean_f1": 0.0,
            "median_f1": 0.0,
            "per_taxon_f1": {},
            "backend": "python",
        }

    t_idx = {t: i for i, t in enumerate(active_taxa)}
    k = len(active_taxa)
    totals = [tax_tot[t] for t in active_taxa]
    best_f1 = [0.0] * k
    best_prec = [0.0] * k
    best_rec = [0.0] * k
    best_tp = [0] * k
    best_sz = [0] * k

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
                    if f1_a > best_f1[i]:
                        best_f1[i] = f1_a
                        best_prec[i] = tp_a / c
                        best_rec[i] = tp_a / tot
                        best_tp[i] = tp_a
                        best_sz[i] = c
                    tp_b = tot - tp_a
                    sz_b = n_leaves - c
                    f1_b = (2.0 * tp_b) / (sz_b + tot)
                    if f1_b > best_f1[i]:
                        best_f1[i] = f1_b
                        best_prec[i] = tp_b / sz_b
                        best_rec[i] = tp_b / tot
                        best_tp[i] = tp_b
                        best_sz[i] = sz_b

    if details_tsv is not None:
        details_tsv.parent.mkdir(parents=True, exist_ok=True)
        with details_tsv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(_DETAIL_COLUMNS)
            for i, tx in enumerate(active_taxa):
                tot = totals[i]
                core = best_tp[i]
                w.writerow([
                    tx, tot, f"{100.0 * best_f1[i]:.4f}", f"{100.0 * best_prec[i]:.4f}",
                    f"{100.0 * best_rec[i]:.4f}", 1 if best_f1[i] >= 1.0 - 1e-12 else 0,
                    "-1.0000", core, tot - core, best_sz[i] - core,
                    "-1.00", "-1.0000", "",
                ])

    per_taxon = {active_taxa[i]: round(100.0 * best_f1[i], 4) for i in range(k)}
    monophyletic = sum(1 for v in best_f1 if v >= 1.0 - 1e-12)
    f1_99 = sum(1 for v in best_f1 if v >= 0.99 - 1e-12)
    shattered = sum(1 for v in best_f1 if v < shattered_cut)
    return {
        "n_leaves": n_leaves,
        "n_taxa": k,
        "monophyletic": monophyletic,
        "monophyly_rate": round(100.0 * monophyletic / k, 4),
        "f1_ge_99": f1_99,
        f"shattered_lt_{int(round(shattered_cut * 100))}": shattered,
        "mean_f1": round(100.0 * sum(best_f1) / k, 4),
        "median_f1": round(100.0 * statistics.median(best_f1), 4),
        "n_replicates": 0,
        "per_taxon_f1": per_taxon,
        "backend": "python",
    }


def evaluate_monophyly(
    nwk_path: Path,
    taxonomy_tsv: Path,
    *,
    col: str = "1",
    min_clade_size: int = 2,
    shattered_cut: float = 0.80,
    replicate_trees: Optional[List[Path]] = None,
    details_tsv: Optional[Path] = None,
    threads: Optional[int] = None,
    diag_bin: Optional[Path] = None,
) -> Dict:
    """Evaluate single-rank unrooted monophyly & clade F1 using C++ kernel or Python fallback."""
    if details_tsv is not None and any(
        details_tsv.resolve() == p.resolve() for p in [nwk_path, taxonomy_tsv, *(replicate_trees or [])]
    ):
        raise ValueError(f"Taxonomy output conflicts with an input: {details_tsv}")
    binary = diag_bin or ToolPaths.discover().superphylo_diag
    if binary is not None and binary.is_file():
        cmd = [
            str(binary),
            "taxonomy",
            "--tree",
            str(nwk_path),
            "--tax",
            str(taxonomy_tsv),
            "--col",
            str(col),
            "--min-size",
            str(min_clade_size),
            "--shattered-cut",
            str(shattered_cut),
        ]
        if details_tsv is not None:
            details_tsv.parent.mkdir(parents=True, exist_ok=True)
            cmd += ["--details", str(details_tsv)]
        if threads is not None and threads > 0:
            cmd += ["--threads", str(threads)]
        if replicate_trees:
            cmd += ["--replicates"] + [str(p) for p in replicate_trees]
        res = run_command(cmd, check=True)
        out = parse_native_json(res.stdout)
        out["backend"] = "cpp"
        out["shattered_cut"] = shattered_cut
        if details_tsv is not None:
            out["details_tsv"] = str(details_tsv)
        return out

    has_hdr, rank_names = _inspect_taxonomy_columns(taxonomy_tsv)
    col_idx = _rank_index(str(col), rank_names)
    out = _evaluate_monophyly_python(
        nwk_path,
        taxonomy_tsv,
        col_index=col_idx,
        skip_header=has_hdr,
        min_clade_size=min_clade_size,
        shattered_cut=shattered_cut,
        details_tsv=details_tsv,
    )
    out["shattered_cut"] = shattered_cut
    out["unavailable_metrics"] = ["best_edge_support", "top_interleaved_taxa"]
    if replicate_trees:
        from .topology import build_leaf_hash_map, extract_splits

        hmap, total, n = build_leaf_hash_map(nwk_path)
        scores = []
        for rep in replicate_trees:
            extract_splits(rep, hmap, total, n)
            result = _evaluate_monophyly_python(
                rep, taxonomy_tsv, col_index=col_idx, skip_header=has_hdr,
                min_clade_size=min_clade_size, shattered_cut=shattered_cut,
            )
            scores.append(result["per_taxon_f1"])
        out["n_replicates"] = len(scores)
        if details_tsv is not None and out["n_taxa"]:
            with details_tsv.open(newline="", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            for row in rows:
                values = [score[row["taxon"]] for score in scores]
                row["ensemble_mono_rate"] = f"{100 * values.count(100.0) / len(values):.2f}"
                row["ensemble_mean_f1"] = f"{statistics.mean(values):.4f}"
            with details_tsv.open("w", newline="", encoding="utf-8") as fh:
                writer = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
                writer.writeheader()
                writer.writerows(rows)
    if details_tsv is not None and details_tsv.is_file():
        out["details_tsv"] = str(details_tsv)
    return out


def evaluate_taxonomy_multi_rank(
    nwk_path: Path,
    taxonomy_tsv: Path,
    *,
    tax_col: str = "all",
    min_clade_size: int = 2,
    shattered_cut: float = 0.80,
    replicate_trees: Optional[List[Path]] = None,
    out_dir: Optional[Path] = None,
    threads: Optional[int] = None,
    diag_bin: Optional[Path] = None,
) -> Dict:
    """Evaluate 1 or all taxonomy ranks from a 2-column or multi-column TSV."""
    _, rank_names = _inspect_taxonomy_columns(taxonomy_tsv)
    if not rank_names:
        raise ValueError(f"Expected leaf IDs and at least one taxonomy rank in {taxonomy_tsv}")
    # Allocate names for every rank, so selecting a single column gives the same path.
    selected = None if tax_col.lower() == "all" else _rank_index(tax_col, rank_names)
    ranks_out: Dict[str, Dict] = {}
    used = set()
    for idx, rname in enumerate(rank_names, start=1):
        base = "".join(ch if ch.isalnum() or ch in "_-" else "_" for ch in rname)[:50]
        safe_name = base
        suffix = 1
        while safe_name.casefold() in used:
            suffix += 1
            safe_name = f"{base}_{suffix}"
        used.add(safe_name.casefold())
        if selected is not None and selected != idx:
            continue
        det_path = (out_dir / f"taxonomy_{safe_name}.tsv") if out_dir is not None else None
        ranks_out[rname] = evaluate_monophyly(
            nwk_path,
            taxonomy_tsv,
            col=str(idx),
            min_clade_size=min_clade_size,
            shattered_cut=shattered_cut,
            replicate_trees=replicate_trees,
            details_tsv=det_path,
            threads=threads,
            diag_bin=diag_bin,
        )

    # Preserve single-rank top-level convenience keys when only 1 rank exists
    first = next(iter(ranks_out))
    if len(ranks_out) == 1:
        only = dict(ranks_out[first])
        only["rank"] = first
        only["ranks"] = ranks_out
        return only
    return {"ranks": ranks_out, "shattered_cut": shattered_cut, "backend": ranks_out[first]["backend"],
            "unavailable_metrics": ranks_out[first].get("unavailable_metrics", [])}
