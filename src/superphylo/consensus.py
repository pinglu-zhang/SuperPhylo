# SPDX-License-Identifier: GPL-3.0-or-later
"""SuperMRE consensus construction, EBC-preserving ML branch-length refitting, and ID restoration."""

from __future__ import annotations

import math
import os
import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from .analysis.topology import build_leaf_hash_map, inspect_tree, normalized_rf, parse_newick_full
from .config import ToolPaths
from .runner import log_warning, parse_native_json, run_command, stage_uncompressed_file, write_json_atomic
from .tree import build_model_flags

_NEWICK_META = set(" \t\r\n(),:;[]'\"")


def _quote_newick_label(label: str) -> str:
    if not any(ch in _NEWICK_META for ch in label):
        return label
    return "'" + label.replace("'", "''") + "'"


def build_consensus(
    tree_paths: List[Path],
    out_nwk: Path,
    *,
    supermre_bin: Optional[Path] = None,
    threads: Optional[int] = None,
    stats_json: Optional[Path] = None,
    edge_table: Optional[Path] = None,
    binary_out: Optional[Path] = None,
    strict_binary: bool = False,
    collapse_exact: int = 1,
    collapse_proj: float = 0.20,
) -> Dict:
    """Run native `supermre` on replicate Newick trees and return its JSON stats."""
    binary = supermre_bin or ToolPaths.discover().supermre
    if binary is None or not binary.is_file():
        raise FileNotFoundError(
            "supermre binary not found. Install via Conda "
            "(`conda install -c malab -c conda-forge superphylo`), build from source with `make && make install`, "
            "or set SUPERPHYLO_SUPERMRE."
        )
    out_nwk.parent.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    if threads is not None and threads > 0:
        env["OMP_NUM_THREADS"] = str(threads)

    cmd = [str(binary)]
    if strict_binary:
        cmd.append("--strict-binary")
    else:
        cmd += ["--collapse-exact", str(collapse_exact), "--collapse-proj", str(collapse_proj)]
    if threads is not None and threads > 0:
        cmd += ["--threads", str(threads)]
    if edge_table is not None:
        edge_table.parent.mkdir(parents=True, exist_ok=True)
        cmd += ["--edge-table", str(edge_table)]

    tmp_nwk = out_nwk.with_suffix(out_nwk.suffix + ".tmp")
    tmp_bin: Optional[Path] = None
    if any(out_nwk.resolve() == p.resolve() for p in tree_paths):
        raise ValueError(f"Consensus destination conflicts with input {out_nwk}")
    if edge_table is not None and edge_table.resolve() == out_nwk.resolve():
        raise ValueError("Edge table and consensus tree must have different paths")
    if binary_out is not None:
        if any(binary_out.resolve() == p.resolve() for p in tree_paths) or binary_out.resolve() == out_nwk.resolve():
            raise ValueError(f"Binary consensus destination conflicts with existing path {binary_out}")
        binary_out.parent.mkdir(parents=True, exist_ok=True)
        tmp_bin = binary_out.with_suffix(binary_out.suffix + ".tmp")
        cmd += ["--binary-out", str(tmp_bin)]
    cmd += ["-o", str(tmp_nwk)] + [str(p) for p in tree_paths]
    res = run_command(cmd, env=env, check=True)
    meta = parse_native_json(res.stdout)
    tmp_nwk.replace(out_nwk)
    if tmp_bin is not None and binary_out is not None:
        tmp_bin.replace(binary_out)
    if stats_json is not None:
        write_json_atomic(stats_json, meta)
    return meta


def _transfer_supports_python(topology_nwk: Path, support_nwk: Path, out_nwk: Path) -> Dict:
    """Pure-Python 128-bit split-hash support transfer fallback."""
    hmap, h_all, n_leaves = build_leaf_hash_map(topology_nwk)

    def node_keys(root, children, labels):
        if {labels[i] for i, c in enumerate(children) if not c} != hmap.keys():
            raise ValueError("Leaf set mismatch during support transfer")
        order = []
        st = [root]
        while st:
            u = st.pop()
            order.append(u)
            st.extend(children[u])
        xors = [0] * len(children)
        cnts = [0] * len(children)
        for u in reversed(order):
            if not children[u]:
                xors[u] = hmap[labels[u]]
                cnts[u] = 1
            else:
                x, c = 0, 0
                for v in children[u]:
                    x ^= xors[v]
                    c += cnts[v]
                xors[u] = x
                cnts[u] = c
        return order, xors, cnts

    s_root, s_ch, s_lbl, s_sup, _ = parse_newick_full(support_nwk)
    s_order, s_xor, s_cnt = node_keys(s_root, s_ch, s_lbl)
    sup_map: Dict[int, str] = {}
    for u in s_order:
        if u != s_root and s_ch[u] and 1 < s_cnt[u] < n_leaves - 1 and s_sup[u] is not None:
            x = s_xor[u]
            comp = h_all ^ x
            key = x if x < comp else comp
            sup_map[key] = s_sup[u]

    t_root, t_ch, t_lbl, _, t_len = parse_newick_full(topology_nwk)
    t_order, t_xor, t_cnt = node_keys(t_root, t_ch, t_lbl)
    new_sup: List[Optional[str]] = [None] * len(t_ch)
    matched = 0
    total_internal = 0
    for u in t_order:
        if u != t_root and t_ch[u] and 1 < t_cnt[u] < n_leaves - 1:
            total_internal += 1
            x = t_xor[u]
            comp = h_all ^ x
            key = x if x < comp else comp
            if key in sup_map:
                new_sup[u] = sup_map[key]
                matched += 1

    # Iterative writer
    parts: List[str] = []
    stack: List[List[int]] = [[t_root, 0]]
    while stack:
        top = stack[-1]
        u, idx = top[0], top[1]
        if not t_ch[u]:
            parts.append(_quote_newick_label(t_lbl[u]))
            if t_len[u] is not None:
                parts.append(":" + t_len[u])
            stack.pop()
        elif idx == len(t_ch[u]):
            parts.append(")")
            if u != t_root:
                if new_sup[u] is not None:
                    parts.append(new_sup[u])
                if t_len[u] is not None:
                    parts.append(":" + t_len[u])
            stack.pop()
        else:
            parts.append("(" if idx == 0 else ",")
            top[1] += 1
            stack.append([t_ch[u][idx], 0])
    parts.append(";\n")
    out_nwk.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_nwk.with_suffix(out_nwk.suffix + ".tmp")
    tmp.write_text("".join(parts), encoding="utf-8")
    tmp.replace(out_nwk)
    return {
        "n_leaves": n_leaves,
        "internal_nodes": total_internal,
        "matched_supports": matched,
        "out_nwk": str(out_nwk),
    }


def transfer_supports(
    topology_nwk: Path,
    support_nwk: Path,
    out_nwk: Path,
    *,
    diag_bin: Optional[Path] = None,
) -> Dict:
    """Transfer support labels for matching splits after branch-length refitting."""
    if out_nwk.resolve() in {topology_nwk.resolve(), support_nwk.resolve()}:
        raise ValueError(f"Support destination conflicts with input {out_nwk}")
    binary = diag_bin or ToolPaths.discover().superphylo_diag
    if binary is not None and binary.is_file():
        out_nwk.parent.mkdir(parents=True, exist_ok=True)
        tmp = out_nwk.with_suffix(out_nwk.suffix + ".tmp")
        res = run_command(
            [
                str(binary),
                "transfer-support",
                "--topology",
                str(topology_nwk),
                "--support",
                str(support_nwk),
                "--out",
                str(tmp),
            ],
            check=True,
        )
        meta = parse_native_json(res.stdout)
        tmp.replace(out_nwk)
        meta["out_nwk"] = str(out_nwk)
        return meta
    return _transfer_supports_python(topology_nwk, support_nwk, out_nwk)


MULTIFURCATION_REASON = (
    "Consensus tree contains multifurcations; use --strict-binary to enable ML branch-length refitting."
)


def _verify_refit(original: Path, candidate: Path, n_leaves: int) -> None:
    try:
        if inspect_tree(candidate)["n_leaves"] != n_leaves or normalized_rf(original, candidate) != 0.0:
            raise RuntimeError(f"Refit changed the leaf count or topology in {candidate}")
    except (OSError, ValueError, KeyError) as exc:
        raise RuntimeError(f"Invalid refit topology in {candidate}: {exc}") from exc


def _write_newick_iterative(
    out_nwk: Path,
    root: int,
    children: List[List[int]],
    labels: List[str],
    supports: List[Optional[str]],
    lengths: List[Optional[str]],
) -> None:
    parts: List[str] = []
    stack: List[List[int]] = [[root, 0]]
    while stack:
        top = stack[-1]
        u, idx = top[0], top[1]
        if not children[u]:
            parts.append(_quote_newick_label(labels[u]))
            if lengths[u] is not None:
                parts.append(":" + lengths[u])
            stack.pop()
        elif idx == len(children[u]):
            parts.append(")")
            if u != root:
                if supports[u] is not None:
                    parts.append(supports[u])
                if lengths[u] is not None:
                    parts.append(":" + lengths[u])
            stack.pop()
        else:
            parts.append("(" if idx == 0 else ",")
            top[1] += 1
            stack.append([children[u][idx], 0])
    parts.append(";\n")
    out_nwk.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_nwk.with_suffix(out_nwk.suffix + ".tmp")
    tmp.write_text("".join(parts), encoding="utf-8")
    tmp.replace(out_nwk)


def _transfer_and_collapse_to_consensus(
    mllen_nwk: Path,
    consensus_nwk: Path,
    out_nwk: Path,
) -> Dict:
    """Transfer EBC supports from a possibly multifurcating consensus onto a refitted binary tree
    and contract every internal edge absent from the consensus back into a polytomy."""
    hmap, h_all, n_leaves = build_leaf_hash_map(consensus_nwk)

    def node_keys(root, children, labels):
        if {labels[i] for i, c in enumerate(children) if not c} != hmap.keys():
            raise ValueError("Leaf set mismatch during support transfer")
        order = []
        st = [root]
        while st:
            u = st.pop()
            order.append(u)
            st.extend(children[u])
        xors = [0] * len(children)
        cnts = [0] * len(children)
        for u in reversed(order):
            if not children[u]:
                xors[u] = hmap[labels[u]]
                cnts[u] = 1
            else:
                x, c = 0, 0
                for v in children[u]:
                    x ^= xors[v]
                    c += cnts[v]
                xors[u] = x
                cnts[u] = c
        return order, xors, cnts

    s_root, s_ch, s_lbl, s_sup, _ = parse_newick_full(consensus_nwk)
    s_order, s_xor, s_cnt = node_keys(s_root, s_ch, s_lbl)
    sup_map: Dict[int, Optional[str]] = {}
    for u in s_order:
        if u != s_root and s_ch[u] and 1 < s_cnt[u] < n_leaves - 1:
            x = s_xor[u]
            comp = h_all ^ x
            key = x if x < comp else comp
            if key not in sup_map or (sup_map[key] is None and s_sup[u] is not None):
                sup_map[key] = s_sup[u]

    t_root, t_ch, t_lbl, _, t_len = parse_newick_full(mllen_nwk)
    # Normalize a binary serialization root into an unrooted (deg >= 3) root so every
    # non-root internal node maps 1-to-1 to a unique bipartition.
    if len(t_ch[t_root]) == 2:
        c0, c1 = t_ch[t_root]
        if t_ch[c0] or t_ch[c1]:
            pivot, other = (c1, c0) if t_ch[c1] else (c0, c1)
            if t_len[pivot] is not None or t_len[other] is not None:
                l0 = float(t_len[other]) if t_len[other] is not None else 0.0
                l1 = float(t_len[pivot]) if t_len[pivot] is not None else 0.0
                t_len[other] = f"{max(0.0, l0 + l1):.9g}"
            t_ch[t_root] = [other] + t_ch[pivot]
            t_ch[pivot] = []

    t_order, t_xor, t_cnt = node_keys(t_root, t_ch, t_lbl)
    new_sup: List[Optional[str]] = [None] * len(t_ch)
    collapse_node = [False] * len(t_ch)
    matched = 0
    collapsed = 0
    for u in t_order:
        if u != t_root and t_ch[u] and 1 < t_cnt[u] < n_leaves - 1:
            x = t_xor[u]
            comp = h_all ^ x
            key = x if x < comp else comp
            if key in sup_map:
                new_sup[u] = sup_map[key]
                matched += 1
            else:
                collapse_node[u] = True
                collapsed += 1

    # Contract collapsed internal nodes top-down into their nearest surviving ancestor.
    new_ch: List[List[int]] = [[] for _ in range(len(t_ch))]
    for u in t_order:
        if collapse_node[u] or not t_ch[u]:
            continue
        expanded: List[int] = []
        pending = list(reversed(t_ch[u]))
        while pending:
            v = pending.pop()
            if collapse_node[v]:
                pending.extend(reversed(t_ch[v]))
            else:
                expanded.append(v)
        new_ch[u] = expanded

    _write_newick_iterative(out_nwk, t_root, new_ch, t_lbl, new_sup, t_len)
    return {
        "n_leaves": n_leaves,
        "internal_nodes": len(sup_map),
        "matched_supports": matched,
        "collapsed_edges": collapsed,
        "out_nwk": str(out_nwk),
    }


def refit_branch_lengths(
    consensus_nwk: Path,
    trimmed_msa: Path,
    out_nwk: Path,
    *,
    tree_bin: Path,
    binary_nwk: Optional[Path] = None,
    model: str = "auto",
    alphabet: str = "protein",
    gamma: bool = True,
    double_precision: bool = True,
    threads: int = 16,
    ext: Optional[str] = None,
    gpu_id: Optional[str] = None,
    diag_bin: Optional[Path] = None,
    zstd_bin: Optional[Path] = None,
    use_shm: bool = True,
    quiet: bool = False,
    log_file: Optional[Path] = None,
) -> Dict:
    """Optimize ML branch lengths on the fixed consensus topology while preserving EBC supports.

    When the consensus contains Proj20 multifurcations and `binary_nwk` (the pre-collapse
    strictly binary MRE tree) is supplied, ML branch lengths are fitted on `binary_nwk` and
    every collapsed edge is then contracted back into the exact multifurcating consensus.
    """
    out_nwk.parent.mkdir(parents=True, exist_ok=True)
    if out_nwk.resolve() in {consensus_nwk.resolve(), trimmed_msa.resolve()}:
        raise ValueError(f"Refit destination conflicts with input {out_nwk}")
    topology = inspect_tree(consensus_nwk)
    use_pre_collapse = False
    fit_intree = consensus_nwk
    if not topology["is_strictly_binary"]:
        if binary_nwk is not None and binary_nwk.is_file():
            bin_topo = inspect_tree(binary_nwk)
            if bin_topo["is_strictly_binary"] and bin_topo["n_leaves"] == topology["n_leaves"]:
                use_pre_collapse = True
                fit_intree = binary_nwk
        if not use_pre_collapse:
            log_warning(MULTIFURCATION_REASON, quiet=quiet)
            return {"status": "skipped", "reason": MULTIFURCATION_REASON}
    raw_mllen = out_nwk.with_suffix(".raw_mllen.nwk")
    raw_mllen.unlink(missing_ok=True)
    model_flags = build_model_flags(model, alphabet)

    with stage_uncompressed_file(
        trimmed_msa,
        out_nwk.parent / "_stage",
        zstd_bin=zstd_bin,
        use_shm=use_shm, quiet=quiet,
    ) as plain_msa:
        cmd = [str(tree_bin), "-nome", "-mllen", "-intree", str(fit_intree)] + model_flags
        if gamma:
            cmd.append("-gamma")
        if double_precision:
            cmd.append("-double-precision")
        cmd += ["-threads", str(threads)]
        if ext and ext.upper() != "AUTO":
            cmd += ["-ext", ext]
        elif gpu_id is not None and "superfasttree" in tree_bin.name.lower():
            cmd += ["-ext", "CUDA"]
        cmd += ["-out", str(raw_mllen), str(plain_msa)]

        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(threads)
        if gpu_id is not None:
            env["CUDA_VISIBLE_DEVICES"] = gpu_id
        res = run_command(
            cmd,
            env=env,
            check=True,
            log_file=log_file or out_nwk.parent / "logs" / "refit.log",
            label="[5/6 Refit]",
            quiet=quiet,
        )

    _verify_refit(fit_intree, raw_mllen, topology["n_leaves"])
    candidate = out_nwk.with_suffix(".candidate.nwk")
    if use_pre_collapse:
        xfer = _transfer_and_collapse_to_consensus(raw_mllen, consensus_nwk, candidate)
    else:
        # Restore EBC labels on matching splits after branch-length refitting.
        xfer = transfer_supports(raw_mllen, consensus_nwk, candidate, diag_bin=diag_bin)
    matched, internal = xfer.get("matched_supports"), xfer.get("internal_nodes")
    if matched != internal or not isinstance(internal, int) or internal < topology["n_internal_splits"]:
        raise RuntimeError(f"Incomplete support transfer after refit: matched {matched} of {internal} internal nodes")
    _verify_refit(consensus_nwk, candidate, topology["n_leaves"])
    candidate.replace(out_nwk)
    raw_mllen.unlink(missing_ok=True)
    result = {
        "status": "completed",
        "normalized_rf": 0.0,
        "out_nwk": str(out_nwk),
        "wall_seconds": round(res.wall_seconds, 3),
        "model_flags": model_flags,
        "matched_supports": xfer["matched_supports"],
        "internal_nodes": xfer["internal_nodes"],
    }
    if use_pre_collapse:
        result["refit_mode"] = "binary_then_collapse"
        result["collapsed_edges"] = xfer.get("collapsed_edges", 0)
    return result


def restore_duplicate_leaves(
    tree_nwk: Path,
    dedup_map_tsv: Path,
    out_nwk: Path,
    *,
    id_map_tsv: Optional[Path] = None,
) -> int:
    """Graft deduplicated identical sequences back onto their representative tips with zero length."""
    id_map: Dict[str, str] = {}
    if id_map_tsv is not None and id_map_tsv.is_file():
        with id_map_tsv.open("r", encoding="utf-8", errors="replace") as f:
            next(f, None)
            for line in f:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) >= 2 and parts[0]:
                    id_map[parts[0]] = parts[1]

    groups: Dict[str, List[str]] = {}
    with dedup_map_tsv.open("r", encoding="utf-8", errors="replace") as f:
        next(f, None)
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) >= 2 and parts[0] and parts[1]:
                rep_leaf = id_map.get(parts[0], parts[0])
                member = parts[1]
                if member != rep_leaf:
                    groups.setdefault(rep_leaf, []).append(member)

    if not groups:
        if tree_nwk.resolve() != out_nwk.resolve():
            out_nwk.write_text(tree_nwk.read_text(encoding="utf-8"), encoding="utf-8")
        return 0

    root, children, labels, supports, lengths = parse_newick_full(tree_nwk)
    has_lengths = any(x is not None for x in lengths)
    restored = 0
    for u in range(len(children)):
        if children[u]:
            continue
        dups = groups.get(labels[u])
        if not dups:
            continue
        rep_label = labels[u]
        labels[u] = ""
        supports[u] = None
        zero = "0" if has_lengths else None
        new_members = [rep_label] + dups
        for member in new_members:
            idx = len(children)
            children.append([])
            labels.append(member)
            supports.append(None)
            lengths.append(zero)
            children[u].append(idx)
        restored += len(dups)

    _write_newick_iterative(out_nwk, root, children, labels, supports, lengths)
    return restored


def _build_unrooted_graph(
    tree_nwk: Path,
) -> Tuple[List[List[Tuple[int, Optional[str], Optional[float]]]], List[str], List[bool], bool, Dict[str, int]]:
    """Collapse a Newick tree (including any degree-2 root) into an unrooted adjacency graph."""
    _, children, labels, supports, lengths = parse_newick_full(tree_nwk)
    n_nodes = len(children)
    adj: List[List[Tuple[int, Optional[str], Optional[float]]]] = [[] for _ in range(n_nodes)]
    has_lengths = any(x is not None for x in lengths)

    def _to_float(val: Optional[str]) -> Optional[float]:
        if val is None:
            return None
        v = float(val)
        return max(0.0, v) if math.isfinite(v) else None

    for u in range(n_nodes):
        for v in children[u]:
            lv = _to_float(lengths[v])
            sv = supports[v]
            adj[u].append((v, sv, lv))
            adj[v].append((u, sv, lv))

    # Contract any degree-2 node (such as a binary serialization root).
    active = [True] * n_nodes
    for u in range(n_nodes):
        if len(adj[u]) == 2:
            (a, sa, la), (b, sb, lb) = adj[u]
            comb_l: Optional[float] = None
            if la is not None or lb is not None:
                comb_l = (la or 0.0) + (lb or 0.0)
            comb_s = sa if sa is not None else sb
            adj[a] = [(b, comb_s, comb_l) if x == u else (x, s, l) for x, s, l in adj[a]]
            adj[b] = [(a, comb_s, comb_l) if x == u else (x, s, l) for x, s, l in adj[b]]
            adj[u] = []
            active[u] = False

    leaf_to_node = {labels[u]: u for u in range(n_nodes) if active[u] and len(adj[u]) == 1}
    return adj, labels, active, has_lengths, leaf_to_node


def _write_rooted_on_edge(
    tree_nwk: Path,
    out_nwk: Path,
    adj: List[List[Tuple[int, Optional[str], Optional[float]]]],
    labels: List[str],
    has_lengths: bool,
    side_a: int,
    side_b: int,
    edge_sup: Optional[str],
    len_a: Optional[float],
    len_b: Optional[float],
) -> None:
    """Place a binary root on edge (side_a, side_b) and verify zero unrooted topology change."""
    out_ch: List[List[int]] = []
    out_lbl: List[str] = []
    out_sup: List[Optional[str]] = []
    out_len: List[Optional[str]] = []

    def add_node(lbl: str, sup: Optional[str], bl: Optional[str]) -> int:
        idx = len(out_ch)
        out_ch.append([])
        out_lbl.append(lbl)
        out_sup.append(sup)
        out_len.append(bl)
        return idx

    new_root = add_node("", None, None)

    def fmt_len(val: Optional[float]) -> Optional[str]:
        if val is not None:
            return f"{max(0.0, val):.9g}"
        return "0" if has_lengths else None

    def build_branch(start_u: int, blocked: int, sup_val: Optional[str], bl_val: Optional[str]) -> int:
        is_leaf = len(adj[start_u]) == 1
        root_child = add_node(labels[start_u] if is_leaf else "", None if is_leaf else sup_val, bl_val)
        work_st: List[Tuple[int, int, int]] = [(start_u, blocked, root_child)]
        while work_st:
            u, prev, dst_u = work_st.pop()
            for v, sv, lv in adj[u]:
                if v == prev:
                    continue
                v_leaf = len(adj[v]) == 1
                bl_s = f"{lv:.9g}" if lv is not None else None
                dst_v = add_node(labels[v] if v_leaf else "", None if v_leaf else sv, bl_s)
                out_ch[dst_u].append(dst_v)
                if not v_leaf:
                    work_st.append((v, u, dst_v))
        return root_child

    a_internal = len(adj[side_a]) > 1
    sup_a = edge_sup if a_internal else None
    sup_b = edge_sup if not a_internal else None
    ch_a = build_branch(side_a, side_b, sup_a, fmt_len(len_a))
    ch_b = build_branch(side_b, side_a, sup_b, fmt_len(len_b))
    out_ch[new_root] = [ch_a, ch_b]

    tmp_out = out_nwk.with_suffix(out_nwk.suffix + ".root.tmp")
    _write_newick_iterative(tmp_out, new_root, out_ch, out_lbl, out_sup, out_len)
    if normalized_rf(tree_nwk, tmp_out) != 0.0:
        tmp_out.unlink(missing_ok=True)
        raise RuntimeError(f"Rooting altered unrooted topology for {tree_nwk}")
    tmp_out.replace(out_nwk)


def root_tree_on_outgroup(
    tree_nwk: Path,
    outgroup: List[str],
    out_nwk: Path,
    *,
    tolerant: bool = False,
) -> Dict:
    """Root an unrooted/arbitrarily rooted Newick tree on an outgroup set.

    With `tolerant=False` (default), requires strict outgroup monophyly.
    With `tolerant=True`, falls back to the unrooted edge maximizing outgroup Clade F1
    when strict monophyly does not hold.
    """
    if not outgroup:
        raise ValueError("Outgroup list must be non-empty")
    adj, labels, active, has_lengths, leaf_to_node = _build_unrooted_graph(tree_nwk)
    n_nodes = len(adj)
    n_leaves = len(leaf_to_node)
    missing = [g for g in outgroup if g not in leaf_to_node]
    if missing:
        raise ValueError(f"Outgroup leaf IDs not found in {tree_nwk.name}: {', '.join(missing[:10])}")
    out_set = {leaf_to_node[g] for g in outgroup}
    if len(out_set) >= n_leaves:
        raise ValueError("--outgroup cannot include every leaf in the tree")

    anchor = next(u for u in leaf_to_node.values() if u not in out_set)
    parent = [-1] * n_nodes
    p_sup: List[Optional[str]] = [None] * n_nodes
    p_len: List[Optional[float]] = [None] * n_nodes
    order: List[int] = []
    stack = [anchor]
    parent[anchor] = anchor
    while stack:
        u = stack.pop()
        order.append(u)
        for v, sv, lv in adj[u]:
            if parent[v] != -1:
                continue
            parent[v] = u
            p_sup[v] = sv
            p_len[v] = lv
            stack.append(v)

    sub_tot = [0] * n_nodes
    sub_out = [0] * n_nodes
    sep_child = -1
    k_out = len(out_set)
    best_f1 = -1.0
    best_edge: Tuple[int, bool, int, int] = (-1, True, 0, 0)  # (u, out_is_sub, tp, side_sz)

    for u in reversed(order):
        if len(adj[u]) == 1:
            sub_tot[u] = 1
            sub_out[u] = 1 if u in out_set else 0
        if u != anchor:
            if sub_out[u] == k_out and sub_tot[u] == k_out:
                sep_child = u
                break
            if tolerant:
                # Side A: subtree u
                tp_a, sz_a = sub_out[u], sub_tot[u]
                f1_a = (2.0 * tp_a) / (sz_a + k_out)
                if (f1_a > best_f1 + 1e-12) or (abs(f1_a - best_f1) <= 1e-12 and tp_a > best_edge[2]):
                    best_f1 = f1_a
                    best_edge = (u, True, tp_a, sz_a)
                # Side B: complement
                tp_b, sz_b = k_out - sub_out[u], n_leaves - sub_tot[u]
                f1_b = (2.0 * tp_b) / (sz_b + k_out)
                if (f1_b > best_f1 + 1e-12) or (abs(f1_b - best_f1) <= 1e-12 and tp_b > best_edge[2]):
                    best_f1 = f1_b
                    best_edge = (u, False, tp_b, sz_b)
            p = parent[u]
            sub_tot[p] += sub_tot[u]
            sub_out[p] += sub_out[u]

    if sep_child >= 0:
        sep_parent = parent[sep_child]
        sep_len = p_len[sep_child]
        half = 0.5 * sep_len if sep_len is not None else None
        _write_rooted_on_edge(tree_nwk, out_nwk, adj, labels, has_lengths,
                              sep_child, sep_parent, p_sup[sep_child], half, half)
        return {
            "method": "outgroup",
            "outgroup": list(outgroup),
            "outgroup_size": k_out,
            "monophyletic": True,
            "outgroup_f1": 1.0,
            "rooted": True,
        }

    if not tolerant or best_edge[0] < 0:
        raise ValueError(
            f"Outgroup taxa ({', '.join(outgroup[:5])}) are not monophyletic in {tree_nwk.name}"
        )

    u_best, out_is_sub, tp_best, sz_best = best_edge
    p_best = parent[u_best]
    side_out, side_in = (u_best, p_best) if out_is_sub else (p_best, u_best)
    sep_len = p_len[u_best]
    half = 0.5 * sep_len if sep_len is not None else None
    _write_rooted_on_edge(tree_nwk, out_nwk, adj, labels, has_lengths,
                          side_out, side_in, p_sup[u_best], half, half)
    return {
        "method": "outgroup-tolerant",
        "outgroup": list(outgroup),
        "outgroup_size": k_out,
        "monophyletic": False,
        "outgroup_f1": round(best_f1, 6),
        "core_outgroup": tp_best,
        "split_off_outgroup": k_out - tp_best,
        "interleaved_ingroup": sz_best - tp_best,
        "rooted": True,
    }


def root_tree_midpoint(tree_nwk: Path, out_nwk: Path) -> Dict:
    """Exact O(V) midpoint rooting using two-pass tree diameter."""
    adj, labels, active, has_lengths, leaf_to_node = _build_unrooted_graph(tree_nwk)
    if not has_lengths:
        raise ValueError(f"Midpoint rooting requires positive branch lengths in {tree_nwk.name}")
    n_nodes = len(adj)

    def farthest_from(start: int) -> Tuple[int, float, List[int], List[float], List[Optional[str]], List[float]]:
        parent = [-1] * n_nodes
        dist = [0.0] * n_nodes
        e_sup: List[Optional[str]] = [None] * n_nodes
        e_len = [0.0] * n_nodes
        parent[start] = start
        stack = [start]
        far_node = start
        far_dist = -1.0
        while stack:
            u = stack.pop()
            if len(adj[u]) == 1 and dist[u] > far_dist:
                far_dist = dist[u]
                far_node = u
            for v, sv, lv in adj[u]:
                if parent[v] != -1:
                    continue
                w = lv if lv is not None else 0.0
                parent[v] = u
                dist[v] = dist[u] + w
                e_sup[v] = sv
                e_len[v] = w
                stack.append(v)
        return far_node, far_dist, parent, dist, e_sup, e_len

    seed_leaf = next(iter(leaf_to_node.values()))
    end_a, _, _, _, _, _ = farthest_from(seed_leaf)
    end_b, diam, parent, dist, e_sup, e_len = farthest_from(end_a)
    if diam <= 0.0:
        raise ValueError(f"Midpoint rooting requires positive branch lengths in {tree_nwk.name}")

    half = 0.5 * diam
    cur = end_b
    while parent[cur] != cur and dist[parent[cur]] > half:
        cur = parent[cur]
    prev = parent[cur]
    w = e_len[cur]
    len_prev = max(0.0, half - dist[prev])
    len_cur = max(0.0, w - len_prev)
    _write_rooted_on_edge(tree_nwk, out_nwk, adj, labels, True,
                          prev, cur, e_sup[cur], len_prev, len_cur)
    return {
        "method": "midpoint",
        "diameter": round(diam, 9),
        "diameter_leaves": [labels[end_a], labels[end_b]],
        "rooted": True,
    }


def root_tree_minvar(tree_nwk: Path, out_nwk: Path) -> Dict:
    """Exact O(V) Minimum Variance (MV / MinVar) rooting minimizing root-to-tip distance variance."""
    adj, labels, active, has_lengths, leaf_to_node = _build_unrooted_graph(tree_nwk)
    if not has_lengths:
        raise ValueError(f"MinVar rooting requires positive branch lengths in {tree_nwk.name}")
    n_nodes = len(adj)
    n_leaves = len(leaf_to_node)
    if n_leaves < 3:
        raise ValueError("MinVar rooting requires at least 3 leaves")

    anchor = next(iter(leaf_to_node.values()))
    parent = [-1] * n_nodes
    p_len = [0.0] * n_nodes
    p_sup: List[Optional[str]] = [None] * n_nodes
    order: List[int] = []
    stack = [anchor]
    parent[anchor] = anchor
    total_len = 0.0
    while stack:
        u = stack.pop()
        order.append(u)
        for v, sv, lv in adj[u]:
            if parent[v] != -1:
                continue
            w = lv if lv is not None else 0.0
            parent[v] = u
            p_len[v] = w
            p_sup[v] = sv
            total_len += w
            stack.append(v)
    if total_len <= 0.0:
        raise ValueError(f"MinVar rooting requires positive branch lengths in {tree_nwk.name}")

    # Bottom-up: subtree leaf count, sum of distances S_sub, sum of squared distances Q_sub
    n_sub = [0] * n_nodes
    s_sub = [0.0] * n_nodes
    q_sub = [0.0] * n_nodes
    for u in reversed(order):
        if len(adj[u]) == 1 and u != anchor:
            n_sub[u] = 1
        elif len(adj[u]) == 1 and u == anchor:
            n_sub[u] = 1
        if u != anchor:
            p = parent[u]
            w = p_len[u]
            nu = n_sub[u]
            su = s_sub[u]
            qu = q_sub[u]
            n_sub[p] += nu
            s_sub[p] += su + nu * w
            q_sub[p] += qu + 2.0 * w * su + nu * w * w

    # Top-down: total sum T[u] and total sum of squares W[u] from u to all N leaves;
    # evaluate exact closed-form minimum variance on every edge (p, u).
    t_all = [0.0] * n_nodes
    w_all = [0.0] * n_nodes
    t_all[anchor] = s_sub[anchor]
    w_all[anchor] = q_sub[anchor]

    best_var = math.inf
    best_mu = 0.0
    best_edge: Tuple[int, int, Optional[str], float, float] = (-1, -1, None, 0.0, 0.0)
    inv_n = 1.0 / n_leaves

    for u in order:
        if u == anchor:
            continue
        p = parent[u]
        L = p_len[u]
        na = n_sub[u]
        sa = s_sub[u]
        qa = q_sub[u]
        nb = n_leaves - na
        sb = t_all[p] - (sa + na * L)
        qb = w_all[p] - (qa + 2.0 * L * sa + na * L * L)

        t_all[u] = sa + sb + nb * L
        w_all[u] = qa + qb + 2.0 * L * sb + nb * L * L

        alpha = (na - nb) * inv_n
        denom = 1.0 - alpha * alpha
        mu0 = (sa + sb + nb * L) * inv_n
        if L <= 0.0 or denom <= 1e-15:
            x = 0.0
        else:
            x = (alpha * mu0 - (sa - sb - nb * L) * inv_n) / denom
            if x < 0.0:
                x = 0.0
            elif x > L:
                x = L
        y = L - x
        mu = mu0 + alpha * x
        e_d2 = (qa + 2.0 * sa * x + na * x * x + qb + 2.0 * sb * y + nb * y * y) * inv_n
        var = max(0.0, e_d2 - mu * mu)
        if var < best_var - 1e-15:
            best_var = var
            best_mu = mu
            best_edge = (u, p, p_sup[u], x, y)

    u_b, p_b, sup_b, len_u, len_p = best_edge
    _write_rooted_on_edge(tree_nwk, out_nwk, adj, labels, True,
                          u_b, p_b, sup_b, len_u, len_p)
    return {
        "method": "minvar",
        "root_to_tip_variance": round(best_var, 9),
        "root_to_tip_mean": round(best_mu, 9),
        "rooted": True,
    }


def root_tree(
    tree_nwk: Path,
    out_nwk: Path,
    *,
    method: str = "none",
    outgroup: Optional[List[str]] = None,
) -> Optional[Dict]:
    """Dispatch tree rooting by method ('none', 'midpoint', 'minvar', 'outgroup', 'outgroup-tolerant')."""
    eff = method
    if eff == "none" and outgroup:
        eff = "outgroup"
    if eff == "none":
        return None
    if eff == "midpoint":
        return root_tree_midpoint(tree_nwk, out_nwk)
    if eff == "minvar":
        return root_tree_minvar(tree_nwk, out_nwk)
    if eff == "outgroup":
        if not outgroup:
            raise ValueError("--root outgroup requires --outgroup LEAF1,LEAF2,...")
        return root_tree_on_outgroup(tree_nwk, outgroup, out_nwk, tolerant=False)
    if eff == "outgroup-tolerant":
        if not outgroup:
            raise ValueError("--root outgroup-tolerant requires --outgroup LEAF1,LEAF2,...")
        return root_tree_on_outgroup(tree_nwk, outgroup, out_nwk, tolerant=True)
    raise ValueError(f"Unknown rooting method {method!r}. Use none, midpoint, minvar, outgroup or outgroup-tolerant.")


def restore_leaf_ids(tree_nwk: Path, id_map_tsv: Path, out_nwk: Path) -> int:
    """Restore original (properly Newick-quoted) sequence IDs from `work/qc/id_map.tsv`."""
    mapping: Dict[str, str] = {}
    with id_map_tsv.open("r", encoding="utf-8", errors="replace") as f:
        hdr = f.readline()
        _ = hdr
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) >= 2 and parts[0]:
                mapping[parts[0]] = _quote_newick_label(parts[1])
    if not mapping:
        if tree_nwk != out_nwk:
            out_nwk.write_text(tree_nwk.read_text(encoding="utf-8"), encoding="utf-8")
        return 0

    text = tree_nwk.read_text(encoding="utf-8", errors="replace")
    # Clean IDs generated by qc.py are safe alphanumeric tokens (SP0000001) occurring right after '(' or ','
    replaced = 0

    def repl(m: re.Match) -> str:
        nonlocal replaced
        prefix = m.group(1)
        tok = m.group(2)
        if tok in mapping:
            replaced += 1
            return prefix + mapping[tok]
        return m.group(0)

    out_text = re.sub(r"([,(]\s*)([A-Za-z0-9_.-]+)(?=\s*[:),;])", repl, text)
    out_nwk.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_nwk.with_suffix(out_nwk.suffix + ".tmp")
    tmp.write_text(out_text, encoding="utf-8")
    tmp.replace(out_nwk)
    return replaced
