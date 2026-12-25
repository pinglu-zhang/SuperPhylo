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
            "supermre binary not found. Build it with `make` in the SuperPhylo root "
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


def root_tree_on_outgroup(tree_nwk: Path, outgroup: List[str], out_nwk: Path) -> Dict:
    """Root an unrooted/arbitrarily rooted Newick tree on a monophyletic outgroup set."""
    if not outgroup:
        raise ValueError("Outgroup list must be non-empty")
    root, children, labels, supports, lengths = parse_newick_full(tree_nwk)

    # Collapse a binary root into an unrooted adjacency graph while preserving exact edge lengths & supports.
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
    missing = [g for g in outgroup if g not in leaf_to_node]
    if missing:
        raise ValueError(f"Outgroup leaf IDs not found in {tree_nwk.name}: {', '.join(missing[:10])}")
    out_set = {leaf_to_node[g] for g in outgroup}
    if len(out_set) >= len(leaf_to_node):
        raise ValueError("--outgroup cannot include every leaf in the tree")

    # Anchor DFS at any ingroup leaf so every subtree containing all of out_set and nothing else
    # corresponds to the unique separating edge (parent[x], x).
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
    for u in reversed(order):
        if len(adj[u]) == 1:
            sub_tot[u] = 1
            sub_out[u] = 1 if u in out_set else 0
        if u != anchor:
            if sub_out[u] == len(out_set) and sub_tot[u] == len(out_set):
                sep_child = u
                break
            p = parent[u]
            sub_tot[p] += sub_tot[u]
            sub_out[p] += sub_out[u]

    if sep_child < 0:
        raise ValueError(
            f"Outgroup taxa ({', '.join(outgroup[:5])}) are not monophyletic in {tree_nwk.name}"
        )

    sep_parent = parent[sep_child]
    sep_len = p_len[sep_child]
    sep_sup = p_sup[sep_child]
    half_len = (f"{0.5 * sep_len:.9g}" if sep_len is not None else ("0" if has_lengths else None))

    # Build a clean rooted tree with new binary root separating sep_child (outgroup) & sep_parent (ingroup).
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

    def build_branch(start_u: int, blocked: int, edge_sup: Optional[str], edge_len: Optional[str]) -> int:
        is_leaf = len(adj[start_u]) == 1
        root_child = add_node(labels[start_u] if is_leaf else "", None if is_leaf else edge_sup, edge_len)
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

    out_side = build_branch(sep_child, sep_parent, sep_sup if len(out_set) > 1 else None, half_len)
    in_side = build_branch(sep_parent, sep_child, sep_sup if len(out_set) == 1 else None, half_len)
    out_ch[new_root] = [out_side, in_side]

    tmp_out = out_nwk.with_suffix(out_nwk.suffix + ".root.tmp")
    _write_newick_iterative(tmp_out, new_root, out_ch, out_lbl, out_sup, out_len)
    if normalized_rf(tree_nwk, tmp_out) != 0.0:
        tmp_out.unlink(missing_ok=True)
        raise RuntimeError(f"Outgroup rooting altered unrooted topology for {tree_nwk}")
    tmp_out.replace(out_nwk)
    return {"outgroup": list(outgroup), "outgroup_size": len(out_set), "rooted": True}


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
