"""SuperMRE consensus construction, EBC-preserving ML branch-length refitting, and ID restoration."""

from __future__ import annotations

import json
import os
import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from .analysis.topology import build_leaf_hash_map
from .config import ToolPaths
from .runner import run_command, stage_uncompressed_file, write_json_atomic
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
        cmd += ["--collapse-exact", str(collapse_exact), "--collapse-proj", f"{collapse_proj:.4f}"]
    if threads is not None and threads > 0:
        cmd += ["--threads", str(threads)]
    if edge_table is not None:
        edge_table.parent.mkdir(parents=True, exist_ok=True)
        cmd += ["--edge-table", str(edge_table)]

    tmp_nwk = out_nwk.with_suffix(out_nwk.suffix + ".tmp")
    cmd += [str(tmp_nwk)] + [str(p) for p in tree_paths]
    res = run_command(cmd, env=env, check=True)
    tmp_nwk.replace(out_nwk)

    meta = json.loads(res.stdout.strip().splitlines()[-1])
    if stats_json is not None:
        write_json_atomic(stats_json, meta)
    return meta


def _parse_newick_full(path: Path) -> Tuple[int, List[List[int]], List[str], List[Optional[str]], List[Optional[str]]]:
    """Parse Newick preserving leaf labels, internal supports, and exact branch-length strings."""
    s = path.read_text(encoding="utf-8", errors="replace").strip()
    if s.endswith(";"):
        s = s[:-1]
    children: List[List[int]] = [[]]
    parent: List[int] = [-1]
    labels: List[str] = [""]
    supports: List[Optional[str]] = [None]
    lengths: List[Optional[str]] = [None]

    def new_node(p: int) -> int:
        idx = len(children)
        children.append([])
        parent.append(p)
        labels.append("")
        supports.append(None)
        lengths.append(None)
        children[p].append(idx)
        return idx

    cur = 0
    i, n = 0, len(s)
    while i < n:
        ch = s[i]
        if ch == "(":
            cur = new_node(cur)
            i += 1
        elif ch == ",":
            cur = parent[cur]
            cur = new_node(cur)
            i += 1
        elif ch == ")":
            cur = parent[cur]
            i += 1
            j = i
            while j < n and s[j] not in ",)();":
                j += 1
            tok = s[i:j].strip()
            if tok:
                if ":" in tok:
                    sup, bl = tok.split(":", 1)
                    if sup.strip():
                        supports[cur] = sup.strip()
                    if bl.strip():
                        lengths[cur] = bl.strip()
                else:
                    supports[cur] = tok
            i = j
        elif ch.isspace():
            i += 1
        else:
            if ch in "'\"":
                q = ch
                i += 1
                buf = []
                while i < n:
                    if s[i] == q:
                        if i + 1 < n and s[i + 1] == q:
                            buf.append(q)
                            i += 2
                            continue
                        i += 1
                        break
                    buf.append(s[i])
                    i += 1
                labels[cur] = "".join(buf)
                while i < n and s[i].isspace():
                    i += 1
                if i < n and s[i] == ":":
                    i += 1
                    j = i
                    while j < n and s[j] not in ",)();":
                        j += 1
                    lengths[cur] = s[i:j].strip()
                    i = j
            else:
                j = i
                while j < n and s[j] not in ",)();":
                    j += 1
                tok = s[i:j].strip()
                if ":" in tok:
                    lbl, bl = tok.rsplit(":", 1)
                    labels[cur] = lbl.strip()
                    lengths[cur] = bl.strip()
                else:
                    labels[cur] = tok
                i = j

    root = 0
    while len(children[root]) == 1 and labels[root] == "":
        root = children[root][0]
    return root, children, labels, supports, lengths


def _transfer_supports_python(topology_nwk: Path, support_nwk: Path, out_nwk: Path) -> Dict:
    """Pure-Python 128-bit split-hash support transfer fallback."""
    hmap, h_all, n_leaves = build_leaf_hash_map(topology_nwk)

    def node_keys(root, children, labels):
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

    s_root, s_ch, s_lbl, s_sup, _ = _parse_newick_full(support_nwk)
    s_order, s_xor, s_cnt = node_keys(s_root, s_ch, s_lbl)
    sup_map: Dict[int, str] = {}
    for u in s_order:
        if u != s_root and s_ch[u] and 1 < s_cnt[u] < n_leaves - 1 and s_sup[u] is not None:
            x = s_xor[u]
            comp = h_all ^ x
            key = x if x < comp else comp
            sup_map[key] = s_sup[u]

    t_root, t_ch, t_lbl, _, t_len = _parse_newick_full(topology_nwk)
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
    """Transfer exact split supports (e.g. SuperMRE EBC) onto a branch-length-refitted tree."""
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
        tmp.replace(out_nwk)
        meta = json.loads(res.stdout.strip().splitlines()[-1])
        meta["out_nwk"] = str(out_nwk)
        return meta
    return _transfer_supports_python(topology_nwk, support_nwk, out_nwk)


def refit_branch_lengths(
    consensus_nwk: Path,
    trimmed_msa: Path,
    out_nwk: Path,
    *,
    tree_bin: Path,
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
) -> Dict:
    """Optimize ML branch lengths on the fixed consensus topology while preserving EBC supports."""
    out_nwk.parent.mkdir(parents=True, exist_ok=True)
    raw_mllen = out_nwk.with_suffix(".raw_mllen.nwk")
    model_flags = build_model_flags(model, alphabet)

    with stage_uncompressed_file(
        trimmed_msa,
        out_nwk.parent / "_stage",
        zstd_bin=zstd_bin,
        use_shm=use_shm,
    ) as plain_msa:
        cmd = [str(tree_bin), "-nome", "-mllen", "-intree", str(consensus_nwk)] + model_flags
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
        res = run_command(cmd, env=env, check=True)

    # Transfer SuperMRE EBC supports back onto the branch-length-refitted tree!
    xfer = transfer_supports(raw_mllen, consensus_nwk, out_nwk, diag_bin=diag_bin)
    raw_mllen.unlink(missing_ok=True)
    return {
        "out_nwk": str(out_nwk),
        "wall_seconds": round(res.wall_seconds, 3),
        "model_flags": model_flags,
        "matched_supports": xfer["matched_supports"],
        "internal_nodes": xfer["internal_nodes"],
    }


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
