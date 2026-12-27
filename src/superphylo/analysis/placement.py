# SPDX-License-Identifier: GPL-3.0-or-later
"""Root-invariant O(N) phylogenetic placement for unclassified/novel leaves and novel clade discovery."""

from __future__ import annotations

import csv
import re
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

from .diagnostics import UNCLASSIFIED_SENTINELS
from .taxonomy import _inspect_taxonomy_columns, _rank_index, load_taxonomy_tsv
from .topology import parse_newick_full

# Pure/mixed side states:
#   -1: novel-only (0 known leaves)
#   >=0: pure taxon ID (all known leaves on this side belong to one taxon)
#   -2: mixed (>= 2 distinct known taxa)


def _merge_state(s1: int, k1: int, t1: int, s2: int, k2: int, t2: int) -> Tuple[int, int, int]:
    if s1 == -1:
        s = s2
    elif s2 == -1:
        s = s1
    elif s1 == s2:
        s = s1
    else:
        s = -2
    return s, k1 + k2, t1 + t2


def _parse_support_float(tok: Optional[str]) -> float:
    if not tok:
        return -1.0
    head = tok.split("/", 1)[0].strip()
    try:
        return float(head)
    except ValueError:
        return -1.0


def _build_unrooted_with_ebc(
    tree_nwk: Path,
    diag_dir: Optional[Path] = None,
) -> Tuple[List[List[Tuple[int, float]]], List[str], Dict[str, int]]:
    """Build an unrooted adjacency graph carrying exact EBC (or tree support) per edge."""
    root, children, labels, supports, _ = parse_newick_full(tree_nwk)
    n_nodes = len(children)

    # Optional EBC lookup from edges.tsv / edges_diagnostics.tsv keyed by target-tree internal node u
    node_ebc: Dict[int, float] = {}
    edges_tsv = None
    if diag_dir is not None:
        for cand_name in ("edges.tsv", "edges_diagnostics.tsv"):
            cand = diag_dir / cand_name
            if cand.is_file():
                edges_tsv = cand
                break
    if edges_tsv is not None:
        parent = [-1] * n_nodes
        depth = [0] * n_nodes
        leaf_node: Dict[str, int] = {}
        st = [root]
        while st:
            u = st.pop()
            if not children[u]:
                leaf_node[labels[u]] = u
            else:
                for v in children[u]:
                    parent[v] = u
                    depth[v] = depth[u] + 1
                    st.append(v)

        def lca(a: int, b: int) -> int:
            while depth[a] > depth[b]:
                a = parent[a]
            while depth[b] > depth[a]:
                b = parent[b]
            while a != b:
                a = parent[a]
                b = parent[b]
            return a

        with edges_tsv.open("r", encoding="utf-8", errors="replace") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                na = leaf_node.get((row.get("lca_leaf_a") or "").strip())
                nb = leaf_node.get((row.get("lca_leaf_b") or "").strip())
                if na is not None and nb is not None and na != nb:
                    u = lca(na, nb)
                    if u != root and children[u]:
                        try:
                            node_ebc[u] = float(row["ebc"])
                        except (ValueError, KeyError):
                            pass

    raw_sups = [_parse_support_float(s) for s in supports]
    max_sup = max(raw_sups) if raw_sups else -1.0
    sup_is_pct = max_sup > 1.0 + 1e-6

    adj: List[List[Tuple[int, float]]] = [[] for _ in range(n_nodes)]
    for u in range(n_nodes):
        for v in children[u]:
            if v in node_ebc:
                ev = node_ebc[v]
            elif raw_sups[v] >= 0.0:
                ev = raw_sups[v] / 100.0 if sup_is_pct else raw_sups[v]
            else:
                ev = -1.0
            adj[u].append((v, ev))
            adj[v].append((u, ev))

    # Contract degree-2 root nodes while preserving max EBC/support
    active = [True] * n_nodes
    for u in range(n_nodes):
        if len(adj[u]) == 2:
            (a, ea), (b, eb) = adj[u]
            comb = max(ea, eb)
            adj[a] = [(b, comb) if x == u else (x, e) for x, e in adj[a]]
            adj[b] = [(a, comb) if x == u else (x, e) for x, e in adj[b]]
            adj[u] = []
            active[u] = False

    leaf_to_node = {labels[u]: u for u in range(n_nodes) if active[u] and len(adj[u]) == 1}
    return adj, labels, leaf_to_node


def _confidence_band(ebc: float) -> str:
    if ebc < 0.0:
        return "N/A"
    if ebc >= 0.90 - 1e-9:
        return "HIGH"
    if ebc >= 0.50 - 1e-9:
        return "MEDIUM"
    return "LOW"


def _place_single_rank(
    adj: List[List[Tuple[int, float]]],
    labels: List[str],
    leaf_to_node: Dict[str, int],
    leaf_to_tax: Dict[str, str],
    rank_name: str,
    *,
    min_novel_size: int = 3,
    placement_tsv: Optional[Path] = None,
    novel_clades_tsv: Optional[Path] = None,
) -> Dict:
    """Exact O(N) root-invariant phylogenetic placement for one taxonomic rank."""
    n_nodes = len(adj)
    n_leaves = len(leaf_to_node)
    taxon_names: List[str] = []
    taxon_to_id: Dict[str, int] = {}
    node_tax = [-1] * n_nodes  # -1 = internal or query leaf; >=0 = known taxon ID

    n_known = 0
    n_query = 0
    for lbl, u in leaf_to_node.items():
        raw = leaf_to_tax.get(lbl, "").strip()
        if raw.lower() in UNCLASSIFIED_SENTINELS:
            n_query += 1
        else:
            tid = taxon_to_id.get(raw)
            if tid is None:
                tid = len(taxon_names)
                taxon_to_id[raw] = tid
                taxon_names.append(raw)
            node_tax[u] = tid
            n_known += 1

    if n_query == 0 or n_known == 0:
        return {
            "rank": rank_name,
            "n_leaves": n_leaves,
            "n_known_leaves": n_known,
            "n_query_leaves": n_query,
            "n_known_taxa": len(taxon_names),
            "counts": {},
            "n_novel_clades": 0,
            "high_conf_novel_clades": 0,
        }

    # Anchor DFS at any active node (prefer a known leaf)
    anchor = next(u for u in leaf_to_node.values() if node_tax[u] >= 0)
    parent = [-1] * n_nodes
    p_ebc = [-1.0] * n_nodes
    tree_children: List[List[int]] = [[] for _ in range(n_nodes)]
    order: List[int] = []
    st = [anchor]
    parent[anchor] = anchor
    while st:
        u = st.pop()
        order.append(u)
        for v, ev in adj[u]:
            if parent[v] != -1:
                continue
            parent[v] = u
            p_ebc[v] = ev
            tree_children[u].append(v)
            st.append(v)

    # Bottom-up DP: down[u] = (state, known_cnt, total_cnt) for subtree rooted at u
    down: List[Tuple[int, int, int]] = [(-1, 0, 0)] * n_nodes
    for u in reversed(order):
        if len(adj[u]) == 1 and u != anchor:
            tid = node_tax[u]
            down[u] = (tid, 1 if tid >= 0 else 0, 1)
        else:
            s, k, t = (-1, 0, 0)
            if len(adj[u]) == 1:  # anchor leaf
                tid = node_tax[u]
                s, k, t = (tid, 1 if tid >= 0 else 0, 1)
            for v in tree_children[u]:
                s, k, t = _merge_state(s, k, t, *down[v])
            down[u] = (s, k, t)

    # Top-down DP: up[u] = (state, known_cnt, total_cnt) for complement side of edge (parent[u], u)
    up: List[Tuple[int, int, int]] = [(-1, 0, 0)] * n_nodes
    for u in order:
        ch = tree_children[u]
        if not ch:
            continue
        base = up[u]
        if u == anchor and len(adj[u]) == 1:
            tid = node_tax[u]
            base = (tid, 1 if tid >= 0 else 0, 1)
        m = len(ch)
        pref: List[Tuple[int, int, int]] = [(-1, 0, 0)] * (m + 1)
        pref[0] = base
        for i in range(m):
            pref[i + 1] = _merge_state(*pref[i], *down[ch[i]])
        suff = (-1, 0, 0)
        for i in range(m - 1, -1, -1):
            up[ch[i]] = _merge_state(*pref[i], *suff)
            suff = _merge_state(*suff, *down[ch[i]])

    def directed_side(src: int, dst: int) -> Tuple[int, int, int]:
        """Return (state, known_cnt, total_cnt) for the side of edge (src, dst) containing dst."""
        if parent[dst] == src:
            return down[dst]
        return up[src]

    def edge_ebc(a: int, b: int) -> float:
        return p_ebc[b] if parent[b] == a else p_ebc[a]

    # 1. Identify all pairwise-disjoint maximal tight pure-taxon crowns.
    #    A directed edge (out_a -> in_b) defines a tight pure-T crown iff:
    #      - side(in_b) is PURE(T) (s_in >= 0, k_in > 0), and
    #      - in_b is tight: either a known leaf of T, or >= 2 branches from in_b (away from out_a)
    #        contain known leaves of T (so in_b is the exact convex-hull boundary of those T leaves).
    #    Sorting candidates by descending (k_in, t_in) and skipping already-painted nodes produces
    #    100% pairwise-disjoint maximal tight crowns even when only 2 known taxa exist.
    node_crown: Dict[int, Tuple[int, int, int, float, int, int]] = {}
    # maps node inside tight crown -> (tid, clade_total, clade_known, stem_ebc, outside_a, inside_b)
    crown_roots: Dict[int, Tuple[int, int, int, float, int, int]] = {}

    if len(taxon_names) == 1:
        tid = 0
        # Entire convex hull of the sole known taxon
        for u in order:
            node_crown[u] = (tid, n_leaves, n_known, -1.0, -1, -1)
    else:
        candidates: List[Tuple[int, int, int, int, int, float]] = []
        for u in order:
            if u == anchor:
                continue
            p = parent[u]
            for out_a, in_b in ((p, u), (u, p)):
                s_in, k_in, t_in = directed_side(out_a, in_b)
                if s_in < 0 or k_in == 0:
                    continue
                if len(adj[in_b]) == 1:
                    is_tight = (node_tax[in_b] == s_in)
                else:
                    known_branches = 0
                    for w, _ in adj[in_b]:
                        if w == out_a:
                            continue
                        if directed_side(in_b, w)[1] > 0:
                            known_branches += 1
                    is_tight = (known_branches >= 2)
                if is_tight:
                    candidates.append((k_in, t_in, s_in, out_a, in_b, edge_ebc(out_a, in_b)))

        candidates.sort(key=lambda item: (-item[0], -item[1], item[4]))
        for k_in, t_in, s_in, out_a, in_b, ev in candidates:
            if in_b in node_crown:
                continue
            info = (s_in, t_in, k_in, ev, out_a, in_b)
            crown_roots[in_b] = info
            paint_st = [(in_b, out_a)]
            while paint_st:
                cur, prev = paint_st.pop()
                node_crown[cur] = info
                for nxt, _ in adj[cur]:
                    if nxt != prev:
                        paint_st.append((nxt, cur))

    # 2. Find all maximal novel-only pendants: directed edges (attach_v -> r_novel) where
    #    side(r_novel) is NOVEL_ONLY (-1) and attach_v lies on the known backbone B_known
    #    (at least 2 neighbors of attach_v != r_novel have known_cnt > 0, or n_known == 1 and attach_v is known).
    pendants: List[Tuple[int, int, float, List[int]]] = []
    for u in order:
        if u == anchor:
            continue
        p = parent[u]
        for attach_v, r_nov in ((p, u), (u, p)):
            s_nov, _, _ = directed_side(attach_v, r_nov)
            if s_nov != -1:
                continue
            if n_known == 1:
                on_backbone = (node_tax[attach_v] >= 0)
            else:
                known_dirs = 0
                for w, _ in adj[attach_v]:
                    if w != r_nov and directed_side(attach_v, w)[1] > 0:
                        known_dirs += 1
                on_backbone = (known_dirs >= 2)
            if not on_backbone:
                continue
            q_leaves: List[int] = []
            qst = [(r_nov, attach_v)]
            while qst:
                cur, prev = qst.pop()
                if len(adj[cur]) == 1:
                    q_leaves.append(cur)
                else:
                    for nxt, _ in adj[cur]:
                        if nxt != prev:
                            qst.append((nxt, cur))
            pendants.append((attach_v, r_nov, edge_ebc(attach_v, r_nov), q_leaves))

    def nearest_known_summary(attach_v: int, blocked: int, limit: int = 3) -> str:
        """Summarize nearest known taxa radiating from attachment node `attach_v`."""
        direct_pure: Counter = Counter()
        for w, _ in adj[attach_v]:
            if w == blocked:
                continue
            sw, kw, _ = directed_side(attach_v, w)
            if sw >= 0 and kw > 0:
                direct_pure[taxon_names[sw]] += kw
        if direct_pure:
            return ", ".join(f"{t} ({c})" for t, c in direct_pure.most_common(limit))
        found: Counter = Counter()
        visited = {attach_v, blocked}
        frontier = [w for w, _ in adj[attach_v] if w != blocked]
        hops = 0
        while frontier and hops < 12 and len(found) < limit * 2:
            nxt_front: List[int] = []
            for cur in frontier:
                if cur in visited:
                    continue
                visited.add(cur)
                if len(adj[cur]) == 1 and node_tax[cur] >= 0:
                    found[taxon_names[node_tax[cur]]] += 1
                    continue
                for w, _ in adj[cur]:
                    if w in visited:
                        continue
                    sw, kw, _ = directed_side(cur, w)
                    if sw >= 0 and kw > 0:
                        found[taxon_names[sw]] += kw
                        visited.add(w)
                    elif sw != -1:
                        nxt_front.append(w)
            frontier = nxt_front
            hops += 1
        return ", ".join(f"{t} ({c})" for t, c in found.most_common(limit))

    # 3. Classify every maximal novel-only pendant and build novel clade catalog + per-query placement rows
    pendants.sort(key=lambda item: (-len(item[3]), min(labels[x] for x in item[3])))

    placement_rows: List[Dict[str, str]] = []
    novel_clade_rows: List[Dict[str, str]] = []
    type_counts: Counter = Counter()
    novel_idx = 0
    high_conf_novel = 0

    safe_rank_prefix = re.sub(r"[^A-Za-z0-9]+", "_", rank_name).strip("_") or "Rank"

    for attach_v, r_nov, p_stem_ebc, q_leaves in pendants:
        q_names = sorted(labels[x] for x in q_leaves)
        p_size = len(q_leaves)
        crown_info = node_crown.get(attach_v)

        novel_clade_id = ""
        if crown_info is not None:
            tid, c_tot, c_known, c_stem_ebc, _out_a, _in_b = crown_info
            tname = taxon_names[tid]
            ptype = "crown_nested"
            context = f"nested_in:{tname}"
            assigned = tname
            rep_ebc = c_stem_ebc
            clade_sz = c_tot
            known_in = c_known
            near_str = tname
        else:
            # Check if attach_v is directly sister to a unique tight pure-taxon crown
            adj_crowns = [
                (w, crown_roots[w])
                for w, _ in adj[attach_v]
                if w != r_nov and w in crown_roots and crown_roots[w][4] == attach_v
            ]
            sister_info = None
            if len(adj_crowns) == 1:
                cw, cinfo = adj_crowns[0]
                other_nbrs = [w for w, _ in adj[attach_v] if w != r_nov and w != cw]
                # Exclusive sister iff a single outward edge separates {C_T, pendant} cleanly
                if len(other_nbrs) == 1:
                    u_out = other_nbrs[0]
                    s_comb, k_comb, t_comb = directed_side(u_out, attach_v)
                    if s_comb == cinfo[0] and k_comb == cinfo[2]:
                        # Guard against 2-taxon degenerate bridge where u_out is also a tight crown root
                        if not (u_out in crown_roots and crown_roots[u_out][4] == attach_v):
                            sister_info = (cinfo[0], t_comb, k_comb, edge_ebc(u_out, attach_v))

            if p_size >= min_novel_size:
                ptype = "novel_clade"
                assigned = ""
                rep_ebc = p_stem_ebc
                clade_sz = p_size
                known_in = 0
                if sister_info is not None:
                    sname = taxon_names[sister_info[0]]
                    context = f"sister_to:{sname}"
                    near_str = sname
                else:
                    context = "independent_backbone"
                    near_str = nearest_known_summary(attach_v, r_nov)
            elif sister_info is not None:
                tid, s_tot, s_known, s_stem_ebc = sister_info
                tname = taxon_names[tid]
                ptype = "sister_to_taxon"
                context = f"sister_to:{tname}"
                assigned = tname
                rep_ebc = s_stem_ebc
                clade_sz = s_tot
                known_in = s_known
                near_str = tname
            else:
                ptype = "ambiguous_backbone"
                context = "ambiguous_backbone"
                assigned = ""
                rep_ebc = p_stem_ebc
                clade_sz = p_size
                known_in = 0
                near_str = nearest_known_summary(attach_v, r_nov)

        if p_size >= min_novel_size:
            novel_idx += 1
            novel_clade_id = f"Novel_{safe_rank_prefix}_{novel_idx:03d}"
            nc_conf = _confidence_band(p_stem_ebc)
            if ptype == "novel_clade" and nc_conf == "HIGH":
                high_conf_novel += 1
            novel_clade_rows.append({
                "novel_clade_id": novel_clade_id,
                "n_leaves": str(p_size),
                "stem_ebc": f"{p_stem_ebc:.4f}" if p_stem_ebc >= 0.0 else "-1.0000",
                "confidence": nc_conf,
                "context": context,
                "nearest_known_taxa": near_str,
                "lca_leaf_a": q_names[0],
                "lca_leaf_b": q_names[-1],
                "member_sample": ",".join(q_names[:5]),
            })

        conf = _confidence_band(rep_ebc)
        type_counts[ptype] += p_size
        for qname in q_names:
            placement_rows.append({
                "leaf_id": qname,
                "placement_type": ptype,
                "assigned_taxon": assigned,
                "confidence": conf,
                "stem_ebc": f"{rep_ebc:.4f}" if rep_ebc >= 0.0 else "-1.0000",
                "clade_size": str(clade_sz),
                "known_members_in_clade": str(known_in),
                "nearest_known_taxa": near_str,
                "novel_clade_id": novel_clade_id,
            })

    placement_rows.sort(key=lambda r: r["leaf_id"])

    if placement_tsv is not None:
        placement_tsv.parent.mkdir(parents=True, exist_ok=True)
        p_cols = [
            "leaf_id", "placement_type", "assigned_taxon", "confidence",
            "stem_ebc", "clade_size", "known_members_in_clade",
            "nearest_known_taxa", "novel_clade_id",
        ]
        with placement_tsv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=p_cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(placement_rows)

    if novel_clades_tsv is not None and novel_clade_rows:
        novel_clades_tsv.parent.mkdir(parents=True, exist_ok=True)
        n_cols = [
            "novel_clade_id", "n_leaves", "stem_ebc", "confidence", "context",
            "nearest_known_taxa", "lca_leaf_a", "lca_leaf_b", "member_sample",
        ]
        with novel_clades_tsv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=n_cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(novel_clade_rows)

    out: Dict = {
        "rank": rank_name,
        "n_leaves": n_leaves,
        "n_known_leaves": n_known,
        "n_query_leaves": n_query,
        "n_known_taxa": len(taxon_names),
        "counts": {
            "crown_nested": type_counts.get("crown_nested", 0),
            "sister_to_taxon": type_counts.get("sister_to_taxon", 0),
            "novel_clade": type_counts.get("novel_clade", 0),
            "ambiguous_backbone": type_counts.get("ambiguous_backbone", 0),
        },
        "n_novel_clades": len(novel_clade_rows),
        "high_conf_novel_clades": high_conf_novel,
    }
    if placement_tsv is not None:
        out["placement_tsv"] = str(placement_tsv)
    if novel_clades_tsv is not None and novel_clade_rows:
        out["novel_clades_tsv"] = str(novel_clades_tsv)
    return out


def evaluate_novel_placement_multi_rank(
    tree_nwk: Path,
    taxonomy_tsv: Path,
    *,
    tax_col: str = "all",
    diag_dir: Optional[Path] = None,
    min_novel_size: int = 3,
    out_dir: Optional[Path] = None,
) -> Optional[Dict]:
    """Run phylogenetic placement for unclassified/novel leaves across all selected ranks.

    Returns None when every leaf in `tree_nwk` already carries a known label at all ranks.
    """
    has_header, rank_names = _inspect_taxonomy_columns(taxonomy_tsv)
    if not rank_names:
        return None
    if tax_col == "all":
        selected = [(name, i) for i, name in enumerate(rank_names, start=1)]
    else:
        idx = _rank_index(tax_col, rank_names)
        selected = [(rank_names[idx - 1], idx)]

    adj, labels, leaf_to_node = _build_unrooted_with_ebc(tree_nwk, diag_dir=diag_dir)
    ranks_out: Dict[str, Dict] = {}
    used_names: Set[str] = set()
    any_queries = False

    for rname, cidx in selected:
        leaf_to_tax = load_taxonomy_tsv(taxonomy_tsv, col_index=cidx, skip_header=has_header)
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", rname).strip("._-") or f"rank_{cidx}"
        cand = safe
        suffix = 2
        while cand in used_names:
            cand = f"{safe}_{suffix}"
            suffix += 1
        used_names.add(cand)

        p_tsv = (out_dir / f"placement_{cand}.tsv") if out_dir is not None else None
        n_tsv = (out_dir / f"novel_clades_{cand}.tsv") if out_dir is not None else None
        res = _place_single_rank(
            adj, labels, leaf_to_node, leaf_to_tax, rname,
            min_novel_size=min_novel_size,
            placement_tsv=p_tsv,
            novel_clades_tsv=n_tsv,
        )
        if res["n_query_leaves"] > 0 and res["n_known_leaves"] > 0:
            any_queries = True
            ranks_out[rname] = res

    if not any_queries:
        return None
    return {
        "min_novel_size": min_novel_size,
        "ranks": ranks_out,
    }
