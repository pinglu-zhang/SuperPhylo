"""Fast Newick parsing, 128-bit split hashing, RF distance, and topology inspection."""

from __future__ import annotations

import random
from pathlib import Path
from typing import Dict, List, Tuple


def parse_newick(path: Path) -> Tuple[int, List[List[int]], List[str]]:
    """Parse a Newick file into `(root, children, labels)`."""
    s = path.read_text(encoding="utf-8", errors="replace").strip()
    if s.endswith(";"):
        s = s[:-1]
    children: List[List[int]] = [[]]
    parent: List[int] = [-1]
    labels: List[str] = [""]

    def new_node(p: int) -> int:
        idx = len(children)
        children.append([])
        parent.append(p)
        labels.append("")
        children[p].append(idx)
        return idx

    cur = 0
    i, length = 0, len(s)
    while i < length:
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
        elif ch.isspace():
            i += 1
        else:
            j = i
            while j < length and s[j] not in ",)();":
                j += 1
            tok = s[i:j].strip()
            lbl = tok.rsplit(":", 1)[0] if ":" in tok else tok
            labels[cur] = lbl.strip().strip("'\"")
            i = j

    root = 0
    while len(children[root]) == 1 and labels[root] == "":
        root = children[root][0]
    return root, children, labels


def build_leaf_hash_map(nwk_path: Path, seed: int = 20261218) -> Tuple[Dict[str, int], int, int]:
    """Assign deterministic 128-bit XOR hashes to sorted leaf labels of `nwk_path`."""
    root, children, labels = parse_newick(nwk_path)
    leaves: List[str] = []
    st = [root]
    while st:
        u = st.pop()
        if not children[u]:
            leaves.append(labels[u])
        else:
            st.extend(children[u])
    leaves.sort()
    rng = random.Random(seed)
    hmap = {nm: rng.getrandbits(128) for nm in leaves}
    h_all = 0
    for v in hmap.values():
        h_all ^= v
    return hmap, h_all, len(leaves)


def extract_splits(nwk_path: Path, hmap: Dict[str, int], h_all: int, n_leaves: int) -> Dict[int, int]:
    """Return `{canonical_split_hash: minor_side_size}` for all nontrivial splits."""
    root, children, labels = parse_newick(nwk_path)
    order: List[int] = []
    st = [root]
    while st:
        u = st.pop()
        order.append(u)
        st.extend(children[u])

    xors = [0] * len(children)
    cnts = [0] * len(children)
    splits: Dict[int, int] = {}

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
            if 1 < c < n_leaves - 1:
                comp = h_all ^ x
                key = x if x < comp else comp
                splits[key] = c if c <= n_leaves - c else n_leaves - c
    return splits


def normalized_rf(tree_a: Path, tree_b: Path) -> float:
    """Compute normalized Robinson-Foulds distance in `[0, 1]` between two trees."""
    hmap, h_all, n_leaves = build_leaf_hash_map(tree_a)
    sa = extract_splits(tree_a, hmap, h_all, n_leaves)
    sb = extract_splits(tree_b, hmap, h_all, n_leaves)
    shared = sum(1 for k in sa if k in sb)
    denom = len(sa) + len(sb)
    return 0.0 if denom == 0 else 1.0 - (2.0 * shared / denom)


def inspect_tree(nwk_path: Path) -> Dict:
    """Inspect leaf count, internal split count, binary resolution, and max node degree."""
    root, children, _ = parse_newick(nwk_path)
    n_leaves = sum(1 for c in children if not c)
    degs = [len(c) for c in children if c]
    hmap, h_all, n = build_leaf_hash_map(nwk_path)
    splits = extract_splits(nwk_path, hmap, h_all, n)
    return {
        "tree": str(nwk_path),
        "n_leaves": n_leaves,
        "n_internal_splits": len(splits),
        "target_binary_splits": max(0, n_leaves - 3),
        "is_strictly_binary": len(splits) == max(0, n_leaves - 3),
        "max_children_degree": max(degs) if degs else 0,
    }
