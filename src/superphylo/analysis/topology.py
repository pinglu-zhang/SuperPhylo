"""Fast Newick parsing, 128-bit split hashing, RF distance, and topology inspection."""

from __future__ import annotations

import math
import random
from pathlib import Path
from typing import Dict, List, Optional, Tuple


def parse_newick_full(path: Path):
    """Iteratively parse one complete tree, retaining support and branch length tokens."""
    text = path.read_text(encoding="utf-8")
    children: List[List[int]] = []
    labels: List[str] = []
    supports: List[Optional[str]] = []
    lengths: List[Optional[str]] = []
    leaves = set()
    stack: List[int] = []
    pos = 0

    def fail(reason: str):
        raise ValueError(f"Malformed Newick in {path} at offset {pos}: {reason}")

    def peek() -> str:
        nonlocal pos
        while pos < len(text):
            if text[pos].isspace():
                pos += 1
            elif text[pos] == "[":
                depth = 1
                pos += 1
                while pos < len(text) and depth:
                    depth += (text[pos] == "[") - (text[pos] == "]")
                    pos += 1
                if depth:
                    fail("unclosed comment")
            else:
                return text[pos]
        return ""

    def token() -> str:
        nonlocal pos
        ch = peek()
        if ch in ("'", '"'):
            pos += 1
            buf = []
            while pos < len(text):
                c = text[pos]
                pos += 1
                if c == ch:
                    if pos == len(text) or text[pos] != ch:
                        return "".join(buf)
                    pos += 1
                buf.append(c)
            fail("unclosed quote")
        start = pos
        while pos < len(text) and text[pos] not in "(),:;[]" and not text[pos].isspace():
            pos += 1
        return text[start:pos]

    if peek() != "(":
        fail("expected '('")
    need_child = True
    while True:
        ch = peek()
        if not ch:
            fail("missing ';'")
        if need_child:
            node = len(children)
            if stack:
                children[stack[-1]].append(node)
            children.append([])
            labels.append("")
            supports.append(None)
            lengths.append(None)
            if ch == "(":
                pos += 1
                stack.append(node)
                continue
            label = token()
            if not label:
                fail("missing leaf label")
            if label in leaves:
                fail(f"duplicate leaf {label}")
            leaves.add(label)
            labels[node] = label
        elif ch == ")" and stack:
            pos += 1
            node = stack.pop()
            supports[node] = token() or None
            labels[node] = supports[node] or ""
        elif ch == "," and stack:
            pos += 1
            need_child = True
            continue
        elif ch == ";" and not stack:
            pos += 1
            if peek():
                fail("trailing data after ';'")
            break
        else:
            fail("unexpected delimiter or unbalanced parentheses")
        if peek() == ":":
            pos += 1
            value = token()
            try:
                numeric = float(value)
            except ValueError:
                fail("invalid branch length")
            if not math.isfinite(numeric):
                fail("non-finite branch length")
            lengths[node] = value
        need_child = False

    if len(leaves) < 4:
        fail("at least 4 leaves are required")
    root = 0
    while len(children[root]) == 1 and not labels[root]:
        root = children[root][0]
    return root, children, labels, supports, lengths


def parse_newick(path: Path) -> Tuple[int, List[List[int]], List[str]]:
    return parse_newick_full(path)[:3]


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
    if {labels[i] for i, c in enumerate(children) if not c} != hmap.keys():
        raise ValueError(f"Leaf set mismatch in {nwk_path}")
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
        "is_strictly_binary": (
            len(splits) == n_leaves - 3 and len(children[root]) in (2, 3)
            and all(len(c) == 2 for i, c in enumerate(children) if c and i != root)
        ),
        "max_children_degree": max(degs) if degs else 0,
    }
