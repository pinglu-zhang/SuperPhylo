"""Consensus tree construction (native C++17 mre_consensus v2.0) and ML branch-length refitting."""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Dict, List, Optional

from .config import ToolPaths
from .runner import run_command, write_json_atomic


def build_consensus(
    tree_paths: List[Path],
    out_nwk: Path,
    *,
    mre_bin: Optional[Path] = None,
    threads: Optional[int] = None,
    stats_json: Optional[Path] = None,
) -> Dict:
    """Run native `mre_consensus` on replicate Newick trees and return its JSON stats."""
    binary = mre_bin or ToolPaths.discover().mre_consensus
    if binary is None or not binary.is_file():
        raise FileNotFoundError(
            "mre_consensus binary not found. Build it with `make` in the SuperPhylo root "
            "or set SUPERPHYLO_MRE_CONSENSUS."
        )
    out_nwk.parent.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    if threads is not None and threads > 0:
        env["OMP_NUM_THREADS"] = str(threads)

    cmd = [str(binary), str(out_nwk)] + [str(p) for p in tree_paths]
    res = run_command(cmd, env=env, check=True)
    meta = json.loads(res.stdout.strip().splitlines()[-1])
    if stats_json is not None:
        write_json_atomic(stats_json, meta)
    return meta


def refit_branch_lengths(
    consensus_nwk: Path,
    trimmed_msa: Path,
    out_nwk: Path,
    *,
    tree_bin: Path,
    model: str = "lg",
    gamma: bool = True,
    double_precision: bool = True,
    threads: int = 16,
    ext: Optional[str] = None,
) -> Dict:
    """Optimize ML branch lengths on the fixed consensus topology via SuperFastTree/VeryFastTree."""
    out_nwk.parent.mkdir(parents=True, exist_ok=True)
    cmd = [str(tree_bin), "-nome", "-mllen", "-intree", str(consensus_nwk)]
    if model:
        cmd.append(f"-{model}")
    if gamma:
        cmd.append("-gamma")
    if double_precision:
        cmd.append("-double-precision")
    cmd += ["-threads", str(threads)]
    if ext:
        cmd += ["-ext", ext]
    cmd += ["-out", str(out_nwk), str(trimmed_msa)]
    res = run_command(cmd, check=True)
    return {"out_nwk": str(out_nwk), "wall_seconds": round(res.wall_seconds, 3)}
