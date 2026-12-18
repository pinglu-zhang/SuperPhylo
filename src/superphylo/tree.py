"""Stage 4: Replicate ML tree inference via SuperFastTree or VeryFastTree."""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import List

from .config import RunConfig
from .runner import run_command, write_json_atomic


def run_tree_ensemble(trimmed_msas: List[Path], out_dir: Path, cfg: RunConfig) -> List[Path]:
    """Infer one ML tree per trimmed replicate MSA with resumable checkpoints."""
    binary = cfg.tools.superfasttree if cfg.tree_engine == "superfasttree" else cfg.tools.veryfasttree
    if binary is None or not binary.is_file():
        raise FileNotFoundError(
            f"Tree engine binary '{cfg.tree_engine}' not found. "
            "Set SUPERPHYLO_SUPERFASTTREE or SUPERPHYLO_VERYFASTTREE."
        )
    out_dir.mkdir(parents=True, exist_ok=True)

    def infer_one(msa: Path) -> Path:
        stem = msa.stem
        out_nwk = out_dir / f"{stem}.nwk"
        done_json = out_dir / f"{stem}.done.json"
        if out_nwk.is_file() and done_json.is_file():
            return out_nwk
        tmp_nwk = out_dir / f"{stem}.nwk.tmp"
        cmd = [str(binary)]
        if cfg.tree_model:
            cmd.append(f"-{cfg.tree_model}")
        if cfg.tree_gamma:
            cmd.append("-gamma")
        if cfg.double_precision:
            cmd.append("-double-precision")
        cmd += ["-threads", str(cfg.threads)]
        if cfg.tree_ext:
            cmd += ["-ext", cfg.tree_ext]
        cmd += ["-out", str(tmp_nwk), str(msa)]

        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(cfg.threads)
        res = run_command(cmd, env=env, check=True)
        tmp_nwk.replace(out_nwk)
        write_json_atomic(
            done_json,
            {
                "replicate": stem,
                "engine": cfg.tree_engine,
                "wall_seconds": round(res.wall_seconds, 4),
                "tree_path": str(out_nwk),
            },
        )
        return out_nwk

    with ThreadPoolExecutor(max_workers=max(1, cfg.workers)) as pool:
        return list(pool.map(infer_one, trimmed_msas))
