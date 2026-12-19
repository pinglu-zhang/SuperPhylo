"""Stage 2: SuperMUSCLE stratified perturbation MSA ensemble driver with multi-GPU scheduling."""

from __future__ import annotations

import os
import queue
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import List, Optional

from .config import ReplicateSpec, RunConfig, parse_gpu_ids
from .runner import run_command, write_json_atomic


def run_msa_ensemble(
    input_fasta: Path,
    out_dir: Path,
    replicates: List[ReplicateSpec],
    cfg: RunConfig,
) -> List[Path]:
    """Generate stratified perturbation MSAs using external SuperMUSCLE."""
    binary = cfg.tools.supermuscle
    if binary is None or not binary.is_file():
        raise FileNotFoundError(
            "SuperMUSCLE binary not found. Set SUPERPHYLO_SUPERMUSCLE or place it on PATH."
        )
    out_dir.mkdir(parents=True, exist_ok=True)
    gpu_ids = parse_gpu_ids(cfg.gpus)
    gpu_pool: Optional["queue.Queue[str]"] = None
    if gpu_ids:
        gpu_pool = queue.Queue()
        for gid in gpu_ids:
            gpu_pool.put(gid)
        max_workers = len(gpu_ids)
    else:
        max_workers = max(1, cfg.workers)

    def align_one(rep: ReplicateSpec) -> Path:
        out_afa = out_dir / f"{rep.name}.afa"
        done_json = out_dir / f"{rep.name}.msa.done.json"
        if not cfg.force and out_afa.is_file() and out_afa.stat().st_size > 0 and done_json.is_file():
            return out_afa

        gpu_id: Optional[str] = None
        if gpu_pool is not None:
            gpu_id = gpu_pool.get()
        try:
            tmp_afa = out_dir / f"{rep.name}.afa.tmp"
            cmd = [
                str(binary),
                f"-{cfg.msa_mode}",
                str(input_fasta),
                "-output",
                str(tmp_afa),
                "-threads",
                str(cfg.threads),
                "-perm",
                rep.perm,
                "-perturb",
                str(rep.perturb),
            ]
            env = os.environ.copy()
            env["OMP_NUM_THREADS"] = str(cfg.threads)
            if gpu_id is not None:
                env["CUDA_VISIBLE_DEVICES"] = gpu_id

            res = run_command(cmd, env=env, check=True)
            tmp_afa.replace(out_afa)
            write_json_atomic(
                done_json,
                {
                    "replicate": rep.name,
                    "perm": rep.perm,
                    "perturb": rep.perturb,
                    "gpu": gpu_id,
                    "wall_seconds": round(res.wall_seconds, 4),
                    "msa_path": str(out_afa),
                },
            )
            return out_afa
        finally:
            if gpu_pool is not None and gpu_id is not None:
                gpu_pool.put(gpu_id)

    if max_workers == 1:
        return [align_one(rep) for rep in replicates]
    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        return list(pool.map(align_one, replicates))
