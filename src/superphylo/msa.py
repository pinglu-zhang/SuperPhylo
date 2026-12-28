"""Stage 2: SuperMUSCLE stratified perturbation MSA ensemble driver with multi-GPU scheduling."""

from __future__ import annotations

import os
import queue
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import List, Optional

from .config import ReplicateSpec, RunConfig, parse_gpu_ids
from .runner import file_record, load_checkpoint, log_progress, run_command, save_checkpoint, stage_spec


def msa_spec(source: dict, rep: ReplicateSpec, cfg: RunConfig, alphabet: str) -> dict:
    use_gpu = cfg.resolve_msa_device(probe=True) == "gpu"
    return stage_spec("msa", [source], cfg.tools.identity("supermuscle"),
                      msa_mode=cfg.msa_mode, alphabet=alphabet, requested_alphabet=cfg.alphabet,
                      perm=rep.perm, perturb=rep.perturb,
                      threads=cfg.threads, gpus=parse_gpu_ids(cfg.gpus) if use_gpu else [],
                      gpu=use_gpu)


def run_msa_ensemble(
    input_fasta: Path,
    out_dir: Path,
    replicates: List[ReplicateSpec],
    cfg: RunConfig,
    *,
    qc_fingerprint: Optional[str] = None,
    alphabet: Optional[str] = None,
) -> List[Path]:
    """Generate stratified perturbation MSAs using external SuperMUSCLE."""
    binary = cfg.tools.require("supermuscle", gpu=False)
    request_gpu = cfg.resolve_msa_device(probe=True) == "gpu"
    alphabet = alphabet or cfg.alphabet
    source = file_record(input_fasta)
    if qc_fingerprint:
        source["upstream"] = qc_fingerprint
    out_dir.mkdir(parents=True, exist_ok=True)
    log_dir = cfg.output_dir / "work" / "logs" / "msa"
    gpu_ids = parse_gpu_ids(cfg.gpus) if request_gpu else []
    gpu_pool: Optional["queue.Queue[str]"] = None
    if gpu_ids:
        gpu_pool = queue.Queue()
        for gid in gpu_ids:
            gpu_pool.put(gid)

    total = len(replicates)
    max_workers = cfg.effective_workers(total, probe=True)
    done_counter = [0]
    counter_lock = threading.Lock()

    def align_one(rep: ReplicateSpec) -> Path:
        out_afa = out_dir / f"{rep.name}.afa"
        done_json = out_dir / f"{rep.name}.msa.done.json"
        spec = msa_spec(source, rep, cfg, alphabet)
        if not cfg.force and load_checkpoint(done_json, spec, [out_afa]):
            with counter_lock:
                done_counter[0] += 1
                idx = done_counter[0]
            log_progress(f"[2/6 MSA] {idx}/{total} {rep.name} (cached)", quiet=cfg.quiet)
            return out_afa

        gpu_id: Optional[str] = None
        if gpu_pool is not None:
            gpu_id = gpu_pool.get()
        try:
            tmp_afa = out_dir / f"{rep.name}.afa.tmp.{os.getpid()}.{threading.get_ident()}"
            tmp_afa.unlink(missing_ok=True)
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
            if cfg.msa_mode == "super5" and alphabet != "auto":
                cmd.append("-nt" if alphabet == "nucleotide" else "-amino")
            if request_gpu:
                cmd.append("-gpu")

            env = os.environ.copy()
            env["OMP_NUM_THREADS"] = str(cfg.threads)
            if gpu_id is not None:
                env["CUDA_VISIBLE_DEVICES"] = gpu_id

            res = run_command(
                cmd,
                env=env,
                check=True,
                log_file=log_dir / f"{rep.name}.log",
                label=f"[2/6 MSA] {rep.name}",
                quiet=cfg.quiet,
            )
            tmp_afa.replace(out_afa)
            save_checkpoint(
                done_json, spec, [out_afa],
                **{
                    "replicate": rep.name,
                    "perm": rep.perm,
                    "perturb": rep.perturb,
                    "gpu": gpu_id,
                    "gpu_flag": request_gpu,
                    "wall_seconds": round(res.wall_seconds, 4),
                    "msa_path": str(out_afa),
                },
            )
            with counter_lock:
                done_counter[0] += 1
                idx = done_counter[0]
            gpu_note = f" gpu={gpu_id}" if gpu_id is not None else (" gpu=auto" if request_gpu else "")
            log_progress(
                f"[2/6 MSA] {idx}/{total} {rep.name} done in {res.wall_seconds:.1f}s{gpu_note}",
                quiet=cfg.quiet,
            )
            return out_afa
        finally:
            if gpu_pool is not None and gpu_id is not None:
                gpu_pool.put(gpu_id)

    if max_workers == 1:
        return [align_one(rep) for rep in replicates]
    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        return list(pool.map(align_one, replicates))
