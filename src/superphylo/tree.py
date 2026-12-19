"""Stage 4: Replicate ML tree inference via SuperFastTree/VeryFastTree with multi-GPU & /dev/shm staging."""

from __future__ import annotations

import os
import queue
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import List, Optional

from .config import RunConfig, parse_gpu_ids
from .runner import open_text_stream, run_command, stage_uncompressed_file, write_json_atomic

NT_CHARS = set("ACGTUNacgtun-.")


def detect_msa_alphabet(msa_path: Path, zstd_bin: Optional[Path] = None, max_seqs: int = 20) -> str:
    """Quickly detect whether an alignment is nucleotide or protein from the first sequences."""
    seen = 0
    nt_only = True
    with open_text_stream(msa_path, zstd_bin=zstd_bin) as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                seen += 1
                if seen > max_seqs:
                    break
            else:
                if any(ch not in NT_CHARS for ch in s if ch.isalpha()):
                    nt_only = False
                    break
    return "nucleotide" if (seen > 0 and nt_only) else "protein"


def build_model_flags(tree_model: str, alphabet: str) -> List[str]:
    """Translate `tree_model` + `alphabet` into FastTree/SuperFastTree CLI model flags."""
    m = (tree_model or "auto").strip().lower()
    if m == "auto":
        return ["-nt", "-gtr"] if alphabet == "nucleotide" else ["-lg"]
    if m in ("gtr", "nt-gtr"):
        return ["-nt", "-gtr"]
    if m in ("jc", "nt", "nt-jc"):
        return ["-nt"]
    return [f"-{m}"]


def _clean_msa_stem(msa: Path) -> str:
    name = msa.name
    for ext in (".zst", ".gz", ".afa", ".fasta", ".fa"):
        if name.lower().endswith(ext):
            name = name[: -len(ext)]
    return name or msa.stem


def run_tree_ensemble(
    trimmed_msas: List[Path],
    out_dir: Path,
    cfg: RunConfig,
    *,
    alphabet: Optional[str] = None,
) -> List[Path]:
    """Infer one ML tree per trimmed replicate MSA with multi-GPU scheduling & atomic resume."""
    binary = cfg.tools.superfasttree if cfg.tree_engine == "superfasttree" else cfg.tools.veryfasttree
    if binary is None or not binary.is_file():
        raise FileNotFoundError(
            f"Tree engine binary '{cfg.tree_engine}' not found. "
            "Set SUPERPHYLO_SUPERFASTTREE or SUPERPHYLO_VERYFASTTREE."
        )
    if not trimmed_msas:
        raise ValueError("No trimmed MSA files supplied to run_tree_ensemble.")

    out_dir.mkdir(parents=True, exist_ok=True)
    eff_alphabet = alphabet or detect_msa_alphabet(trimmed_msas[0], zstd_bin=cfg.tools.zstd)
    model_flags = build_model_flags(cfg.tree_model, eff_alphabet)

    gpu_ids = parse_gpu_ids(cfg.gpus)
    gpu_pool: Optional["queue.Queue[str]"] = None
    if gpu_ids:
        gpu_pool = queue.Queue()
        for gid in gpu_ids:
            gpu_pool.put(gid)
        max_workers = len(gpu_ids)
    else:
        max_workers = max(1, cfg.workers)

    def infer_one(msa: Path) -> Path:
        stem = _clean_msa_stem(msa)
        out_nwk = out_dir / f"{stem}.nwk"
        done_json = out_dir / f"{stem}.done.json"
        if not cfg.force and out_nwk.is_file() and out_nwk.stat().st_size > 0 and done_json.is_file():
            return out_nwk

        gpu_id: Optional[str] = None
        if gpu_pool is not None:
            gpu_id = gpu_pool.get()
        try:
            tmp_nwk = out_dir / f"{stem}.nwk.tmp"
            with stage_uncompressed_file(
                msa,
                out_dir / "_stage",
                zstd_bin=cfg.tools.zstd,
                use_shm=cfg.use_shm,
            ) as plain_msa:
                cmd = [str(binary)] + model_flags
                if cfg.tree_gamma:
                    cmd.append("-gamma")
                if cfg.double_precision:
                    cmd.append("-double-precision")
                cmd += ["-threads", str(cfg.threads)]

                ext = (cfg.tree_ext or "AUTO").strip().upper()
                if ext == "AUTO":
                    if gpu_id is not None and cfg.tree_engine == "superfasttree":
                        cmd += ["-ext", "CUDA"]
                else:
                    cmd += ["-ext", ext]

                cmd += ["-out", str(tmp_nwk), str(plain_msa)]

                env = os.environ.copy()
                env["OMP_NUM_THREADS"] = str(cfg.threads)
                if gpu_id is not None:
                    env["CUDA_VISIBLE_DEVICES"] = gpu_id

                res = run_command(cmd, env=env, check=True)
            tmp_nwk.replace(out_nwk)
            write_json_atomic(
                done_json,
                {
                    "replicate": stem,
                    "engine": cfg.tree_engine,
                    "alphabet": eff_alphabet,
                    "model_flags": model_flags,
                    "gpu": gpu_id,
                    "wall_seconds": round(res.wall_seconds, 4),
                    "tree_path": str(out_nwk),
                },
            )
            return out_nwk
        finally:
            if gpu_pool is not None and gpu_id is not None:
                gpu_pool.put(gpu_id)

    if max_workers == 1:
        return [infer_one(m) for m in trimmed_msas]
    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        return list(pool.map(infer_one, trimmed_msas))
