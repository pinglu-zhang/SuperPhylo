# SPDX-License-Identifier: GPL-3.0-or-later
"""Stage 4: Replicate ML tree inference via SuperFastTree/VeryFastTree with multi-GPU & /dev/shm staging."""

from __future__ import annotations

import os
from collections import Counter
import queue
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import List, Optional

from .config import RunConfig, parse_gpu_ids
from .qc import infer_alphabet
from .runner import (load_checkpoint, log_progress, open_text_stream, run_command, save_checkpoint,
                     stage_input, stage_spec, stage_uncompressed_file)


def detect_msa_alphabet(msa_path: Path, zstd_bin: Optional[Path] = None, max_seqs: int = 20) -> str:
    """Quickly detect whether an alignment is nucleotide or protein from the first sequences."""
    seen = 0
    counts = Counter()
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
                counts.update(s.upper())
    if not seen:
        raise ValueError(f"No FASTA sequences found in {msa_path}")
    return infer_alphabet(counts)


def build_model_flags(tree_model: str, alphabet: str) -> List[str]:
    """Translate `tree_model` + `alphabet` into FastTree/SuperFastTree CLI model flags."""
    m = (tree_model or "auto").strip().lower()
    if m == "auto":
        return ["-nt", "-gtr"] if alphabet == "nucleotide" else ["-lg"]
    if m not in {"lg", "jtt", "wag", "gtr", "jc"}:
        raise ValueError(f"Unknown substitution model {m!r}. Use auto, lg, wag, jtt, gtr or jc.")
    if (m in {"gtr", "jc"}) != (alphabet == "nucleotide"):
        raise ValueError(f"Model {m} is incompatible with {alphabet} input. Use --model auto.")
    return {"gtr": ["-nt", "-gtr"], "jc": ["-nt"], "jtt": [],
            "lg": ["-lg"], "wag": ["-wag"]}[m]


MSA_EXTENSIONS = (".afa", ".fa", ".fasta", ".aln", ".faa", ".fna")


def msa_stem(msa: Path) -> str:
    if msa.suffix.lower() in (".gz", ".zst"):
        msa = msa.with_suffix("")
    return msa.stem


def validate_stems(files: List[Path]) -> None:
    seen = {}
    for path in files:
        key = msa_stem(path).casefold()
        if key in seen:
            raise ValueError(f"MSA output stem collision between {seen[key]} and {path}")
        seen[key] = path


def tree_spec(source: dict, cfg: RunConfig, alphabet: str) -> dict:
    zstd = cfg.tools.identity("zstd") if source["path"].lower().endswith(".zst") and cfg.tools.zstd else None
    use_gpu = cfg.resolve_tree_device(probe=True) == "gpu"
    eff_ext = "CUDA" if (use_gpu and cfg.tree_engine == "superfasttree") else (
        "AUTO" if cfg.tree_ext.upper() == "CUDA" else cfg.tree_ext
    )
    return stage_spec("tree", [source], cfg.tools.identity(cfg.tree_engine), zstd=zstd,
                      tree_engine=cfg.tree_engine, tree_model=cfg.tree_model,
                      msa_mode=cfg.msa_mode, requested_alphabet=cfg.alphabet,
                      alphabet=alphabet, model_flags=build_model_flags(cfg.tree_model, alphabet),
                      tree_gamma=cfg.tree_gamma, double_precision=cfg.double_precision,
                      tree_ext=eff_ext, threads=cfg.threads,
                      gpus=parse_gpu_ids(cfg.gpus) if use_gpu else [])


def run_tree_ensemble(
    trimmed_msas: List[Path],
    out_dir: Path,
    cfg: RunConfig,
    *,
    alphabet: Optional[str] = None,
    from_trim: bool = False,
) -> List[Path]:
    """Infer one ML tree per trimmed replicate MSA with multi-GPU scheduling & atomic resume."""
    validate_stems(trimmed_msas)
    binary = cfg.tools.require(cfg.tree_engine, gpu=False)
    request_gpu = cfg.resolve_tree_device(probe=True) == "gpu"
    if not trimmed_msas:
        raise ValueError("No trimmed MSA files supplied to run_tree_ensemble.")

    out_dir.mkdir(parents=True, exist_ok=True)
    log_dir = cfg.output_dir / "work" / "logs" / "trees"
    eff_alphabet = alphabet or cfg.alphabet
    if eff_alphabet == "auto":
        eff_alphabet = detect_msa_alphabet(trimmed_msas[0], zstd_bin=cfg.tools.zstd)
    model_flags = build_model_flags(cfg.tree_model, eff_alphabet)

    gpu_ids = parse_gpu_ids(cfg.gpus) if request_gpu else []
    gpu_pool: Optional["queue.Queue[str]"] = None
    if gpu_ids:
        gpu_pool = queue.Queue()
        for gid in gpu_ids:
            gpu_pool.put(gid)

    total = len(trimmed_msas)
    max_workers = cfg.effective_workers(total, probe=True)
    done_counter = [0]
    counter_lock = threading.Lock()

    def infer_one(msa: Path) -> Path:
        stem = msa_stem(msa)
        out_nwk = out_dir / f"{stem}.nwk"
        done_json = out_dir / f"{stem}.done.json"
        parent = msa.with_name(f"{stem}.trim.done.json") if from_trim else None
        spec = tree_spec(stage_input(msa, parent), cfg, eff_alphabet)
        if not cfg.force and load_checkpoint(done_json, spec, [out_nwk]):
            with counter_lock:
                done_counter[0] += 1
                idx = done_counter[0]
            log_progress(f"[4/6 Tree] {idx}/{total} {stem} (cached)", quiet=cfg.quiet)
            return out_nwk

        gpu_id: Optional[str] = None
        if gpu_pool is not None:
            gpu_id = gpu_pool.get()
        try:
            tmp_nwk = out_dir / f"{stem}.nwk.tmp.{os.getpid()}.{threading.get_ident()}"
            tmp_nwk.unlink(missing_ok=True)
            with stage_uncompressed_file(
                msa,
                out_dir / "_stage",
                zstd_bin=cfg.tools.zstd,
                use_shm=cfg.use_shm, quiet=cfg.quiet,
            ) as plain_msa:
                cmd = [str(binary)] + model_flags
                if cfg.tree_gamma:
                    cmd.append("-gamma")
                if cfg.double_precision:
                    cmd.append("-double-precision")
                cmd += ["-threads", str(cfg.threads)]

                ext = (cfg.tree_ext or "AUTO").strip().upper()
                if request_gpu and cfg.tree_engine == "superfasttree":
                    cmd += ["-ext", "CUDA"]
                elif ext not in ("AUTO", "CUDA"):
                    cmd += ["-ext", ext]

                cmd += ["-out", str(tmp_nwk), str(plain_msa)]

                env = os.environ.copy()
                env["OMP_NUM_THREADS"] = str(cfg.threads)
                if gpu_id is not None:
                    env["CUDA_VISIBLE_DEVICES"] = gpu_id

                res = run_command(
                    cmd,
                    env=env,
                    check=True,
                    log_file=log_dir / f"{stem}.log",
                    label=f"[4/6 Tree] {stem}",
                    quiet=cfg.quiet,
                )
            tmp_nwk.replace(out_nwk)
            save_checkpoint(
                done_json, spec, [out_nwk],
                **{
                    "replicate": stem,
                    "engine": cfg.tree_engine,
                    "alphabet": eff_alphabet,
                    "model_flags": model_flags,
                    "gpu": gpu_id,
                    "wall_seconds": round(res.wall_seconds, 4),
                    "tree_path": str(out_nwk),
                },
            )
            with counter_lock:
                done_counter[0] += 1
                idx = done_counter[0]
            gpu_note = f" gpu={gpu_id}" if gpu_id is not None else ""
            log_progress(
                f"[4/6 Tree] {idx}/{total} {stem} done in {res.wall_seconds:.1f}s{gpu_note}",
                quiet=cfg.quiet,
            )
            return out_nwk
        finally:
            if gpu_pool is not None and gpu_id is not None:
                gpu_pool.put(gpu_id)

    if max_workers == 1:
        return [infer_one(m) for m in trimmed_msas]
    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        return list(pool.map(infer_one, trimmed_msas))
