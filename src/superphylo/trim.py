"""Stage 3: Streaming O(ncols)-RAM MSA gap-column trimming (`gap90` default)."""

from __future__ import annotations

import math
import os
import shutil
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from .config import RunConfig
from .runner import (engine_record, load_checkpoint, log_warning, open_text_stream, parse_native_json,
                     run_command, save_checkpoint, stage_input, stage_spec, stage_uncompressed_file)
from .tree import validate_stems


def _trim_python_streaming(
    in_afa: Path,
    out_afa: Path,
    max_gap_fraction: float = 0.90,
    zstd_bin: Optional[Path] = None,
) -> Dict:
    """Two-pass streaming gap trimmer using O(ncols) RAM (zero full-MSA buffering)."""
    # Pass 1: count sequences & per-column gap counts
    gap_counts: List[int] = []
    n_seqs = 0
    ncols = 0
    col_pos = 0

    def finish_p1() -> None:
        nonlocal ncols, col_pos
        if n_seqs == 1:
            ncols = col_pos
        elif n_seqs > 1 and col_pos != ncols:
            raise ValueError(
                f"Inconsistent MSA sequence length at record #{n_seqs} in {in_afa}: "
                f"expected {ncols}, got {col_pos}"
            )
        col_pos = 0

    with open_text_stream(in_afa, zstd_bin=zstd_bin) as fin:
        for line in fin:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if n_seqs > 0:
                    finish_p1()
                n_seqs += 1
            else:
                if n_seqs == 1:
                    if col_pos + len(s) > len(gap_counts):
                        gap_counts.extend([0] * (col_pos + len(s) - len(gap_counts)))
                for ch in s:
                    if col_pos >= len(gap_counts):
                        raise ValueError(f"Inconsistent MSA sequence length in {in_afa}")
                    if ch in "-.":
                        gap_counts[col_pos] += 1
                    col_pos += 1
    if n_seqs > 0:
        finish_p1()

    if n_seqs == 0 or ncols == 0:
        raise ValueError(f"Empty MSA file: {in_afa}")

    max_gaps = int(math.floor(n_seqs * max_gap_fraction + 1e-12))
    keep_idx = [i for i, g in enumerate(gap_counts[:ncols]) if g <= max_gaps]

    # Pass 2: stream sequences out keeping selected columns and tracking per-sequence coverage
    out_afa.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_afa.with_suffix(f"{out_afa.suffix}.tmp.{os.getpid()}.{threading.get_ident()}")
    kept = len(keep_idx)
    n_all_gap_seqs = 0
    n_low_cov_seqs = 0
    all_gap_ids: List[str] = []

    def emit_seq(hdr: str, chunks: List[str], fout) -> None:
        nonlocal n_all_gap_seqs, n_low_cov_seqs
        seq = "".join(chunks)
        trimmed = "".join(seq[i] for i in keep_idx)
        if kept > 0:
            non_gap = sum(1 for ch in trimmed if ch not in "-.")
            if non_gap == 0:
                n_all_gap_seqs += 1
                if len(all_gap_ids) < 20:
                    all_gap_ids.append(hdr[1:].strip().split()[0] if hdr[1:].strip() else "")
            elif non_gap * 20 < kept:
                n_low_cov_seqs += 1
        fout.write(hdr + "\n")
        fout.write(trimmed + "\n")

    with open_text_stream(in_afa, zstd_bin=zstd_bin) as fin, tmp.open("w", encoding="utf-8") as fout:
        cur_hdr: Optional[str] = None
        chunks: List[str] = []
        for line in fin:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if cur_hdr is not None:
                    emit_seq(cur_hdr, chunks, fout)
                cur_hdr = s
                chunks = []
            else:
                chunks.append(s)
        if cur_hdr is not None:
            emit_seq(cur_hdr, chunks, fout)
    tmp.replace(out_afa)
    return {
        "n_sequences": n_seqs,
        "raw_cols": ncols,
        "kept_cols": kept,
        "retention_pct": round(100.0 * kept / ncols, 2),
        "max_gap": max_gap_fraction,
        "n_all_gap_seqs": n_all_gap_seqs,
        "all_gap_ids": all_gap_ids,
        "n_low_cov_seqs": n_low_cov_seqs,
    }


def trim_alignment_gap(
    in_afa: Path,
    out_afa: Path,
    max_gap_fraction: float = 0.90,
    *,
    diag_bin: Optional[Path] = None,
    zstd_bin: Optional[Path] = None,
    stage_dir: Optional[Path] = None,
    use_shm: bool = True,
    quiet: bool = False,
) -> Dict:
    """Filter alignment columns whose gap fraction exceeds `max_gap_fraction`."""
    if in_afa.resolve() == out_afa.resolve():
        raise ValueError(f"Trim output would overwrite MSA input {in_afa}")
    if diag_bin is not None and diag_bin.is_file():
        out_afa.parent.mkdir(parents=True, exist_ok=True)
        tmp = out_afa.with_suffix(f"{out_afa.suffix}.tmp.{os.getpid()}.{threading.get_ident()}")
        with stage_uncompressed_file(
            in_afa,
            stage_dir or out_afa.parent / "_stage",
            zstd_bin=zstd_bin,
            use_shm=use_shm, quiet=quiet,
        ) as plain_in:
            res = run_command(
                [
                    str(diag_bin),
                    "trim",
                    "--in",
                    str(plain_in),
                    "--out",
                    str(tmp),
                    "--max-gap",
                    str(max_gap_fraction),
                ],
                check=True,
            )
        stats = parse_native_json(res.stdout)
        tmp.replace(out_afa)
        return stats
    return _trim_python_streaming(in_afa, out_afa, max_gap_fraction=max_gap_fraction, zstd_bin=zstd_bin)


def _out_name_for_msa(msa: Path) -> str:
    name = msa.name
    for ext in (".zst", ".gz"):
        if name.lower().endswith(ext):
            name = name[: -len(ext)]
    return name


def trim_spec(source: dict, cfg: RunConfig) -> dict:
    engine = (cfg.tools.identity("superphylo_diag") if cfg.max_gap_fraction < 1 and cfg.tools.superphylo_diag
              else engine_record(None))
    zstd = cfg.tools.identity("zstd") if source["path"].lower().endswith(".zst") and cfg.tools.zstd else None
    return stage_spec("trim", [source], engine, max_gap_fraction=cfg.max_gap_fraction, zstd=zstd)


def run_msa_trimming(msa_files: List[Path], out_dir: Path, cfg: RunConfig,
                     *, from_raw: bool = False) -> List[Path]:
    """Trim all replicate alignments with checkpointing, --force, and parallel workers."""
    out_dir.mkdir(parents=True, exist_ok=True)

    validate_stems(msa_files)

    def trim_one(msa: Path) -> Tuple[Path, Dict]:
        out_p = out_dir / _out_name_for_msa(msa)
        if msa.resolve() == out_p.resolve():
            raise ValueError(f"Trimmed output would overwrite MSA input {msa}")
        done_json = out_dir / f"{out_p.stem}.trim.done.json"
        parent = msa.with_name(f"{msa.stem}.msa.done.json") if from_raw else None
        spec = trim_spec(stage_input(msa, parent), cfg)
        if not cfg.force:
            cached = load_checkpoint(done_json, spec, [out_p])
            if cached:
                return out_p, cached
        if cfg.max_gap_fraction >= 1.0:
            # Pass-through without column removal (decompress if needed)
            with stage_uncompressed_file(
                msa, out_dir / "_stage", zstd_bin=cfg.tools.zstd, use_shm=cfg.use_shm, quiet=cfg.quiet
            ) as plain:
                if plain != out_p:
                    tmp = out_p.with_suffix(f"{out_p.suffix}.tmp.{os.getpid()}.{threading.get_ident()}")
                    with plain.open("rb") as src, tmp.open("wb") as dst:
                        shutil.copyfileobj(src, dst, length=1 << 20)
                    tmp.replace(out_p)
            stats = {"skipped_trim": True, "max_gap": cfg.max_gap_fraction}
        else:
            stats = trim_alignment_gap(
                msa,
                out_p,
                max_gap_fraction=cfg.max_gap_fraction,
                diag_bin=cfg.tools.superphylo_diag,
                zstd_bin=cfg.tools.zstd,
                stage_dir=out_dir / "_stage",
                use_shm=cfg.use_shm, quiet=cfg.quiet,
            )
        if stats.get("kept_cols") == 0:
            raise ValueError(f"No columns remain after trimming {msa}")
        n_all_gap = stats.get("n_all_gap_seqs", 0)
        if n_all_gap > 0:
            sample = ", ".join(stats.get("all_gap_ids", [])[:5])
            log_warning(
                f"Trimming {msa.name} (--max-gap {cfg.max_gap_fraction:g}) left {n_all_gap} sequence(s) "
                f"with 0 remaining residues ({sample}). All-gap fragments can act as rogue taxa; "
                "consider removing short fragments or increasing --max-gap.",
                quiet=cfg.quiet,
            )
        save_checkpoint(done_json, spec, [out_p], **stats)
        return out_p, stats

    max_workers = max(1, min(cfg.workers, len(msa_files), 8))
    if max_workers == 1:
        results = [trim_one(m) for m in msa_files]
    else:
        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            results = list(pool.map(trim_one, msa_files))
    return [p for p, _ in results]
