"""Stage 1: Input FASTA QC, compressed I/O, Newick ID hygiene, and optional deduplication."""

from __future__ import annotations

import hashlib
import statistics
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from .runner import open_text_stream, write_json_atomic

NT_CHARS = set("ACGTUNacgtun")
NEWICK_UNSAFE_CHARS = set(":(),;'\"[]")


def _has_unsafe_chars(seq_id: str) -> bool:
    return any(ch in NEWICK_UNSAFE_CHARS or ch.isspace() for ch in seq_id)


def run_input_qc(
    fasta_path: Path,
    out_dir: Path,
    *,
    sanitize_ids: str = "auto",
    dedup: bool = False,
    zstd_bin: Optional[Path] = None,
    force: bool = False,
) -> Dict:
    """Inspect FASTA (plain/.gz/.zst), check ID hygiene, and emit clean FASTA if needed."""
    out_dir.mkdir(parents=True, exist_ok=True)
    qc_json = out_dir / "input_qc.json"
    clean_fa = out_dir / "input_clean.fa"
    id_map_tsv = out_dir / "id_map.tsv"
    dedup_map_tsv = out_dir / "dedup_map.tsv"

    # Pass 1: streaming QC & duplicate / unsafe-ID detection (low memory)
    lengths: List[int] = []
    seen_ids = set()
    dup_ids: List[str] = []
    unsafe_ids = 0
    nt_only = True
    cur_len = 0
    in_seq = False

    with open_text_stream(fasta_path, zstd_bin=zstd_bin) as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if in_seq:
                    lengths.append(cur_len)
                seq_id = s[1:].split()[0]
                if seq_id in seen_ids:
                    dup_ids.append(seq_id)
                seen_ids.add(seq_id)
                if _has_unsafe_chars(seq_id):
                    unsafe_ids += 1
                cur_len = 0
                in_seq = True
            else:
                cur_len += len(s)
                if nt_only and any(ch not in NT_CHARS for ch in s if ch.isalpha()):
                    nt_only = False
    if in_seq:
        lengths.append(cur_len)

    if not lengths:
        raise ValueError(f"Input FASTA contains 0 sequences: {fasta_path}")

    is_compressed = fasta_path.suffix.lower() in (".gz", ".zst")
    do_sanitize = (
        sanitize_ids == "always"
        or (sanitize_ids == "auto" and (unsafe_ids > 0 or len(dup_ids) > 0))
    )
    need_rewrite = is_compressed or do_sanitize or dedup

    effective_fasta = fasta_path
    n_dedup_dropped = 0
    wrote_id_map = False
    wrote_dedup_map = False

    if need_rewrite:
        if force or not clean_fa.is_file() or clean_fa.stat().st_size == 0:
            tmp_fa = clean_fa.with_suffix(".fa.tmp")
            id_rows: List[Tuple[str, str]] = []
            dedup_rows: List[Tuple[str, str]] = []
            seen_seq_hash: Dict[str, str] = {}
            rec_idx = 0

            def emit_record(raw_id: str, seq_chunks: List[str], fout) -> None:
                nonlocal rec_idx, n_dedup_dropped
                seq_str = "".join(seq_chunks)
                seq_norm = seq_str.upper()
                if dedup:
                    h = hashlib.sha256(seq_norm.encode("ascii", errors="replace")).hexdigest()
                    rep_id = seen_seq_hash.get(h)
                    if rep_id is not None:
                        n_dedup_dropped += 1
                        dedup_rows.append((rep_id, raw_id))
                        return
                rec_idx += 1
                clean_id = f"SP{rec_idx:07d}" if do_sanitize else raw_id
                if dedup:
                    h = hashlib.sha256(seq_norm.encode("ascii", errors="replace")).hexdigest()
                    seen_seq_hash[h] = clean_id
                    dedup_rows.append((clean_id, raw_id))
                if do_sanitize:
                    id_rows.append((clean_id, raw_id))
                fout.write(f">{clean_id}\n{seq_str}\n")

            cur_id: Optional[str] = None
            chunks: List[str] = []
            with open_text_stream(fasta_path, zstd_bin=zstd_bin) as fin, tmp_fa.open("w", encoding="utf-8") as fout:
                for line in fin:
                    s = line.strip()
                    if not s:
                        continue
                    if s.startswith(">"):
                        if cur_id is not None:
                            emit_record(cur_id, chunks, fout)
                        cur_id = s[1:].split()[0]
                        chunks = []
                    else:
                        chunks.append(s)
                if cur_id is not None:
                    emit_record(cur_id, chunks, fout)
            tmp_fa.replace(clean_fa)

            if do_sanitize:
                tmp_map = id_map_tsv.with_suffix(".tsv.tmp")
                with tmp_map.open("w", encoding="utf-8") as fm:
                    fm.write("clean_id\torig_id\n")
                    for cid, oid in id_rows:
                        fm.write(f"{cid}\t{oid}\n")
                tmp_map.replace(id_map_tsv)
                wrote_id_map = True

            if dedup:
                tmp_dm = dedup_map_tsv.with_suffix(".tsv.tmp")
                with tmp_dm.open("w", encoding="utf-8") as fd:
                    fd.write("representative_id\tmember_orig_id\n")
                    for rep, mem in dedup_rows:
                        fd.write(f"{rep}\t{mem}\n")
                tmp_dm.replace(dedup_map_tsv)
                wrote_dedup_map = True
        else:
            wrote_id_map = do_sanitize and id_map_tsv.is_file()
            wrote_dedup_map = dedup and dedup_map_tsv.is_file()
        effective_fasta = clean_fa

    summary = {
        "input_fasta": str(fasta_path),
        "effective_fasta": str(effective_fasta),
        "n_sequences": len(lengths),
        "n_unique_ids": len(seen_ids),
        "n_duplicate_ids": len(dup_ids),
        "n_unsafe_newick_ids": unsafe_ids,
        "sanitized_ids": bool(do_sanitize),
        "id_map_tsv": str(id_map_tsv) if wrote_id_map else None,
        "dedup_enabled": bool(dedup),
        "n_dedup_dropped": n_dedup_dropped,
        "dedup_map_tsv": str(dedup_map_tsv) if wrote_dedup_map else None,
        "alphabet": "nucleotide" if nt_only else "protein",
        "min_len": min(lengths),
        "median_len": statistics.median(lengths),
        "mean_len": round(statistics.mean(lengths), 2),
        "max_len": max(lengths),
    }
    write_json_atomic(qc_json, summary)
    return summary
