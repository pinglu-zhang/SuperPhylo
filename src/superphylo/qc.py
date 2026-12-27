"""Stage 1: Input FASTA QC, compressed I/O, Newick ID hygiene, and optional deduplication."""

from __future__ import annotations

import csv
import hashlib
import os
import re
import threading
from collections import Counter
import statistics
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from .config import ToolPaths
from .runner import (engine_record, file_record, load_checkpoint, open_text_stream, read_json,
                     save_checkpoint, stage_spec, write_json_atomic)

NT_CHARS = frozenset("ACGTUNRYSWKMBDHV")
PROTEIN_AMBIG_CHARS = frozenset("XBZJ")
NT_AMBIG_CHARS = frozenset("NRYSWKMBDHV")
SHORT_FRAGMENT_RATIO = 0.50
HIGH_AMBIG_FRAC = 0.05


def load_seq_stats_tsv(path: Path) -> Dict[str, Dict]:
    """Load `work/qc/seq_stats.tsv` keyed by `orig_id` (and `clean_id` when different)."""
    stats: Dict[str, Dict] = {}
    if not path.is_file():
        return stats
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            oid = (row.get("orig_id") or "").strip()
            cid = (row.get("clean_id") or "").strip()
            if not oid:
                continue
            rec = {
                "orig_id": oid,
                "clean_id": cid or oid,
                "length": int(row.get("length", "0")),
                "rel_median_len": float(row.get("rel_median_len", "1")),
                "ambig_frac": float(row.get("ambig_frac", "0")),
                "is_short_fragment": row.get("is_short_fragment", "0") == "1",
                "has_internal_stop": row.get("has_internal_stop", "0") == "1",
            }
            stats[oid] = rec
            if cid and cid != oid:
                stats[cid] = rec
    return stats


def compute_fasta_seq_stats(
    fasta_path: Path,
    *,
    zstd_bin: Optional[Path] = None,
    alphabet: str = "auto",
) -> Dict[str, Dict]:
    """Stream any FASTA (.fa/.gz/.zst) and return per-sequence length and ambiguity stats."""
    records: List[Tuple[str, int, int, int, bool]] = []
    counts: Counter = Counter()
    cur_id: Optional[str] = None
    cur_len = 0
    prot_ambig = 0
    nt_ambig = 0
    has_stop = False

    def flush() -> None:
        if cur_id is not None:
            records.append((cur_id, cur_len, prot_ambig, nt_ambig, has_stop))

    with open_text_stream(fasta_path, zstd_bin=zstd_bin) as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                flush()
                cur_id = s[1:].split()[0] if s[1:].strip() else ""
                cur_len = 0
                prot_ambig = 0
                nt_ambig = 0
                has_stop = False
            elif cur_id is not None:
                chunk = "".join(s.split()).upper().replace("-", "").replace(".", "")
                stripped = chunk.rstrip("*")
                if "*" in stripped:
                    has_stop = True
                cur_len += len(stripped)
                if alphabet == "auto":
                    counts.update(stripped)
                for ch in stripped:
                    if ch in PROTEIN_AMBIG_CHARS:
                        prot_ambig += 1
                    if ch in NT_AMBIG_CHARS:
                        nt_ambig += 1
    flush()
    if not records:
        return {}
    resolved = infer_alphabet(counts) if alphabet == "auto" else alphabet
    med = statistics.median([r[1] for r in records]) or 1.0
    out: Dict[str, Dict] = {}
    for sid, length, pa, na, stop in records:
        if not sid:
            continue
        amb = na if resolved == "nucleotide" else pa
        amb_frac = amb / max(1, length)
        rel = length / med
        out[sid] = {
            "orig_id": sid,
            "clean_id": sid,
            "length": length,
            "rel_median_len": round(rel, 4),
            "ambig_frac": round(amb_frac, 4),
            "is_short_fragment": rel < SHORT_FRAGMENT_RATIO,
            "has_internal_stop": stop,
        }
    return out


def infer_alphabet(counts: Counter) -> str:
    """Require IUPAC letters and a substantial canonical base or N fraction."""
    letters = {key for key in counts if key.isalpha()}
    if not letters or not letters <= NT_CHARS:
        return "protein"
    # Ambiguity symbols overlap amino acids. Avoid calling e.g. MKWVHV a nucleotide.
    bases = sum(counts[key] for key in "ACGTUN")
    return "nucleotide" if 3 * bases >= sum(counts[key] for key in letters) else "protein"



NEWICK_UNSAFE_CHARS = set(":(),;'\"[]")
_PHYLIP_HEADER_RE = re.compile(r"^\d+\s+\d+(?:\s+\S+)?$")


def detect_non_fasta_format(first_line: str) -> Optional[str]:
    """Identify common non-FASTA bioinformatics file headers for clearer user errors."""
    s = first_line.lstrip("\ufeff").strip()
    upper = s.upper()
    if upper.startswith("#NEXUS"):
        return "NEXUS"
    if upper.startswith("# STOCKHOLM"):
        return "Stockholm"
    if upper.startswith("CLUSTAL"):
        return "Clustal"
    if _PHYLIP_HEADER_RE.match(s):
        return "PHYLIP"
    if s.startswith("@"):
        return "FASTQ"
    if s.startswith("("):
        return "Newick"
    return None


def _has_unsafe_chars(seq_id: str) -> bool:
    return any(ch in NEWICK_UNSAFE_CHARS or ch.isspace() for ch in seq_id)


def run_input_qc(
    fasta_path: Path,
    out_dir: Path,
    *,
    sanitize_ids: str = "auto",
    msa_mode: str = "super5",
    alphabet: str = "auto",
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
    seq_stats_tsv = out_dir / "seq_stats.tsv"

    checkpoint = out_dir / "qc.done.json"
    for target in (checkpoint, qc_json, clean_fa, id_map_tsv, dedup_map_tsv, seq_stats_tsv):
        if target.resolve() == fasta_path.resolve():
            raise ValueError(f"QC output would overwrite input {fasta_path}")
    zstd = None
    if fasta_path.suffix.lower() == ".zst":
        tools = ToolPaths(zstd=zstd_bin) if zstd_bin else ToolPaths.discover()
        zstd = tools.identity("zstd")
        zstd_bin = tools.zstd
    spec = stage_spec("qc", [file_record(fasta_path)], engine_record(None),
                      sanitize_ids=sanitize_ids, dedup=dedup, zstd=zstd,
                      msa_mode=msa_mode, alphabet=alphabet, qc_schema=2)
    previous = read_json(qc_json)
    if not force and previous.get("input_fasta") == str(fasta_path):
        outputs = [qc_json]
        if previous.get("seq_stats_tsv"):
            outputs.append(seq_stats_tsv)
        if previous.get("effective_fasta") == str(clean_fa):
            outputs.append(clean_fa)
        if previous.get("id_map_tsv"):
            outputs.append(id_map_tsv)
        if previous.get("dedup_map_tsv"):
            outputs.append(dedup_map_tsv)
        if load_checkpoint(checkpoint, spec, outputs):
            return previous

    # Count distinct sequences without retaining the sequence data.
    sequence_hashes = set()
    digest = hashlib.sha256()
    has_residue = False
    trailing_stars = 0
    internal_stars = 0
    n_trailing_stop_seqs = 0
    n_internal_stop_seqs = 0
    cur_prot_ambig = 0
    cur_nt_ambig = 0
    seq_meta: List[Tuple[str, int, int, int, bool]] = []

    def finish_record() -> None:
        nonlocal n_trailing_stop_seqs, n_internal_stop_seqs
        if not has_residue:
            raise ValueError(f"Empty or all-gap sequence for ID {seq_id} in {fasta_path}")
        if trailing_stars > 0:
            n_trailing_stop_seqs += 1
        if internal_stars > 0:
            n_internal_stop_seqs += 1
        lengths.append(cur_len)
        seq_meta.append((seq_id, cur_len, cur_prot_ambig, cur_nt_ambig, internal_stars > 0))
        sequence_hashes.add(digest.digest())

    lengths: List[int] = []
    seen_ids = set()
    dup_ids: List[str] = []
    unsafe_ids = 0
    counts = Counter()
    cur_len = 0
    in_seq = False

    with open_text_stream(fasta_path, zstd_bin=zstd_bin) as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if in_seq:
                    finish_record()
                if not s[1:].strip():
                    raise ValueError(f"Empty FASTA header in {fasta_path}")
                seq_id = s[1:].split()[0]
                digest = hashlib.sha256()
                has_residue = False
                trailing_stars = 0
                internal_stars = 0
                cur_prot_ambig = 0
                cur_nt_ambig = 0
                if seq_id in seen_ids:
                    dup_ids.append(seq_id)
                seen_ids.add(seq_id)
                if _has_unsafe_chars(seq_id):
                    unsafe_ids += 1
                cur_len = 0
                in_seq = True
            else:
                if not in_seq:
                    fmt = detect_non_fasta_format(s)
                    if fmt is not None:
                        raise ValueError(
                            f"Detected {fmt} format in {fasta_path.name}; SuperPhylo requires FASTA input "
                            "(headers starting with '>'). Please convert to FASTA first."
                        )
                    raise ValueError(f"Sequence data before FASTA header in {fasta_path}")
                s = "".join(s.split())
                if "*" not in s and trailing_stars == 0:
                    has_residue |= bool(s.strip("-."))
                    upper = s.upper()
                    digest.update(upper.encode("utf-8"))
                    cur_len += len(upper)
                    for ch in upper:
                        if ch in PROTEIN_AMBIG_CHARS:
                            cur_prot_ambig += 1
                        if ch in NT_AMBIG_CHARS:
                            cur_nt_ambig += 1
                    if alphabet == "auto":
                        counts.update(upper)
                else:
                    stripped_end = s.rstrip("*")
                    end_stars = len(s) - len(stripped_end)
                    if stripped_end:
                        if trailing_stars:
                            internal_stars += trailing_stars
                            digest.update(b"*" * trailing_stars)
                            cur_len += trailing_stars
                            trailing_stars = 0
                        internal_stars += stripped_end.count("*")
                        has_residue |= bool(stripped_end.strip("-.*"))
                        upper = stripped_end.upper()
                        digest.update(upper.encode("utf-8"))
                        cur_len += len(upper)
                        for ch in upper:
                            if ch in PROTEIN_AMBIG_CHARS:
                                cur_prot_ambig += 1
                            if ch in NT_AMBIG_CHARS:
                                cur_nt_ambig += 1
                        if alphabet == "auto":
                            counts.update(upper)
                    trailing_stars += end_stars
    if in_seq:
        finish_record()

    if dup_ids:
        raise ValueError("Duplicate FASTA sequence IDs: " + ", ".join(sorted(set(dup_ids))))
    if not lengths:
        raise ValueError(f"Input FASTA contains 0 sequences: {fasta_path}")
    if len(sequence_hashes) < 4:
        raise ValueError(f"At least 4 unique sequences are required for tree inference, found {len(sequence_hashes)}")
    if unsafe_ids and sanitize_ids == "never":
        raise ValueError("Unsafe Newick IDs in FASTA. Use --sanitize-ids auto or always.")

    resolved_alphabet = infer_alphabet(counts) if alphabet == "auto" else alphabet
    strip_trailing_stops = resolved_alphabet == "protein" and n_trailing_stop_seqs > 0
    is_compressed = fasta_path.suffix.lower() in (".gz", ".zst")
    do_sanitize = (
        sanitize_ids == "always"
        or (sanitize_ids == "auto" and unsafe_ids > 0)
    )
    need_rewrite = is_compressed or do_sanitize or dedup or strip_trailing_stops

    effective_fasta = fasta_path
    n_dedup_dropped = 0
    wrote_id_map = False
    wrote_dedup_map = False
    id_rows: List[Tuple[str, str]] = []

    if need_rewrite:
        tmp_suffix = f".tmp.{os.getpid()}.{threading.get_ident()}"
        tmp_fa = clean_fa.with_suffix(".fa" + tmp_suffix)
        dedup_rows: List[Tuple[str, str]] = []
        seen_seq_hash: Dict[str, str] = {}
        rec_idx = 0

        def emit_record(raw_id: str, seq_chunks: List[str], fout) -> None:
            nonlocal rec_idx, n_dedup_dropped
            seq_str = "".join(seq_chunks)
            if strip_trailing_stops:
                seq_str = seq_str.rstrip("*")
            seq_norm = seq_str.upper()
            if dedup:
                h = hashlib.sha256(seq_norm.encode("utf-8")).hexdigest()
                rep_id = seen_seq_hash.get(h)
                if rep_id is not None:
                    n_dedup_dropped += 1
                    dedup_rows.append((rep_id, raw_id))
                    return
            rec_idx += 1
            clean_id = f"SP{rec_idx:07d}" if do_sanitize else raw_id
            if dedup:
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
                    chunks.append("".join(s.split()))
            if cur_id is not None:
                emit_record(cur_id, chunks, fout)
        if rec_idx < 4:
            raise ValueError(f"At least 4 representatives are required after deduplication, found {rec_idx}")
        tmp_fa.replace(clean_fa)

        if do_sanitize:
            tmp_map = id_map_tsv.with_suffix(".tsv" + tmp_suffix)
            with tmp_map.open("w", encoding="utf-8") as fm:
                fm.write("clean_id\torig_id\n")
                for cid, oid in id_rows:
                    fm.write(f"{cid}\t{oid}\n")
            tmp_map.replace(id_map_tsv)
            wrote_id_map = True

        if dedup:
            tmp_dm = dedup_map_tsv.with_suffix(".tsv" + tmp_suffix)
            with tmp_dm.open("w", encoding="utf-8") as fd:
                fd.write("representative_id\tmember_orig_id\n")
                for rep, mem in dedup_rows:
                    fd.write(f"{rep}\t{mem}\n")
            tmp_dm.replace(dedup_map_tsv)
            wrote_dedup_map = True
        effective_fasta = clean_fa

    # Write per-sequence QC stats (for rogue-taxon fragment/ambiguity cross-attribution)
    med_len = statistics.median(lengths) or 1.0
    orig_to_clean = {oid: cid for cid, oid in id_rows} if wrote_id_map else {}
    n_short_fragments = 0
    n_high_ambig_seqs = 0
    tmp_stats = seq_stats_tsv.with_suffix(f".tsv.tmp.{os.getpid()}.{threading.get_ident()}")
    with tmp_stats.open("w", encoding="utf-8", newline="") as fs:
        sw = csv.writer(fs, delimiter="\t", lineterminator="\n")
        sw.writerow(["orig_id", "clean_id", "length", "rel_median_len", "ambig_frac",
                     "is_short_fragment", "has_internal_stop"])
        for oid, slen, pa, na, stop in seq_meta:
            amb = na if resolved_alphabet == "nucleotide" else pa
            amb_frac = amb / max(1, slen)
            rel_len = slen / med_len
            is_short = rel_len < SHORT_FRAGMENT_RATIO
            if is_short:
                n_short_fragments += 1
            if amb_frac >= HIGH_AMBIG_FRAC:
                n_high_ambig_seqs += 1
            sw.writerow([
                oid,
                orig_to_clean.get(oid, oid),
                slen,
                f"{rel_len:.4f}",
                f"{amb_frac:.4f}",
                1 if is_short else 0,
                1 if stop else 0,
            ])
    tmp_stats.replace(seq_stats_tsv)

    summary = {
        "input_fasta": str(fasta_path),
        "effective_fasta": str(effective_fasta),
        "n_sequences": len(lengths),
        "n_unique_ids": len(seen_ids),
        "n_unique_sequences": len(sequence_hashes),
        "n_duplicate_ids": len(dup_ids),
        "n_unsafe_newick_ids": unsafe_ids,
        "sanitized_ids": bool(do_sanitize),
        "id_map_tsv": str(id_map_tsv) if wrote_id_map else None,
        "dedup_enabled": bool(dedup),
        "n_dedup_dropped": n_dedup_dropped,
        "dedup_map_tsv": str(dedup_map_tsv) if wrote_dedup_map else None,
        "seq_stats_tsv": str(seq_stats_tsv),
        "n_trailing_stops_stripped": n_trailing_stop_seqs if strip_trailing_stops else 0,
        "n_internal_stops": n_internal_stop_seqs,
        "n_short_fragments": n_short_fragments,
        "n_high_ambig_seqs": n_high_ambig_seqs,
        "alphabet": resolved_alphabet,
        "min_len": min(lengths),
        "median_len": med_len,
        "mean_len": round(statistics.mean(lengths), 2),
        "max_len": max(lengths),
    }
    write_json_atomic(qc_json, summary)
    outputs = [qc_json, seq_stats_tsv]
    if need_rewrite:
        outputs.append(clean_fa)
    if wrote_id_map:
        outputs.append(id_map_tsv)
    if wrote_dedup_map:
        outputs.append(dedup_map_tsv)
    save_checkpoint(checkpoint, spec, outputs)
    return summary
