"""Stage 1: Input FASTA quality control, alphabet detection, and sequence statistics."""

from __future__ import annotations

import statistics
from pathlib import Path
from typing import Dict, List

from .runner import write_json_atomic

NT_CHARS = set("ACGTUNacgtun")


def run_input_qc(fasta_path: Path, out_dir: Path) -> Dict:
    """Compute sequence count, length distribution, duplicate IDs, and alphabet summary."""
    lengths: List[int] = []
    seen_ids = set()
    dup_ids: List[str] = []
    nt_only = True
    cur_len = 0
    in_seq = False

    with fasta_path.open("r", encoding="utf-8", errors="replace") as f:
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
                cur_len = 0
                in_seq = True
            else:
                cur_len += len(s)
                if nt_only and any(ch not in NT_CHARS for ch in s if ch.isalpha()):
                    nt_only = False
    if in_seq:
        lengths.append(cur_len)

    summary = {
        "input_fasta": str(fasta_path),
        "n_sequences": len(lengths),
        "n_unique_ids": len(seen_ids),
        "n_duplicate_ids": len(dup_ids),
        "alphabet": "nucleotide" if (lengths and nt_only) else "protein",
        "min_len": min(lengths) if lengths else 0,
        "median_len": statistics.median(lengths) if lengths else 0,
        "mean_len": round(statistics.mean(lengths), 2) if lengths else 0.0,
        "max_len": max(lengths) if lengths else 0,
    }
    write_json_atomic(out_dir / "input_qc.json", summary)
    return summary
