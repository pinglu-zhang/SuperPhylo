"""Stage 3: MSA gap-column filtering / trimming (`gap90` default)."""

from __future__ import annotations

from pathlib import Path
from typing import List

from .config import RunConfig


def trim_alignment_gap(in_afa: Path, out_afa: Path, max_gap_fraction: float = 0.90) -> int:
    """Filter alignment columns whose gap fraction exceeds `max_gap_fraction`."""
    headers: List[str] = []
    seqs: List[str] = []
    buf: List[str] = []
    with in_afa.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if headers:
                    seqs.append("".join(buf))
                headers.append(s)
                buf = []
            else:
                buf.append(s)
        if headers:
            seqs.append("".join(buf))

    n = len(seqs)
    if n == 0:
        return 0
    ncols = len(seqs[0])
    max_gaps = int(n * max_gap_fraction)
    gap_counts = [0] * ncols
    for seq in seqs:
        for i, ch in enumerate(seq):
            if ch in "-.":
                gap_counts[i] += 1
    keep = [i for i, g in enumerate(gap_counts) if g <= max_gaps]

    out_afa.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_afa.with_suffix(out_afa.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8") as fout:
        for hdr, seq in zip(headers, seqs):
            fout.write(hdr + "\n")
            fout.write("".join(seq[i] for i in keep) + "\n")
    tmp.replace(out_afa)
    return len(keep)


def run_msa_trimming(msa_files: List[Path], out_dir: Path, cfg: RunConfig) -> List[Path]:
    """Trim all replicate alignments (skips already-trimmed outputs)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    trimmed: List[Path] = []
    for msa in msa_files:
        out_p = out_dir / msa.name
        if not out_p.is_file() or out_p.stat().st_size == 0:
            trim_alignment_gap(msa, out_p, max_gap_fraction=cfg.max_gap_fraction)
        trimmed.append(out_p)
    return trimmed
