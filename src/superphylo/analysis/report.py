"""Structured TSV/JSON summary reporting utilities."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Dict, Iterable, List


def write_tsv(path: Path, rows: Iterable[Dict], fieldnames: List[str]) -> None:
    """Write a clean tab-separated table with explicit column order."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
