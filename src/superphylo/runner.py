"""Subprocess execution, compressed I/O, /dev/shm staging, and atomic checkpointing."""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import shutil
import subprocess
import tempfile
import time
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterator, List, Optional, TextIO


@dataclass
class CommandResult:
    returncode: int
    wall_seconds: float
    stdout: str
    stderr: str


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def run_command(
    cmd: List[str],
    *,
    env: Optional[Dict[str, str]] = None,
    cwd: Optional[Path] = None,
    check: bool = True,
) -> CommandResult:
    t0 = time.monotonic()
    proc = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        env=env,
        cwd=str(cwd) if cwd else None,
        check=check,
    )
    return CommandResult(
        returncode=proc.returncode,
        wall_seconds=time.monotonic() - t0,
        stdout=proc.stdout,
        stderr=proc.stderr,
    )


def write_json_atomic(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    tmp.replace(path)


@contextmanager
def open_text_stream(path: Path, zstd_bin: Optional[Path] = None) -> Iterator[TextIO]:
    """Stream-read plain text, .gz, or .zst files without loading them into memory."""
    suffix = path.suffix.lower()
    if suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            yield fh
        return
    if suffix == ".zst":
        zbin = str(zstd_bin) if zstd_bin else shutil.which("zstd")
        if not zbin:
            raise FileNotFoundError(
                f"Cannot read compressed file '{path}': `zstd` executable not found on PATH."
            )
        proc = subprocess.Popen(
            [zbin, "-dc", str(path)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
        assert proc.stdout is not None
        try:
            yield proc.stdout
        finally:
            proc.stdout.close()
            stderr_txt = proc.stderr.read() if proc.stderr else ""
            if proc.stderr:
                proc.stderr.close()
            rc = proc.wait()
            if rc != 0:
                raise RuntimeError(f"zstd decompression failed for {path} (rc={rc}): {stderr_txt.strip()}")
        return
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        yield fh


def _pick_stage_parent(fallback_dir: Path, estimated_bytes: int, use_shm: bool) -> Path:
    """Use /dev/shm when requested and safely sized; otherwise fall back to disk."""
    if use_shm and os.name == "posix":
        shm = Path("/dev/shm")
        if shm.is_dir() and os.access(shm, os.W_OK):
            try:
                free_bytes = shutil.disk_usage(shm).free
                need = max(512 * 1024 * 1024, estimated_bytes + 256 * 1024 * 1024)
                if free_bytes >= need:
                    return shm
            except OSError:
                pass
    fallback_dir.mkdir(parents=True, exist_ok=True)
    return fallback_dir


@contextmanager
def stage_uncompressed_file(
    src: Path,
    fallback_dir: Path,
    *,
    zstd_bin: Optional[Path] = None,
    use_shm: bool = True,
) -> Iterator[Path]:
    """Yield an uncompressed path for `src`, staging `.gz`/`.zst` to `/dev/shm` or `fallback_dir`."""
    suffix = src.suffix.lower()
    if suffix not in (".gz", ".zst"):
        yield src
        return

    est_bytes = src.stat().st_size * 8
    parent = _pick_stage_parent(fallback_dir, est_bytes, use_shm=use_shm)
    tmp_dir = Path(tempfile.mkdtemp(prefix="superphylo_stage_", dir=str(parent)))
    out_name = src.stem if src.stem else "staged.fa"
    dst = tmp_dir / out_name
    try:
        if suffix == ".gz":
            with gzip.open(src, "rb") as fin, dst.open("wb") as fout:
                shutil.copyfileobj(fin, fout, length=1 << 20)
        else:
            zbin = str(zstd_bin) if zstd_bin else shutil.which("zstd")
            if not zbin:
                raise FileNotFoundError(
                    f"Cannot stage '{src}': `zstd` executable not found on PATH."
                )
            run_command([zbin, "-dc", "-f", str(src), "-o", str(dst)], check=True)
        yield dst
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)
