# SPDX-License-Identifier: GPL-3.0-or-later
"""Subprocess execution, progress logging, compressed I/O, /dev/shm staging, and atomic checkpoints."""

from __future__ import annotations

import errno
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import threading
from contextlib import contextmanager
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import BinaryIO, Dict, Iterator, List, Optional, TextIO

from . import __version__


@dataclass
class CommandResult:
    returncode: int
    wall_seconds: float
    stdout: str
    stderr: str


def log_progress(message: str, *, quiet: bool = False) -> None:
    """Emit structured progress message to stderr without polluting JSON stdout."""
    if not quiet:
        sys.stderr.write(f"[SuperPhylo] {message}\n")
        sys.stderr.flush()


def log_warning(message: str, *, quiet: bool = False) -> None:
    if not quiet:
        print(f"superphylo: warning: {message}", file=sys.stderr, flush=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def read_json(path: Path) -> Dict:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except (OSError, ValueError):
        return {}


def file_record(path: Path) -> Dict:
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f"Missing or empty file: {path}")
    return {"path": str(path.resolve()), "size": path.stat().st_size, "sha256": sha256_file(path)}


@lru_cache(maxsize=32)
def _binary_record(path: Path, identity: tuple) -> Dict:
    return file_record(path)


def engine_record(binary: Optional[Path], version: Optional[str] = None) -> Dict:
    if binary is None:
        return {"engine": "python", "version": __version__}
    path = binary.resolve()
    st = path.stat()
    identity = (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)
    return {**_binary_record(path, identity), "version": version or __version__}


def stage_spec(stage: str, inputs: List[Dict], engine: Dict, **params) -> Dict:
    return {"stage": stage, "superphylo": __version__, "inputs": inputs,
            "engine": engine, "parameters": params}


def fingerprint(data: Dict) -> str:
    encoded = json.dumps(data, ensure_ascii=True, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(encoded.encode()).hexdigest()


def save_checkpoint(path: Path, spec: Dict, outputs: List[Path], **metadata) -> Dict:
    record = {"spec": spec, "outputs": [file_record(p) for p in outputs]}
    record["fingerprint"] = fingerprint(record)
    write_json_atomic(path, {**metadata, **record})
    return record


def load_checkpoint(path: Path, spec: Dict, outputs: List[Path], *, allow_removed=False) -> Dict:
    """A removed intermediate can only supply provenance for checking its descendants."""
    data = read_json(path)
    saved = data.get("outputs")
    if data.get("spec") != spec or not isinstance(saved, list) or len(saved) != len(outputs):
        return {}
    if data.get("fingerprint") != fingerprint({"spec": spec, "outputs": saved}):
        return {}
    try:
        for dest, expected in zip(outputs, saved):
            if allow_removed and not dest.exists() and expected["path"] == str(dest.resolve()):
                continue
            if file_record(dest) != expected:
                return {}
    except (KeyError, TypeError, ValueError, OSError):
        return {}
    return data


def stage_input(path: Path, parent: Optional[Path] = None) -> Dict:
    record = file_record(path)
    if parent is not None:
        checkpoint = read_json(parent)
        if not checkpoint.get("outputs") or checkpoint["outputs"][0] != record:
            raise RuntimeError(f"Stage output changed before use: {path}")
        record["upstream"] = checkpoint["fingerprint"]
    return record


def recorded_input(checkpoint: Dict) -> Dict:
    return {**checkpoint["outputs"][0], "upstream": checkpoint["fingerprint"]}


def _tail(stream: BinaryIO, start: int = 0, limit: int = 16384) -> str:
    end = stream.seek(0, os.SEEK_END)
    stream.seek(max(start, end - limit))
    return stream.read(limit).decode("utf-8", errors="replace")


def parse_native_json(stdout: str) -> Dict:
    """Require exactly one JSON object from a native command."""
    try:
        data = json.loads(stdout.strip())
    except ValueError as exc:
        raise ValueError(f"Invalid native JSON output: {exc}") from exc
    if not isinstance(data, dict):
        raise ValueError("Expected one JSON object from the native command")
    return data


def _heartbeat_interval(explicit: Optional[float]) -> float:
    if explicit is not None:
        return max(0.0, float(explicit))
    raw = os.environ.get("SUPERPHYLO_HEARTBEAT_S", "60")
    try:
        return max(0.0, float(raw))
    except ValueError:
        return 60.0


def run_command(
    cmd: List[str],
    *,
    env: Optional[Dict[str, str]] = None,
    cwd: Optional[Path] = None,
    check: bool = True,
    log_file: Optional[Path] = None,
    label: Optional[str] = None,
    quiet: bool = False,
    heartbeat_seconds: Optional[float] = None,
) -> CommandResult:
    """Return native JSON in full. Logged engines return only bounded output tails."""
    t0 = time.monotonic()
    if log_file is None:
        proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8",
                              errors="replace", env=env, cwd=cwd, check=False)
        returncode = proc.returncode
        stdout, stderr = proc.stdout, proc.stderr
    else:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        hb = 0.0 if quiet else _heartbeat_interval(heartbeat_seconds)
        with log_file.open("w+b", buffering=0) as log, tempfile.TemporaryFile() as out:
            log.write(f"$ {' '.join(cmd)}\n--- STDERR ---\n".encode())
            start = log.tell()
            try:
                child = subprocess.Popen(cmd, stdout=out, stderr=log, env=env, cwd=cwd)
            except OSError as exc:
                raise RuntimeError(f"Cannot start {cmd[0]} (log: {log_file}): {exc}") from exc
            try:
                if hb > 0:
                    while True:
                        try:
                            returncode = child.wait(timeout=hb)
                            break
                        except subprocess.TimeoutExpired:
                            elapsed = int(time.monotonic() - t0)
                            tag = label or Path(cmd[0]).name
                            log_progress(
                                f"Still running {tag} ({elapsed}s elapsed; live log: {log_file})",
                                quiet=quiet,
                            )
                else:
                    returncode = child.wait()
            except BaseException:
                if child.poll() is None:
                    child.terminate()
                    try:
                        child.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        child.kill()
                        child.wait()
                raise
            stderr = _tail(log, start)
            stdout = _tail(out)
            if out.tell():
                log.write(b"\n--- STDOUT ---\n")
                out.seek(0)
                shutil.copyfileobj(out, log, length=1 << 20)
            log.write(f"\nexit_code={returncode} wall_seconds={time.monotonic()-t0:.3f}\n".encode())

    if check and returncode:
        note = f" (full log: {log_file})" if log_file is not None else ""
        message = f"{cmd[0]} exited with code {returncode}{note}"
        for stream_name, output in (("stderr", stderr), ("stdout", stdout)):
            tail = "\n".join(output[-16384:].strip().splitlines()[-25:])
            if tail:
                message += f"\n--- {stream_name} tail ---\n{tail}"
        raise RuntimeError(message)
    return CommandResult(returncode, time.monotonic() - t0, stdout, stderr)


def write_json_atomic(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(f"{path.suffix}.tmp.{os.getpid()}.{threading.get_ident()}")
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
        # Keep decoder diagnostics off the pipe so a verbose decoder cannot block.
        with tempfile.TemporaryFile() as errors:
            proc = subprocess.Popen([zbin, "-dc", str(path)], stdout=subprocess.PIPE,
                                    stderr=errors, text=True, encoding="utf-8", errors="replace")
            assert proc.stdout is not None
            complete = False
            try:
                yield proc.stdout
                # A prefix reader may have stopped inside a frame. Probe one character
                # before closing instead of draining gigabytes to validate a sample.
                complete = not proc.stdout.closed and not proc.stdout.read(1)
            finally:
                proc.stdout.close()
                if not complete and proc.poll() is None:
                    proc.terminate()
                rc = proc.wait()
            if complete and rc:
                raise RuntimeError(f"zstd decompression failed for {path} (rc={rc}): {_tail(errors).strip()}")
        return
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        yield fh


_stage_lock = threading.Lock()
_reserved_bytes = 0


@contextmanager
def _stage_parent(fallback: Path, estimate: int, use_shm: bool, quiet: bool) -> Iterator[Path]:
    """Reserve estimated space across concurrent workers in this process."""
    global _reserved_bytes
    shm = Path("/dev/shm")
    reserved = False
    reason = "disabled" if not use_shm else "unavailable"
    if use_shm and os.name == "posix" and shm.is_dir() and os.access(shm, os.W_OK):
        with _stage_lock:
            try:
                free = shutil.disk_usage(shm).free
                reason = f"free={free} reserved={_reserved_bytes}"
                if free - _reserved_bytes >= max(512 << 20, estimate + (256 << 20)):
                    _reserved_bytes += estimate
                    reserved = True
            except OSError as exc:
                reason = str(exc)
    try:
        if not reserved:
            fallback.mkdir(parents=True, exist_ok=True)
        parent = shm if reserved else fallback
        log_progress(f"Staging in {parent} (estimated bytes={estimate}, shm {reason})", quiet=quiet)
        yield parent
    finally:
        if reserved:
            with _stage_lock:
                _reserved_bytes -= estimate


@contextmanager
def stage_uncompressed_file(
    src: Path,
    fallback_dir: Path,
    *,
    zstd_bin: Optional[Path] = None,
    use_shm: bool = True,
    quiet: bool = False,
) -> Iterator[Path]:
    """Stage compressed input and report storage errors separately from engine errors."""
    suffix = src.suffix.lower()
    if suffix not in (".gz", ".zst"):
        yield src
        return

    with _stage_parent(fallback_dir, src.stat().st_size * 8, use_shm, quiet) as parent:
        tmp_dir = None
        try:
            try:
                tmp_dir = Path(tempfile.mkdtemp(prefix="superphylo_stage_", dir=parent))
                dst = tmp_dir / (src.stem or "staged.fa")
                if suffix == ".gz":
                    with gzip.open(src, "rb") as fin, dst.open("wb") as fout:
                        shutil.copyfileobj(fin, fout, length=1 << 20)
                else:
                    zbin = str(zstd_bin) if zstd_bin else shutil.which("zstd")
                    if not zbin:
                        raise FileNotFoundError(f"Cannot stage {src}. Install zstd or set SUPERPHYLO_ZSTD.")
                    run_command([zbin, "-d", "-f", str(src), "-o", str(dst)])
                size = dst.stat().st_size
                if not size:
                    raise ValueError(f"Compressed input is empty: {src}")
                log_progress(f"Staged {src.name} ({size} bytes)", quiet=quiet)
            except (OSError, RuntimeError) as exc:
                if getattr(exc, "errno", None) == errno.ENOSPC or "no space left" in str(exc).lower():
                    raise RuntimeError(f"Insufficient space staging {src} in {parent}. "
                                       "Free space, reduce concurrency or retry with --no-shm.") from exc
                raise
            yield dst
        finally:
            if tmp_dir:
                try:
                    shutil.rmtree(tmp_dir)
                except OSError as exc:
                    log_warning(f"could not remove staging directory {tmp_dir}: {exc}")
