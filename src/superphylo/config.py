# SPDX-License-Identifier: GPL-3.0-or-later
"""Configuration models and external tool discovery for SuperPhylo."""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

from . import __version__
from .runner import engine_record


REPO_ROOT = Path(__file__).resolve().parents[2]


def _is_windows() -> bool:
    return os.name == "nt"

PRESETS = {
    "fast": {"replicates": 9, "refit_branch_lengths": False},
    "balanced": {"replicates": 25, "refit_branch_lengths": False},
    "accurate": {"replicates": 25, "refit_branch_lengths": True},
}


@dataclass(frozen=True)
class ReplicateSpec:
    name: str
    perm: str = "none"
    perturb: int = 0


def stratified_replicates(count: int = 25) -> List[ReplicateSpec]:
    """Generate stratified SuperMUSCLE perturbation replicate specifications."""
    if count < 1:
        raise ValueError("-k/--replicates must be at least 1")
    order = [ReplicateSpec("none_0", "none", 0)]
    for perm in ("none", "abc", "acb", "bca"):
        for seed in range(1, 7):
            order.append(ReplicateSpec(f"{perm}_{seed}", perm, seed))
    if count <= len(order):
        return order[:count]
    extra = list(order)
    seed = 7
    while len(extra) < count:
        for perm in ("none", "abc", "acb", "bca"):
            if len(extra) >= count:
                break
            extra.append(ReplicateSpec(f"{perm}_{seed}", perm, seed))
        seed += 1
    return extra


def available_cpu_count() -> int:
    """Return CPU cores available to this process under Linux cgroups/taskset and SLURM."""
    count: Optional[int] = None
    if hasattr(os, "sched_getaffinity"):
        try:
            aff = len(os.sched_getaffinity(0))
            if aff > 0:
                count = aff
        except OSError:
            pass
    if count is None:
        count = os.cpu_count() or 1
    slurm = os.environ.get("SLURM_CPUS_PER_TASK")
    if slurm:
        try:
            slurm_n = int(slurm.strip())
            if slurm_n > 0:
                count = min(count, slurm_n)
        except ValueError:
            pass
    return max(1, count)


def select_replicates(items: List, spec: str, name_fn) -> List:
    """Select a subset of replicates by 0-based index, inclusive range (e.g. '0-3'), or exact name."""
    if not spec or not spec.strip():
        raise ValueError("--replicate requires a 0-based index, range (e.g. 0-3), or replicate name")
    by_name = {name_fn(item): idx for idx, item in enumerate(items)}
    chosen = set()
    for raw_tok in spec.split(","):
        tok = raw_tok.strip()
        if not tok:
            raise ValueError(f"Empty token in --replicate={spec!r}")
        if re.fullmatch(r"\d+", tok):
            idx = int(tok)
            if not 0 <= idx < len(items):
                raise ValueError(f"Replicate index {idx} out of range [0, {len(items) - 1}]")
            chosen.add(idx)
        elif re.fullmatch(r"\d+-\d+", tok):
            a_s, b_s = tok.split("-", 1)
            a, b = int(a_s), int(b_s)
            if a > b or not (0 <= a and b < len(items)):
                raise ValueError(f"Replicate range '{tok}' out of range [0, {len(items) - 1}]")
            chosen.update(range(a, b + 1))
        elif tok in by_name:
            chosen.add(by_name[tok])
        else:
            sample = ", ".join(list(by_name.keys())[:5])
            raise ValueError(f"Unknown replicate '{tok}' in --replicate (available e.g. 0..{len(items) - 1}, {sample})")
    return [items[i] for i in sorted(chosen)]


def parse_gpu_ids(gpus: Optional[str]) -> List[str]:
    """Parse a comma-separated GPU ID string (e.g. '0,1,2') into clean IDs."""
    if gpus is None:
        return []
    ids = [token.strip() for token in gpus.split(",")]
    if any(not re.fullmatch(r"0|[1-9][0-9]*", token) for token in ids):
        raise ValueError("--gpus requires comma-separated non-negative integer IDs, e.g. 0,1")
    if len(ids) != len(set(ids)):
        raise ValueError("--gpus contains duplicate device IDs")
    return ids


def available_gpu_ids() -> List[str]:
    """Return visible NVIDIA GPU indices reported by nvidia-smi (empty if disabled or absent)."""
    visible = os.environ.get("CUDA_VISIBLE_DEVICES")
    if visible is not None and visible.strip() in ("", "-1", "NoDevFiles"):
        return []
    if not shutil.which("nvidia-smi"):
        return []
    try:
        out = subprocess.check_output(
            ["nvidia-smi", "--query-gpu=index", "--format=csv,noheader"],
            text=True,
            stderr=subprocess.DEVNULL,
            timeout=5,
        )
        return [line.strip() for line in out.splitlines() if line.strip()]
    except Exception:
        return []


def has_cuda_hardware() -> bool:
    """Detect whether at least one visible NVIDIA GPU is available."""
    return bool(available_gpu_ids())


@dataclass
class ToolPaths:
    supermuscle: Optional[Path] = None
    superfasttree: Optional[Path] = None
    veryfasttree: Optional[Path] = None
    supermre: Optional[Path] = None
    superphylo_diag: Optional[Path] = None
    zstd: Optional[Path] = None
    errors: Dict[str, str] = field(default_factory=dict)
    _probes: Dict = field(default_factory=dict, init=False, repr=False)

    def inspect_paths(self) -> Dict:
        """Check discovery and file permissions without starting any programs."""
        probes = {}
        for name, path in self.as_dict().items():
            executable = bool(path and Path(path).is_file() and os.access(path, os.X_OK))
            probes[name] = {"path": path, "executable": executable, "version": None, "gpu": None}
            if not executable:
                probes[name]["error"] = self.errors.get(name, f"{name} is missing or not executable")
        return probes

    def probe(self, name: str) -> Dict:
        """Check the actual executable. CPU builds can mention CUDA in their help."""
        path = getattr(self, name)
        info = {"path": str(path) if path else None, "ok": False, "gpu": False, "version": None}
        if not path or not path.is_file() or not os.access(path, os.X_OK):
            return {**info, "error": self.errors.get(name, f"{name} is missing or not executable")}
        try:
            identity = engine_record(path)
        except (OSError, ValueError) as exc:
            return {**info, "error": str(exc)}
        previous = self._probes.get(name)
        if previous and previous[0] == identity:
            return previous[1]

        def banner(flag: str) -> str:
            try:
                result = subprocess.run([str(path.resolve()), flag], timeout=4, stdin=subprocess.DEVNULL,
                                        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                        text=True, errors="replace", check=False)
                return result.stdout.strip() if result.returncode == 0 else ""
            except (OSError, subprocess.TimeoutExpired):
                return ""

        version = banner("--version") or banner("-version")
        help_text = banner("-h") if name == "supermuscle" or not version else ""
        text = version or help_text
        expected = {"superphylo_diag": "superphylo-diag", "zstd": "Zstandard"}.get(name, name)
        match = re.search(r"(?im)^\s*" + re.escape(expected) + r"\b[^\n]*?\bv?(\d+\.\d+(?:\.\d+)?)", text)
        if name == "zstd":
            match = re.search(r"(?i)(?:zstd|zstandard).*?v?(\d+\.\d+(?:\.\d+)?)", text)
        if match:
            info.update(ok=True, version=match.group(1), banner=match.group(0).strip())
            if name in {"supermre", "superphylo_diag"} and match.group(1) != __version__:
                info.update(ok=False, error=f"{path} is version {match.group(1)}. Rebuild for SuperPhylo {__version__}.")
            if name == "supermuscle":
                info["gpu"] = bool(re.search(r"(?<!\w)-gpu\b", help_text) and
                                   not re.search(r"CPU_ONLY|CPU[- ]only build|CUDA (?:is )?not enabled", version + help_text, re.I))
            elif name == "superfasttree":
                info["gpu"] = bool(re.search(r"\bCUDA\b", version, re.I) and
                                   not re.search(r"CPU_ONLY|no CUDA|without CUDA", version, re.I))
        else:
            info["error"] = f"Expected {expected} at {path}, got {text[:120] or 'no valid version response'}"
        self._probes[name] = (identity, info)
        return info

    def require(self, name: str, gpu: bool = False) -> Path:
        info = self.probe(name)
        if not info["ok"]:
            raise RuntimeError(info["error"] + ". Check PATH or the SUPERPHYLO_* override.")
        if gpu and not info["gpu"]:
            raise RuntimeError(f"{name} at {info['path']} lacks CUDA support. Install a GPU build or use --device cpu without --gpus.")
        return getattr(self, name).resolve()

    def identity(self, name: str) -> Dict:
        binary = self.require(name)
        return engine_record(binary, self._probes[name][1]["version"])

    @classmethod
    def discover(cls) -> "ToolPaths":
        errors = {}

        bin_dir = REPO_ROOT / "bin"
        is_win = _is_windows()
        exe_dir = Path(sys.executable).resolve().parent if sys.executable else None
        exe_dirs: List[Path] = []
        if exe_dir is not None:
            exe_dirs.append(exe_dir)
            if is_win:
                for extra in (exe_dir / "Library" / "bin", exe_dir / "Scripts", exe_dir.parent / "Library" / "bin"):
                    if extra not in exe_dirs:
                        exe_dirs.append(extra)

        def find_one(env_var: str, candidates: List[str], local_paths: List[Path]) -> Optional[Path]:
            env_val = os.environ.get(env_var)
            if env_val is not None:
                path = Path(env_val).expanduser()
                if path.is_file() and os.access(path, os.X_OK):
                    return path.resolve()
                name = env_var.removeprefix("SUPERPHYLO_").lower()
                errors["superphylo_diag" if name == "diag" else name] = (
                    f"{env_var}={env_val!r} is missing or not executable"
                )
                return None
            for p in local_paths:
                if p.is_file() and os.access(p, os.X_OK):
                    return p.resolve()
            if exe_dirs:
                exts = ("", ".exe") if is_win else ("",)
                for search_dir in exe_dirs:
                    for name in candidates:
                        for ext in exts:
                            sib = search_dir / (name + ext)
                            if sib.is_file() and os.access(sib, os.X_OK):
                                return sib.resolve()
            for name in candidates:
                hit = shutil.which(name)
                if hit:
                    return Path(hit)
            return None

        exe_suffixes = ("", ".exe") if is_win else ("",)
        return cls(
            supermuscle=find_one(
                "SUPERPHYLO_SUPERMUSCLE",
                ["supermuscle", "muscle"],
                [
                    REPO_ROOT.parent / "muscle" / "bin" / (name + ext)
                    for name in ("supermuscle", "muscle")
                    for ext in exe_suffixes
                ],
            ),
            # Prefer the public command. Older checkouts may still use a mixed-case path.
            superfasttree=find_one(
                "SUPERPHYLO_SUPERFASTTREE",
                ["superfasttree", "superFastTree"],
                [
                    REPO_ROOT.parent / d / b / (exe + ext)
                    for d in ("SuperFastTree", "superFastTree")
                    for b in ("build-cpu", "build-cuda", "build", "build/Release")
                    for exe in ("superfasttree", "superFastTree")
                    for ext in exe_suffixes
                ],
            ),
            veryfasttree=find_one(
                "SUPERPHYLO_VERYFASTTREE",
                ["VeryFastTree", "veryfasttree"],
                [],
            ),
            supermre=find_one(
                "SUPERPHYLO_SUPERMRE",
                ["supermre"],
                [bin_dir / "supermre", bin_dir / "supermre.exe"],
            ),
            superphylo_diag=find_one(
                "SUPERPHYLO_DIAG",
                ["superphylo-diag"],
                [bin_dir / "superphylo-diag", bin_dir / "superphylo-diag.exe"],
            ),
            zstd=find_one("SUPERPHYLO_ZSTD", ["zstd"], []),
            errors=errors,
        )

    def as_dict(self) -> Dict[str, Optional[str]]:
        return {
            "supermuscle": str(self.supermuscle) if self.supermuscle else None,
            "superfasttree": str(self.superfasttree) if self.superfasttree else None,
            "veryfasttree": str(self.veryfasttree) if self.veryfasttree else None,
            "supermre": str(self.supermre) if self.supermre else None,
            "superphylo_diag": str(self.superphylo_diag) if self.superphylo_diag else None,
            "zstd": str(self.zstd) if self.zstd else None,
        }


@dataclass
class RunConfig:
    output_dir: Path
    input_fasta: Optional[Path] = None
    msa_inputs: Optional[List[Path]] = None
    replicates: int = 25
    until: str = "analyze"
    msa_mode: str = "super5"
    alphabet: str = "auto"
    requested_device: Optional[str] = None
    max_gap_fraction: float = 0.90
    sanitize_ids: str = "auto"  # "auto" | "always" | "never"
    dedup: bool = False
    restore_duplicates: bool = False
    root_method: str = "none"  # "none" | "midpoint" | "minvar" | "outgroup" | "outgroup-tolerant"
    outgroup: Optional[List[str]] = None
    tree_engine: str = "superfasttree"
    tree_model: str = "auto"  # "auto" (lg for protein, gtr for nt) or explicit model
    tree_gamma: bool = True
    double_precision: bool = True
    tree_ext: str = "AUTO"
    gpus: Optional[str] = None
    threads: int = 16
    workers: int = 1
    use_shm: bool = True
    strict_binary: bool = False
    collapse_exact: int = 1
    collapse_proj: float = 0.20
    refit_branch_lengths: bool = False
    taxonomy_path: Optional[Path] = None
    export_itol: bool = False
    export_dual_support: bool = False
    export_single_tree: bool = False
    replicate_filter: Optional[str] = None
    compact_work: bool = False
    keep_work: bool = False
    force: bool = False
    quiet: bool = False
    tools: ToolPaths = field(default_factory=ToolPaths.discover)

    def __post_init__(self) -> None:
        for name, value in (("-k/--replicates", self.replicates), ("--workers", self.workers),
                            ("-t/--threads", self.threads)):
            if value < 1:
                raise ValueError(f"{name} must be at least 1")
        if self.collapse_exact < 0 or not 0 <= self.collapse_proj <= 1:
            raise ValueError("Require --collapse-exact >= 0 and --collapse-proj in [0, 1]")
        if self.msa_mode not in {"super5", "align"}:
            raise ValueError("--msa-mode must be super5 or align")
        if self.alphabet not in {"auto", "nucleotide", "protein"}:
            raise ValueError("--alphabet must be auto, nucleotide or protein")
        ids = parse_gpu_ids(self.gpus)
        if self.requested_device is None:
            self.requested_device = "gpu" if (ids or self.tree_ext.upper() == "CUDA") else "cpu"
        if self.requested_device not in {"cpu", "gpu", "auto"}:
            raise ValueError("--device must be cpu, gpu or auto")
        if self.restore_duplicates and not self.dedup:
            raise ValueError("--restore-duplicates requires --dedup")
        if self.compact_work and self.keep_work:
            raise ValueError("--compact-work cannot be combined with --keep-work")
        if self.root_method not in {"none", "midpoint", "minvar", "outgroup", "outgroup-tolerant"}:
            raise ValueError("--root must be none, midpoint, minvar, outgroup or outgroup-tolerant")
        if self.outgroup is not None:
            cleaned = [tok.strip() for tok in self.outgroup if tok.strip()]
            if not cleaned:
                raise ValueError("--outgroup requires at least one non-empty leaf ID")
            if len(cleaned) != len(set(cleaned)):
                raise ValueError("--outgroup contains duplicate leaf IDs")
            self.outgroup = cleaned
            if self.root_method in {"midpoint", "minvar"}:
                raise ValueError(f"--outgroup cannot be combined with --root {self.root_method}")
        elif self.root_method in {"outgroup", "outgroup-tolerant"}:
            raise ValueError(f"--root {self.root_method} requires --outgroup")
        if self.requested_device == "cpu" and ids:
            raise ValueError("--device cpu is incompatible with --gpus")

    @property
    def effective_device(self) -> str:
        return self.resolve_device()

    def gpu_fallback_reason(self, stage_tool: Optional[str] = None) -> Optional[str]:
        """Return a human-readable fallback reason if GPU was requested but cannot be used."""
        want_gpu = self.requested_device == "gpu" or self.tree_ext.upper() == "CUDA"
        if not want_gpu:
            return None
        if stage_tool == "veryfasttree":
            return "veryfasttree does not support CUDA"
        if stage_tool in {"supermuscle", "superfasttree"}:
            pr = self.tools.probe(stage_tool)
            if pr["ok"] and not pr["gpu"]:
                return f"{stage_tool} binary at {pr['path']} does not include CUDA support"
        phys = available_gpu_ids()
        if not phys:
            return "no compatible NVIDIA GPU detected on this host"
        ids = parse_gpu_ids(self.gpus)
        if ids:
            missing = [g for g in ids if g not in phys]
            if missing:
                return f"requested GPU ID(s) {','.join(missing)} not found (available: {','.join(phys)})"
        return None

    def gpu_fallback_reasons(self) -> List[str]:
        """Collect unique fallback reasons across all active GPU-capable stages."""
        reasons: List[str] = []
        want_gpu = self.requested_device == "gpu" or self.tree_ext.upper() == "CUDA"
        if not want_gpu:
            return reasons
        checks: List[str] = []
        if self.msa_inputs is None and self.until != "qc":
            checks.append("supermuscle")
        if self.until in {"tree", "supermre", "analyze"}:
            checks.append(self.tree_engine)
        if not checks:
            r = self.gpu_fallback_reason(None)
            if r:
                reasons.append(r)
            return reasons
        for tool in checks:
            r = self.gpu_fallback_reason(tool)
            if r and r not in reasons:
                reasons.append(r)
        return reasons

    def resolve_msa_device(self, *, probe: bool = True) -> str:
        """Resolve MSA backend: CPU by default; GPU only when requested (or auto) and available."""
        if self.msa_inputs is not None or self.until == "qc":
            return "cpu"
        ext = self.tree_ext.upper()
        if ext not in {"AUTO", "CUDA"}:
            return "cpu"
        if self.requested_device == "cpu" and ext != "CUDA":
            return "cpu"
        if self.requested_device == "gpu" or ext == "CUDA":
            if not probe:
                return "gpu"
            return "cpu" if self.gpu_fallback_reason("supermuscle") else "gpu"
        if not probe:
            return "auto" if self.tools.supermuscle else "cpu"
        return "gpu" if (has_cuda_hardware() and self.tools.probe("supermuscle")["gpu"]) else "cpu"

    def resolve_tree_device(self, *, probe: bool = True) -> str:
        """Resolve tree inference backend: CPU by default; GPU only when requested (or auto) and available."""
        if self.until in {"qc", "align", "trim"}:
            return "cpu"
        ext = self.tree_ext.upper()
        if ext not in {"AUTO", "CUDA"}:
            return "cpu"
        if self.requested_device == "cpu" and ext != "CUDA":
            return "cpu"
        if self.requested_device == "gpu" or ext == "CUDA":
            if not probe:
                return "gpu" if self.tree_engine == "superfasttree" else "cpu"
            return "cpu" if self.gpu_fallback_reason(self.tree_engine) else "gpu"
        if not probe:
            return "auto" if self.tree_engine == "superfasttree" and self.tools.superfasttree else "cpu"
        return "gpu" if (self.tree_engine == "superfasttree" and has_cuda_hardware()
                         and self.tools.probe(self.tree_engine)["gpu"]) else "cpu"

    def resolve_device(self, *, probe: bool = True) -> str:
        """Resolve overall effective device across active stages."""
        if self.until in {"qc", "trim"}:
            return "cpu"
        ext = self.tree_ext.upper()
        if ext not in {"AUTO", "CUDA"}:
            return "cpu"
        if self.requested_device == "cpu" and ext != "CUDA":
            return "cpu"
        stage_devs: List[str] = []
        if self.msa_inputs is None and self.until != "qc":
            stage_devs.append(self.resolve_msa_device(probe=probe))
        if self.until in {"tree", "supermre", "analyze"}:
            stage_devs.append(self.resolve_tree_device(probe=probe))
        if "gpu" in stage_devs:
            return "gpu"
        if "auto" in stage_devs:
            return "auto"
        return "cpu"

    def effective_gpu_ids(self, *, probe: bool = True) -> List[str]:
        """Return parsed GPU IDs only when GPU execution is active."""
        if self.resolve_device(probe=probe) != "gpu":
            return []
        return parse_gpu_ids(self.gpus)

    def effective_workers(self, count: int, *, probe: bool = False) -> int:
        gpu_ids = self.effective_gpu_ids(probe=probe)
        return min(count, len(gpu_ids) or self.workers)
