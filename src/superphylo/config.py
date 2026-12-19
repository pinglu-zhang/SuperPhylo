"""Configuration models and external tool discovery for SuperPhylo."""

from __future__ import annotations

import os
import shutil
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional


REPO_ROOT = Path(__file__).resolve().parents[2]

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


def parse_gpu_ids(gpus: Optional[str]) -> List[str]:
    """Parse a comma-separated GPU ID string (e.g. '0,1,2') into clean IDs."""
    if not gpus:
        return []
    return [g.strip() for g in gpus.split(",") if g.strip()]


@dataclass
class ToolPaths:
    supermuscle: Optional[Path] = None
    superfasttree: Optional[Path] = None
    veryfasttree: Optional[Path] = None
    supermre: Optional[Path] = None
    superphylo_diag: Optional[Path] = None
    zstd: Optional[Path] = None

    @classmethod
    def discover(cls) -> "ToolPaths":
        def find_one(env_var: str, candidates: List[str], local_paths: List[Path]) -> Optional[Path]:
            env_val = os.environ.get(env_var)
            if env_val and Path(env_val).is_file():
                return Path(env_val)
            for p in local_paths:
                if p.is_file():
                    return p
            for name in candidates:
                hit = shutil.which(name)
                if hit:
                    return Path(hit)
            return None

        bin_dir = REPO_ROOT / "bin"
        return cls(
            supermuscle=find_one(
                "SUPERPHYLO_SUPERMUSCLE",
                ["supermuscle", "muscle"],
                [REPO_ROOT.parent / "muscle" / "bin" / "muscle"],
            ),
            superfasttree=find_one(
                "SUPERPHYLO_SUPERFASTTREE",
                ["superFastTree", "superfasttree"],
                [REPO_ROOT.parent / "superFastTree" / "build" / "superFastTree"],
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
    max_gap_fraction: float = 0.90
    sanitize_ids: str = "auto"  # "auto" | "always" | "never"
    dedup: bool = False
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
    keep_work: bool = False
    force: bool = False
    tools: ToolPaths = field(default_factory=ToolPaths.discover)
