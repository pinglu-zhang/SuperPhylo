"""Configuration models and external tool discovery for SuperPhylo."""

from __future__ import annotations

import os
import shutil
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional


REPO_ROOT = Path(__file__).resolve().parents[2]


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


@dataclass
class ToolPaths:
    supermuscle: Optional[Path] = None
    superfasttree: Optional[Path] = None
    veryfasttree: Optional[Path] = None
    mre_consensus: Optional[Path] = None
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
            mre_consensus=find_one(
                "SUPERPHYLO_MRE_CONSENSUS",
                ["mre_consensus"],
                [bin_dir / "mre_consensus", bin_dir / "mre_consensus.exe"],
            ),
            zstd=find_one("SUPERPHYLO_ZSTD", ["zstd"], []),
        )

    def as_dict(self) -> Dict[str, Optional[str]]:
        return {
            "supermuscle": str(self.supermuscle) if self.supermuscle else None,
            "superfasttree": str(self.superfasttree) if self.superfasttree else None,
            "veryfasttree": str(self.veryfasttree) if self.veryfasttree else None,
            "mre_consensus": str(self.mre_consensus) if self.mre_consensus else None,
            "zstd": str(self.zstd) if self.zstd else None,
        }


@dataclass
class RunConfig:
    input_fasta: Path
    output_dir: Path
    replicates: int = 25
    msa_mode: str = "super5"
    max_gap_fraction: float = 0.90
    tree_engine: str = "superfasttree"
    tree_model: str = "lg"
    tree_gamma: bool = True
    double_precision: bool = True
    tree_ext: str = "CUDA"
    threads: int = 16
    workers: int = 1
    refit_branch_lengths: bool = False
    taxonomy_path: Optional[Path] = None
    tools: ToolPaths = field(default_factory=ToolPaths.discover)
