"""Stage 2: SuperMUSCLE stratified perturbation MSA ensemble driver."""

from __future__ import annotations

from pathlib import Path
from typing import List

from .config import ReplicateSpec, RunConfig
from .runner import run_command


def run_msa_ensemble(
    input_fasta: Path,
    out_dir: Path,
    replicates: List[ReplicateSpec],
    cfg: RunConfig,
) -> List[Path]:
    """Generate stratified perturbation MSAs using external SuperMUSCLE."""
    binary = cfg.tools.supermuscle
    if binary is None or not binary.is_file():
        raise FileNotFoundError(
            "SuperMUSCLE binary not found. Set SUPERPHYLO_SUPERMUSCLE or place it on PATH."
        )
    out_dir.mkdir(parents=True, exist_ok=True)
    outputs: List[Path] = []
    for rep in replicates:
        out_afa = out_dir / f"{rep.name}.afa"
        if not out_afa.is_file() or out_afa.stat().st_size == 0:
            tmp_afa = out_dir / f"{rep.name}.afa.tmp"
            cmd = [
                str(binary),
                f"-{cfg.msa_mode}",
                str(input_fasta),
                "-output",
                str(tmp_afa),
                "-threads",
                str(cfg.threads),
                "-perm",
                rep.perm,
                "-perturb",
                str(rep.perturb),
            ]
            run_command(cmd, check=True)
            tmp_afa.replace(out_afa)
        outputs.append(out_afa)
    return outputs
