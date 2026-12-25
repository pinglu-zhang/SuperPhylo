# SuperPhylo

[![CI](https://github.com/pinglu-zhang/SuperPhylo/actions/workflows/ci.yml/badge.svg)](https://github.com/pinglu-zhang/SuperPhylo/actions/workflows/ci.yml)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

SuperPhylo 1.0.0 builds a consensus tree from protein or nucleotide sequences
and reports how often each split occurs across replicate trees. The default
workflow generates 25 perturbed alignments with [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE),
infers a tree for each with [SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree)
and combines the trees with SuperMRE.

- `superphylo run` accepts unaligned FASTA (`-i`) or one alignment per replicate (`--msa`).
  A full run writes `superphylo.nwk`, `summary.json` and `report.md`.
- `superphylo analyze` compares compatible Newick trees and can export diagnostic tables and iTOL annotations.
- `superphylo check` reports discovered programs and CPU and GPU readiness.

The Python 3.9+ CLI uses the standard library. The native commands `supermre`
(consensus) and `superphylo-diag` (diagnostics and trimming) also run independently.
Consensus and convergence require `supermre`. Transfer distances require `superphylo-diag`.
Use the zstd CLI for `.zst` inputs.

## Quick Start

### 1. Build and install

The default SuperPhylo Make and CMake builds use the compiler’s target. `PORTABLE=1` or `-DPORTABLE=ON` adds `-march=x86-64-v3`, which requires a compatible CPU. See the [three-repository installation](docs/INSTALLATION.md#install-all-three-repositories).

```bash
git clone https://github.com/pinglu-zhang/SuperPhylo.git
cd SuperPhylo

# Build native C++17 + OpenMP engines (bin/supermre & bin/superphylo-diag)
make                 # compiler default target
# make PORTABLE=1    # portable x86-64-v3 build for clusters & containers

# Install Python CLI (pure standard library, Python 3.9+)
pip install -e .

# Verify binaries, GPUs, and external engines
superphylo check
```

### 2. Example using 20 taxa

The [example](examples/toy_20seq/README.md) uses six precomputed trees.
It runs without an alignment or tree inference program.

```bash
# Build SuperMRE (Proj20) consensus + per-edge table
./bin/supermre --edge-table /tmp/toy_edges.tsv -o /tmp/toy_cons.nwk examples/toy_20seq/trees/rep_*.nwk

# Run diagnostics, rogue-taxon detection, multi-rank taxonomy, benchmark, convergence & iTOL export
superphylo analyze \
  --tree examples/toy_20seq/trees/rep_0.nwk \
  --replicates examples/toy_20seq/trees/rep_*.nwk \
  --tax examples/toy_20seq/taxonomy.tsv \
  --truth examples/toy_20seq/truth.nwk \
  --convergence \
  -o /tmp/toy_demo_out

cat /tmp/toy_demo_out/report.md
cat /tmp/toy_demo_out/diagnostics/rogue_taxa.tsv
```

### 3. Common Workflows

```bash
# Preview the schedule without starting any programs or writing to out_dir
superphylo run -i seqs.fa -o out_dir --dry-run

# Run 25 replicates on two GPUs
superphylo run -i seqs.fa -o out_dir --msa-mode super5 --alphabet auto --gpus 0,1

# Run 25 replicates with ML branch-length refitting (preserves Proj20 collapse) and taxonomy
superphylo run -i seqs.fa -o refit_dir --preset accurate --tax taxonomy.tsv --gpus 0,1

# Start from existing MSAs
superphylo run --msa msa_dir/ -o from_msa --gpus 0,1

# Shard replicates across a SLURM job array (#SBATCH --array=0-24), then merge
superphylo run -i seqs.fa -o shared_out --replicate "$SLURM_ARRAY_TASK_ID" --gpus 0
superphylo run -i seqs.fa -o shared_out

# Standalone SuperMRE consensus (supports -o, @trees.list and --strict-binary)
./bin/supermre -o consensus.nwk trees/*.nwk

# Consensus labels contain ensemble branch consistency (EBC) values
superphylo analyze --tree consensus.nwk --support-kind ebc --replicates trees/*.nwk --tax taxonomy.tsv -o analysis_out
```

## Documentation

- [Installation](docs/INSTALLATION.md) covers build targets and external program discovery.
- [User guide](docs/USER_GUIDE.md) describes scheduling, checkpoints and output files.
- [CLI reference](docs/CLI_REFERENCE.md) lists options, defaults and output fields.
- [Diagnostics](docs/DIAGNOSTICS.md) defines split frequencies, transfer distance and collapse rules.
- [Validation records](docs/VALIDATION.md) document the calibration cohort and timing conditions.
- [Troubleshooting](docs/TROUBLESHOOTING.md) covers labels, memory and build problems.
- [Architecture](docs/ARCHITECTURE.md) describes the six stages and native commands.

## Contributing & Changelog

- See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup and test instructions.
- See [CHANGELOG.md](CHANGELOG.md) for release notes.

## License

GNU General Public License version 3 or later (`GPL-3.0-or-later`) ([LICENSE](LICENSE)).
