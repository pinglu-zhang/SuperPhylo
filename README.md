# SuperPhylo

SuperPhylo (`v1.0.0`) builds a consensus tree with SuperMRE and measures how often its splits recur across alignment replicates.

Compare single-tree support with ensemble branch consistency (EBC), inspect transfer distances and export iTOL annotations and Markdown reports.

## Key Features

- **Native C++17 + OpenMP Kernels (`cpp/`)**:
  - `bin/supermre` builds the consensus and writes optional per-edge statistics. [Projection and collapse rules](docs/DIAGNOSTICS.md) describe Phase-2 residual splits.
  - `bin/superphylo-diag`: Depth-stratified EBC vs. SH traffic-light diagnostics, targeted **Perturbation-TBE** rogue-taxon attribution, multi-rank taxonomic clade F1 & shattered-clade anatomy (`CORE / SPLIT-OFF / INTERLEAVED`), reference-tree benchmarking, EBC support transfer, and `O(ncols)`-RAM streaming gap trimming.
- **Python 3.9+ orchestration**
  - 6-stage resumable pipeline (`qc -> msa -> trim -> tree -> supermre -> analyze`) with default `K = 25` stratified replicates, automatic protein/nucleotide model selection (`--model auto`), reversible Newick ID sanitization (`--sanitize-ids auto`), multi-GPU `CUDA_VISIBLE_DEVICES` work queues, `/dev/shm` staging, EBC-preserving ML branch-length refitting (`--refit`), per-replicate log archiving, and automatic **iTOL v5** + `report.md` export.
- **Clean Engine Separation**:
  - The Python 3.9+ package uses the standard library. Consensus and convergence require `supermre`. Native transfer diagnostics require `superphylo-diag`. The Python fallback reports unavailable metrics. A full FASTA run also needs SuperMUSCLE and a tree engine. Reading `.zst` files requires the zstd CLI.

## Pipeline Overview

```text
FASTA Input (or pre-built --msa)
   │
   ├─► 1. QC        : Alphabet detection, reversible Newick-ID sanitization, optional deduplication
   ├─► 2. MSA       : SuperMUSCLE stratified perturbation ensemble (default K=25: none_0 + 4 perms × 6 seeds)
   ├─► 3. Trim      : Native C++ two-pass O(ncols)-RAM streaming gap-column trimming (default gap90)
   ├─► 4. Tree      : SuperFastTree (CUDA/CPU) or VeryFastTree multi-GPU/multi-worker ML inference
   ├─► 5. SuperMRE  : Native C++17 SuperMRE (Proj20) consensus + optional EBC-preserving ML branch-length refit
   └─► 6. Analyze   : Depth-stratified EBC vs. SH traffic lights, Perturbation-TBE rogues, multi-rank taxonomy,
                      iTOL annotations and report.md
```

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

### 2. Toy example with precomputed trees and native kernels

Verify `supermre` and `superphylo analyze` immediately on the bundled 20-taxon synthetic dataset ([`examples/toy_20seq/`](examples/toy_20seq/README.md)):

```bash
# Build SuperMRE (Proj20) consensus + per-edge table
./bin/supermre --edge-table /tmp/toy_edges.tsv /tmp/toy_cons.nwk examples/toy_20seq/trees/rep_*.nwk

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
# End-to-end FASTA -> K=25 ensemble -> SuperMRE -> diagnostics & report.md
superphylo run -i seqs.fa -o out_dir --msa-mode super5 --alphabet auto --gpus 0,1

# Request refitting on a binary consensus (K=25) with multi-rank taxonomy
superphylo run -i seqs.fa -o out_dir --preset accurate --strict-binary --tax taxonomy.tsv --gpus 0,1

# Start from existing MSAs
superphylo run --msa msa_dir/ -o out_dir --gpus 0,1

# Standalone SuperMRE consensus (supports @trees.list and --strict-binary)
./bin/supermre consensus.nwk trees/*.nwk

# Use --support-kind sh (the default) for an individual ML tree
superphylo analyze --tree consensus.nwk --support-kind ebc --replicates trees/*.nwk --tax taxonomy.tsv -o analysis_out
```

## Documentation

Full guides live in [`docs/`](docs/README.md):

- [**Installation Guide**](docs/INSTALLATION.md) — `make` / `PORTABLE=1` / `CMake` / `Docker`, connecting `SuperMUSCLE` & `SuperFastTree`, environment variables
- [**User Guide**](docs/USER_GUIDE.md) — `superphylo run` presets, multi-GPU scheduling, `--msa`, `--until` checkpoints, output layout
- [Diagnostics and iTOL](docs/DIAGNOSTICS.md) covers depth tiers, support thresholds, transfer distance, taxonomy and convergence.
- [**CLI Reference**](docs/CLI_REFERENCE.md) — Complete flag tables & output schemas for `superphylo`, `supermre`, and `superphylo-diag`
- [**Troubleshooting & FAQ**](docs/TROUBLESHOOTING.md) — Missing binaries, `:start-end` ID sanitization, `/dev/shm` sizing, OOM tuning, portable builds
- [**Architecture**](docs/ARCHITECTURE.md) — Internal pipeline and C++17 kernel design

See [validation records](docs/VALIDATION.md) for the calibration cohort, timing scope and archive identifiers.

## Ecosystem

| Repository | Role |
| :--- | :--- |
| [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE) | GPU/CPU stratified perturbation MSA engine (`super5 -perm -perturb -gpu`) |
| [SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree) | GPU/CPU ultra-large ML tree inference (`-lg -gamma -double-precision -ext CUDA`) |
| **SuperPhylo** *(this repo)* | End-to-end ensemble framework, native C++17 `SuperMRE`, diagnostics, taxonomy & iTOL reporting |

## Contributing & Changelog

- See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup and test instructions.
- See [CHANGELOG.md](CHANGELOG.md) for release notes.

## License

GNU General Public License version 3 or later (`GPL-3.0-or-later`) ([LICENSE](LICENSE)).
