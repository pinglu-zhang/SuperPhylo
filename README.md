# SuperPhylo

[![CI](https://github.com/pinglu-zhang/SuperPhylo/actions/workflows/ci.yml/badge.svg)](https://github.com/pinglu-zhang/SuperPhylo/actions/workflows/ci.yml)
[![Conda](https://img.shields.io/conda/vn/malab/superphylo.svg)](https://anaconda.org/malab/superphylo)
[![Conda Platforms](https://img.shields.io/conda/pn/malab/superphylo-core.svg?label=conda%20platforms)](https://anaconda.org/malab/superphylo)
[![Docker](https://img.shields.io/docker/v/pingluzhang/superphylo?label=docker&sort=semver)](https://hub.docker.com/r/pingluzhang/superphylo)
[![Platforms](https://img.shields.io/badge/Platforms-Linux%20%7C%20macOS%20%7C%20Windows-blue.svg)](docs/INSTALLATION.md)
[![glibc](https://img.shields.io/badge/glibc-%3E%3D%202.17-brightgreen.svg)](docs/INSTALLATION.md)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

SuperPhylo 1.0.0 builds perturbation-ensemble phylogenetic consensus trees from
protein or nucleotide sequences and quantifies alignment sensitivity across clades.
By default, `superphylo run` generates 25 stratified alignments with
[SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE), infers ML trees with
[SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree), combines them with
`supermre` (Proj20 consensus with branch lengths), and exports depth-stratified
EBC/SH/TBE diagnostics, iTOL overlays, and offline NHX trees.

- `superphylo run` — end-to-end pipeline from unaligned FASTA (`-i`, plain/`.gz`/`.zst`) or pre-built MSAs (`--msa`), with CPU-by-default execution, optional `--gpu` acceleration with CPU fallback, rooting (`--root`), resumable checkpoints, and SLURM job-array sharding (`--replicate`).
- `superphylo analyze` — one-line diagnostics on a completed run directory (`superphylo analyze demo_out --tax tax.tsv`), a folder of trees (auto-builds a SuperMRE consensus tree and diagnoses it in one step: `superphylo analyze trees/ --tax tax.tsv`), or any Newick tree (`superphylo analyze tree.nwk -r trees/`), with automatic output naming, EBC/SH detection, rogue-taxon attribution, and multi-rank taxonomy/novel placement.
- `superphylo check` — verifies tool discovery, versions, CPU quota, and NVIDIA GPU readiness.

The Python 3.9+ CLI uses only the standard library. The native C++17+OpenMP commands `supermre` and `superphylo-diag` also run standalone. Reading `.zst` files requires the `zstd` CLI.

### Ecosystem

1. **[SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE)** — multiple sequence alignment and perturbation ensembles (`supermuscle`).
2. **[SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree)** — CPU/CUDA maximum-likelihood tree inference with Gamma4 refinement (`superfasttree`).
3. **SuperPhylo** *(this repository)* — workflow orchestration, `supermre` consensus, and `superphylo-diag` analysis (`superphylo`).

---

## Quick Start

### 1. Install via Conda or Docker (Recommended — Single Unified Package)

Installing via Conda or Docker bundles the entire toolkit (`superphylo`, `supermre`, `superphylo-diag`, `supermuscle`, `superfasttree`, and `zstd`) into a **single unified installation** (no separate CPU vs. GPU build to choose). Every command runs on **CPU by default**; pass `--gpu` (or `-gpu` / `--gpus 0,1`) to enable CUDA 12 GPU acceleration, with automatic fallback to CPU if no compatible GPU is available.

Prebuilt Conda packages cover **Linux x86_64** (unified CPU + CUDA 12, `glibc >= 2.17`, `x86-64-v3`, Volta `sm_70` through Blackwell `sm_120` — installs cleanly even on GPU-less HPC login nodes), **macOS Apple Silicon (`osx-arm64`)**, and **Windows x86_64 (`win-64`)**.

```bash
# Conda (Python >= 3.9; single unified package — no separate CPU/CUDA install needed)
conda create -n superphylo -c malab -c conda-forge superphylo
conda activate superphylo
superphylo check --strict
```

```bash
# Docker — Single unified CPU + CUDA 12 image
docker pull pingluzhang/superphylo:1.0.0

# Run on CPU (default; works on any host without NVIDIA drivers)
docker run --rm -v "$PWD:/data" pingluzhang/superphylo:1.0.0 \
  superphylo run -i /data/seqs.fa -o /data/out -t 16

# Run with CUDA GPU acceleration (automatically falls back to CPU if no compatible GPU is found)
docker run --rm --gpus all -v "$PWD:/data" pingluzhang/superphylo:1.0.0 \
  superphylo run -i /data/seqs.fa -o /data/out -t 16 --gpu

# Singularity / Apptainer (HPC clusters)
singularity exec --nv docker://pingluzhang/superphylo:1.0.0 \
  superphylo check --strict
```

### 2. Run a Minimal Example

A small 20-sequence dataset (`seqs.fa`, `taxonomy.tsv`, and six pre-built replicate trees) is bundled in [`examples/toy_20seq/`](examples/toy_20seq/README.md) (~1 second):

```bash
# If you installed via Conda/Docker without cloning the repo, download the example file first:
curl -fsSLO https://raw.githubusercontent.com/pinglu-zhang/SuperPhylo/main/examples/toy_20seq/seqs.fa
# (If running inside a cloned repo, pass examples/toy_20seq/seqs.fa directly.)

# End-to-end alignment, ML tree ensemble (K=5), SuperMRE consensus, and diagnostics (CPU by default)
superphylo run -i seqs.fa -o demo_out -k 5 -t 4
# Optional CUDA GPU acceleration (falls back to CPU if no compatible GPU is available):
# superphylo run -i seqs.fa -o demo_out -k 5 -t 4 --gpu

cat demo_out/superphylo.nwk
cat demo_out/report.md
```

Already have replicate trees (no external alignment/tree engines required)? Pass the tree directory directly to `superphylo analyze` — it builds the SuperMRE consensus tree and full diagnostic report automatically:

```bash
# Inside a cloned repo: builds SuperMRE consensus + EBC/TBE/taxonomy report in ./trees_analysis/
superphylo analyze examples/toy_20seq/trees/ --tax examples/toy_20seq/taxonomy.tsv
cat trees_analysis/report.md
```

Using Docker instead of Conda:

```bash
docker run --rm -v "$PWD:/data" pingluzhang/superphylo:1.0.0 \
  superphylo run -i /data/seqs.fa -o /data/demo_out -k 5 -t 4
```

### 3. Build from Source (Linux, macOS, and Windows)

- **Consensus & diagnostics only (`supermre` / `superphylo analyze`)**: Requires a **C++17** compiler (Linux GCC 11+, macOS Apple Clang with optional Homebrew `libomp`, or Windows MSYS2 UCRT64 `g++`) and **Python 3.9+**.
- **Full sequence-to-tree pipeline (`superphylo run`)**: Also install [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE) and [SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree); see the [Installation Guide](docs/INSTALLATION.md) for Linux, macOS, and Windows setup (Windows GPU users can also run the prebuilt Linux CUDA images via **Docker Desktop** or **WSL2 + Conda**).

```bash
git clone https://github.com/pinglu-zhang/SuperPhylo.git
cd SuperPhylo

# Linux / macOS: build native C++17 engines (bin/supermre & bin/superphylo-diag)
# On macOS, run `brew install libomp` first for multi-threaded OpenMP (or `make` works single-threaded without it)
make                 # host compiler target
# make PORTABLE=1    # portable x86-64-v3 on x86_64 (safe no-op on Apple Silicon ARM64)

# Windows (inside an MSYS2 UCRT64 shell — builds standalone static bin/supermre.exe & bin/superphylo-diag.exe)
# pacman -S --needed mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-libgomp make
# make -j"$(nproc)" PORTABLE=1

# Install Python CLI (standard library only, Python 3.9+)
pip install -e .

# Verify native binaries, external engines, CPU threads, and GPUs
superphylo check
```

### 4. Common Workflows

```bash
# Preview the execution plan without writing files or launching tools
superphylo run -i seqs.fa -o out_dir --dry-run

# Default balanced run (K=25, auto alphabet/model, CPU by default)
superphylo run -i seqs.fa -o out_dir

# Enable GPU acceleration (single GPU or multi-GPU; automatically falls back to CPU if unavailable)
superphylo run -i seqs.fa -o out_dir --gpu
superphylo run -i seqs.fa -o refit_dir --preset accurate --root minvar --tax taxonomy.tsv --gpus 0,1

# Add taxonomy or convergence analysis to a completed run directory (writes to out_dir/analysis/ by default)
superphylo analyze out_dir --tax taxonomy.tsv

# Build a SuperMRE consensus and diagnose an external folder of replicate trees in one command
superphylo analyze trees/ --tax taxonomy.tsv

# Audit a specific Newick tree against a replicate folder (auto-detects EBC vs SH supports)
superphylo analyze tree.nwk -r trees/ --tax taxonomy.tsv

# Deduplicate identical sequences during alignment/tree search, then restore them as zero-length tips
superphylo run -i seqs.fa -o dedup_dir --dedup --restore-duplicates --compact-work --gpus 0,1

# Start from pre-built replicate MSAs (plain, .gz, or .zst)
superphylo run --msa msa_dir/ -o from_msa --gpus 0,1

# Shard replicates across a SLURM job array (#SBATCH --array=0-24), then merge
superphylo run -i seqs.fa -o shared_out --replicate "$SLURM_ARRAY_TASK_ID" --gpus 0
superphylo run -i seqs.fa -o shared_out --compact-work

# Standalone SuperMRE consensus (supports -o, @trees.list, --binary-out, and --strict-binary)
supermre -o consensus.nwk trees/*.nwk
```

For benchmarking against a reference tree (`--truth`), replicate convergence curves (`--convergence`), and standalone `supermre --edge-table` usage, see the [20-taxon walkthrough](examples/toy_20seq/README.md).

### Key Outputs of `superphylo run`

Outputs are intentionally lean (modeled after IQ-TREE / GTDB-Tk). Only the two primary deliverables sit at the root, one offline viewing tree sits in `visualization/`, and only non-empty tables are written to `supplementary/`:

| Priority | Output | Description |
| :--- | :--- | :--- |
| **Primary** | `superphylo.nwk` | Final SuperMRE consensus tree with original leaf IDs, branch lengths, and EBC supports |
| **Primary** | `report.md` | Concise diagnostic report (Executive Summary, consensus robustness, taxonomy/novel clades, risk audit) |
| Visualization | `visualization/superphylo.nhx` | Offline `[&&NHX:...]` tree (tier/EBC/TBE/light) for FigTree, Dendroscope, and R `ggtree` (add `--itol` or `--dual-support` for extra overlays) |
| Supplementary | `supplementary/` | `summary.json`, `edges.tsv`, plus non-empty `rogue_taxa.tsv`, `red_flags.tsv`, and `taxonomy/` (add `--export-single-tree` for `single_tree.nwk`) |
| Internal | `work/` | Resumable checkpoints, QC stats (`seq_stats.tsv`), replicate MSAs/trees, and logs |

---

## Documentation

- [Installation](docs/INSTALLATION.md) — Conda, Docker, source build, and three-repo setup.
- [User guide](docs/USER_GUIDE.md) — presets, multi-GPU/SLURM scheduling, checkpoints, and output layout.
- [CLI reference](docs/CLI_REFERENCE.md) — options, defaults, `--dry-run` fields, and native command syntax.
- [Diagnostics](docs/DIAGNOSTICS.md) — depth tiers, EBC/SH traffic lights, Perturbation-TBE, and Proj20 rules.
- [Validation](docs/VALIDATION.md) — release checks, test suites, and compatibility matrix.
- [Troubleshooting](docs/TROUBLESHOOTING.md) — sequence IDs, memory/staging, and build issues.
- [Architecture](docs/ARCHITECTURE.md) — pipeline stages and native C++17 utilities.

See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup and tests, and [CHANGELOG.md](CHANGELOG.md) for release notes.

## License & Citation

SuperPhylo is distributed under the **GNU General Public License version 3 or later** (`GPL-3.0-or-later`; see [LICENSE](LICENSE)).

Citation metadata is provided in [CITATION.cff](CITATION.cff) (accessible via GitHub's *Cite this repository* button). When using SuperPhylo in published work, please cite this repository along with [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE), [SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree), and the upstream methods they build on:

- **MUSCLE 5**: Robert C. Edgar. *Muscle5: High-accuracy alignment ensembles enable unbiased assessments of sequence homology and phylogeny*. Nature Communications, **13**, 6968, 2022. https://doi.org/10.1038/s41467-022-34630-w
- **VeryFastTree 4.0**: César Piñeiro and Juan C. Pichel. *Efficient phylogenetic tree inference for massive taxonomic datasets: harnessing the power of a server to analyze 1 million taxa*. GigaScience, **13**, 1–12, 2024. https://doi.org/10.1093/gigascience/giae055
- **FastTree-2**: Morgan N. Price, Paramvir S. Dehal, and Adam P. Arkin. *FastTree 2 – Approximately Maximum-Likelihood Trees for Large Alignments*. PLoS ONE, **5**(3): e9490, 2010. https://doi.org/10.1371/journal.pone.0009490
