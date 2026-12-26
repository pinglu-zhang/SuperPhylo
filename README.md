# SuperPhylo

[![CI](https://github.com/pinglu-zhang/SuperPhylo/actions/workflows/ci.yml/badge.svg)](https://github.com/pinglu-zhang/SuperPhylo/actions/workflows/ci.yml)
[![Conda](https://img.shields.io/conda/vn/malab/superphylo.svg)](https://anaconda.org/malab/superphylo)
[![Docker](https://img.shields.io/docker/v/pingluzhang/superphylo?label=docker&sort=semver)](https://hub.docker.com/r/pingluzhang/superphylo)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

SuperPhylo 1.0.0 builds perturbation-ensemble phylogenetic consensus trees from
protein or nucleotide sequences and quantifies alignment sensitivity across clades.
By default, `superphylo run` generates 25 stratified alignments with
[SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE), infers ML trees with
[SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree), combines them with
`supermre` (Proj20 consensus with branch lengths), and exports depth-stratified
EBC/SH/TBE diagnostics, iTOL overlays, and offline NHX trees.

- `superphylo run` — end-to-end pipeline from unaligned FASTA (`-i`, plain/`.gz`/`.zst`) or pre-built MSAs (`--msa`), with automatic GPU detection, resumable checkpoints, and SLURM job-array sharding (`--replicate`).
- `superphylo analyze` — standalone diagnostics, rogue-taxon attribution, multi-rank taxonomy monophyly/Clade F1, reference benchmarking, convergence curves, iTOL annotations, and offline NHX export.
- `superphylo check` — verifies tool discovery, versions, CPU quota, and NVIDIA GPU readiness.

The Python 3.9+ CLI uses only the standard library. The native C++17+OpenMP commands `supermre` and `superphylo-diag` also run standalone. Reading `.zst` files requires the `zstd` CLI.

### Ecosystem

1. **[SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE)** — multiple sequence alignment and perturbation ensembles (`supermuscle`).
2. **[SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree)** — CPU/CUDA maximum-likelihood tree inference with Gamma4 refinement (`superfasttree`).
3. **SuperPhylo** *(this repository)* — workflow orchestration, `supermre` consensus, and `superphylo-diag` analysis (`superphylo`).

---

## Quick Start

### 1. Install via Conda or Docker (Recommended — All-in-One)

Installing via Conda or Docker bundles the entire toolkit (`superphylo`, `supermre`, `superphylo-diag`, `supermuscle`, `superfasttree`, and `zstd`). Prebuilt Linux x86_64 packages target `glibc >= 2.17` (CentOS 7+ / Ubuntu 16.04+ / HPC clusters) and `x86-64-v3`, with CUDA 12 support covering NVIDIA Volta (`sm_70`) through Blackwell (`sm_120`).

```bash
# Conda (Python >= 3.9; auto-selects CUDA 12 on GPU hosts, or pure CPU on CPU-only hosts)
conda create -n superphylo -c malab -c conda-forge superphylo
conda activate superphylo
superphylo check --strict
```

```bash
# Docker — All-in-one CPU image
docker pull pingluzhang/superphylo:1.0.0
docker run --rm -v "$PWD:/data" pingluzhang/superphylo:1.0.0 \
  superphylo run -i /data/seqs.fa -o /data/out -t 16 --device cpu

# Docker — All-in-one CPU + CUDA 12.8 image
docker pull pingluzhang/superphylo:1.0.0-cuda
docker run --rm --gpus all -v "$PWD:/data" pingluzhang/superphylo:1.0.0-cuda \
  superphylo run -i /data/seqs.fa -o /data/out -t 16 --gpus 0

# Singularity / Apptainer (HPC clusters)
singularity exec --nv docker://pingluzhang/superphylo:1.0.0-cuda \
  superphylo check --strict
```

### 2. Build from Source

- **Consensus & diagnostics only (`supermre` / `superphylo analyze`)**: Requires **GCC 11+** (C++17 floating-point `std::from_chars` and OpenMP) and **Python 3.9+**.
- **Full sequence-to-tree pipeline (`superphylo run`)**: Also install [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE) and [SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree); see the step-by-step [three-repository installation guide](docs/INSTALLATION.md#install-all-three-repositories).

```bash
git clone https://github.com/pinglu-zhang/SuperPhylo.git
cd SuperPhylo

# Build native C++17 + OpenMP engines (bin/supermre & bin/superphylo-diag)
make                 # host compiler target
# make PORTABLE=1    # portable x86-64-v3 build for clusters & containers

# Install Python CLI (standard library only, Python 3.9+)
pip install -e .

# Verify native binaries, external engines, CPU threads, and GPUs
superphylo check
```

### 3. Example Using 20 Taxa (No External Engines Required)

The bundled [20-taxon example](examples/toy_20seq/README.md) includes six replicate trees so you can test `supermre` and `superphylo analyze` immediately:

```bash
# Build SuperMRE (Proj20) consensus with median branch lengths + per-edge table
./bin/supermre --edge-table /tmp/toy_edges.tsv -o /tmp/toy_cons.nwk examples/toy_20seq/trees/rep_*.nwk

# Run diagnostics, rogue-taxon detection, multi-rank taxonomy, benchmark, convergence, iTOL & NHX export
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

### 4. Common Workflows

```bash
# Preview the execution plan without writing files or launching tools
superphylo run -i seqs.fa -o out_dir --dry-run

# Default balanced run (K=25, auto alphabet/model, auto CPU/GPU detection)
superphylo run -i seqs.fa -o out_dir

# Multi-GPU run with ML branch-length refitting (preserves Proj20 collapse), outgroup rooting & taxonomy
superphylo run -i seqs.fa -o refit_dir --preset accurate --outgroup OutgroupID --tax taxonomy.tsv --gpus 0,1

# Deduplicate identical sequences during alignment/tree search, then restore them as zero-length tips
superphylo run -i seqs.fa -o dedup_dir --dedup --restore-duplicates --compact-work --gpus 0,1

# Start from pre-built replicate MSAs (plain, .gz, or .zst)
superphylo run --msa msa_dir/ -o from_msa --gpus 0,1

# Shard replicates across a SLURM job array (#SBATCH --array=0-24), then merge
superphylo run -i seqs.fa -o shared_out --replicate "$SLURM_ARRAY_TASK_ID" --gpus 0
superphylo run -i seqs.fa -o shared_out --compact-work

# Standalone SuperMRE consensus (supports -o, @trees.list, --binary-out, and --strict-binary)
./bin/supermre -o consensus.nwk trees/*.nwk

# Standalone analysis on a consensus tree (specify --support-kind ebc for EBC labels)
superphylo analyze --tree consensus.nwk --support-kind ebc --replicates trees/*.nwk --tax taxonomy.tsv -o analysis_out
```

### Key Outputs of `superphylo run`

| Output | Description |
| :--- | :--- |
| `superphylo.nwk` | Final SuperMRE consensus tree with original leaf IDs, branch lengths, and EBC supports |
| `single_tree.nwk` | First-replicate ML tree with restored leaf IDs and SH-like local supports |
| `report.md` / `summary.json` | Human-readable Markdown report and machine-readable JSON summary |
| `diagnostics/` | Per-edge EBC/SH/TBE tables (`edges_diagnostics.tsv`, `red_flags.tsv`, `rogue_taxa.tsv`) |
| `itol/` & `itol/single_tree/` | Drag-and-drop iTOL v5 branch colors, labels, and rogue-taxon bar overlays |
| `nhx/` | Offline `[&&NHX:...]` annotated trees (`superphylo.nhx`, `single_tree.nhx`) for FigTree / Dendroscope / `ggtree` |

---

## Documentation

- [Installation](docs/INSTALLATION.md) — prerequisites, Make/CMake builds, Docker, and three-repo setup.
- [User guide](docs/USER_GUIDE.md) — presets, multi-GPU/SLURM scheduling, checkpoints, and output layout.
- [CLI reference](docs/CLI_REFERENCE.md) — options, defaults, `--dry-run` fields, and native command syntax.
- [Diagnostics](docs/DIAGNOSTICS.md) — depth tiers, EBC/SH traffic lights, Perturbation-TBE, and Proj20 rules.
- [Validation records](docs/VALIDATION.md) — calibration cohort, timing archives, and build verification.
- [Troubleshooting](docs/TROUBLESHOOTING.md) — sequence IDs, memory/staging, and build issues.
- [Architecture](docs/ARCHITECTURE.md) — pipeline stages and native C++17 utilities.

See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup and tests, and [CHANGELOG.md](CHANGELOG.md) for release notes.

## License & Citation

SuperPhylo is distributed under the **GNU General Public License version 3 or later** (`GPL-3.0-or-later`; see [LICENSE](LICENSE)).

Citation metadata is provided in [CITATION.cff](CITATION.cff) (accessible via GitHub's *Cite this repository* button). When using SuperPhylo in published work, please cite this repository along with [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE), [SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree), and the upstream methods they build on:

- **MUSCLE 5**: Robert C. Edgar. *Muscle5: High-accuracy alignment ensembles enable unbiased assessments of sequence homology and phylogeny*. Nature Communications, **13**, 6968, 2022. https://doi.org/10.1038/s41467-022-34630-w
- **VeryFastTree 4.0**: César Piñeiro and Juan C. Pichel. *Efficient phylogenetic tree inference for massive taxonomic datasets: harnessing the power of a server to analyze 1 million taxa*. GigaScience, **13**, 1–12, 2024. https://doi.org/10.1093/gigascience/giae055
- **FastTree-2**: Morgan N. Price, Paramvir S. Dehal, and Adam P. Arkin. *FastTree 2 – Approximately Maximum-Likelihood Trees for Large Alignments*. PLoS ONE, **5**(3): e9490, 2010. https://doi.org/10.1371/journal.pone.0009490
