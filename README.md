# SuperPhylo

**SuperPhylo** is an end-to-end, ultra-large-scale phylogenetic inference, rogue-resistant consensus, and evolutionary analysis framework designed for datasets ranging from hundreds to **500,000+ sequences**.

SuperPhylo integrates two external high-performance core engines with a unified workflow, native C++17 consensus/scoring kernels, and downstream phylogenetic diagnostics:

- **Alignment Engine** (external): [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE) — GPU/CPU stratified perturbation multiple sequence alignment (`super5` / `align`)
- **Tree Inference Engine** (external): [SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree) (CUDA / AVX-512 / AVX2) or VeryFastTree 4 / FastTree-2
- **Everything Else (this repository)**:
  - Input FASTA QC & optional deduplication
  - Perturbation MSA ensemble orchestration & streaming column trimming (`gap90`, occupancy filtering)
  - Multi-GPU / multi-node / multi-CPU replicate tree scheduling with `/dev/shm` staging, telemetry, and atomic resume
  - Native C++17 **SuperMRE** — landmark-guided tree-median extended majority-rule consensus (`cpp/supermre.cpp`, `N = 510,871 × 25` trees in `< 10 s`) + optional ML branch-length refitting
  - Downstream phylogenetic analysis: rogue-taxon & clade stability diagnostics, replicate convergence curves, taxonomic monophyly / single-edge clade F1, and reference-tree benchmarking

## Architecture Overview

```text
FASTA Input
   │
   ├─► 1. qc        : Sequence QC, alphabet check, ID hygiene, optional deduplication
   ├─► 2. msa       : SuperMUSCLE stratified perturbation ensemble (K=13/25 replicates) + MaxCC ranking
   ├─► 3. trim      : Streaming MSA column trimming (e.g. gap90) & alignment stats
   ├─► 4. tree      : SuperFastTree (CUDA/CPU) or VeryFastTree parallel replicate inference
   ├─► 5. consensus : Native C++17 SuperMRE consensus + ML branch-length refit + support annotation
   └─► 6. analyze   : Rogue-taxon diagnostics, K-convergence, taxonomic monophyly, benchmark scoring & reports
```

See [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) for the complete module design and data contracts.

## Quick Start

### 1. Build Native C++17 Engines

```bash
make
# or:
cmake -B build && cmake --build build
```

This compiles `bin/supermre` (C++17 + OpenMP, zero external dependencies).

### 2. Install Python CLI (`superphylo`)

```bash
pip install -e .
superphylo doctor
```

### 3. CLI Subcommands

```bash
# Run full end-to-end SuperPhylo pipeline
superphylo run -i seqs.fa -o out_dir --replicates 25 --tree-engine superfasttree

# Run individual stages
superphylo qc -i seqs.fa -o out_dir/qc
superphylo msa -i seqs.fa -o out_dir/msa --replicates 25
superphylo trim -i out_dir/msa -o out_dir/trimmed --max-gap 0.90
superphylo tree -i out_dir/trimmed -o out_dir/trees --engine superfasttree
superphylo consensus -o consensus.nwk out_dir/trees/*.nwk
superphylo analyze --consensus consensus.nwk --replicates out_dir/trees/*.nwk --taxonomy tax.tsv -o out_dir/analysis
superphylo eval --pred consensus.nwk --truth true_tree.nwk --taxonomy tax.tsv
```

## Repository Structure

```text
SuperPhylo/
├── cpp/                     # Standalone C++17 + OpenMP high-performance kernels
│   └── supermre.cpp         # SuperMRE: landmark-guided tree-median MRE consensus engine
├── src/superphylo/          # Python workflow orchestration & phylogenetic analysis package
│   ├── cli.py               # Unified `superphylo` CLI entrypoint
│   ├── config.py            # Run configuration & external binary discovery
│   ├── runner.py            # Process runner, /dev/shm staging, telemetry, atomic checkpoints
│   ├── qc.py                # Input FASTA QC & deduplication
│   ├── msa.py               # SuperMUSCLE perturbation ensemble driver
│   ├── trim.py              # Column trimming & alignment filtering
│   ├── tree.py              # SuperFastTree / VeryFastTree multi-worker scheduler
│   ├── consensus.py         # SuperMRE consensus wrapper + ML branch-length refitting
│   ├── pipeline.py          # End-to-end orchestrator
│   └── analysis/            # Downstream phylogenetic & ensemble analysis modules
│       ├── topology.py      # Newick parser, 128-bit split hashing, RF & polytomy metrics
│       ├── rogue.py         # Rogue-taxon & clade instability diagnostics
│       ├── convergence.py   # Subsampling convergence analysis (K = 1..R)
│       ├── taxonomy.py      # Taxonomic monophyly & single-edge clade F1
│       ├── benchmark.py     # Reference-tree stratified evaluation
│       └── report.py        # Summary tables & visualization-ready exports
├── workflows/               # Reusable execution presets (e.g. stratified 25-rep ensemble)
├── docs/                    # Architecture and design documentation
└── tests/                   # Unit & integration tests
```

## License

GNU General Public License v3.0 (GPL-3.0).
