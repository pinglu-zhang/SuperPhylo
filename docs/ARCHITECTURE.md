# SuperPhylo Architecture & Module Design

## 1. Design Principles

1. **Clean Separation of Engines vs. Framework**:
   - Alignment (`SuperMUSCLE`) and ML tree search (`SuperFastTree` / `VeryFastTree`) live in their own dedicated repositories and are invoked via clean, configurable CLI adapters.
   - `SuperPhylo` owns everything around them: input QC, perturbation ensemble generation, MSA trimming, multi-GPU/multi-CPU replicate scheduling, **native C++17 SuperMRE consensus**, branch-length refitting, ensemble uncertainty/rogue analysis, taxonomic evaluation, and reproducible reporting.
2. **Scale-Free Performance (`10^2` to `5×10^5+` Taxa)**:
   - Computationally heavy per-leaf / per-column operations (`supermre`, streaming MSA trimming, 128-bit split evaluation) live in standalone C++17 + OpenMP binaries under `cpp/`.
   - Large intermediate alignments are stored compressed (`.afa.zst`) and staged in `/dev/shm` only during active compute.
3. **Resumable, Auditable, Paper-Grade Execution**:
   - Every replicate produces an atomic completion marker (`done.ok` / `*.json`) recording wall time, peak RSS, GPU VRAM, input/output SHA-256 hashes, and Gamma20 LogLk.
   - Re-running any stage automatically skips completed replicates.
4. **Zero Overfitting & Parameter Discipline**:
   - The core `supermre` binary has zero dataset-specific heuristics and zero CLI tuning knobs (`supermre <out.nwk> <tree1.nwk> ...`).

---

## 2. Six-Stage Pipeline Specification

### Stage 1: Input QC & Preparation (`src/superphylo/qc.py`)
- Validates FASTA formatting, detects alphabet (`protein` / `nucleotide`), checks duplicate or Newick-unsafe sequence IDs, and reports sequence length & ambiguity distributions.
- Optional exact-sequence deduplication (`dedup_map.tsv`) with lossless re-expansion or grafting onto the final tree when desired.

### Stage 2: Stratified Perturbation MSA Ensemble (`src/superphylo/msa.py`)
- Drives external `SuperMUSCLE` (`super5` for large datasets, `align` for small/medium datasets).
- Generates the stratified perturbation ensemble (default `K = 25`: `none_0` plus 4 guide-tree permutations `none`, `abc`, `acb`, `bca` × HMM perturbation seeds `1..6`; also supports smaller odd `K` such as `K = 13` or `K = 9`).
- Compresses alignments with `zstd` to minimize disk footprint and optionally computes unsupervised ensemble ranking (PairCC / BLOSUM62-MaxCC) for selecting a representative MSA.

### Stage 3: Streaming Alignment Trimming (`src/superphylo/trim.py` + planned `cpp/fast_trim.cpp`)
- Filters ultra-gappy alignment columns (default `gap90`: retain columns with `< 90%` gaps) and records raw vs. kept column counts, residue retention %, and trimmed MSA SHA-256.
- Designed for streaming zero-disk or `/dev/shm`-backed processing on 500K+ sequence MSAs.

### Stage 4: Replicate ML Tree Inference (`src/superphylo/tree.py`)
- Unified adapter for:
  - `SuperFastTree` (`-lg -gamma -double-precision -ext CUDA` / `AVX512` / `AVX2`),
  - `VeryFastTree` (`-lg -gamma -double-precision -ext AVX2` / `AVX512`),
  - `FastTree` / `IQ-TREE` (optional backends).
- Supports two execution topologies:
  1. **Single-node multi-worker** (e.g., `8 × 16t` CPU workers with memory gates for `>= 150K` taxa),
  2. **Shared-storage multi-GPU work-stealing** (atomic lock-directory workers across multiple GPU nodes).

### Stage 5: SuperMRE Consensus & Refitting (`cpp/supermre.cpp` + `src/superphylo/consensus.py`)
- **Core Algorithm (`cpp/supermre.cpp` — SuperMRE, Landmark-guided Tree-Median MRE)**:
  1. Parses arbitrary-degree unrooted Newick replicate trees, preserving both local support `s_e` and evolutionary branch lengths `l_e`.
  2. Computes scale-free branch evidence `w_e = s_e * l_e / (l_e + median_l)`.
  3. Locks the exact strict-majority (`> R/2`) backbone.
  4. Resolves remaining polytomies via root-independent metric tree-median projection + landmark stable-clade projection with modal attachment reconstruction (`regraft`) to prevent rogue sibling blocks from shattering deep splits + greedy split-level compatible maximum-evidence MRE.
  5. Guarantees a strictly binary (`N - 3` internal splits) unrooted consensus tree.
- **ML Branch-Length Refitting (optional)**:
  - Runs `SuperFastTree -nome -mllen -intree <consensus.nwk>` (or `VeryFastTree`) on the reference/MaxCC trimmed MSA so the final consensus tree carries maximum-likelihood branch lengths and Gamma20 LogLk alongside replicate support values.
- **Multi-Support Annotation**:
  - Annotates branches with exact replicate frequency (`f / R`), optional transfer/projected support, and optional SH-like local support.

### Stage 6: Downstream Phylogenetic & Ensemble Analysis (`src/superphylo/analysis/`)
1. **`topology.py`**: Fast Newick parser, 128-bit XOR split hashing, normalized Robinson-Foulds (nRF) distance, polytomy inspection, and pairwise replicate tree distance matrix.
2. **`rogue.py`**: Quantifies taxon-level and clade-level phylogenetic instability across the `R` replicate trees (identifies jumping rogue leaves and unstable deep junctions).
3. **`convergence.py`**: Evaluates ensemble saturation across increasing replicate counts (`K = 1, 5, 9, 13, 17, 21, 25`) to verify topology stabilization.
4. **`taxonomy.py`**: Computes taxonomic monophyly recovery and single-edge maximum clade F1 across taxonomic ranks (Phylum / Class / Order / Family / Genus / Supergroup) from standard TSV lineage tables (GTDB, RVMT, LucaProt, custom).
5. **`benchmark.py`** (+ planned `cpp/tree_eval.cpp`): Publication-grade evaluation against reference/true trees: `TreeAcc`, `Shallow`, `Mid`, `Deep`, `Backbone`, `Boundary`, `PhylumF1`, and `MRC` precision/coverage.
6. **`report.py`**: Generates structured `summary.json`, per-replicate & per-clade TSVs, and visualization-ready metadata tables (compatible with iTOL, ggtree, and FigTree).

---

## 3. Standard Output Directory Layout (`superphylo run -o <out_dir>`)

```text
<out_dir>/
├── run_config.json            # Resolved binaries, versions, flags, replicate spec
├── qc/
│   └── input_qc.json          # Sequence counts, length stats, alphabet, ID checks
├── msa/
│   ├── raw/                   # Replicate MSAs (.afa.zst)
│   └── trimmed/               # Trimmed MSAs (e.g. gap90/*.afa.zst)
├── trees/
│   ├── replicates/            # Individual replicate ML trees (<rep>.nwk + logs + telemetry)
│   ├── consensus_topo.nwk     # Strictly binary SuperMRE consensus topology
│   ├── consensus_mllen.nwk    # Consensus tree with ML refitted branch lengths (optional)
│   └── consensus_stats.json   # MRC/MRE split counts, projection rounds, elapsed_s
└── analysis/
    ├── ensemble_summary.json  # Pairwise RF, replicate stability, consensus summary
    ├── rogue_taxa.tsv         # Per-taxon instability ranking
    ├── convergence.tsv        # Topology stability vs replicate count K
    └── taxonomy_monophyly.tsv # Clade monophyly & single-edge F1 (when --taxonomy given)
```

---

## 4. Implementation Roadmap

- **Milestone 1 (Complete)**: Repository scaffold, build system (`Makefile` / `CMakeLists.txt` / `pyproject.toml`), core C++17 `SuperMRE` (`cpp/supermre.cpp`) engine, `superphylo` CLI & config/binary discovery, consensus wrapper, and `topology.py` core.
- **Milestone 2**: Native C++17 `cpp/fast_trim.cpp` (streaming `gap90` trimmer) and `cpp/tree_eval.cpp` (unified 128-bit RF/depth/monophyly evaluator), plus complete `qc.py`, `msa.py`, `trim.py`, and `tree.py` drivers.
- **Milestone 3**: Full `analysis/` suite (`rogue.py`, `convergence.py`, `taxonomy.py`, `report.py`) and end-to-end integration tests on small and large datasets.
