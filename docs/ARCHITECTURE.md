# SuperPhylo Architecture & Module Design (`v1.0.0`)

## 1. Design Principles

1. **Clean Separation of Engines vs. Framework**:
   - Alignment ([SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE)) and ML tree search ([superFastTree](https://github.com/pinglu-zhang/SuperFastTree) / `VeryFastTree`) live in their own dedicated repositories and are invoked via clean, logged CLI adapters.
   - `SuperPhylo` owns everything around them: input QC & reversible ID sanitization, stratified perturbation MSA scheduling, streaming alignment trimming, multi-GPU / multi-worker replicate execution, **native C++17 `SuperMRE` (`Proj20`) consensus**, EBC-preserving ML branch-length refitting, **native C++17 depth-stratified diagnostics & Perturbation-TBE rogue detection**, multi-rank taxonomic clade anatomy, iTOL v5 export, and Markdown/JSON reporting.
2. **Native tools and Python fallbacks**
   - The Python 3.9+ package uses the standard library. Consensus and convergence require `supermre`. Native transfer diagnostics require `superphylo-diag`. The Python fallback reports unavailable metrics. A full FASTA run also needs SuperMUSCLE and a tree engine. Reading `.zst` files requires the zstd CLI.
   - The default SuperPhylo Make and CMake builds use the compiler’s target. `PORTABLE=1` or `-DPORTABLE=ON` adds `-march=x86-64-v3`, which requires a compatible CPU.
   - Raw alignments are `work/msa/raw/<rep>.afa` and are removed after trimming unless retained. Compressed supplied alignments can be staged in shared memory or on disk.
3. **Checkpoints and logging**
   - Every replicate produces an atomic completion marker (`.json`) recording wall time and parameters, while engine `stderr` is archived under `work/logs/`.
   - Reuse requires matching stage options, input and engine identities and output hashes. QC, alignment and tree checkpoints include alignment mode and alphabet.
   - Stage progress goes strictly to `stderr`; final structured JSON goes strictly to `stdout`.

---

## 2. Native C++17 + OpenMP Kernels (`cpp/`)

### `cpp/supermre.cpp` (`bin/supermre`)
Landmark-guided Tree-Median Extended Majority-Rule Consensus (`SuperMRE`):
1. Parses arbitrary-degree unrooted Newick replicate trees in parallel (validating consistent taxon sets across replicates), preserving local support `s_e` and branch length `l_e`.
2. Computes scale-free branch evidence `w_e = s_e · l_e / (l_e + median_l)`.
3. Locks the exact strict-majority (`> R/2`) backbone.
4. Resolves remaining polytomies via root-independent metric tree-median projection + landmark stable-clade projection with modal attachment reconstruction (`regraft`) + greedy split-level compatible MRE.
5. Root-invariant damping reduces the weight of a polished split using the minimum observed frequency of staying on one side among sufficiently large regrafted clades whose attachment votes cross that split. For at least three replicates with collapse enabled, splits with `exact_count <= --collapse-exact` (default 1) must reach the projection threshold (default 0.20) to survive. Phase-2 residual splits in this group require at least `max(--collapse-proj, 0.50)`. Set `--strict-binary` or `--collapse-proj 0` to disable collapse.

### `cpp/superphylo_diag.cpp` (`bin/superphylo-diag`)
Unified 5-subcommand native diagnostic and utility kernel using 128-bit SplitMix64 XOR bipartition hashing:
1. `diagnose` computes exact EBC and depth tiers. Native TBE defaults to 500 candidate edges and lists at most 500 rogue taxa. See [field definitions](DIAGNOSTICS.md).
2. `taxonomy` scores unrooted clade F1. Each active batch uses up to 64 integer counters per node in addition to tree storage. Use `--tax-col phylum` or a 0-based index. Column 0 is `leaf_id` and column 1 is the first rank. `--tax-col all` selects every rank. With no header, two columns give rank `taxon` and wider tables use `rank_1`, `rank_2` and so on.
3. **`benchmark`**: Depth-stratified Robinson-Foulds, normalized RF, Precision, Recall, and F1 against a reference tree.
4. **`transfer-support`**: Transfers exact EBC split supports from a consensus tree onto a branch-length-refitted (`-nome -mllen`) tree in `O(N)`.
5. **`trim`**: Two-pass `O(ncols)`-RAM streaming alignment gap-column filter.

---

## 3. Six-Stage Pipeline Specification (`src/superphylo/`)

| Stage | Module | Responsibilities |
| :--- | :--- | :--- |
| **1. Input QC** | `qc.py` | Streaming FASTA/gzip/zstd inspection, protein/nucleotide alphabet detection, duplicate/unsafe Newick ID detection, reversible ID sanitization (`id_map.tsv`), optional exact-sequence deduplication (`dedup_map.tsv`). |
| **2. Stratified MSA** | `msa.py` | Runs `-super5` by default or `-align` per seed and permutation. Only Super5 receives explicit alphabet flags. `fast` takes the first nine entries of [default_p25.json](../workflows/default_p25.json) in order, `none_0`, `none_1`, `none_2`, `none_3`, `none_4`, `none_5`, `none_6`, `abc_1` and `abc_2`. |
| **3. Streaming Trim** | `trim.py` | Wraps `superphylo-diag trim` (with pure-Python fallback) for `gap90` filtering on plain, `.gz`, or `.zst` alignments. |
| **4. Replicate ML Trees** | `tree.py` | Drives `superFastTree` / `VeryFastTree` with auto protein/DNA models (`-lg` / `-nt -gtr`), multi-GPU `CUDA_VISIBLE_DEVICES` work queues or multi-worker CPU scheduling, `/dev/shm` staging, atomic checkpoints, and per-replicate log archiving. |
| **5. Consensus & Refit** | `consensus.py` | Runs `bin/supermre` (`Proj20` or `--strict-binary`), optional `-nome -mllen` ML branch-length refit + `superphylo-diag transfer-support` (preserving EBC values), and reversible original leaf-ID restoration (`restore_leaf_ids`). |
| **6. Analysis** | `analysis/` | Diagnostics, taxonomy, reference comparisons, convergence, reports and iTOL export. Convergence uses ordered prefixes of size `1, 3, 5, 9, 13, 17, 21, 25` up to the available count R, appending R if absent. The first tree represents K=1. `convergence.tsv` reports normalized RF distance to the full consensus. |

---

## 4. Repository Layout

```text
SuperPhylo/
├── cpp/
│   ├── supermre.cpp              # Native C++17 SuperMRE (Proj20) engine
│   └── superphylo_diag.cpp       # Native C++17 diagnose/taxonomy/benchmark/transfer-support/trim kernel
├── src/superphylo/
│   ├── __init__.py               # Version 1.0.0
│   ├── cli.py                    # Unified CLI: superphylo run | analyze | check
│   ├── config.py                 # Presets, ToolPaths discovery, RunConfig, stratified_replicates()
│   ├── runner.py                 # Subprocess runner with log archiving, progress logging & atomic JSON
│   ├── pipeline.py               # 6-stage orchestrator
│   ├── qc.py / msa.py / trim.py / tree.py / consensus.py
│   └── analysis/                 # diagnostics.py, taxonomy.py, benchmark.py, convergence.py, topology.py, rogue.py, report.py
├── examples/toy_20seq/           # Self-contained 1-minute demo (seqs, taxonomy, truth, 6 replicate trees)
├── docs/                         # 7 Markdown guides (README, INSTALLATION, USER_GUIDE, DIAGNOSTICS, CLI_REFERENCE, TROUBLESHOOTING, ARCHITECTURE)
├── workflows/default_p25.json    # Reference v1.0.0 workflow specification
├── tests/test_smoke.py           # Automated unit & end-to-end integration test suite
├── Makefile & CMakeLists.txt     # Native build systems with PORTABLE=1 / -DPORTABLE=ON & install targets
├── Dockerfile                    # Portable multi-stage container image
└── .github/workflows/ci.yml      # GitHub Actions CI (-Wall -Wextra -Werror + unittest + toy demo)
```
