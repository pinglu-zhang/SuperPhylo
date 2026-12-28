# Changelog

## [1.0.0] - 2026-12-28

### Added

- **Single unified CPU + CUDA distribution**: `superphylo run` executes on **CPU by default** and enables CUDA 12 GPU acceleration via `-gpu` / `--gpu` (or `--gpus 0,1`), automatically warning and falling back to CPU per stage when no compatible NVIDIA GPU or CUDA-enabled engine is available, plus cgroup / `SLURM_CPUS_PER_TASK` CPU quota detection and worker-aware default thread division.
- **Cross-platform support & Conda recipes**: Prebuilt Conda packages (`malab` channel) and CI coverage across **Linux x86_64** (unified CPU + CUDA 12, `glibc >= 2.17`, Volta `sm_70`–Blackwell `sm_120`), **macOS Apple Silicon (`osx-arm64`, Apple Clang + Conda `llvm-openmp` or `OPENMP=0`)**, and **Windows x86_64 (`win-64`, static MinGW-w64 UCRT64 binaries with automatic Conda `Library/bin` discovery)**, plus unified single-image Docker (`pingluzhang/superphylo`) and checked-in Conda recipes for all three platforms and `noarch` under `packaging/conda/`.
- End-to-end 25-replicate stratified perturbation workflow (`superphylo run`) orchestrating `SuperMUSCLE`, streaming `gap90` trimming, `SuperFastTree` / `VeryFastTree`, `supermre`, and downstream diagnostics, with `--dry-run` plan previews, resumable SHA-256 checkpoints, and multi-GPU / SLURM job-array sharding (`--replicate`, `--compact-work`).
- Native C++17 + OpenMP `supermre` engine implementing landmark-guided tree-median `Proj20` consensus with root-invariant median replicate branch lengths, `-o`/`--out` overwrite protection, `--binary-out`, and `--strict-binary`.
- `Proj20`-preserving ML branch-length refitting (`--refit` / `--preset accurate`), fitting branch lengths on the pre-collapse binary topology and contracting collapsed splits back while transferring EBC supports.
- Native C++17 + OpenMP `superphylo-diag` engine for depth-stratified EBC/SH diagnostics, Perturbation-TBE across low-EBC and yellow mid/deep splits, rogue-taxon attribution, multi-rank taxonomy monophyly/Clade F1, reference-tree benchmarking, support transfer, and streaming alignment trimming.
- Root-invariant `O(N)` unclassified/novel sequence placement (`placement_<rank>.tsv`, `novel_clades_<rank>.tsv`) and streamlined `superphylo analyze`: accepts a completed run directory (defaulting to `<run_dir>/analysis/` without overwriting the original report), a directory of trees or multiple tree files (auto-building a SuperMRE consensus tree and diagnosing it in one command), or a single Newick tree (`-r` accepts directories, files, or `@list.txt`, with automatic EBC vs. SH detection and zero-disk-write `--json` mode).
- Input QC handling `.gz`/`.zst` FASTA, per-sequence length & ambiguity stats (`seq_stats.tsv`), protein stop-codon (`*`) checks, post-trim all-gap fragment warnings, reversible Newick ID sanitization, optional sequence deduplication with `--restore-duplicates`, and `--root midpoint|minvar|outgroup|outgroup-tolerant` rooting.
- Lean output layout (`superphylo.nwk` and pyramid `report.md` at root; offline `visualization/superphylo.nhx` by default with opt-in `--itol` and `--dual-support`; non-empty tables in `supplementary/`).
- Bundled 20-taxon example (`examples/toy_20seq/`), GPU integration test suite (`tests/test_gpu_integration.py`), step-by-step manual CLI workflow documentation (`docs/USER_GUIDE.md`), `Makefile` install target, unified `Dockerfile`, and `CITATION.cff`.

### Compatibility and limitations

Prebuilt Conda packages cover Linux x86_64 (`glibc >= 2.17`, unified CPU + static CUDA 12 `sm_70`–`sm_120`), macOS Apple Silicon (`osx-arm64`, macOS 11+, CPU), Windows x86_64 (`win-64`, static CPU; GPU available via Docker Desktop or WSL2 + Conda), and `noarch` Python 3.9+. Use matching versions of `superphylo`, `supermre`, and `superphylo-diag`. See [installation](docs/INSTALLATION.md) and [validation](docs/VALIDATION.md).
