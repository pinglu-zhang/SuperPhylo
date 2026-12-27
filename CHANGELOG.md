# Changelog

## [1.0.0] - 2026-12-26

### Added

- End-to-end 25-replicate stratified perturbation workflow (`superphylo run`) orchestrating `SuperMUSCLE`, streaming `gap90` trimming, `SuperFastTree` / `VeryFastTree`, `supermre`, and downstream diagnostics, with `--dry-run` plan previews, resumable SHA-256 checkpoints, and multi-GPU / SLURM job-array sharding (`--replicate`, `--compact-work`).
- Automatic GPU detection (`--device auto`) dispatching CUDA for both `SuperMUSCLE` and `SuperFastTree` when compatible builds and NVIDIA GPUs are present, plus cgroup / `SLURM_CPUS_PER_TASK` CPU quota detection and worker-aware default thread division.
- Native C++17 + OpenMP `supermre` engine implementing landmark-guided tree-median `Proj20` consensus with root-invariant median replicate branch lengths, `-o`/`--out` overwrite protection, `--binary-out`, and `--strict-binary`.
- `Proj20`-preserving ML branch-length refitting (`--refit` / `--preset accurate`), fitting branch lengths on the pre-collapse binary topology and contracting collapsed splits back while transferring EBC supports.
- Native C++17 + OpenMP `superphylo-diag` engine for depth-stratified EBC/SH diagnostics, Perturbation-TBE across low-EBC and yellow mid/deep splits, rogue-taxon attribution, multi-rank taxonomy monophyly/Clade F1, reference-tree benchmarking, support transfer, and streaming alignment trimming.
- Root-invariant `O(N)` unclassified/novel sequence placement (`placement_<rank>.tsv`, `novel_clades_<rank>.tsv`) and simplified `superphylo analyze` accepting a completed run directory or Newick tree with `--support-kind auto`.
- Input QC handling `.gz`/`.zst` FASTA, per-sequence length & ambiguity stats (`seq_stats.tsv`), protein stop-codon (`*`) checks, post-trim all-gap fragment warnings, reversible Newick ID sanitization, optional sequence deduplication with `--restore-duplicates`, and `--root midpoint|minvar|outgroup|outgroup-tolerant` rooting.
- Lean output layout (`superphylo.nwk` and pyramid `report.md` at root; offline `visualization/superphylo.nhx` by default with opt-in `--itol` and `--dual-support`; non-empty tables in `supplementary/`).
- Bundled 20-taxon example (`examples/toy_20seq/`), `Makefile` install target, `Dockerfile`, `CITATION.cff`, Conda (`malab` channel), and Docker Hub (`pingluzhang/superphylo`) distributions.

### Compatibility and limitations

Prebuilt Linux x86_64 Conda packages target `glibc >= 2.17` and Python 3.9+, with CUDA 12 builds covering Volta (`sm_70`) through Blackwell (`sm_120`). Use matching versions of `superphylo`, `supermre`, and `superphylo-diag`. See [installation](docs/INSTALLATION.md) and [validation](docs/VALIDATION.md).
