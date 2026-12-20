# Changelog

All notable changes to **SuperPhylo** are documented in this file.

## [1.0.0] - 2026-12-19

### Added
- **SuperMRE `Proj20` Consensus Engine (`cpp/supermre.cpp`)**:
  - Root-invariant damping reduces the weight of a polished split using the minimum observed frequency of staying on one side among sufficiently large regrafted clades whose attachment votes cross that split. For at least three replicates with collapse enabled, splits with `exact_count <= --collapse-exact` (default 1) must reach the projection threshold (default 0.20) to survive. Phase-2 residual splits in this group require at least `max(--collapse-proj, 0.50)`. Set `--strict-binary` or `--collapse-proj 0` to disable collapse.
  - CLI controls: `--collapse-proj`, `--collapse-exact`, `--strict-binary`, `--edge-table <tsv>`, `-l/--list`, `@trees.list`, `-t/--threads`, `-v/--version`, `-h/--help`, plus input file and leaf-set integrity checks.
- **Native C++17 + OpenMP Diagnostic Kernel (`cpp/superphylo_diag.cpp`, `bin/superphylo-diag`)**:
  - `diagnose`: 3-tier relative depth (`<1%`, `1%–5%`, `≥5%`) `EBC` vs `SH-like` traffic-light diagnostics (`GOLD`, `GREEN`, `YELLOW`, `RED_SH`, `UNSUPPORTED`), targeted `Perturbation-TBE` (`d ≤ 5%·|A|`) rogue-leaf vs deep-conflict disambiguation, top rogue-taxon attribution, and exact LCA leaf pairs for iTOL export.
  - `taxonomy`: Multi-rank exact unrooted single-edge best F1, ensemble monophyly recovery across `R` replicates, and shattered-clade anatomy (`CORE / SPLIT-OFF / INTERLEAVED`).
  - `benchmark`: Reference-tree RF/nRF/Precision/Recall/F1 stratified by relative depth (`1% / 5%` default) or absolute cuts.
  - `transfer-support` matches consensus splits and restores their EBC after branch-length refitting.
  - `trim`: Two-pass `O(ncols)`-RAM streaming gap-column MSA trimmer.
- **Production Pipeline, Reporting & Visualization (`src/superphylo/`)**:
  - Default `K = 25` stratified perturbation ensemble (`none_0` + 4 permutations × 6 seeds).
  - GPU workers set `CUDA_VISIBLE_DEVICES` and pass `-gpu` to SuperMUSCLE and `-ext CUDA` to superFastTree. Added `--msa-mode`, `--alphabet` and per-worker log archives.
  - Markdown and JSON reports, TSV tables, convergence curves and optional iTOL annotations.
- **Packaging, Examples & Documentation**:
  - Make and CMake installation targets, CI and bundled `examples/toy_20seq/` inputs.
