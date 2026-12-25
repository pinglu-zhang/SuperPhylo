# Changelog

## Unreleased

- Added SLURM/cgroup CPU quota detection (`sched_getaffinity` and `SLURM_CPUS_PER_TASK`), cross-node replicate sharding (`--replicate`), `--compact-work` trimmed-MSA cleanup, PID-unique atomic temp files, offline NHX annotated tree export (`nhx/*.nhx`), protein trailing stop-codon (`*`) stripping with internal-stop warnings, post-trim all-gap fragment warnings, and `CITATION.cff`.
- `--device auto` now automatically enables CUDA for `SuperMUSCLE` as well as `SuperFastTree` when visible NVIDIA GPUs and CUDA builds are present, logging per-stage device assignments (`msa=...`, `tree=...`).
- `supermre` adds `-o`/`--out`, positional overwrite protection against wildcard mistakes (`supermre *.nwk`), `--binary-out`, and root-invariant median replicate branch lengths (`--no-branch-lengths` to omit).
- `superphylo run --refit` (and `--preset accurate`) now supports `Proj20` multifurcating consensus trees by fitting ML branch lengths on the pre-collapse binary MRE tree and contracting the exact collapsed edges back while preserving EBC supports.
- Added `--restore-duplicates` (re-grafts deduplicated identical sequences as zero-length sister tips), `--outgroup` rooting, upfront `--msa` header consistency/Newick-ID validation, periodic heartbeats with live log paths for long tasks (`SUPERPHYLO_HEARTBEAT_S`), worker-aware default thread division, ID-restored `single_tree.nwk` + `itol/single_tree/` exports, `LCA Leaf Pair` column in `report.md`, and a warning when `analyze` runs default `--support-kind sh` on consensus EBC labels.
- Added `superphylo run --dry-run` to print the input paths, replicate schedule, stages, tool paths and thread budget as JSON.
- Added `support_kind` to the top level of consensus and `superphylo analyze` summaries. Reports describe transfer frequencies and keep reference comparisons separate.
- `run` checks that `--max-gap` lies in [0, 1] and rejects GPU tree inference with `--engine veryfasttree` before starting work.
- Both native commands print help to stdout and prefix errors with the command name.

## [1.0.0] - 2026-12-19

### Added

- SuperMRE consensus with landmark projection, optional split collapse, per-edge statistics and leaf-set checks. See the [collapse rules](docs/DIAGNOSTICS.md).
- Native support for split diagnostics, transfer distances, multi-rank taxonomy, reference-tree comparisons and streaming gap trimming.
- A 25-replicate workflow with CPU and GPU workers, input QC, checkpoints and optional ML branch-length refitting. Support transfer uses 128-bit keys to match bipartitions.
- Markdown reports, TSV and JSON exports, convergence tables, iTOL annotations and a [20-taxon example](examples/toy_20seq/README.md).
- Make and CMake installation targets and release checks.

### Compatibility and limitations

Use matching versions of `superphylo`, `supermre` and `superphylo-diag`.
See [validation](docs/VALIDATION.md) for program versions, build requirements and test scope.
