# Changelog

## Unreleased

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
