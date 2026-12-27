# Troubleshooting & FAQ

## 1. `superphylo check` Shows `supermuscle: null` or `superfasttree: null`

**Symptom**: `ready_core` is `true`, but `ready_end_to_end` is `false`.

**Fix**:
- If you only need `supermre` or `superphylo analyze` on existing trees, you do **not** need `SuperMUSCLE` or `SuperFastTree`.
- For end-to-end `superphylo run`, either install the all-in-one Conda/Docker bundle ([INSTALLATION.md](INSTALLATION.md)), or install [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE) and [SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree) and add them to `PATH` (or set `SUPERPHYLO_SUPERMUSCLE` / `SUPERPHYLO_SUPERFASTTREE`).

---

## 2. Sequence Headers Contain `:`, `(`, `)`, `,`, or Spaces (Truncated Tip Labels)

A colon in an unquoted Newick label can be parsed as a branch-length delimiter (for example `>SG001|contig123:75-340`).

- For FASTA input, `--sanitize-ids auto` maps unsafe IDs to clean tokens during QC and restores the original IDs in `superphylo.nwk` (and optional `--export-single-tree`), quoting them where Newick requires and recording the mapping in `work/qc/id_map.tsv`.
- If you already have quoted IDs in an external Newick tree, both `supermre` and `superphylo-diag` parse single- and double-quoted Newick labels natively.

---

## 3. `Unknown leaf label` or `Leaf count mismatch` in `supermre` / `superphylo-diag`

**Symptom**: `supermre: error: Unknown leaf label ...` when combining replicate trees.

**Cause**: All replicate trees must share the exact same taxon set. Common causes include a truncated replicate tree, mixing deduplicated and non-deduplicated runs, or a shell glob matching an unrelated Newick file.

**Fix**: Inspect leaf counts with `superphylo analyze --tree <each.nwk>` or pass an explicit `@trees.list` file.

---

## 4. `Illegal instruction (SIGILL)` on Cluster Compute Nodes

**Symptom**: `supermre` or `superphylo-diag` runs on the login node but crashes with `Illegal instruction` on older worker nodes.

**Fix**: Avoid `-march=native` when compiling for heterogeneous nodes. Either use the prebuilt `glibc >= 2.17` Conda packages (where `supermre` and `superphylo-diag` target generic `x86-64`), or rebuild from source with `make clean && make` (or `make PORTABLE=1` on x86-64-v3 nodes).

---

## 5. Out of Space in `/dev/shm` During Alignment Staging

**Symptom**: `No space left on device` while decompressing `.afa.zst` alignments inside a Docker container (default Docker `/dev/shm` is 64 MB) or a small-tmpfs node.

**Fix**: Either pass `--no-shm` to stage on disk instead, or enlarge Docker's shared memory mount (`docker run --shm-size=16g ...`).

---

## 6. Out of Memory (OOM) or CPU Thread Oversubscription

**Fix**: Check `effective_workers × threads` in `work/run_config.json`. Start with `--workers 1` to measure peak memory on a representative dataset before increasing concurrency. On large datasets, pass `--compact-work` to remove intermediate trimmed MSAs once consensus completes.

---

## 7. Frequently Asked Questions

### Q: Why does `superphylo.nwk` contain multifurcations (polytomies) by default?
By default, `SuperMRE` (`Proj20`) collapses unsupported splits that appear in at most 1 replicate (`--collapse-exact 1`) and fail the projection support cutoff (`--collapse-proj 0.20`). Pass `--strict-binary` to force a fully resolved binary tree. See [DIAGNOSTICS.md](DIAGNOSTICS.md#4-supermre-proj20-consensus--unsupported-collapse).

### Q: When I use `--refit` (or `--preset accurate`), do I lose EBC supports or `Proj20` multifurcations?
No. When `Proj20` collapses splits, SuperPhylo fits ML branch lengths (`SuperFastTree -nome -mllen`) on the pre-collapse binary MRE topology (`--binary-out`), contracts the exact collapsed edges back, and transfers EBC supports onto every surviving internal split. See `work/logs/refit.log` for the engine log.

### Q: Can I run `superphylo analyze` on trees built with IQ-TREE, RAxML-NG, or FastTree?
Yes. Run `superphylo analyze target.nwk -r reps/*.nwk -o analysis_out` with matching unique leaf labels; `--support-kind auto` detects consensus `ebc` vs single-tree `sh` automatically, or pass `--support-kind bootstrap`/`unknown` explicitly.

### Q: How many replicates (`K`) should I use?
Use `--preset balanced` (`K=25`, default) for publication-grade analyses, or `--preset fast` (`K=9`) for rapid exploratory runs. Pass `--convergence` to `superphylo analyze` to inspect how topology nRF stabilizes as `K` grows (see [DIAGNOSTICS.md](DIAGNOSTICS.md#6-replicate-convergence-curve---convergence)).
