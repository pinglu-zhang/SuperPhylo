# Troubleshooting & FAQ

## 1. `superphylo check` Shows `supermuscle: null` or `superfasttree: null`

**Symptom**: `ready_core` is `true`, but `ready_end_to_end` is `false`.

**Fix**:
- If you only need `supermre` or `superphylo analyze` on existing trees, you do **not** need `SuperMUSCLE` or `SuperFastTree`.
- For end-to-end `superphylo run`, install [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE) and [SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree), then either add their binaries to `PATH` or point directly to them:
  ```bash
  export SUPERPHYLO_SUPERMUSCLE=/path/to/SuperMUSCLE/bin/supermuscle
  export SUPERPHYLO_SUPERFASTTREE=/path/to/SuperFastTree/build-cpu/superfasttree
  superphylo check
  ```

---

## 2. Sequence Headers Contain `:`, `(`, `)`, `,`, or Spaces (Truncated Tip Labels)

**Symptom**: Databases like LucaProt/RVMT often use headers like `>SG001|contig123:75-340`. Raw FastTree/VeryFastTree strips everything from the first `:` onward, causing duplicate tip names or mismatches against `taxonomy.tsv`.

**Fix**:
- `superphylo run` enables `--sanitize-ids auto` by default: it detects unsafe IDs during Stage 1 QC, replaces them with clean tokens (`SP0000001`, ...), records the mapping in `work/qc/id_map.tsv`, and restores the exact original (properly Newick-quoted) labels on `superphylo.nwk`.
- If you already ran tree inference externally and have quoted IDs in your Newick file (`'SG001|contig123:75-340'`), both `supermre` and `superphylo-diag` parse single- and double-quoted Newick labels natively.

---

## 3. `Unknown leaf label` or `Leaf count mismatch` in `supermre` / `superphylo-diag`

**Symptom**: `[supermre error] Unknown leaf label ...` when combining replicate trees.

**Cause**: All replicate trees passed to `supermre` or `superphylo-diag diagnose` must share the **exact same taxon set**. Common causes include:
- One replicate failed silently or was truncated mid-write,
- One replicate came from a deduplicated or differently sanitized FASTA, or
- A non-tree file was matched by a shell glob (`trees/*.nwk` accidentally including a pruned subset tree).

**Fix**: Inspect leaf counts quickly with `superphylo analyze --tree <each.nwk>` or pass an explicit `@trees.list` file listing verified replicate trees.

---

## 4. `Illegal instruction (SIGILL)` on Cluster Compute Nodes

**Symptom**: `bin/supermre` or `bin/superphylo-diag` runs on the login node but crashes with `Illegal instruction` on older worker nodes.

The default SuperPhylo Make and CMake builds use the compiler’s target. `PORTABLE=1` or `-DPORTABLE=ON` adds `-march=x86-64-v3`, which requires a compatible CPU. An incompatible CPU target or custom compiler flags can cause this error.

Rebuild on the target host. Use the portable option below only on x86-64-v3 or newer hosts.
```bash
make clean && make PORTABLE=1
# or CMake:
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DPORTABLE=ON && cmake --build build -j
```

---

## 5. Out of Space in `/dev/shm` During Large Runs (`> 100K` Taxa)

**Symptom**: `No space left on device` while decompressing `.afa.zst` alignments inside a Docker container (default Docker `/dev/shm` is only 64 MB) or a small-tmpfs node.

Check the staging path and estimated size in progress output. Reduce concurrent workers or use disk staging.
- Either disable `/dev/shm` staging:
  ```bash
  superphylo run -i seqs.fa -o out_dir --no-shm
  ```
- Or enlarge Docker's shared memory mount (`docker run --shm-size=16g ...`).

---

## 6. Out of Memory (OOM) or CPU Thread Oversubscription

**Symptom**: System swaps heavily or OOM-kills `SuperFastTree` / `SuperMUSCLE` when running multiple concurrent workers.

**Fix**:
- Check `effective_workers × threads` in `work/run_config.json`. With a GPU list, the worker limit is the number of distinct IDs, capped by the replicate count.
- Start with one worker and measure peak memory before scaling the number of workers.

---

## 7. Frequently Asked Questions

### Q: Why does `superphylo.nwk` contain multifurcations (polytomies) by default?
For at least three replicates with collapse enabled, splits with `exact_count <= --collapse-exact` (default 1) must reach the projection threshold (default 0.20) to survive. Phase-2 residual splits in this group require at least `max(--collapse-proj, 0.50)`. Set `--strict-binary` or `--collapse-proj 0` to disable collapse.

### Q: When I use `--refit` (or `--preset accurate`), do I lose EBC support values?
SuperPhylo transfers EBC back to the refitted tree and checks leaf sets, topology and support coverage. See `work/logs/refit.log` for the tree-engine log. A multifurcating consensus skips refitting.

### Q: Can I run `superphylo analyze` on trees built with IQ-TREE, RAxML-NG, or FastTree?
Supply Newick trees with matching unique leaf labels. Specify `--support-kind ebc` for a consensus or `--support-kind unknown` for uninterpreted labels.

### Q: How many replicates (`K`) should I use?
`fast` takes the first nine entries of [default_p25.json](../workflows/default_p25.json) in order, `none_0`, `none_1`, `none_2`, `none_3`, `none_4`, `none_5`, `none_6`, `abc_1` and `abc_2`. Convergence uses ordered prefixes of size `1, 3, 5, 9, 13, 17, 21, 25` up to the available count R, appending R if absent. The first tree represents K=1. `convergence.tsv` reports normalized RF distance to the full consensus.
