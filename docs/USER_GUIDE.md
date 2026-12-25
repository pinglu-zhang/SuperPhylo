# User Guide (`superphylo run`)

`superphylo run` can start from FASTA or supplied alignments. A full FASTA run uses six stages.

```text
[1/6 QC] -> [2/6 MSA] -> [3/6 Trim] -> [4/6 Tree] -> [5/6 SuperMRE (+ optional Refit)] -> [6/6 Analyze]
```

On restart, SuperPhylo validates the input hashes, effective options, engine identity and output sizes and SHA-256 hashes in each stage checkpoint. Changing a tree model invalidates the affected trees and consensus. It can still reuse valid trimmed alignments after raw files have been removed.

---

## Preview a run

```bash
superphylo run -i seqs.fa -o out_dir --workers 3 -t 4 --device cpu --dry-run
superphylo run --msa alignments/ -o from_msa --until tree --dry-run
```

Read the JSON on stdout to check the ordered inputs, replicate names, stages and thread budget.
The first example schedules up to three workers with four threads each. The second starts
with supplied alignments and stops after tree inference. Remove `--dry-run` to execute.

Previewing only checks options, paths and file metadata. It leaves the output path untouched,
including when `--force` is set. Sequence QC, alphabet detection, checkpoint reuse and tool
version and CUDA checks are deferred. Use `superphylo check` for executable probes.
See the [plan fields](CLI_REFERENCE.md#execution-plan).

## 1. Choosing a Preset & Replicate Count

| Preset | Replicates (`K`) | Branch-Length Refit | Recommended Use Case |
| :--- | :---: | :---: | :--- |
| `--preset fast` | `9` | Off | First nine entries of the default schedule |
| `--preset balanced` *(default)* | `25` | Off | Stratified ensemble (`none_0` + 4 guide-tree perms × 6 seeds) |
| `--preset accurate` | `25` | On (`--refit`) | Refit branch lengths on a binary consensus and transfer EBC labels |

For FASTA input, `-k` sets a positive replicate count. `fast` takes the first nine entries of [default_p25.json](../workflows/default_p25.json) in order, `none_0`, `none_1`, `none_2`, `none_3`, `none_4`, `none_5`, `none_6`, `abc_1` and `abc_2`.

### Branch-length refitting

When replicate trees include branch lengths, `supermre` writes median replicate branch lengths directly onto `superphylo.nwk` (omit with `--no-branch-lengths` in standalone `supermre`).

`--refit` and `--preset accurate` optimize full ML branch lengths with `SuperFastTree -nome -mllen` while preserving `Proj20` multifurcations: when `Proj20` collapses unsupported splits, `supermre --binary-out` saves the pre-collapse binary MRE tree, ML branch lengths are fitted on that binary topology, and the exact collapsed edges are contracted back while transferring EBC supports onto every surviving split.

The engine log is saved in `work/logs/refit.log`. SuperPhylo requires identical leaf sets, zero normalized RF distance and a matched EBC support for every surviving internal edge before using the refitted tree.

```bash
# Default balanced run (K=25, auto protein/DNA detection, auto CPU/GPU)
superphylo run -i seqs.fa -o out_dir

# Request a binary consensus, refit and taxonomy
superphylo run -i seqs.fa -o out_dir --preset accurate --strict-binary --tax taxonomy.tsv

# Custom replicate count (e.g. K=13)
superphylo run -i seqs.fa -o out_dir -k 13
```

---

## 2. Stratified Perturbation Design

By default (`K = 25`), SuperPhylo runs `supermuscle -super5` with the following combinations.
- `none_0`: unperturbed baseline (`-perm none -perturb 0`)
- 4 guide-tree joining permutations (`none`, `abc`, `acb`, `bca`) × 6 HMM perturbation seeds (`1..6`)

`--msa-mode align` selects the all-pairs command for each replicate. Both commands receive one permutation and seed per invocation. SuperMUSCLE’s standalone `-align -stratified -replicates 6` instead uses seeds 0 through 5 for 24 alignments.

Convergence uses ordered prefixes of size `1, 3, 5, 9, 13, 17, 21, 25` up to the available count R, appending R if absent. The first tree represents K=1. `convergence.tsv` reports normalized RF distance to the full consensus.

---

## 3. Multi-GPU & Multi-Worker Scheduling

### Multi-GPU Execution

Pass unique nonnegative CUDA indices with `--gpus`. One worker per listed GPU runs up to the replicate count. Each process sees its assigned device in `CUDA_VISIBLE_DEVICES`. The scheduler passes `-gpu` to SuperMUSCLE and `-ext CUDA` to SuperFastTree.

```bash
# Run across 4 GPUs (16 CPU threads per worker)
superphylo run -i seqs.fa -o out_dir --gpus 0,1,2,3 -t 16
```

### Multi-Node / SLURM Job-Array Sharding (`--replicate`)

For very large datasets on HPC clusters, distribute replicates across a SLURM job array (`#SBATCH --array=0-24`) sharing one output directory, then run a final merge command without `--replicate`:

```bash
# Array job: each task aligns, trims, and builds its own replicate tree
superphylo run -i large.fa -o shared_out --replicate "$SLURM_ARRAY_TASK_ID" --gpus 0

# Merge job (after array completes): reuses all 25 cached trees and runs SuperMRE + Analyze
superphylo run -i large.fa -o shared_out --compact-work
```

Default thread allocation respects Linux cgroups (`sched_getaffinity`) and `SLURM_CPUS_PER_TASK`. Pass `--compact-work` on large runs to remove intermediate trimmed MSAs once consensus and optional refitting finish while preserving checkpoints.

### Single-GPU or CPU-Only Execution

```bash
# Force single GPU (device 0)
superphylo run -i seqs.fa -o out_dir --device gpu --gpus 0 -t 16

# CPU-only mode with 4 concurrent replicate workers × 16 threads each (64 threads total)
superphylo run -i seqs.fa -o out_dir --device cpu --workers 4 -t 16
```
`--device cpu` rejects `--gpus` and sets `-ext NONE` on the tree engine. `--device gpu` or a GPU list requires CUDA builds. In automatic mode (`--device auto`) without a GPU list, SuperPhylo detects visible NVIDIA GPUs and enables CUDA for each stage whose executable supports CUDA (`SuperMUSCLE` and `SuperFastTree`), falling back to CPU per stage otherwise.

`work/run_config.json` records `requested_device`, `effective_device`, `msa_device`, `tree_device`, `effective_workers`, `threads` and `worker_threads_total`. When `-t/--threads` is omitted, SuperPhylo divides available cores across concurrent workers (`min(16, nproc // workers)`) to avoid oversubscription. OpenMP may cap actual thread counts. Threads and workers must be positive.

Choose a worker count that fits available memory. Measure peak usage with one worker before increasing concurrency.

---

## 4. Starting from Pre-Built MSAs (`--msa`)

If you already generated an ensemble of MSAs (plain `.afa`/`.fa`, `.gz`, or `.zst`), skip Stages 1–2 and start directly from `--msa`:

```bash
# Pass multiple MSA files
superphylo run --msa work_msa/rep_*.afa.zst -o out_dir --gpus 0,1

# Or pass a directory containing MSA files
superphylo run --msa path/to/msas_dir/ -o out_dir --gpus 0,1
```

Each file supplies one replicate. Directories are scanned in sorted order for `.afa`, `.fa`, `.fasta`, `.aln`, `.faa` and `.fna`, including `.gz` or `.zst` compression. The ordered paths and count are recorded in `work/run_config.json`. Use unique filename stems across directories and formats. Before launching trimming or tree inference, SuperPhylo scans all supplied MSA headers to verify unique, Newick-safe IDs and identical sequence ID sets across replicates.

`--msa` skips QC and alignment. Omit `-k`, `--dedup` and `--sanitize-ids`. The stops `--until qc` and `--until align` are invalid. By default the pipeline trims into `work/msa/trimmed/`. Use `--max-gap 1.0` to pass the alignments through unchanged. In both cases `--until trim` records `trimmed_files` and stops before inference.

---

## 5. Input QC, Sequence IDs, Models & Trimming

- **Automatic Alphabet & Model Selection (`--model auto`, default)**:
  - `--alphabet auto` considers IUPAC nucleotide letters `ACGTUNRYSWKMBDHV` and requires at least one third of letters to be `ACGTUN`. QC scans the FASTA. Supplied MSAs are sampled through 20 records each and must agree in auto mode. Use `--alphabet protein` or `--alphabet nucleotide` for ambiguous inputs.
  - Super5 receives `-amino` or `-nt` from the resolved alphabet. `--msa-mode align` always performs its own alphabet detection. The override still controls QC and the tree model.
  - Selects `-lg` for protein and `-nt -gtr` for nucleotide.
  - Protein models are `lg`, `wag` and `jtt`. JTT uses the engine default. Nucleotide models are `gtr` and `jc`.
- **Reversible Newick ID Sanitization (`--sanitize-ids auto`, default)**:
  - The first whitespace-delimited token after `>` is the ID. Empty headers, duplicate IDs, empty or all-gap records and fewer than four distinct sequences fail QC. Choose `auto` or `always` for Newick punctuation in IDs.
  - With `--sanitize-ids auto`, the pipeline records unsafe ID mappings in `work/qc/id_map.tsv`. It restores the recorded IDs of retained leaves in `superphylo.nwk` with Newick quoting as needed. Header descriptions are excluded.
- **Exact-Sequence Deduplication (`--dedup` and `--restore-duplicates`)**:
  - By default, `--dedup` retains only the first member of each group of identical sequences as a tree leaf and writes `work/qc/dedup_map.tsv`. Add `--restore-duplicates` to graft identical sequences back onto `superphylo.nwk` as zero-length sister tips after consensus construction.
  - Use original IDs in `--tax`. The pipeline maps them to working IDs for all replicate trees. Diagnostic tables and iTOL annotations use the final representative leaf IDs.
- **Outgroup Rooting (`--outgroup`)**:
  - Pass comma-separated leaf IDs (e.g. `--outgroup TaxonA` or `--outgroup TaxonA,TaxonB`) to root `superphylo.nwk` (and `single_tree.nwk` when monophyletic) before diagnostics and iTOL export, keeping unrooted splits and branch lengths intact.
- **Streaming Gap Trimming (`--max-gap 0.90`, default)**:
  - Use a fraction in [0, 1]. The native `superphylo-diag trim` command reads the alignment twice and retains columns with at most 90% gaps by default.
- **`/dev/shm` Staging (`--no-shm` to disable)**:
  - Compressed alignments can use shared memory while a native tool reads them. A free-space check accounts for concurrent reservations. Use `--no-shm` to stage on disk.

---

## 6. Staged Execution, Resuming & Logging

Use `--until` to stop after `qc`, `align`, `trim`, `tree`, `supermre` or `analyze` (default).
To use trimmed alignments on another host, pass the copied directory via `--msa` with `--max-gap 1.0`.
With `--force`, a run ignores checkpoints and moves prior analysis folders and reports to `work/previous_analysis_*`.

Stage progress goes to stderr. Use `-q` or `--quiet` to suppress it. On success, stdout contains the JSON summary or, with `--dry-run`, the plan.

Engine logs are in `work/logs/msa/<rep>.log`, `work/logs/trees/<rep>.log` and `work/logs/refit.log`.
Failure messages identify the log and show up to 25 lines per stream from the last 16 KiB.
Set `SUPERPHYLO_DEBUG=1` or use `--debug` for a traceback.

---

## 7. Output from `superphylo run`

This layout shows a complete FASTA run with at least two replicate trees. `--msa` skips QC and raw alignment generation.

```text
<out_dir>/
├── superphylo.nwk                  # Final SuperMRE consensus tree (retained sequence IDs, branch lengths & EBC labels)
├── single_tree.nwk                 # Single-tree representative (first replicate with restored leaf IDs & SH supports)
├── summary.json                    # Machine-readable QC, consensus, diagnostics, taxonomy & timing summary
├── report.md                       # Markdown diagnostic report (with LCA leaf pairs for Red-SH splits)
├── diagnostics/
│   ├── consensus/                  # EBC labels, no independent SH support
│   └── single_tree/                # SH-like supports from the first ML tree
├── itol/
│   ├── itol_traffic_light.txt      # iTOL v5 TREE_COLORS branch-color overlay for superphylo.nwk
│   ├── itol_ebc_labels.txt         # Optional, for eligible branches
│   ├── itol_rogue_bars.txt         # Optional, when transfers were attributed
│   └── single_tree/                # iTOL v5 GOLD & RED_SH overlays for single_tree.nwk
├── nhx/
│   ├── superphylo.nhx              # Offline NHX-annotated consensus tree (FigTree / Dendroscope / ggtree)
│   └── single_tree.nhx             # Offline NHX-annotated single-tree representative (with Gold/Red-SH)
├── taxonomy/                       # Created when --tax is supplied
│   └── taxonomy_<rank>.tsv         # Per-taxon F1, ensemble monophyly & shattered-clade anatomy
└── work/
    ├── run_config.json             # Exact resolved binaries, flags & replicate specs
    ├── supermre_edges.tsv          # Per-edge exact EBC & landmark projection support from supermre
    ├── supermre_stats.json         # Consensus split counts, collapsed splits & runtime
    ├── qc/                         # input_qc.json, sanitized FASTA, id_map.tsv, dedup_map.tsv
    ├── msa/raw/                    # <rep>.afa and checkpoints. Raw files are normally removed after trim.
    ├── msa/trimmed/                # Trimmed replicate MSAs + trim stats
    ├── trees/                      # Individual replicate ML trees (<rep>.nwk + checkpoints)
    ├── consensus_raw.nwk           # Before optional length refit and ID restoration
    └── logs/                       # msa/, trees/ and optional refit.log
```

In `summary.json`, the top-level `support_kind` is `ebc` for the SuperMRE consensus. The `diagnostics_single_tree` section uses `sh`.

Both diagnostic folders contain `edges_diagnostics.tsv`, `depth_summary.tsv`, `red_flags.tsv` and `diagnostics_summary.json`. Native TBE analysis also writes `rogue_taxa.tsv`. For standalone analysis of a SuperMRE consensus, use `superphylo analyze --support-kind ebc`. The default `sh` applies to single ML trees.

## 8. Output from `superphylo analyze`

With `-o analysis_out` the target stays at its input path. Without `-o` the summary goes to stdout. Convergence still uses a working directory.

```text
analysis_out/
├── summary.json
├── report.md
├── diagnostics/                 # With --replicates, one target
│   ├── edges_diagnostics.tsv
│   ├── depth_summary.tsv
│   ├── red_flags.tsv
│   ├── diagnostics_summary.json
│   └── rogue_taxa.tsv           # Native TBE only
├── itol/                        # With replicates unless --no-itol
├── taxonomy/taxonomy_<rank>.tsv # With --tax
├── convergence.tsv              # With --replicates and --convergence
└── work_convergence/            # Prefix consensus trees
```

Use `--tax-col phylum` or a 0-based index. Column 0 is `leaf_id` and column 1 is the first rank. `--tax-col all` selects every rank. With no header, two columns give rank `taxon` and wider tables use `rank_1`, `rank_2` and so on.

Use `summary.json` to identify current outputs. Reusing a directory can leave earlier optional files on disk. For an independent analysis choose a new output directory.
