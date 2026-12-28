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

For FASTA input, `-k` sets a positive replicate count. `--preset fast` runs the first 9 replicates (`none_0`–`none_6`, `abc_1`, `abc_2`).

### Branch-length refitting

When replicate trees include branch lengths, `supermre` writes median replicate branch lengths directly onto `superphylo.nwk` (omit with `--no-branch-lengths` in standalone `supermre`).

`--refit` and `--preset accurate` optimize full ML branch lengths with `SuperFastTree -nome -mllen` while preserving `Proj20` multifurcations: when `Proj20` collapses unsupported splits, `supermre --binary-out` saves the pre-collapse binary MRE tree, ML branch lengths are fitted on that binary topology, and the exact collapsed edges are contracted back while transferring EBC supports onto every surviving split.

The engine log is saved in `work/logs/refit.log`. SuperPhylo requires identical leaf sets, zero normalized RF distance and a matched EBC support for every surviving internal edge before using the refitted tree.

```bash
# Default balanced run (K=25, auto protein/DNA detection, CPU by default)
superphylo run -i seqs.fa -o out_dir

# Enable GPU acceleration (automatically falls back to CPU if no compatible GPU is available)
superphylo run -i seqs.fa -o out_dir --gpu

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

Pass `--convergence` to `superphylo analyze` to evaluate how nRF stabilizes across increasing replicate prefixes (see [DIAGNOSTICS.md](DIAGNOSTICS.md#6-replicate-convergence-curve---convergence)).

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
# Enable GPU acceleration (falls back to CPU if no compatible GPU is available)
superphylo run -i seqs.fa -o out_dir --gpu -t 16

# CPU-only mode (default) with 4 concurrent replicate workers × 16 threads each (64 threads total)
superphylo run -i seqs.fa -o out_dir --workers 4 -t 16
```
`superphylo run` executes on **CPU by default** (`--device cpu`, passing CPU SIMD `-ext AUTO` to `SuperFastTree` and CPU mode to `SuperMUSCLE`). Pass `--gpu`, `-gpu`, `--gpus 0,1`, or `--device gpu`/`auto` to request CUDA GPU acceleration; when no compatible NVIDIA GPU or CUDA-enabled binary is available on the host, SuperPhylo warns and automatically falls back to CPU per stage instead of aborting. `--device cpu` cannot be combined with `--gpu` or `--gpus`.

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
- **Tree Rooting (`--root` and `--outgroup`)**:
  - Pass `--root midpoint` (exact `O(V)` diameter midpoint) or `--root minvar` (exact `O(V)` minimum root-to-tip variance) when no outgroup is available, or pass `--outgroup TaxonA,TaxonB` (strict monophyletic outgroup by default; add `--root outgroup-tolerant` to fall back to the optimal outgroup Clade-F1 separating edge when outgroups are non-monophyletic). Rooting runs before diagnostics and NHX/iTOL export while preserving all unrooted splits (`nRF = 0`).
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

Outputs are deliberately lean. Only the two primary deliverables (`superphylo.nwk` and `report.md`) sit at the root, one offline viewing tree (`superphylo.nhx`) sits in `visualization/`, and `supplementary/` writes only non-empty tables (no empty files or temporary lists). Pass `--itol`, `--dual-support`, or `--export-single-tree` when extra plotting or comparison files are needed.

```text
<out_dir>/
├── superphylo.nwk                     # PRIMARY: Final SuperMRE consensus tree (standard Newick with EBC labels & branch lengths)
├── report.md                          # PRIMARY: Concise pyramid diagnostic report
│
├── visualization/                     # Tree viewing package
│   ├── superphylo.nhx                 # Default offline NHX tree (tier/EBC/TBE/light; FigTree / Dendroscope / R ggtree)
│   ├── superphylo_ebc_tbe.nwk         # [optional: --dual-support] Dual EBC/TBE branch-labeled tree
│   └── itol/                          # [optional: --itol] iTOL v5 overlays (traffic lights, labels, rogue bars, taxonomy colorstrips)
│
├── supplementary/                     # Minimal non-empty tables & machine JSON
│   ├── summary.json                   # Complete machine-readable summary JSON
│   ├── edges.tsv                      # Primary consensus per-edge EBC, Perturbation-TBE, tier, length & LCA table
│   ├── rogue_taxa.tsv                 # [written only when rogues are detected] Ranked rogue transfer leaves
│   ├── red_flags.tsv                  # [written only when single-tree Red-SH splits are detected] High-SH false-confidence splits
│   ├── single_tree.nwk                # [optional: --export-single-tree] Restored first-replicate ML tree
│   └── taxonomy/                      # [written only when --tax is supplied] Monophyly/F1, shattered clades & novel placement
│
└── work/                              # Internal checkpoints, QC stats (seq_stats.tsv), replicate MSAs/trees & logs
```

In `supplementary/summary.json`, the top-level `support_kind` is `ebc` for the SuperMRE consensus, while `diagnostics_single_tree` audits the first-replicate ML tree (`work/trees/none_0.nwk`) with `sh`.

## 8. Output from `superphylo analyze`

`superphylo analyze` accepts three input forms with automatic output directory selection:
- **Completed run directory** (`superphylo analyze out_dir --tax tax.tsv`): auto-loads `superphylo.nwk`, replicates, ID map, and QC stats, writing by default to `out_dir/analysis/` (preserving `out_dir/report.md`).
- **Directory of trees or multiple tree files** (`superphylo analyze trees/ --tax tax.tsv`): automatically builds a SuperMRE consensus tree (`superphylo.nwk`) and runs full EBC/TBE diagnostics, writing by default to `./<dir_name>_analysis/` (or `./superphylo_analysis/`).
- **Single Newick tree** (`superphylo analyze tree.nwk -r trees/`): audits the tree (auto-detecting EBC vs SH supports; `-r` accepts files, directories, or `@list.txt`), writing by default to `./<stem>_analysis/`.

Pass `-o <dir>` to override the output directory, or pass `--json` without `-o` to print machine-readable JSON to stdout without writing files.

```text
<analysis_out>/
├── superphylo.nwk                     # [when given a tree directory or multiple tree files] Auto-built SuperMRE consensus
├── report.md                          # PRIMARY diagnostic report
├── visualization/
│   ├── annotated.nhx                  # Default offline NHX tree (with replicates)
│   ├── annotated_ebc_tbe.nwk          # [optional: --dual-support]
│   └── itol/                          # [optional: --itol]
└── supplementary/
    ├── summary.json
    ├── edges.tsv                      # Per-edge diagnostic table (with replicates)
    ├── rogue_taxa.tsv                 # [non-empty only]
    ├── red_flags.tsv                  # [non-empty only]
    ├── taxonomy/                      # [with --tax]
    └── convergence.tsv                # [with --convergence]
```

Use `--tax-col phylum` or a 0-based index. Column 0 is `leaf_id` and column 1 is the first rank. `--tax-col all` selects every rank. With no header, two columns give rank `taxon` and wider tables use `rank_1`, `rank_2` and so on.

Use `supplementary/summary.json` to identify current outputs. For an independent analysis choose a new output directory.

---

## 9. Under the Hood: Running Each Stage Manually

`superphylo run` orchestrates the underlying native binaries (`supermuscle`, `superphylo-diag`, `superfasttree`, and `supermre`) with automatic input QC, reversible Newick ID sanitization, checkpointing, and worker/GPU scheduling. To inspect or reproduce the workflow step by step—or integrate individual stages into a custom pipeline—you can invoke each tool directly as shown below.

All commands run on **CPU by default**; add `-gpu` to `supermuscle` and `superfasttree` to enable CUDA 12 GPU acceleration (automatically falling back to CPU if no compatible GPU is present).

### Stage 1: Input Preparation (QC)

In automated mode, `superphylo run` automatically detects the sequence alphabet (`protein` vs. `nucleotide`), checks for duplicate/empty records, and reversibly sanitizes Newick-unsafe sequence IDs (`work/qc/id_map.tsv`). When running the tools manually, ensure your input FASTA has unique, Newick-safe sequence headers (avoiding `:`, `,`, `(`, `)`, `;`, `[`, `]`, or whitespace inside IDs).

```bash
mkdir -p manual_run/{msa,trim,trees}
```

### Stage 2: Stratified Perturbation MSAs (`supermuscle`)

By default (`--preset balanced`, `K=25`), `superphylo run` generates one unperturbed baseline (`none_0`) plus 24 stratified perturbation alignments (`4` guide-tree permutations × `6` HMM seeds). Replace `-amino` with `-nt` for nucleotide inputs, and use `-align` instead of `-super5` for small datasets if preferred.

```bash
# Baseline unperturbed alignment (none_0)
supermuscle -super5 seqs.fa -amino -perm none -perturb 0 -t 8 -o manual_run/msa/none_0.afa

# Stratified perturbations (K=25 full schedule: 4 permutations x 6 seeds = 24 replicates)
for perm in none abc acb bca; do
  for seed in 1 2 3 4 5 6; do
    supermuscle -super5 seqs.fa -amino \
      -perm "$perm" -perturb "$seed" \
      -t 8 -o "manual_run/msa/${perm}_${seed}.afa"
    # Add `-gpu` (or `-gpu -gpu_device 0`) to enable CUDA GPU acceleration
  done
done
```

### Stage 3: Streaming Gap-Column Trimming (`superphylo-diag trim`)

By default, SuperPhylo removes alignment columns with more than 90% gaps (`--max-gap 0.90`; set `1.0` to skip trimming):

```bash
for afa in manual_run/msa/*.afa; do
  name=$(basename "$afa")
  superphylo-diag trim --in "$afa" --out "manual_run/trim/$name" --max-gap 0.90
done
```

### Stage 4: Replicate ML Tree Inference (`superfasttree`)

Infer one maximum-likelihood tree per trimmed alignment (`-lg` for protein, or `-nt -gtr` for nucleotide):

```bash
for afa in manual_run/trim/*.afa; do
  stem=$(basename "$afa" .afa)
  superfasttree -lg -gamma -double-precision -t 8 \
    -o "manual_run/trees/${stem}.nwk" "$afa"
  # For nucleotide alignments, replace `-lg` with `-nt -gtr`.
  # Add `-gpu` (or `-gpu -gpu-device 0`) to enable CUDA GPU acceleration.
done
```

### Stage 5: Consensus Construction (`supermre`) & Optional Branch-Length Refit

Combine all replicate trees into the `SuperMRE` (`Proj20`) consensus tree with EBC branch supports and median replicate branch lengths:

```bash
# Standard Proj20 consensus (matches --preset balanced)
supermre -t 8 -o manual_run/superphylo.nwk manual_run/trees/*.nwk
```

Optional ML branch-length refitting (what `--refit` / `--preset accurate` does):

```bash
# 1. Also export the pre-collapse strictly binary MRE topology (--binary-out)
supermre -t 8 \
  --binary-out manual_run/consensus_binary.nwk \
  -o manual_run/consensus_proj20.nwk \
  manual_run/trees/*.nwk

# 2. Fit ML branch lengths on the fixed binary topology using the baseline alignment
superfasttree -nome -mllen -intree manual_run/consensus_binary.nwk \
  -lg -gamma -double-precision -t 8 \
  -o manual_run/consensus_mllen.nwk manual_run/trim/none_0.afa

# 3. Transfer exact EBC supports onto the refitted tree (exact for strictly binary consensus;
#    for Proj20 multifurcating trees, `superphylo run --refit` also re-contracts collapsed edges)
superphylo-diag transfer-support \
  --topology manual_run/consensus_mllen.nwk \
  --support manual_run/consensus_proj20.nwk \
  --out manual_run/superphylo.nwk
```

### Stage 6: Diagnostics, Taxonomy & Report (`superphylo analyze` or `superphylo-diag`)

You can run the high-level `superphylo analyze` command to generate `report.md`, `visualization/annotated.nhx`, and non-empty diagnostic tables, or invoke the native C++ `superphylo-diag` subcommands directly:

```bash
# High-level diagnostic report + NHX tree (or pass `manual_run/trees/` directly to skip Stage 5)
superphylo analyze manual_run/superphylo.nwk -r manual_run/trees/ --tax taxonomy.tsv -o manual_run/analysis

# Equivalent low-level native C++ diagnostic commands:
superphylo-diag diagnose \
  --tree manual_run/superphylo.nwk \
  --replicates manual_run/trees/*.nwk \
  --support-kind ebc \
  --out-dir manual_run/diag_raw -t 8

superphylo-diag taxonomy \
  --tree manual_run/superphylo.nwk \
  --tax taxonomy.tsv \
  --col phylum \
  --details manual_run/diag_raw/taxonomy_phylum.tsv \
  --replicates manual_run/trees/*.nwk -t 8
```

### Equivalent Automated Command

All six stages above (plus automatic alphabet detection, reversible ID sanitization, resumable checkpoints, and multi-worker/multi-GPU scheduling) are equivalent to:

```bash
superphylo run -i seqs.fa -o auto_out -t 8 --tax taxonomy.tsv
# Add `--gpu` (or `--gpus 0,1`) to enable CUDA GPU acceleration, or `--preset accurate` to include ML refitting.
```
