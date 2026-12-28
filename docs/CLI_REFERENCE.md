# CLI Reference

SuperPhylo provides the Python CLI `superphylo` (`run`, `analyze` and `check`)
and two native commands, `supermre` and `superphylo-diag`. All three accept
`--help` and `--version` on stdout. The release version is `1.0.0`.

---

## 1. `superphylo`

Interactive terminal sessions print a concise human-readable completion summary on stdout; redirected/piped stdout or `--json` emits machine-readable JSON. Progress goes to stderr unless `-q` is set. Errors return 1, interrupts return 130. Set `SUPERPHYLO_DEBUG=1` or add `--debug` for Python tracebacks. `check --strict` returns its readiness output even when the check fails.

### `superphylo check`

Inspects discovered binaries, CPU threads, NVIDIA GPUs, and actionable install hints, printing JSON to `stdout`.

```bash
superphylo check --strict --engine superfasttree
```

`--engine` defaults to `superfasttree`. Select `veryfasttree` explicitly for that engine. `probes` reports executable identity, version and GPU build capability. `ready_core` covers the two native utilities. `ready_cpu` and `ready_end_to_end` also require SuperMUSCLE and the selected tree engine. `ready_gpu` additionally requires both CUDA builds and a GPU reported by `nvidia-smi`. `--strict` returns nonzero on missing required tools or invalid environment overrides.

### `superphylo run`

Runs the end-to-end perturbation-ensemble pipeline from unaligned FASTA (`-i`) or pre-built MSAs (`--msa`).

| Option | Default | Description |
| :--- | :--- | :--- |
| `-i`, `--input <file>` | *(mutually exclusive with `--msa`)* | Input FASTA file (`.fa`, `.fasta`, `.gz`, `.zst`) |
| `--msa <path...>` | *(mutually exclusive with `-i`)* | One replicate per alignment. Skips QC and alignment, applies trimming unless `--max-gap 1.0`. Omit `-k`. The earliest stop is `--until trim`. |
| `-o`, `--output <dir>` | *(required)* | Output directory (resumes checkpoints by default) |
| `--dry-run` | off | Validate options and input paths, print the execution plan to stdout and exit without writing files or launching programs |
| `--preset <name>` | `balanced` | `fast` (`K=9`), `balanced` (`K=25`), `accurate` (`K=25` + `--refit`) |
| `-k`, `--replicates N` | preset | Positive FASTA replicate count |
| `--replicate <spec>` | none | Shard mode for HPC/SLURM arrays: run only selected 0-based index, range (`0-4`), or name up to `tree` stage without touching global `summary.json` |
| `--msa-mode` | `super5` | `super5` or `align`. Only Super5 accepts explicit alphabet flags |
| `--alphabet` | `auto` | `auto`, `nucleotide` or `protein` for QC and model selection |
| `--until <stage>` | `analyze` | Stop after stage: `qc`, `align`, `trim`, `tree`, `supermre`, `analyze` |
| `--tax <tsv/csv>` | none | Taxonomy TSV or CSV (UTF-8 / BOM supported; 2-column or multi-rank) for monophyly, shattered-clade anatomy & novel-sequence placement |
| `--sanitize-ids <mode>` | `auto` | Reversibly sanitize Newick-unsafe IDs (`auto`, `always`, `never`) for both `-i` FASTA and `--msa` inputs |
| `--dedup` | off | FASTA only. Keep one representative per identical sequence group and write `work/qc/dedup_map.tsv`. At least four distinct sequences must remain. |
| `--restore-duplicates` | off | With `--dedup`, graft identical sequences back onto `superphylo.nwk` as zero-length sister tips. |
| `--root <method>` | `none` | Tree rooting applied before diagnostics and iTOL/NHX export: `none`, `midpoint`, `minvar`, `outgroup`, or `outgroup-tolerant` (falls back to optimal F1 separating edge if outgroup is non-monophyletic). |
| `--outgroup <ids>` | none | Comma-separated outgroup leaf ID(s) used to root output trees (implies `--root outgroup` unless `--root outgroup-tolerant` is given). |
| `--refit` | off (`on` in `accurate`) | Fit ML branch lengths via `-nome -mllen`. For Proj20 multifurcating consensus trees, fits the pre-collapse binary MRE tree and restores the exact collapsed polytomies. |
| `--model <name>` | `auto` | `auto` (`lg` for protein, `gtr` for nucleotide) or `lg`, `wag`, `jtt`, `gtr`, `jc` |
| `-gpu`, `--gpu` | off | Enable CUDA GPU acceleration (automatically falls back to CPU if no compatible GPU is available) |
| `--gpus` | none | Unique comma-separated nonnegative device IDs. Enables GPU with automatic CPU fallback if unavailable |
| `--device` | `cpu` | Compute device mode (`cpu`, `gpu`, or `auto`; `gpu`/`auto` fall back to CPU per stage if no compatible GPU is available; `cpu` rejects `--gpu`/`--gpus`) |
| `-t`, `--threads <int>` | `min(16, nproc // workers)` | CPU threads per worker (divided across concurrent workers when omitted) |
| `--workers N` | `1` | Positive worker count when no GPU list is given. Threads per worker must also be positive |
| `--no-shm` | off | Disable `/dev/shm` staging for compressed MSAs |
| `--engine <name>` | `superfasttree` | Use `superfasttree` for CPU or GPU inference, or `veryfasttree` for CPU inference |
| `--max-gap <float>` | `0.90` | Maximum gap fraction in [0, 1] (`1.0` disables trimming) |
| `--strict-binary` | off | Disable `Proj20` unsupported split collapse (output strictly binary tree) |
| `--collapse-proj <float>` | `0.20` | `SuperMRE` projection support cutoff for collapse (`[0, 1]`) |
| `--collapse-exact <int>` | `1` | Max exact replicate count eligible for `SuperMRE` collapse |
| `--keep-work` | off | Retain uncompressed intermediate raw MSAs |
| `--compact-work` | off | Remove intermediate trimmed MSAs after consensus/refit completes (keeps checkpoints; mutually exclusive with `--keep-work`) |
| `--itol` | off | Export optional iTOL v5 overlay files into `visualization/itol/` |
| `--dual-support` | off | Export optional dual `EBC/TBE` branch-labeled tree (`visualization/superphylo_ebc_tbe.nwk`) |
| `--export-single-tree` | off | Copy restored first-replicate ML tree to `supplementary/single_tree.nwk` |
| `--force` | off | Ignore completed checkpoints and rerun from scratch |
| `-q`, `--quiet` | off | Suppress stage progress logs on `stderr` |
| `--json` | off | Force machine-readable JSON output on `stdout` (automatic when stdout is redirected) |

Refit logs are saved in `work/logs/refit.log`. Changed leaf sets, nonzero normalized RF distance or incomplete EBC transfer fail the run. A skipped refit emits a warning and records the reason in `summary.json` and `report.md`.

#### Execution plan

A successful `run --dry-run` returns 0 and one JSON object. `-o` is required to check path conflicts.
Missing or empty inputs and invalid options use the normal error path.

| Fields | Meaning |
| --- | --- |
| `dry_run`, `output_dir`, `input_fasta`, `msa_inputs`, `taxonomy_path` | Preview flag and absolute paths. Unused input forms are `null`. |
| `replicates`, `n_replicates` | Ordered list and length. FASTA entries have `name`, `perm` and `perturb`. Supplied alignments have `name` and `msa`. |
| `until`, `stages`, `refit_if_binary` | Stages through the requested stop, before checkpoint reuse. Supplied MSAs skip QC and alignment. Refit is conditional on a binary consensus. |
| `filter_columns` | Whether the plan includes column filtering. At `--max-gap 1`, FASTA runs still copy and checkpoint the alignments in the trim stage. Supplied MSAs bypass this stage. |
| `requested_device`, `effective_device`, `msa_device`, `tree_device` | Overall and per-stage CPU/GPU selection, or `auto` when hardware/build dispatch is deferred until live execution. |
| `effective_workers`, `threads`, `worker_threads_total` | Concurrent alignment or tree workers, threads per worker and their product. A GPU list sets the worker limit. The replicate count caps it. |
| `tools`, `probes` | Discovered paths and file permission checks (`executable`). `version` and `gpu` remain `null`. Use `check` for live probes. |

The plan does not read sequence contents or evaluate existing checkpoints. A missing program is visible in `probes`. An invalid explicit `SUPERPHYLO_*` path is an error.

### `superphylo analyze`

Analyze a completed `superphylo run` directory (`superphylo analyze out_dir --tax tax.tsv`), auto-build a SuperMRE consensus and diagnose a directory of replicate trees (`superphylo analyze trees/ --tax tax.tsv`), or audit any Newick tree (`superphylo analyze tree.nwk -r trees/`). Support kind is auto-detected (`ebc` vs `sh`) by default.

| Option | Default | Description |
| :--- | :--- | :--- |
| `[target...]` | required | Positional `superphylo run` output directory, directory of replicate trees (auto-builds SuperMRE consensus), or one or more Newick tree files (`--tree <nwk>` remains accepted as a legacy alias) |
| `--support-kind` | `auto` | Internal label type: `auto` (detects `ebc` vs `sh`), `sh`, `ebc`, `bootstrap`, or `unknown`. Only `sh` enables Gold and Red-SH. |
| `-r`, `--replicates <path... \| @list>` | auto (`run` dir / multi-tree) | Replicate Newick trees, a directory of trees, or `@trees.list` file (one path per line) |
| `--tax <tsv/csv>` | none | Taxonomy TSV or CSV (UTF-8 / BOM supported; first column = `leaf_id`, remaining columns = ranks) |
| `--tax-col` | `all` | Name such as `phylum` or 0-based index (0 is reserved for leaf IDs, 1 is the first rank) |
| `--min-clade-size <int>` | `2` | Minimum leaves per taxon included in taxonomy scoring |
| `--shattered-cut <float>` | `0.80` | Clade F1 threshold below which a taxon is flagged as shattered |
| `--min-novel-size <int>` | `3` | Minimum unclassified leaves to call a candidate novel clade when `--tax` contains unclassified tips |
| `--fasta <file>` | none | Optional FASTA to cross-attribute rogue taxa with sequence length, relative median length, and ambiguity QC flags |
| `--truth <nwk>` | none | Reference ground-truth tree for depth-stratified RF/Precision/Recall/F1 |
| `--mid-frac <float>` | `0.01` | Relative split-size boundary between Shallow and Mid (`1%`) |
| `--deep-frac <float>` | `0.05` | Relative split-size boundary between Mid and Deep (`5%`) |
| `--mid-cut <int>` | none | Optional absolute leaf-count boundary for Shallow/Mid (overrides `--mid-frac` in benchmark) |
| `--deep-cut <int>` | none | Optional absolute leaf-count boundary for Mid/Deep (overrides `--deep-frac` in benchmark) |
| `--tbe-max-ebc <float>` | `< ebc_green` | Max EBC threshold for Perturbation-TBE on mid/deep splits (by default evaluates both red/low-EBC and yellow splits, prioritizing low-EBC first) |
| `--no-tbe` | off | Skip Perturbation-TBE rogue-taxon computation |
| `--convergence` | off | Compute nested `K`-replicate SuperMRE convergence curve (`supplementary/convergence.tsv`) |
| `--itol` | off | Export optional iTOL v5 overlay files into `visualization/itol/` |
| `--dual-support` | off | Export optional dual `EBC/TBE` branch-labeled tree (`visualization/annotated_ebc_tbe.nwk`) |
| `--itol-scope <mode>` | `auto` | iTOL branch scope when `--itol` is enabled: `auto` (`all` if `N<=2000`, else `mid_deep_and_red`), `all`, `mid_deep_and_red` |
| `-t`, `--threads <int>` | auto | OpenMP threads for native C++ kernels |
| `-o`, `--output <dir>` | `<run_dir>/analysis` or `<name>_analysis` | Output directory (`report.md` and optional auto-built `superphylo.nwk` at root; `visualization/` for NHX & overlays; `supplementary/` for TSVs & `summary.json`). Omitted without disk writes when `--json` is set without `-o`. |
| `-q`, `--quiet` | off | Suppress non-JSON progress logs on `stderr` |
| `--json` | off | Force machine-readable JSON output on `stdout` (automatic when stdout is redirected) |

---

## 2. `bin/supermre` (Standalone C++17 Consensus Engine)

```bash
./bin/supermre [options] -o out.nwk tree1.nwk [tree2.nwk ... | @trees.list]
./bin/supermre [options] out.nwk tree1.nwk [tree2.nwk ... | @trees.list]
```

| Option | Default | Description |
| :--- | :--- | :--- |
| `-o`, `--out <nwk>` | *(positional 1st arg)* | Output consensus Newick path (recommended; protects against wildcard overwrites) |
| `--binary-out <nwk>` | none | Also write the pre-collapse strictly binary MRE consensus tree |
| `--collapse-proj <float>` | `0.20` | Projection support threshold for unsupported collapse (`0` disables) |
| `--collapse-exact <int>` | `1` | Max exact replicate count eligible for collapse |
| `--strict-binary` | off | Disable collapse; output strictly binary (`N - 3` splits) tree |
| `--no-branch-lengths` | off | Omit median replicate branch lengths from output Newick |
| `--force` | off | Allow positional output path to overwrite an existing Newick file |
| `--edge-table <tsv>` | none | Write per-edge exact EBC & landmark projection table |
| `-l`, `--list <file>` | none | Read replicate tree paths from a text file (one path per line; `#` comments ignored) |
| `-t`, `--threads <int>` | OpenMP default | Number of OpenMP threads |
| `-v`, `--version` | — | Print `supermre 1.0.0` and exit |
| `-h`, `--help` | — | Print usage summary and exit |

**Stdout**: Single-line JSON summary (`n_leaves`, `n_trees`, `mrc_splits`, `mre_splits`, `collapsed_splits`, `strict_binary`, `collapse_exact`, `collapse_proj`, `projection_rounds`, `has_branch_lengths`, `elapsed_s`).

---

## 3. `bin/superphylo-diag`

Use `superphylo-diag SUBCOMMAND --help`. Commands create missing output directories and return one JSON object on success. Numeric fractions must be finite and in [0, 1].

```bash
./bin/superphylo-diag <subcommand> [options]
```

### `superphylo-diag diagnose`

Computes depth-stratified EBC vs. SH traffic lights, Perturbation-TBE, rogue-taxon rankings, and exact LCA leaf pairs for iTOL.

```bash
./bin/superphylo-diag diagnose \
  --tree target.nwk \
  --replicates rep_*.nwk \
  --out-dir diag_out \
  [--support-kind sh|ebc|bootstrap|unknown] \
  [--mid-frac 0.01] [--deep-frac 0.05] \
  [--sh-red 0.95] [--ebc-red 0.20] [--ebc-green 0.90] [--sh-gold 0.90] \
  [--tbe-max-frac 0.05] [--tbe-max-edges 500] [--no-tbe] [-t 16] [-l trees.list]
```

**Output files in `--out-dir`**:
- `edges_diagnostics.tsv`: `edge_id`, `clade_size`, `rel_depth`, `depth_tier`, `sh_support`, `exact_count`, `ebc`, `traffic_light`, `pert_tbe`, `pert_tbe_tol`, `mean_transfer`, `branch_length`, `lca_leaf_a`, `lca_leaf_b`
- `depth_summary.tsv`: `depth_tier`, `total_splits`, `gold`, `green_total`, `yellow`, `red_sh`, `unsupported`, `sh_ge_95`, `sh_ge_95_red`, `red_rate_among_sh95`, `mean_ebc`, `tbe_evaluated`, `tbe_true_conflict`
- `red_flags.tsv` contains every `RED_SH` row. The report displays up to 20 mid/deep rows. `green_total` includes Gold, and `sh_ge_95` follows `--sh-red`.
- Native TBE evaluates up to 500 edges by default. `rogue_taxa.tsv` lists up to 500 leaves by transfer hits when TBE is enabled.
- `diagnostics_summary.json`: same JSON payload printed to `stdout`

### `superphylo-diag taxonomy`

Use `--tax-col phylum` or a 0-based index. Column 0 is `leaf_id` and column 1 is the first rank. `--tax-col all` selects every rank. With no header, two columns give rank `taxon` and wider tables use `rank_1`, `rank_2` and so on. The native equivalent is `--col phylum` or `--col 1`.

```bash
./bin/superphylo-diag taxonomy \
  --tree target.nwk --tax taxonomy.tsv \
  [--col 1 | --col phylum] [--min-size 2] [--shattered-cut 0.80] \
  [--details taxonomy_details.tsv] [--replicates rep_*.nwk] [-o summary.json] [-t 16]
```

### `superphylo-diag benchmark`

Depth-stratified RF distance, normalized RF, Precision, Recall, and F1 against a reference truth tree.

```bash
./bin/superphylo-diag benchmark \
  --tree pred.nwk --truth truth.nwk \
  [--mid-frac 0.01] [--deep-frac 0.05] [--mid-cut N] [--deep-cut M]
```

### `superphylo-diag transfer-support`

Transfers split supports (e.g. exact EBC) from a consensus tree onto a branch-length-refitted tree (`-nome -mllen`) via 128-bit canonical bipartition hashing.

```bash
./bin/superphylo-diag transfer-support \
  --topology mllen.nwk --support supermre_ebc.nwk --out merged.nwk
```

### `superphylo-diag trim`

Two-pass `O(ncols)`-RAM streaming FASTA alignment gap-column trimmer.

```bash
./bin/superphylo-diag trim --in raw.afa --out trimmed.afa [--max-gap 0.90]
```
