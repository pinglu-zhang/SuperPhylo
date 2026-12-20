# CLI Reference

SuperPhylo exposes three command-line executables:

1. `superphylo` — Unified Python CLI (`run`, `analyze`, `check`)
2. `bin/supermre` — Standalone native C++17 SuperMRE (`Proj20`) consensus engine
3. `bin/superphylo-diag` — Standalone native C++17 diagnostic, taxonomy, benchmark, support-transfer, and streaming MSA trimming kernel

All three binaries support `--version` and report **`1.0.0`**.

---

## 1. `superphylo`

Successful commands emit JSON on stdout. Progress goes to stderr unless `-q` is set. Errors return 1, interrupts return 130. Set `SUPERPHYLO_DEBUG=1` or add `--debug` for Python tracebacks. `check --strict` returns its readiness JSON even when the check fails.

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
| `--preset <name>` | `balanced` | `fast` (`K=9`), `balanced` (`K=25`), `accurate` (`K=25` + `--refit`) |
| `-k`, `--replicates N` | preset | Positive FASTA replicate count |
| `--msa-mode` | `super5` | `super5` or `align`. Only Super5 accepts explicit alphabet flags |
| `--alphabet` | `auto` | `auto`, `nucleotide` or `protein` for QC and model selection |
| `--until <stage>` | `analyze` | Stop after stage: `qc`, `align`, `trim`, `tree`, `supermre`, `analyze` |
| `--tax <tsv>` | none | Taxonomy TSV (2-column or multi-rank) for monophyly & shattered-clade anatomy |
| `--sanitize-ids <mode>` | `auto` | Reversibly sanitize Newick-unsafe IDs (`auto`, `always`, `never`) |
| `--dedup` | off | FASTA only. Keep the first member of each group as the only output leaf and write `work/qc/dedup_map.tsv`. At least four distinct sequences must remain. |
| `--refit` | off (`on` in `accurate`) | Only binary consensus trees can be refitted. Multifurcations retain the original consensus and record a skipped refit. Use `--strict-binary` to disable collapse. |
| `--model <name>` | `auto` | `auto` (`lg` for protein, `gtr` for nucleotide) or `lg`, `wag`, `jtt`, `gtr`, `jc` |
| `--device` | `auto` | `gpu` requests CUDA. `cpu` selects `-ext NONE` and rejects `--gpus` |
| `--gpus` | none | Unique comma-separated nonnegative device IDs. Implies GPU mode |
| `-t`, `--threads <int>` | `min(16, nproc)` | CPU threads per worker |
| `--workers N` | `1` | Positive worker count when no GPU list is given. Threads per worker must also be positive |
| `--no-shm` | off | Disable `/dev/shm` staging for compressed MSAs |
| `--engine <name>` | `superfasttree` | ML tree engine: `superfasttree` or `veryfasttree` |
| `--max-gap <float>` | `0.90` | Max column gap fraction retained (`1.0` disables trimming) |
| `--strict-binary` | off | Disable `Proj20` unsupported split collapse (output strictly binary tree) |
| `--collapse-proj <float>` | `0.20` | `SuperMRE` projection support cutoff for collapse (`[0, 1]`) |
| `--collapse-exact <int>` | `1` | Max exact replicate count eligible for `SuperMRE` collapse |
| `--keep-work` | off | Retain uncompressed intermediate raw MSAs |
| `--force` | off | Ignore completed checkpoints and rerun from scratch |
| `-q`, `--quiet` | off | Suppress stage progress logs on `stderr` |

Refit logs are saved in `work/logs/refit.log`. Changed leaf sets, nonzero normalized RF distance or incomplete EBC transfer fail the run. A skipped refit emits a warning and records the reason in `summary.json` and `report.md`.

### `superphylo analyze`

Runs downstream diagnostics, taxonomy anatomy, reference benchmarking, convergence curves, iTOL export, and Markdown reporting on any existing tree.

| Option | Default | Description |
| :--- | :--- | :--- |
| `--tree <nwk>` | *(required)* | Target Newick tree to analyze |
| `--support-kind` | `sh` | Internal label type. Choose `ebc` for a consensus, `sh` for a single ML tree, `bootstrap` or `unknown` otherwise. Only `sh` enables Gold and Red-SH. |
| `--replicates <nwk... \| @list>` | none | Replicate Newick trees (or `@trees.list` file, one path per line) |
| `--tax <tsv>` | none | Taxonomy TSV (first column = `leaf_id`, remaining columns = ranks) |
| `--tax-col` | `all` | Name such as `phylum` or 0-based index (0 is reserved for leaf IDs, 1 is the first rank) |
| `--min-clade-size <int>` | `2` | Minimum leaves per taxon included in taxonomy scoring |
| `--shattered-cut <float>` | `0.80` | Clade F1 threshold below which a taxon is flagged as shattered |
| `--truth <nwk>` | none | Reference ground-truth tree for depth-stratified RF/Precision/Recall/F1 |
| `--mid-frac <float>` | `0.01` | Relative split-size boundary between Shallow and Mid (`1%`) |
| `--deep-frac <float>` | `0.05` | Relative split-size boundary between Mid and Deep (`5%`) |
| `--mid-cut <int>` | none | Optional absolute leaf-count boundary for Shallow/Mid (overrides `--mid-frac` in benchmark) |
| `--deep-cut <int>` | none | Optional absolute leaf-count boundary for Mid/Deep (overrides `--deep-frac` in benchmark) |
| `--no-tbe` | off | Skip Perturbation-TBE rogue-taxon computation |
| `--convergence` | off | Compute nested `K`-replicate SuperMRE convergence curve (`convergence.tsv`) |
| `--no-itol` | off | Skip exporting iTOL v5 annotation files under `itol/` |
| `--itol-scope <mode>` | `auto` | iTOL branch scope: `auto` (`all` if `N<=2000`, else `mid_deep_and_red`), `all`, `mid_deep_and_red` |
| `-t`, `--threads <int>` | auto | OpenMP threads for native C++ kernels |
| `-o`, `--output <dir>` | none | Output directory for TSVs, `itol/`, `report.md`, and `summary.json` |
| `-q`, `--quiet` | off | Suppress non-JSON progress logs on `stderr` |

---

## 2. `bin/supermre` (Standalone C++17 Consensus Engine)

```bash
./bin/supermre [options] out.nwk tree1.nwk [tree2.nwk ... | @trees.list]
```

| Option | Default | Description |
| :--- | :--- | :--- |
| `--collapse-proj <float>` | `0.20` | Projection support threshold for unsupported collapse (`0` disables) |
| `--collapse-exact <int>` | `1` | Max exact replicate count eligible for collapse |
| `--strict-binary` | off | Disable collapse; output strictly binary (`N - 3` splits) tree |
| `--edge-table <tsv>` | none | Write per-edge exact EBC & landmark projection table |
| `-l`, `--list <file>` | none | Read replicate tree paths from a text file (one path per line; `#` comments ignored) |
| `-t`, `--threads <int>` | OpenMP default | Number of OpenMP threads |
| `-v`, `--version` | — | Print `supermre 1.0.0` and exit |
| `-h`, `--help` | — | Print usage summary and exit |

**Stdout**: Single-line JSON summary (`n_leaves`, `n_trees`, `mrc_splits`, `mre_splits`, `collapsed_splits`, `strict_binary`, `collapse_exact`, `collapse_proj`, `projection_rounds`, `elapsed_s`).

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
