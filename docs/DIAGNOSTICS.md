# Diagnostics, Consensus & iTOL Guide

This guide defines SuperMRE collapse rules, diagnostic fields, and their units. See [VALIDATION.md](VALIDATION.md) for compatibility notes and built-in release checks.

---

## 1. Local support and alignment sensitivity

SH-like local support evaluates nearby rearrangements on a fixed alignment. A split can have high local support and occur in few replicate trees. Inspect both measures and the input alignments when they disagree.

---

## 2. Depth tiers and branch labels

Every internal branch partitions N leaves into two sides. Let p be the smaller side size.

The default tiers use the smaller split side divided by the leaf count. Shallow is below 1%, mid is 1% to below 5%, and deep is at least 5%.

The default thresholds classify support on a single ML tree (`--support-kind sh`). EBC is the fraction of replicate trees containing the exact unrooted split. For consensus trees use `--support-kind ebc`. With `ebc`, `bootstrap` or `unknown` the independent SH field is unavailable, so Gold and Red-SH are disabled.

| Label | Default rule | iTOL branch color |
| --- | --- | --- |
| `GOLD` | EBC ≥ 0.90 and SH ≥ 0.90 | `#1B7837` |
| `GREEN` | EBC ≥ 0.90 and SH below 0.90 or unavailable | `#5AAE61` |
| `YELLOW` | 0.20 ≤ EBC < 0.90 | `#E6AB02` |
| `RED_SH` | EBC < 0.20 and SH ≥ 0.95 | `#D73027` |
| `UNSUPPORTED` | EBC < 0.20 and SH below 0.95 or unavailable | `#999999` |

`depth_summary.tsv` uses `green_total` and the JSON tiers use `green`. Both include `gold`. The report calls this “Green (incl. Gold)”. The legacy fields `sh_ge_95`, `sh_ge_95_red` and the rate among high-SH splits follow the actual `sh_red` threshold (default 0.95). The rate is the percentage of high-SH splits with low EBC. It does not measure errors against a reference tree. `mean_ebc`, `rel_depth`, `ebc` and available `sh_support` values are fractions.

`red_flags.tsv` contains all `RED_SH` rows, including shallow splits. `report.md` shows up to 20 mid/deep rows by descending minor clade size, then ascending EBC. In `run` these flags come from `diagnostics/single_tree/`. See the [separate directory layouts](USER_GUIDE.md#7-output-from-superphylo-run).

---

## 3. Perturbation-TBE and transfer distance

Native `diagnose` selects mid/deep splits with minor side size p ≥ 3 and EBC ≤ `ebc_red`. It prioritizes larger minor sides and evaluates up to 500 edges by default (`--tbe-max-edges`). `--no-tbe` skips this step.

- `mean_transfer` is the mean minimum transfer distance d over replicates.
- `pert_tbe` averages `1 − d/(p−1)`. `pert_tbe_tol` is the fraction with `d ≤ floor(tbe_max_frac × p)`, using 0.05 by default. Negative values mark unevaluated edges.
- `tbe_true_conflict` counts evaluated splits with `pert_tbe_tol ≤ 0.20`. In the report, the low band is ≤20%, the high band is ≥80%, and intermediate values lie between them. Low recovery alone cannot establish the cause of disagreement.
- `rogue_taxa.tsv` lists up to 500 leaves with attributed transfers. Attribution uses `0 < d < p−1` and `d ≤ max(5, floor(tbe_max_frac × p))`. It can include distances above the tolerance.

The Python fallback records `backend: "python"` and `unavailable_metrics`. It lacks transfer distances and rogue attribution. Taxonomy lacks best-edge support and top interleaved taxa. Reference comparison retains RF, precision, recall and F1 but omits native timing.

---

## 4. SuperMRE (`Proj20`) Consensus & Unsupported Collapse

With `--strict-binary` the consensus retains resolutions that would otherwise be eligible for collapse.

SuperMRE uses the following rules.

1. Scale-free evidence weighting (`w_e = s_e · l_e / (l_e + median_l)`),
2. Strict-majority backbone locking (`> R/2`),
3. Landmark-guided tree-median projection and modal attachment. Root-invariant damping reduces the weight of a polished split using the minimum observed frequency of staying on one side among sufficiently large regrafted clades whose attachment votes cross that split.
4. For at least three replicates with collapse enabled, splits with `exact_count <= --collapse-exact` (default 1) must reach the projection threshold (default 0.20) to survive. Residual splits in this group require at least `max(--collapse-proj, 0.50)`. Set `--strict-binary` or `--collapse-proj 0` to disable collapse.

To obtain a strictly binary tree (e.g. when required by downstream tools that reject polytomies), pass `--strict-binary`:

```bash
./bin/supermre --strict-binary consensus_binary.nwk trees/*.nwk
# Or in the pipeline:
superphylo run -i seqs.fa -o out_dir --strict-binary
```

---

## 5. Multi-Rank Taxonomy & Shattered-Clade Anatomy

Supply a tab-separated taxonomy table with `--tax taxonomy.tsv` (first column = `leaf_id`; remaining columns = any taxonomic ranks such as `phylum`, `class`, `order`, `family`, `genus`):

```tsv
leaf_id	phylum	class
T01	Phylum_A	Class_A1
T02	Phylum_A	Class_A1
...
```

Run `superphylo analyze --tree target.nwk --replicates trees/*.nwk --tax taxonomy.tsv -o out_dir`:

- **Exact Unrooted Clade F1**: For every taxon with `>= --min-clade-size` leaves (default `2`), finds the optimal unrooted split maximizing `F1 = 2·TP / (2·TP + FP + FN)`.
- **Ensemble Monophyly**: When `--replicates` are provided, reports both target-tree F1 and the mean F1 / monophyly rate across all replicate trees.
- For the best matching edge, `core` counts true positives, `split_off` counts members outside the chosen side, and `interleaved` counts nonmembers inside it. The default shattered cutoff is 0.80 on the fractional F1 scale.
- TSV scores `best_f1`, `precision`, `recall`, `ensemble_mono_rate` and `ensemble_mean_f1` are percentages. Missing ensemble metrics use −1. Benchmark recall, precision and F1 are percentages, while nRF is a fraction.

Use `--tax-col phylum` or a 0-based index. Column 0 is `leaf_id` and column 1 is the first rank. `--tax-col all` selects every rank. With no header, two columns give rank `taxon` and wider tables use `rank_1`, `rank_2` and so on. Prefer a `leaf_id` header. A rank name must be unique. The wrapper sanitizes filename characters and adds suffixes to avoid collisions.

---

## 6. Replicate Convergence Curve (`--convergence`)

Use `--convergence` to compare nRF across the evaluated replicate counts.

```bash
superphylo analyze \
  --tree superphylo.nwk --support-kind ebc \
  --replicates work/trees/*.nwk \
  --convergence \
  -o analysis_out
```

Convergence uses ordered prefixes of size `1, 3, 5, 9, 13, 17, 21, 25` up to the available count R, appending R if absent. The first tree represents K=1. `convergence.tsv` reports normalized RF distance to the full consensus.

---

## 7. iTOL annotations

Load the target Newick tree, then the files listed in `summary.json` under `itol`. With `--itol-scope auto`, trees with at most 2,000 leaves use `all`. Larger trees use `mid_deep_and_red`, including shallow Red-SH splits.

- `itol_traffic_light.txt` colors eligible branches using the table above.
- `itol_ebc_labels.txt` appears when there are mid/deep or Red-SH labels.
- `itol_rogue_bars.txt` appears when transfer hits are available. It includes at most 200 leaves.

A previous run may have left optional files in a reused directory. Use a fresh directory when changing analysis options. `--no-itol` suppresses export for the current analysis.
