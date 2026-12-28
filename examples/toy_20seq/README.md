# A 20-taxon example for consensus and diagnostics

Use the six supplied replicate trees to run `superphylo analyze` and `supermre` immediately.
No external alignment or tree-inference engine is required.

## What Is Inside

- `seqs.fa`: 20 synthetic protein sequences
- `taxonomy.tsv`: 2-rank taxonomy (`phylum` and `class`: `Phylum_A`, `Phylum_B`, `Phylum_C`)
- `truth.nwk`: Reference ground-truth tree
- `trees/rep_0.nwk` .. `trees/rep_5.nwk`: 6 replicate ML trees with SH-like local supports, including an intentional rogue taxon (`T20`) and a deep split with high SH and low EBC (`RED_SH`) in `rep_0.nwk`

## Quick Start (One Command)

From the repository root (after `make && pip install -e .`, or with Conda installed):

```bash
# Auto-build the SuperMRE consensus tree and run full EBC/TBE/taxonomy diagnostics
# Writes results to ./trees_analysis/ by default
superphylo analyze examples/toy_20seq/trees/ --tax examples/toy_20seq/taxonomy.tsv

cat trees_analysis/report.md
cat trees_analysis/supplementary/rogue_taxa.tsv
```

## Advanced: Single-Tree Audit, Benchmark & Standalone `supermre`

Audit a specific replicate tree (`rep_0.nwk`) for false-confidence `RED_SH` splits, score against `truth.nwk`, and compute a replicate convergence curve:

```bash
superphylo analyze examples/toy_20seq/trees/rep_0.nwk \
  -r examples/toy_20seq/trees/ \
  --tax examples/toy_20seq/taxonomy.tsv \
  --truth examples/toy_20seq/truth.nwk \
  --convergence \
  -o /tmp/toy_demo_out

cat /tmp/toy_demo_out/report.md
```

Run the standalone native `supermre` consensus engine directly:

```bash
./bin/supermre --edge-table /tmp/toy_edges.tsv -o /tmp/toy_cons.nwk examples/toy_20seq/trees/rep_*.nwk
```
