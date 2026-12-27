# A 20-taxon example for consensus and diagnostics

Use the six supplied replicate trees to run `supermre` and `superphylo analyze`.
The example uses the SuperPhylo CLI and native commands. No alignment or tree search is needed.

## What Is Inside

- `seqs.fa`: 20 synthetic protein sequences
- `taxonomy.tsv`: 2-rank taxonomy (`phylum` and `class`: `Phylum_A`, `Phylum_B`, `Phylum_C`)
- `truth.nwk`: Reference ground-truth tree
- `trees/rep_0.nwk` .. `trees/rep_5.nwk`: 6 replicate ML trees with SH-like local supports, including an intentional rogue taxon (`T20`) and a deep split with high SH and low EBC (`RED_SH`) in `rep_0.nwk`

## Run the Demo

From the repository root (after `make && pip install -e .`):

```bash
# 1. Build a SuperMRE (Proj20) consensus tree + per-edge table
./bin/supermre --edge-table /tmp/toy_edges.tsv -o /tmp/toy_cons.nwk examples/toy_20seq/trees/rep_*.nwk

# 2. Run full depth-stratified diagnostics, Perturbation-TBE rogue detection,
#    multi-rank taxonomy anatomy, benchmark scoring, convergence curve, iTOL export & report.md
superphylo analyze \
  --tree examples/toy_20seq/trees/rep_0.nwk \
  --replicates examples/toy_20seq/trees/rep_*.nwk \
  --tax examples/toy_20seq/taxonomy.tsv \
  --truth examples/toy_20seq/truth.nwk \
  --convergence \
  -o /tmp/toy_demo_out

# 3. Inspect the generated Markdown report and top rogue taxa
cat /tmp/toy_demo_out/report.md
cat /tmp/toy_demo_out/supplementary/rogue_taxa.tsv
```
