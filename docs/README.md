# SuperPhylo Documentation

Welcome to the **SuperPhylo v1.0.0** documentation. SuperPhylo is an end-to-end perturbation-ensemble phylogenetics framework and native C++17 consensus/diagnostic toolkit designed to scale from hundreds to **500,000+ taxa**.

## Guides

| Guide | What you will learn |
| :--- | :--- |
| [INSTALLATION.md](INSTALLATION.md) | Building native C++17 engines (`supermre`, `superphylo-diag`), installing the Python package, connecting `SuperMUSCLE` / `SuperFastTree`, Docker, and `superphylo check` |
| [USER_GUIDE.md](USER_GUIDE.md) | Running `superphylo run` from FASTA or existing MSAs, presets (`fast` / `balanced` / `accurate`), multi-GPU scheduling, resumable checkpoints, and output layouts |
| [DIAGNOSTICS.md](DIAGNOSTICS.md) | Depth-stratified EBC vs. SH traffic lights, `Perturbation-TBE` rogue-taxon attribution, `SuperMRE Proj20`, multi-rank taxonomy anatomy, convergence curves, and iTOL v5 export |
| [CLI_REFERENCE.md](CLI_REFERENCE.md) | Complete CLI flags, defaults, JSON outputs, and TSV schemas for `superphylo`, `supermre`, and `superphylo-diag` |
| [TROUBLESHOOTING.md](TROUBLESHOOTING.md) | Fixing missing engine paths, `:start-end` Newick ID truncation, `/dev/shm` sizing, OOM / thread tuning, portable CPU builds, and FAQ |
| [ARCHITECTURE.md](ARCHITECTURE.md) | Internal 6-stage pipeline architecture, native C++17 kernel design, and module layout |

## 1-Minute Quick Demo (No External Engines Required)

After compiling the native kernels and installing the Python package (`make && pip install -e .`), test `supermre` and `superphylo analyze` immediately on the bundled 20-taxon synthetic dataset in [`examples/toy_20seq/`](../examples/toy_20seq/README.md):

```bash
# 1. Build a SuperMRE (Proj20) consensus tree and per-edge statistics table
./bin/supermre --edge-table /tmp/toy_edges.tsv /tmp/toy_cons.nwk examples/toy_20seq/trees/rep_*.nwk

# 2. Run full diagnostics, rogue attribution, multi-rank taxonomy, benchmark, convergence & iTOL export
superphylo analyze \
  --tree examples/toy_20seq/trees/rep_0.nwk \
  --replicates examples/toy_20seq/trees/rep_*.nwk \
  --tax examples/toy_20seq/taxonomy.tsv \
  --truth examples/toy_20seq/truth.nwk \
  --convergence \
  -o /tmp/toy_demo_out

# 3. Inspect the generated Markdown report and top rogue taxa
cat /tmp/toy_demo_out/report.md
cat /tmp/toy_demo_out/diagnostics/rogue_taxa.tsv
```

## Ecosystem

SuperPhylo orchestrates two companion GPU-accelerated phylogenetic engines:

- **Alignment engine**: [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE) — GPU-accelerated stratified MSA perturbation ensembles (`super5 -perm -perturb -gpu`)
- **ML tree engine**: [SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree) — GPU-accelerated ultra-large ML tree inference (`-lg -gamma -double-precision -ext CUDA`)
- **Framework & native C++17 consensus/diagnostics**: [SuperPhylo](https://github.com/pinglu-zhang/SuperPhylo) (this repository)
