# SuperPhylo Documentation

SuperPhylo 1.0.0 combines replicate trees, compares branch support and reports ensemble diagnostics.

## Guides

| Guide | What you will learn |
| :--- | :--- |
| [INSTALLATION.md](INSTALLATION.md) | Building native C++17 engines (`supermre`, `superphylo-diag`), installing the Python package, connecting `SuperMUSCLE` / `SuperFastTree`, Docker, and `superphylo check` |
| [USER_GUIDE.md](USER_GUIDE.md) | Running `superphylo run` from FASTA or existing MSAs, presets (`fast` / `balanced` / `accurate`), multi-GPU scheduling, resumable checkpoints, and output layouts |
| [DIAGNOSTICS.md](DIAGNOSTICS.md) | Depth-stratified EBC vs. SH traffic lights, `Perturbation-TBE` rogue-taxon attribution, `SuperMRE Proj20`, multi-rank taxonomy anatomy, convergence curves, and iTOL v5 export |
| [CLI_REFERENCE.md](CLI_REFERENCE.md) | Complete CLI flags, defaults, JSON outputs, and TSV schemas for `superphylo`, `supermre`, and `superphylo-diag` |
| [TROUBLESHOOTING.md](TROUBLESHOOTING.md) | Fixing missing engine paths, `:start-end` Newick ID truncation, `/dev/shm` sizing, OOM / thread tuning, portable CPU builds, and FAQ |
| [ARCHITECTURE.md](ARCHITECTURE.md) | Internal 6-stage pipeline architecture, native C++17 kernel design, and module layout |
| [VALIDATION.md](VALIDATION.md) | Version requirements, historical measurements and release checks |

## Example using 20 taxa

Build the native programs with `make` and install the CLI with `python3 -m pip install -e .`.
The [worked example](../examples/toy_20seq/README.md) uses six precomputed trees and a reference tree.
For a run starting with unaligned sequences, follow the [three-repository installation guide](INSTALLATION.md#install-all-three-repositories).
