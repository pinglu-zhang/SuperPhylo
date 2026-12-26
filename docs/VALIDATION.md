# Validation & Release Checks

## Compatibility and limitations

| Component | Release baseline | Scope |
| :--- | :--- | :--- |
| `superphylo` | `1.0.0`, Python 3.9+ | Pure Python standard library at runtime |
| `supermre` and `superphylo-diag` | `1.0.0`, C++17 and OpenMP | Must match the `superphylo` version; native TBE requires `superphylo-diag` |
| `SuperMUSCLE` and `SuperFastTree` | `1.0.0` | Required for FASTA `superphylo run`; `--msa` runs bypass `SuperMUSCLE` |

Diagnostic labels (`GOLD`, `GREEN`, `YELLOW`, `RED_SH`, `UNSUPPORTED`) summarize branch support and replicate transfer across the supplied ensemble. Accuracy against a ground-truth topology is reported only when an explicit reference tree is supplied via `--truth`.

---

## Unit tests & bundled 20-taxon example

From the `SuperPhylo` repository root after building `bin/supermre` and `bin/superphylo-diag` (`make`) and installing the package (`pip install -e .`):

```bash
# Run the full Python + native C++17 test suite
python3 -m unittest discover -s tests -v

# Run standalone consensus and analysis on the bundled 20-taxon example
./bin/supermre -o /tmp/toy_cons.nwk examples/toy_20seq/trees/rep_*.nwk
superphylo analyze \
  --tree examples/toy_20seq/trees/rep_0.nwk \
  --replicates examples/toy_20seq/trees/rep_*.nwk \
  --tax examples/toy_20seq/taxonomy.tsv \
  --truth examples/toy_20seq/truth.nwk \
  --convergence \
  -o /tmp/toy_demo_out
```

---

## Full three-repository release verification

When all three sibling repositories (`muscle`, `SuperFastTree`, `SuperPhylo`) are checked out side-by-side on a Linux x86-64-v3 host, run:

```bash
# CPU end-to-end verification across all three repositories
bash tests/verify_release.sh cpu

# Optional GPU verification (adds SuperMUSCLE CPU/CUDA byte parity and SuperFastTree CUDA CTests)
bash tests/verify_release.sh gpu
```

The script builds isolated copies in a temporary directory and prints its path, verifying CLI flags, `--dry-run`, quiet output, `supermre`, `superphylo-diag`, `--refit`, iTOL/NHX export, and multi-rank taxonomy.
