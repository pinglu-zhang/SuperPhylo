# Validation & Release Checks

## Compatibility and limitations

| Component | Release baseline | Scope |
| :--- | :--- | :--- |
| `superphylo` | `1.0.0`, Python 3.9+ | Pure Python standard library at runtime |
| `supermre` and `superphylo-diag` | `1.0.0`, C++17 and OpenMP | Must match the `superphylo` version; native TBE requires `superphylo-diag` |
| `SuperMUSCLE` and `SuperFastTree` | `1.0.0` | Required for FASTA `superphylo run`; `--msa` runs bypass `SuperMUSCLE` |

Diagnostic labels (`GOLD`, `GREEN`, `YELLOW`, `RED_SH`, `UNSUPPORTED`) summarize branch support and replicate transfer across the supplied ensemble. Accuracy against a ground-truth topology is reported only when an explicit reference tree is supplied via `--truth`.

---

## Unit tests, GPU integration tests & bundled 20-taxon example

From the `SuperPhylo` repository root after building `bin/supermre` and `bin/superphylo-diag` (`make`) and installing the package (`pip install -e .`):

```bash
# Run the full Python + native C++17 test suite
# (automatically runs tests/test_gpu_integration.py on NVIDIA GPU hosts, or skips it cleanly on CPU-only hosts)
python3 -m unittest discover -s tests -v

# Enforce live GPU integration tests (fails instead of skipping if no compatible GPU is available)
SUPERPHYLO_REQUIRE_GPU=1 python3 -m unittest tests/test_gpu_integration.py -v

# Run one-line auto-consensus + diagnostics on the bundled 20-taxon example
superphylo analyze examples/toy_20seq/trees/ --tax examples/toy_20seq/taxonomy.tsv
```

---

## Cross-platform Conda recipes & full release verification

Checked-in `rattler-build` Conda recipes for **Linux x86_64** (unified CPU + static CUDA 12), **macOS Apple Silicon (`osx-arm64`)**, **Windows x86_64 (`win-64`)**, and **`noarch`** live under [`packaging/conda/`](../packaging/conda/README.md).

When all three sibling repositories (`muscle`, `superFastTree`, `SuperPhylo`) are checked out side-by-side on a Linux x86-64-v3 host, run:

```bash
# CPU end-to-end verification across all three repositories
bash tests/verify_release.sh cpu

# Full GPU verification (SuperMUSCLE CPU/CUDA byte parity, SuperFastTree CUDA CTests + E2E, and SuperPhylo live GPU integration)
bash tests/verify_release.sh gpu
```

The script builds isolated copies in a temporary directory and prints its path, verifying CLI flags, `--dry-run`, quiet output, `supermre`, `superphylo-diag`, `--refit`, iTOL/NHX export, and multi-rank taxonomy.
