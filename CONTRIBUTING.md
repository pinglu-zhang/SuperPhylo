# Contributing to SuperPhylo

Thank you for your interest in contributing to **SuperPhylo**!

## Reporting Issues

Please open an issue at <https://github.com/pinglu-zhang/SuperPhylo/issues> and include:

1. Output of `superphylo check` and `superphylo --version`
2. Exact command line used (and `work/run_config.json` / `work/logs/` if applicable)
3. OS, CPU/GPU model, compiler (`g++ --version`), and Python version (`python3 --version`)
4. Minimal reproducible input files (if possible)

## Development & Testing Guidelines

- **C++17 Zero-Warning Standard**: Both `cpp/supermre.cpp` and `cpp/superphylo_diag.cpp` must compile cleanly with:
  ```bash
  make PORTABLE=1 CXXFLAGS="-O3 -std=c++17 -fopenmp -march=x86-64-v3 -Wall -Wextra -Werror"
  ```
- **C++ / Python Parity**: Any change to diagnostic, taxonomy, benchmark, trimming, or support-transfer behavior must maintain parity between the C++17 kernel and the pure-Python fallback.
- **Run Full Test Suite Before Submitting a PR**:
  ```bash
  PYTHONPATH=src python3 -m unittest discover -s tests -v
  ```

## License

By contributing to SuperPhylo, you agree that your contributions will be licensed under the **GNU General Public License version 3 or later (`GPL-3.0-or-later`)** (see [`LICENSE`](LICENSE)).
