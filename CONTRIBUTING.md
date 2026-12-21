# Contributing to SuperPhylo

## Reporting Issues

Please open an issue at <https://github.com/pinglu-zhang/SuperPhylo/issues> and include:

1. Output of `superphylo check` and `superphylo --version`
2. Exact command line used (and `work/run_config.json` / `work/logs/` if applicable)
3. OS, CPU/GPU model, compiler (`g++ --version`), and Python version (`python3 --version`)
4. Minimal reproducible input files (if possible)

## Development and tests

Build both native programs and run the test suite from the repository root on an x86-64-v3 host.

```bash
make PORTABLE=1 CXXFLAGS="-O3 -std=c++17 -fopenmp -march=x86-64-v3 -Wall -Wextra -Werror"
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

Keep the native and Python implementations consistent on shared metrics. Document unavailable metrics explicitly. See the [release checks](docs/VALIDATION.md) for testing with both external programs.

## License

By contributing to SuperPhylo, you agree that your contributions will be licensed under the **GNU General Public License version 3 or later (`GPL-3.0-or-later`)** (see [`LICENSE`](LICENSE)).
