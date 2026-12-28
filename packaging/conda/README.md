# Cross-Platform Conda Recipes (`rattler-build`)

This directory contains the `rattler-build` recipes for building the complete SuperPhylo toolkit (`supermuscle`, `superfasttree`, `superphylo-core`, and the `noarch` `superphylo` package) across all three supported platforms:

| Platform | Subdirectory | Toolchain & Runtime Characteristics |
| :--- | :--- | :--- |
| **Linux x86_64** | [`linux-64/`](linux-64/) | Unified CPU + static CUDA 12 (`sm_70`–`sm_120`, zero `libcudart.so`/`libcuda.so` deps), `glibc >= 2.17`, `x86-64-v3` |
| **macOS Apple Silicon** | [`osx-arm64/`](osx-arm64/) | Apple Clang + Conda `llvm-openmp`, `macOS >= 11.0`, zero Homebrew linkage (also used by `.github/workflows/conda_osx_arm64.yml`) |
| **Windows x86_64** | [`win-64/`](win-64/) | Static standalone CPU executables (`Library/bin/*.exe`; MSVC Release for `superfasttree`, MinGW-w64 UCRT64 static for `supermuscle` & `superphylo-core`) |
| **Platform-independent** | [`noarch/`](noarch/) | Pure-Python `superphylo` CLI & orchestration package (`Python >= 3.9`) |

## Expected Workspace Layout

The relative `source.path` entries assume all three sibling repositories sit side by side:

```text
workspace/
├── muscle/           # https://github.com/pinglu-zhang/SuperMUSCLE
├── superFastTree/    # https://github.com/pinglu-zhang/SuperFastTree
└── SuperPhylo/       # https://github.com/pinglu-zhang/SuperPhylo (this repo)
```

## Building Locally with `rattler-build`

Install `rattler-build` (`conda install -c conda-forge rattler-build` or `micromamba create -n buildtools -c conda-forge rattler-build`), then run from `workspace/`:

### Linux x86_64 (Unified CPU + CUDA 12)

```bash
for pkg in supermuscle superfasttree superphylo-core; do
  rattler-build build \
    -r "SuperPhylo/packaging/conda/linux-64/${pkg}/recipe.yaml" \
    --output-dir conda-out \
    -c conda-forge
done
```

### macOS Apple Silicon (`osx-arm64`)

```bash
for pkg in supermuscle superfasttree superphylo-core; do
  rattler-build build \
    -r "SuperPhylo/packaging/conda/osx-arm64/${pkg}/recipe.yaml" \
    --output-dir conda-out \
    -c conda-forge
done
```

### Windows x86_64 (`win-64`)

Requires Visual Studio C++ Build Tools (for `superfasttree`) and an MSYS2 UCRT64 toolchain (`g++`, `make`, `sed`, `patch`, `libgomp`) on `PATH` (for static `supermuscle` and `superphylo-core`):

```powershell
foreach ($pkg in @("supermuscle", "superfasttree", "superphylo-core")) {
  rattler-build build `
    -r "SuperPhylo/packaging/conda/win-64/$pkg/recipe.yaml" `
    --output-dir conda-out `
    -c conda-forge
}
```

### Pure-Python `noarch` Package (`superphylo`)

```bash
rattler-build build \
  -r SuperPhylo/packaging/conda/noarch/superphylo/recipe.yaml \
  --output-dir conda-out \
  -c file://"$PWD/conda-out" -c malab -c conda-forge
```
