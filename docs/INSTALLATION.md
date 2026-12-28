# Installation Guide

SuperPhylo 1.0.0 can be installed as an all-in-one bundle via **Conda** or **Docker** (recommended), or built from source with `make` and `pip`.

---

## 1. All-in-One Installation via Conda or Docker (Recommended)

Both Conda and Docker distribute a **single unified installation** bundling `superphylo`, `supermre`, `superphylo-diag`, `supermuscle`, `superfasttree`, and `zstd` (no separate CPU vs. GPU variant to choose). Commands run on **CPU by default**; pass `--gpu` (or `-gpu` / `--gpus 0,1`) to enable CUDA 12 GPU acceleration, with automatic fallback to CPU if no compatible GPU is present.

Prebuilt Conda packages cover **Linux x86_64** (unified CPU + CUDA 12, `glibc >= 2.17`, `x86-64-v3`, Volta `sm_70` through Blackwell `sm_120` — safe to install on GPU-less HPC login nodes and run with `--gpu` on GPU compute nodes), **macOS Apple Silicon (`osx-arm64`)**, and **Windows x86_64 (`win-64`)**.

### Conda (Python ≥ 3.9)

```bash
# Single unified installation for Linux (CPU + CUDA 12), macOS Apple Silicon, and Windows
conda create -n superphylo -c malab -c conda-forge superphylo
conda activate superphylo
superphylo check --strict
```

### Docker & Singularity / Apptainer

```bash
# Single unified CPU + CUDA 12 image
docker pull pingluzhang/superphylo:1.0.0

# CPU run (default; works without NVIDIA drivers)
docker run --rm -v "$PWD:/data" pingluzhang/superphylo:1.0.0 \
  superphylo run -i /data/seqs.fa -o /data/out -t 16

# CUDA GPU run (falls back to CPU if no compatible GPU is available)
docker run --rm --gpus all -v "$PWD:/data" pingluzhang/superphylo:1.0.0 \
  superphylo run -i /data/seqs.fa -o /data/out -t 16 --gpu

# Build locally from the repository Dockerfile (unified all-in-one or core-only)
docker build -t superphylo:latest .
docker build --target core -t superphylo:core .

# Singularity / Apptainer on HPC clusters
singularity exec --nv docker://pingluzhang/superphylo:1.0.0 \
  superphylo check --strict
```

---

## 2. Building from Source

### Prerequisites

| Component | Minimum Requirement | Notes |
| :--- | :--- | :--- |
| OS | Linux x86_64 / ARM64, macOS (Apple Silicon & Intel), or Windows x86_64 | Linux recommended for `/dev/shm` staging & multi-GPU runs; Windows GPU runs work via WSL2 + Conda or Docker Desktop (`--gpus all`) |
| C++ compiler | C++17 (GCC 11+, Apple Clang, or MSYS2 MinGW-w64 UCRT64) | OpenMP auto-detected; macOS works with Homebrew `libomp` or single-threaded fallback (`OPENMP=0`) |
| Python | Python 3.9+ | Uses only the Python standard library at runtime |
| Compression *(optional)* | `zstd` CLI | Required for reading `.zst` inputs |
| Alignment engine *(for `run`)* | [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE) 1.0.0+ | Generates stratified perturbation MSA ensembles |
| Tree engine *(for `run`)* | [SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree) 1.0.0+ or `VeryFastTree` | Infers replicate ML trees & optional `-nome -mllen` refit |

### Linux

```bash
git clone https://github.com/pinglu-zhang/SuperPhylo.git
cd SuperPhylo

# Build bin/supermre and bin/superphylo-diag (use PORTABLE=1 for -march=x86-64-v3)
make
make install PREFIX="$HOME/.local"

# Install Python CLI
pip install -e .

superphylo --version
supermre --version
superphylo-diag --version
```

### macOS (Apple Silicon ARM64 & Intel)

The `Makefile` automatically detects Apple Silicon ARM64 and Homebrew `libomp` (and falls back cleanly to single-threaded execution if `libomp` is absent):

```bash
# Recommended for OpenMP multi-threading (optional)
brew install libomp

git clone https://github.com/pinglu-zhang/SuperPhylo.git
cd SuperPhylo
make -j"$(sysctl -n hw.ncpu)" PORTABLE=1
make install PREFIX="$HOME/.local"
pip install -e .
superphylo check
```

To enable end-to-end `superphylo run` on macOS, also build [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE/blob/main/docs/INSTALLATION.md) and [SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree/blob/master/docs/INSTALLATION.md) into the same `$HOME/.local` prefix (or place them on `PATH`).

### Windows (x86_64 Native CPU & WSL2/Docker GPU)

**Option A — Native Windows CPU (MSYS2 UCRT64 + Windows Python 3.9+)**:

1. In an **MSYS2 UCRT64** shell, compile standalone static `bin/supermre.exe` and `bin/superphylo-diag.exe`:
   ```bash
   pacman -S --needed mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-libgomp make
   git clone https://github.com/pinglu-zhang/SuperPhylo.git
   cd SuperPhylo
   make -j"$(nproc)" PORTABLE=1
   ```
2. In **PowerShell** (standard Windows Python 3.9+), install the CLI and verify:
   ```powershell
   cd SuperPhylo
   pip install -e .
   superphylo check
   ```
   For full `superphylo run` on native Windows CPU, also place `supermuscle.exe` and `superfasttree.exe` in sibling build directories, in your Python environment's `Scripts`/`bin` directory, or on `PATH`.

**Option B — Windows with NVIDIA GPU (Recommended for GPU Acceleration)**:
Install the all-in-one Linux CUDA build inside **WSL2** (`conda create -n superphylo -c malab -c conda-forge superphylo`) or run `docker run --rm --gpus all -v "${PWD}:/data" pingluzhang/superphylo:1.0.0-cuda ...` with **Docker Desktop**.

---

## 3. Connecting External Engines (`SuperMUSCLE` & `SuperFastTree`)

When installing from source, SuperPhylo discovers tools (including `.exe` executables on Windows) in this priority order:
1. Explicit environment variable (`SUPERPHYLO_*`)
2. Local `./bin/` and sibling build directories (`../muscle/bin/supermuscle`, `../SuperFastTree/build-cpu/superfasttree`)
3. Sibling binaries next to the active Python executable (allows unactivated Conda/venv invocation)
4. System `PATH`

| Tool | Environment Variable | `PATH` Binary Names |
| :--- | :--- | :--- |
| SuperMUSCLE | `SUPERPHYLO_SUPERMUSCLE` | `supermuscle`, `muscle` |
| SuperFastTree | `SUPERPHYLO_SUPERFASTTREE` | `superfasttree` |
| VeryFastTree | `SUPERPHYLO_VERYFASTTREE` | `VeryFastTree`, `veryfasttree` |
| SuperMRE | `SUPERPHYLO_SUPERMRE` | `supermre` |
| Diagnostic kernel | `SUPERPHYLO_DIAG` | `superphylo-diag` |
| zstd | `SUPERPHYLO_ZSTD` | `zstd` |

Verify tool discovery, CPU quota, and GPU readiness with `superphylo check` (or `superphylo check --strict` to exit non-zero if a required tool is missing).

---

## 4. Install All Three Repositories from Source

To compile the full CPU suite from source into `$HOME/.local`:

```bash
PREFIX="$HOME/.local"
git clone https://github.com/pinglu-zhang/SuperMUSCLE.git muscle
git clone https://github.com/pinglu-zhang/SuperFastTree.git SuperFastTree
git clone https://github.com/pinglu-zhang/SuperPhylo.git SuperPhylo

make -C muscle -j"$(nproc)" CPU_ONLY=1 && make -C muscle install PREFIX="$PREFIX"
cmake -S SuperFastTree -B SuperFastTree/build-cpu -DCMAKE_BUILD_TYPE=Release -DUSE_CUDA=OFF
cmake --build SuperFastTree/build-cpu -j"$(nproc)" && cmake --install SuperFastTree/build-cpu --prefix "$PREFIX"
make -C SuperPhylo -j"$(nproc)" && make -C SuperPhylo install PREFIX="$PREFIX"

python3 -m venv "$PREFIX/share/superphylo/venv"
"$PREFIX/share/superphylo/venv/bin/python" -m pip install ./SuperPhylo
export PATH="$PREFIX/share/superphylo/venv/bin:$PREFIX/bin:$PATH"
superphylo check --strict
```

For CUDA source builds, omit `CPU_ONLY=1` in `SuperMUSCLE` and pass `-DUSE_CUDA=ON` to `SuperFastTree`.
