# Installation Guide

SuperPhylo 1.0.0 can be installed as an all-in-one bundle via **Conda** or **Docker** (recommended), or built from source with `make` and `pip`.

---

## 1. All-in-One Installation via Conda or Docker (Recommended)

Both Conda and Docker bundle the complete toolkit (`superphylo`, `supermre`, `superphylo-diag`, `supermuscle`, `superfasttree`, and `zstd`). Prebuilt Linux x86_64 packages target `glibc >= 2.17` (CentOS 7+ / Ubuntu 16.04+ / modern HPC clusters) and `x86-64-v3`, with CUDA 12 builds covering NVIDIA Volta (`sm_70`) through Blackwell (`sm_120`).

### Conda (Python ≥ 3.9)

```bash
# Auto-selects CUDA 12 engines on NVIDIA GPU hosts, or pure CPU on CPU-only hosts
conda create -n superphylo -c malab -c conda-forge superphylo
conda activate superphylo
superphylo check --strict
```

### Docker & Singularity / Apptainer

```bash
# All-in-one CPU image
docker pull pingluzhang/superphylo:1.0.0
docker run --rm -v "$PWD:/data" pingluzhang/superphylo:1.0.0 \
  superphylo run -i /data/seqs.fa -o /data/out -t 16 --device cpu

# All-in-one CPU + CUDA 12.8 image
docker pull pingluzhang/superphylo:1.0.0-cuda
docker run --rm --gpus all -v "$PWD:/data" pingluzhang/superphylo:1.0.0-cuda \
  superphylo run -i /data/seqs.fa -o /data/out -t 16 --gpus 0

# Build locally from the repository Dockerfile (all-in-one CPU, CUDA, or core-only)
docker build -t superphylo:latest .
docker build --target core -t superphylo:core .

# Singularity / Apptainer on HPC clusters
singularity exec --nv docker://pingluzhang/superphylo:1.0.0-cuda \
  superphylo check --strict
```

---

## 2. Building from Source

### Prerequisites

| Component | Minimum Requirement | Notes |
| :--- | :--- | :--- |
| OS | Linux x86_64 / ARM64 (or WSL2 / macOS Apple Silicon & Intel) | Linux recommended for `/dev/shm` staging & multi-GPU runs; `Makefile` auto-detects macOS Clang/OpenMP and ARM64 |
| C++ compiler | C++17, OpenMP, floating-point `std::from_chars` | GCC 11+ with libstdc++ |
| Python | Python 3.9+ | Uses only the Python standard library at runtime |
| Compression *(optional)* | `zstd` CLI | Required for reading `.zst` inputs |
| Alignment engine *(for `run`)* | [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE) 1.0.0+ | Generates stratified perturbation MSA ensembles |
| Tree engine *(for `run`)* | [SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree) 1.0.0+ or `VeryFastTree` | Infers replicate ML trees & optional `-nome -mllen` refit |

### Build Native Engines & Install Python CLI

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

---

## 3. Connecting External Engines (`SuperMUSCLE` & `SuperFastTree`)

When installing from source, SuperPhylo discovers tools in this priority order:
1. Explicit environment variable (`SUPERPHYLO_*`)
2. Local `./bin/` and sibling build directories (`../muscle/bin/supermuscle`, `../SuperFastTree/build-cpu/superfasttree`)
3. System `PATH`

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
