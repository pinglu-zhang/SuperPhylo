# Installation Guide

The Python 3.9+ package uses the standard library. Consensus and convergence require `supermre`. Native transfer diagnostics require `superphylo-diag`. The Python fallback reports unavailable metrics. A full FASTA run also needs SuperMUSCLE and a tree engine. Reading `.zst` files requires the zstd CLI.

The default SuperPhylo Make and CMake builds use the compiler’s target. `PORTABLE=1` or `-DPORTABLE=ON` adds `-march=x86-64-v3`, which requires a compatible CPU.

---

## 1. Prerequisites

| Component | Minimum Requirement | Notes |
| :--- | :--- | :--- |
| OS | Linux x86_64 (or WSL2 / macOS with OpenMP) | Linux recommended for large-scale `/dev/shm` & multi-GPU runs |
| C++ compiler | C++17, OpenMP and floating-point `std::from_chars` | Use [GCC 11+](https://gcc.gnu.org/gcc-11/changes.html) with libstdc++ or a toolchain providing the same overloads |
| Python | Python 3.9+ | No third-party runtime packages for the CLI |
| Compression (optional) | `zstd` CLI | Strongly recommended for compressing replicate MSAs (`.afa.zst`) |
| Alignment engine (for `run`) | [SuperMUSCLE](https://github.com/pinglu-zhang/SuperMUSCLE) v1.0.0+ | Generates stratified perturbation MSA ensembles |
| Tree engine (for `run`) | [SuperFastTree](https://github.com/pinglu-zhang/SuperFastTree) v1.0.0+ or `VeryFastTree` | Infers replicate ML trees & optional `-nome -mllen` branch-length refit |

---

## 2. Building Native C++17 Engines

### Option A: `make` (Recommended)

```bash
git clone https://github.com/pinglu-zhang/SuperPhylo.git
cd SuperPhylo

# Compiler default target
make

# Or portable x86-64-v3 build for clusters, containers, and heterogeneous nodes
# make PORTABLE=1
```

This builds `bin/supermre` and `bin/superphylo-diag`. To install them into a system or user prefix:

```bash
make install PREFIX=/usr/local          # system-wide
# or:
make install PREFIX="$HOME/.local"      # user-local (~/.local/bin)
```

### Option B: `CMake`

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
# Add -DPORTABLE=ON for portable x86-64-v3 binaries:
# cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DPORTABLE=ON
cmake --build build -j
```

Binaries are placed in `bin/supermre` and `bin/superphylo-diag`. To install via CMake:

```bash
cmake --install build --prefix /usr/local
```

---

## 3. Installing the Python Package

```bash
# Editable install (recommended when developing or tracking git main)
pip install -e .

# Standard install
# pip install .
```

Verify installation:

```bash
superphylo --version
./bin/supermre --version
./bin/superphylo-diag --version
```

All three binaries report **`1.0.0`**.

---

## 4. Connecting External Engines (`SuperMUSCLE` & `SuperFastTree`)

SuperPhylo discovers external tools automatically in this priority order:

1. **Explicit environment variable** (highest priority)
2. Local `bin/` and sibling builds at `../muscle/bin/supermuscle`, `../muscle/bin/muscle` or `../SuperFastTree/build-cpu/superfasttree`
3. **System `PATH`**

| Tool | Environment Variable | `PATH` Binary Names | Sibling Repo Auto-Detect |
| :--- | :--- | :--- | :--- |
| SuperMUSCLE | `SUPERPHYLO_SUPERMUSCLE` | `supermuscle`, `muscle` | `../muscle/bin/supermuscle` or `../muscle/bin/muscle` |
| SuperFastTree | `SUPERPHYLO_SUPERFASTTREE` | `superfasttree`, `superFastTree` | `../SuperFastTree/build-cpu/superfasttree` |
| VeryFastTree | `SUPERPHYLO_VERYFASTTREE` | `VeryFastTree`, `veryfasttree` | — |
| SuperMRE | `SUPERPHYLO_SUPERMRE` | `supermre` | `./bin/supermre` |
| Diagnostic kernel | `SUPERPHYLO_DIAG` | `superphylo-diag` | `./bin/superphylo-diag` |
| zstd | `SUPERPHYLO_ZSTD` | `zstd` | — |

Example environment configuration in `~/.bashrc`:

```bash
export SUPERPHYLO_SUPERMUSCLE=/opt/SuperMUSCLE/bin/supermuscle
export SUPERPHYLO_SUPERFASTTREE=/opt/SuperFastTree/build-cpu/superfasttree
```

---

## 5. Verifying Readiness (`superphylo check`)

Run `superphylo check` to inspect tool discovery, CPU threads, and NVIDIA GPUs:

```bash
superphylo check
```

Example output (selected fields)

```json
{
  "superphylo_version": "1.0.0",
  "ready_core": true,
  "ready_end_to_end": true,
  "tools": {
    "supermuscle": "/opt/SuperMUSCLE/bin/muscle",
    "superfasttree": "/opt/SuperFastTree/build-cpu/superfasttree",
    "veryfasttree": null,
    "supermre": "/path/to/SuperPhylo/bin/supermre",
    "superphylo_diag": "/path/to/SuperPhylo/bin/superphylo-diag",
    "zstd": "/usr/bin/zstd"
  },
  "install_hints": {},
  "hardware": {
    "cpu_threads": 64,
    "gpu_count": 2,
    "gpus": [
      "NVIDIA A100-SXM4-80GB, 81920 MiB",
      "NVIDIA A100-SXM4-80GB, 81920 MiB"
    ]
  }
}
```

- `ready_core` checks the identities and versions of both native SuperPhylo kernels.
- `ready_end_to_end` adds SuperMUSCLE and the selected tree engine. `check --strict` fails on missing required tools or invalid environment overrides. Check `ready_gpu` separately for CUDA.
- If any tool is missing, `"install_hints"` lists the exact command or repository URL needed.

---

## 6. Docker Installation

SuperPhylo includes a portable multi-stage `Dockerfile` containing `supermre`, `superphylo-diag`, `zstd`, and the `superphylo` CLI (ideal for reproducible `supermre` and `superphylo analyze` workflows):

```bash
docker build -t superphylo:1.0.0 .

# Check installation inside container
docker run --rm superphylo:1.0.0 check

# Run diagnostics on local data mounted at /data
docker run --rm -v "$PWD:/data" superphylo:1.0.0 \
  analyze --tree /data/rep_0.nwk --replicates /data/trees/*.nwk -o /data/out
```

## Install all three repositories

Start in an empty directory on Linux x86-64 with Git, GNU Make, GNU patch, CMake, GCC 11+ with OpenMP and Python 3.9+ with venv. SuperPhylo uses C++17 with [floating-point `std::from_chars`](https://gcc.gnu.org/gcc-11/changes.html). The tree engine itself uses C++11. These independent clones build CPU executables for the current host.

```bash
PREFIX="$HOME/.local"
git clone https://github.com/pinglu-zhang/SuperMUSCLE.git muscle
git clone https://github.com/pinglu-zhang/SuperFastTree.git SuperFastTree
git clone https://github.com/pinglu-zhang/SuperPhylo.git SuperPhylo

make -C muscle -j"$(nproc)" CPU_ONLY=1
make -C muscle install PREFIX="$PREFIX"
cmake -S SuperFastTree -B SuperFastTree/build-cpu -DCMAKE_BUILD_TYPE=Release -DUSE_CUDA=OFF
cmake --build SuperFastTree/build-cpu --parallel "$(nproc)"
cmake --install SuperFastTree/build-cpu --prefix "$PREFIX"
make -C SuperPhylo -j"$(nproc)"
make -C SuperPhylo install PREFIX="$PREFIX"

python3 -m venv "$PREFIX/share/superphylo/venv"
"$PREFIX/share/superphylo/venv/bin/python" -m pip install ./SuperPhylo
export PATH="$PREFIX/share/superphylo/venv/bin:$PREFIX/bin:$PATH"
supermuscle -version
superfasttree --version
supermre --version
superphylo-diag --version
superphylo --version
superphylo check --strict
```

Keep both PATH entries in future shells. `check --strict` verifies the required executable identities. Inspect `ready_gpu` separately for CUDA. To test the three source trees together on an x86-64-v3 host, run `bash SuperPhylo/tests/verify_release.sh cpu` from the parent directory.
