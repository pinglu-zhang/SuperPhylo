#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Run on a Linux x86-64-v3 host from a workspace containing all three repositories.
set -euo pipefail

mode=${1:-cpu}
case "$mode" in
    cpu|gpu) ;;
    *) echo 'Usage: bash tests/verify_release.sh [cpu|gpu]' >&2; exit 2 ;;
esac
base=$(cd "$(dirname "$0")/../.." && pwd)
phy="$base/SuperPhylo"
muscle="$base/muscle"
if [[ -d "$base/SuperFastTree" ]]; then
    tree="$base/SuperFastTree"
else
    tree="$base/superFastTree"
fi
jobs=${JOBS:-4}
work=$(mktemp -d "${TMPDIR:-/tmp}/superphylo-verify.XXXXXXXX")
echo "Builds, logs and results are in $work"
export OMP_NUM_THREADS=2
export PYTHONDONTWRITEBYTECODE=1
unset SUPERPHYLO_VERYFASTTREE SUPERPHYLO_ZSTD

patches=("$muscle"/gpu/integration/*.patch)
test "${#patches[@]}" -eq 18
for item in "${patches[@]}"; do
    name=$(basename "$item" .patch)
    patch --dry-run --batch --forward --fuzz=0 "$muscle/src/$name.cpp" "$item"
done
make -C "$muscle" -j"$jobs" BUILD="$work/mcpu" PORTABLE=1 CPU_ONLY=1
test -L "$work/mcpu/muscle"
export SUPERPHYLO_SUPERMUSCLE="$work/mcpu/supermuscle"
python3 "$muscle/test_scripts/check_release_cli.py" "$SUPERPHYLO_SUPERMUSCLE"

# Deliberately omit CPU_ONLY and provide an invalid CUDA compiler for install.
install_cpu() {
    make -C "$muscle" install BUILD="$work/mcpu" NVCC="$work/no-nvcc" PREFIX="$1" "${@:2}"
}
mkdir -p "$work/prefix/bin"
printf 'preserve\n' > "$work/prefix/bin/muscle"
install_cpu "$work/prefix"
cmp "$SUPERPHYLO_SUPERMUSCLE" "$work/prefix/bin/supermuscle"
grep -qx preserve "$work/prefix/bin/muscle"
if install_cpu "$work/prefix" INSTALL_COMPAT_SYMLINK=1; then
    echo "Installation replaced a protected muscle file" >&2
    exit 1
fi
grep -qx preserve "$work/prefix/bin/muscle"
install_cpu "$work/compat" INSTALL_COMPAT_SYMLINK=1
test "$(readlink "$work/compat/bin/muscle")" = supermuscle

make -C "$phy" -j"$jobs" BIN_DIR="$work/phy-bin" PORTABLE=1 \
    CXXFLAGS="-O3 -std=c++17 -fopenmp -march=x86-64-v3 -Wall -Wextra -Werror"
make -C "$phy" install BIN_DIR="$work/phy-bin" PREFIX="$work/phy-prefix"
export SUPERPHYLO_SUPERMRE="$work/phy-prefix/bin/supermre"
export SUPERPHYLO_DIAG="$work/phy-prefix/bin/superphylo-diag"
"$SUPERPHYLO_SUPERMRE" --version | grep -Fx 'supermre 1.0.0'
"$SUPERPHYLO_DIAG" --version | grep -Fx 'superphylo-diag 1.0.0'

mkdir "$work/pkg"
cp -R "$phy"/{src,README.md,LICENSE,pyproject.toml} "$work/pkg/"
python3 -m pip install --no-deps --target "$work/python" "$work/pkg"
export PYTHONPATH="$work/python"
cli="$work/python/bin/superphylo"
"$cli" --version | grep -Fx 'superphylo 1.0.0'
"$cli" --help | grep -F 'analyze'
"$cli" run --help | grep -F -- '--dry-run'
"$SUPERPHYLO_SUPERMRE" --help | grep -F 'Usage:'
"$SUPERPHYLO_DIAG" --help | grep -F 'Usage:'

tree_options=(-DUSE_CUDA=OFF)
device=(--device cpu)
if [[ $mode == gpu ]]; then
    arch=${CUDA_ARCH:-$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader | sed -n '1p' | tr -d '. ')}
    test -n "$arch"
    make -C "$muscle" -j"$jobs" BUILD="$work/mgpu" PORTABLE=1 CUDA_ARCHS="$arch"
    export SUPERPHYLO_SUPERMUSCLE="$work/mgpu/supermuscle"
    python3 "$muscle/test_scripts/check_release_cli.py" "$SUPERPHYLO_SUPERMUSCLE"
    MUSCLE_CUDA_FORCE_BUILDPOST=1 python3 "$muscle/test_scripts/check_cuda_protein.py" \
        "$work/mcpu/supermuscle" "$SUPERPHYLO_SUPERMUSCLE" align \
        "$muscle/test_data/fa/BB11005" --threads 2 --require-device-work
    tree_options=(-DUSE_CUDA=ON -DCUDA_ARCH="$arch")
    device=(--gpu)
fi

cmake -S "$tree" -B "$work/sft" -DCMAKE_BUILD_TYPE=Release -DPORTABLE=ON "${tree_options[@]}"
cmake --build "$work/sft" --parallel "$jobs"
ctest --test-dir "$work/sft" --output-on-failure
cmake --install "$work/sft" --prefix "$work/prefix"
export SUPERPHYLO_SUPERFASTTREE="$work/prefix/bin/superfasttree"
if [[ $mode == cpu ]]; then
    export SUPERPHYLO_SUPERMUSCLE="$work/prefix/bin/supermuscle"
fi
python3 "$tree/tests/check_release_cli.py" "$SUPERPHYLO_SUPERFASTTREE"
if [[ $mode == gpu ]]; then
    python3 "$tree/tests/check_cuda_e2e.py" "$SUPERPHYLO_SUPERFASTTREE" --require-gpu
fi
"$cli" check --strict | tee "$work/check.json"
python3 - "$work/check.json" "$mode" <<'PY'
import json
import sys
from pathlib import Path
info = json.loads(Path(sys.argv[1]).read_text())
assert info["ready_" + sys.argv[2]], info
PY
if [[ $mode == gpu ]]; then
    SUPERPHYLO_REQUIRE_GPU=1 PYTHONPATH="$phy/src" python3 -m unittest discover -s "$phy/tests" -v
else
    PYTHONPATH="$phy/src" python3 -m unittest discover -s "$phy/tests" -v
fi

toy="$phy/examples/toy_20seq"
"$cli" run --dry-run -i "$toy/seqs.fa" -o "$work/unused" --device cpu --workers 2 -t 3 > "$work/plan.json"
test ! -e "$work/unused"
python3 - "$work/plan.json" <<'PY'
import json
import sys
from pathlib import Path
plan = json.loads(Path(sys.argv[1]).read_text())
assert plan["dry_run"] and plan["effective_device"] == "cpu"
assert plan["worker_threads_total"] == 6 and len(plan["replicates"]) == 25
assert plan["replicates"][0] == {"name": "none_0", "perm": "none", "perturb": 0}
assert plan["stages"] == ["qc", "align", "trim", "tree", "supermre", "analyze"]
assert plan["probes"]["superfasttree"]["executable"]
PY
for sub in diagnose taxonomy benchmark transfer-support trim; do
    "$SUPERPHYLO_DIAG" "$sub" --help | grep -F "$sub"
done
"$cli" analyze --tree "$toy/trees/rep_0.nwk" --json -q > "$work/quiet.json" 2> "$work/quiet.err"
"$cli" analyze --tree "$toy/trees/rep_0.nwk" --json > "$work/normal.json" 2> "$work/normal.err"
test ! -s "$work/quiet.err"
test -s "$work/normal.err"
cmp "$work/quiet.json" "$work/normal.json"
for args in '--device cpu --gpus 0' '--gpus 0,0' '-k 0' '-k -1' '--workers 0' '-t 0'; do
    read -ra flags <<< "$args"
    if "$cli" run -i "$toy/seqs.fa" -o "$work/invalid" --until qc "${flags[@]}" 2> "$work/error.log"; then
        exit 1
    fi
    grep -q '^superphylo: error:' "$work/error.log"
    if grep -q Traceback "$work/error.log"; then exit 1; fi
done
"$cli" run -i "$toy/seqs.fa" -o "$work/align" -k 1 -t 2 --device cpu \
    --msa-mode align --alphabet protein --until align > "$work/align.json"
test -s "$work/align/work/msa/raw/none_0.afa"
grep -q -- '-align ' "$work/align/work/logs/msa/none_0.log"
grep -q '"effective_device": "cpu"' "$work/align/work/run_config.json"
for attempt in 1 2; do
    "$cli" run -i "$toy/seqs.fa" -o "$work/demo" -k 3 -t 2 --strict-binary --refit \
        --model jtt --tax "$toy/taxonomy.tsv" "${device[@]}" > "$work/run-$attempt.json"
done
test -s "$work/demo/work/logs/refit.log"
test -s "$work/demo/superphylo.nwk"
test -s "$work/demo/report.md"
test -s "$work/demo/visualization/superphylo.nhx"
test -s "$work/demo/supplementary/edges.tsv"
python3 - "$work/demo/supplementary/summary.json" <<'PY'
import json
import sys
from pathlib import Path
result = json.loads(Path(sys.argv[1]).read_text())
assert result["output_tree_leaves"] == 20
refit = result["refit"]
assert refit["status"] == "completed" and refit["normalized_rf"] == 0
assert refit["matched_supports"] == refit["internal_nodes"] >= 17
assert result["diagnostics_consensus"]["support_kind"] == "ebc"
assert result["diagnostics_single_tree"]["support_kind"] == "sh"
assert all(rank["n_replicates"] == 3 for rank in result["taxonomy"]["ranks"].values())
PY
echo "Passed $mode checks. Results are in $work"
