#!/bin/bash
# Reproduce hypothesis 1: bash hypothesis1/run.sh [parallel jobs]   (from the repo root)
# Needs cmake, R with Rcpp/RInside/MSCquartets (to build TREE-QMC), java,
# and python3 with requirements.txt. Results go to runs/h1/.
set -euo pipefail
cd "$(dirname "$0")/.."
export BIN=hypothesis1/build/tree-qmc-dump OUT=runs/h1

# Patched TREE-QMC that writes each subproblem's quartet graph to $TQMC_DUMP_GRAPHS
if [ ! -x "$BIN" ]; then
    rm -rf hypothesis1/build && mkdir -p hypothesis1/build
    cp -r TREE-QMC/src TREE-QMC/CMakeLists.txt TREE-QMC/version.txt hypothesis1/build/
    ln -s "$PWD/TREE-QMC/external" hypothesis1/build/external
    patch -d hypothesis1/build -p1 < hypothesis1/tree-qmc-dump-graphs.patch
    cmake -S hypothesis1/build -B hypothesis1/build/cmake -DCMAKE_BUILD_TYPE=Release
    cmake --build hypothesis1/build/cmake -j 4
    cp hypothesis1/build/cmake/tree-qmc "$BIN"
fi

# One data set: name, gene trees, normalization, weighting (hybrid|none), [true tree]
run() {
    set -euo pipefail
    local d=$OUT/$1 w=()
    [ "$4" = hybrid ] && w=(--hybrid --bootstrap)
    rm -rf "$d" && mkdir -p "$d/graphs"
    TQMC_DUMP_GRAPHS=$d/graphs "$BIN" "${w[@]}" --norm_atax "$3" --root STRCA,TINMA -v 1 \
        -i "$2" -o "$d/treeqmc.tre" > "$d/treeqmc.log" 2>&1
    python3 hypothesis2/score_localpp.py "$d/treeqmc.tre" "$2" "$d/localpp.tre" > "$d/localpp.log" 2>&1
    python3 hypothesis1/cut_clarity.py "$d/graphs" "$d/treeqmc.tre_subproblems.csv" "$d/localpp.tre" \
        ${5:+--true-tree "$5"} > "$d/h1.tsv"
    echo "done $1"
}
export -f run

for n in 0 1 2; do
    echo "uce-n$n avian_uce_trees_3679.tre $n hybrid"
    echo "tent-n$n data/tent/avian_gene_trees_14446.tre $n hybrid"
    for s in 0.5X 1X 2X; do for g in true 500; do for r in 1 2 3 4 5; do
        echo "sim-$s-$g-R$r-n$n data/aviansim/$s-1000-$g/R$r/all_gt.tre $n none data/aviansim/true-species-tree.tre"
    done; done; done
done | xargs -P "${1:-4}" -L 1 bash -c 'run "$@"' _

python3 hypothesis1/analyze.py "$OUT"
