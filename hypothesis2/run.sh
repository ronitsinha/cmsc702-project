#!/bin/bash
# From the repository root: bash hypothesis2/run.sh [workers] [case-name]
# With Slurm: sbatch --partition=class --account=class --qos=default --cpus-per-task=4 hypothesis2/run.sh
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")/..}"

workers=${1:-${SLURM_CPUS_PER_TASK:-4}}
case_name=${2:-}
if [[ ! $workers =~ ^[1-9][0-9]*$ ]]; then
    echo "Worker count must be a positive integer" >&2
    exit 2
fi

export OUT=${H2_OUT:-runs/h2}
export BIN=${TREE_QMC_BIN:-TREE-QMC/build-local/h2/tree-qmc}
if [[ -z ${TREE_QMC_BIN:-} && ! -x $BIN && -x TREE-QMC/build/tree-qmc ]]; then
    BIN=TREE-QMC/build/tree-qmc
fi
export PYTHON=${H2_PYTHON:-python3}
if [[ -z ${H2_PYTHON:-} && -x .venv/bin/python ]]; then
    PYTHON=.venv/bin/python
fi
export MPLCONFIGDIR=${MPLCONFIGDIR:-"$OUT/.matplotlib"}
mkdir -p "$OUT" "$MPLCONFIGDIR"
"$PYTHON" -c 'import Bio.Phylo, matplotlib'
command -v java >/dev/null

if [[ ! -x $BIN && -z ${TREE_QMC_BIN:-} ]]; then
    cmake -S TREE-QMC -B TREE-QMC/build-local/h2 -DCMAKE_BUILD_TYPE=Release
    cmake --build TREE-QMC/build-local/h2 --parallel "$workers"
fi
if [[ ! -x $BIN ]]; then
    echo "TREE-QMC executable not found at $BIN" >&2
    exit 1
fi

run() {
    set -euo pipefail
    local name=$1 genes=$2 normalization=$3 mode=$4
    local work checkpoint saved_reconstruction="" saved_support="" destination="$OUT/$name"
    local -a weights=()
    if [[ -s $destination/h2.tsv && -s $destination/branch-support.png ]]; then
        echo "skip $name (already complete)"
        return
    fi
    if [[ $mode == hybrid ]]; then
        weights=(--hybrid --bootstrap)
    fi
    work=$(mktemp -d "$OUT/.$name.XXXXXX")
    trap 'echo "Failed $name. See logs in $work" >&2' ERR

    for checkpoint in "$OUT/.$name."*; do
        if [[ $checkpoint != "$work" && -s $checkpoint/treeqmc.tre &&
              -s $checkpoint/treeqmc.tre_subproblems.csv ]] &&
            grep -q '^Execution time:' "$checkpoint/treeqmc.log" 2>/dev/null; then
            saved_reconstruction=$checkpoint
            if [[ -s $checkpoint/support.tsv && -s $checkpoint/annotated.tre ]] &&
                grep -q '^Execution time:' "$checkpoint/support.log" 2>/dev/null; then
                saved_support=$checkpoint
                break
            fi
        fi
    done
    if [[ -n $saved_reconstruction ]]; then
        cp -- "$saved_reconstruction"/{treeqmc.tre,treeqmc.tre_subproblems.csv,treeqmc.log} "$work/"
        echo "resume $name (reusing completed reconstruction)"
    else
        "$BIN" "${weights[@]}" --norm_atax "$normalization" --root STRCA,TINMA -v 1 \
            -i "$genes" -o "$work/treeqmc.tre" > "$work/treeqmc.log" 2>&1
    fi
    if [[ -n $saved_support ]]; then
        cp -- "$saved_support"/{support.tsv,annotated.tre,support.log} "$work/"
        echo "resume $name (reusing completed quartet support)"
    else
        "$BIN" "${weights[@]}" --root STRCA,TINMA --supportonly "$work/treeqmc.tre" \
            -i "$genes" --writetable "$work/support.tsv" -o "$work/annotated.tre" \
            > "$work/support.log" 2>&1
    fi
    echo "score $name (ASTRAL localPP)"
    "$PYTHON" hypothesis2/score_localpp.py "$work/treeqmc.tre" "$genes" \
        "$work/localpp.tre" > "$work/localpp.log" 2>&1
    "$PYTHON" hypothesis2/plot_branch_support.py "$work/treeqmc.tre_subproblems.csv" \
        "$work/localpp.tre" "$work/support.tsv" "$work/branch-support.png" \
        > "$work/h2.tsv" 2> "$work/plot.log"

    mkdir -p "$destination"
    mv -- "$work"/{treeqmc.tre,treeqmc.tre_subproblems.csv,treeqmc.log,support.tsv,annotated.tre,support.log,localpp.tre,localpp.log,branch-support.png,plot.log} "$destination/"
    mv -- "$work/h2.tsv" "$destination/"
    rmdir "$work"
    echo "done $name"
}
export -f run

cases() {
    local n scale genes replicate
    for n in 0 1 2; do
        echo "uce-n$n avian_uce_trees_3679.tre $n hybrid"
        echo "tent-n$n data/tent/avian_gene_trees_14446.tre $n hybrid"
        for scale in 0.5X 1X 2X; do
            for genes in true 500; do
                for replicate in 1 2 3 4 5; do
                    echo "sim-$scale-$genes-R$replicate-n$n data/aviansim/$scale-1000-$genes/R$replicate/all_gt.tre $n none"
                done
            done
        done
    done
}

manifest=$(cases)
if [[ -n $case_name ]]; then
    manifest=$(awk -v name="$case_name" '$1 == name' <<< "$manifest")
    if [[ -z $manifest ]]; then
        echo "Unknown H2 case: $case_name" >&2
        exit 2
    fi
fi
while read -r name genes _; do
    if [[ ! -s $genes ]]; then
        echo "Missing input for $name: $genes" >&2
        exit 1
    fi
done <<< "$manifest"

xargs -P "$workers" -L 1 bash -c 'run "$@"' _ <<< "$manifest"
mapfile -t names < <(awk '{print $1}' <<< "$manifest")
"$PYTHON" hypothesis2/analyze.py "$OUT" "${names[@]}"
