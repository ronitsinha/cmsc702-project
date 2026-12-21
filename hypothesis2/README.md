# Hypothesis 2: TREE-QMC resolves higher-localPP branches earlier

H2 asks whether TREE-QMC tends to resolve branches with higher local posterior
probability (localPP) earlier in its divide-and-conquer recursion. Along a
recursion path, an earlier cut should tend to have higher localPP than the cuts
that descend from it.

## Method

Run TREE-QMC with `-v 1` to record each subproblem's ID, parent, depth, and
input taxa. Each successful max cut becomes an internal branch. Recover the
split from the cut's two child subproblems and expand artificial taxa back to
their original taxa. Match the resulting unrooted split to the same branch in
the ASTRAL-scored tree and the TREE-QMC support table.

Compare localPP with subproblem ID and recursion depth using Kendall's τ-b.
The plot also shows TREE-QMC's native quartet support fraction (QSUPP). For
the pathwise question in H2, use the parent IDs to identify ancestor–descendant
pairs and ask how often the ancestor has higher localPP.

## Subproblem ordering

TREE-QMC assigns IDs in depth-first traversal order. It can finish one side of
a cut before visiting the other, so a high-ID subproblem can still be shallow
and contain many taxa. ID captures when a call was visited. Depth counts how
many recursion steps lead to that call and is a better proxy for how far it
lies from the initial problem. Parent links give the ordering along individual
recursion paths.

## Scripts

- `join_subproblems.py` reconstructs the unrooted split for each cut (resolving intermediate artificial taxa)
  and writes it with the subproblem ID, parent, and depth. With `--support-table`, it also
  adds the branch label and QSUPP from TREE-QMC's `t1` row.
- `score_localpp.py` uses the bundled ASTRAL-III release to score the TREE-QMC generated
  species tree against the input gene trees. It writes a Newick tree with
  localPP annotations using ASTRAL's `-q` and `-t 3` options.
- `plot_branch_support.py` uses the join functions to align localPP and QSUPP
  by split. It writes a two-panel PNG with Kendall's τ-b for localPP versus ID
  and versus depth, plus a TSV with one row per branch on standard output.

## Run

From the repository root, with Java and a built TREE-QMC binary available:

```bash
pip install -r requirements.txt
TREE-QMC/build/tree-qmc -i gene-trees.tre -v 1 -o species-tree.tre
TREE-QMC/build/tree-qmc -i gene-trees.tre --supportonly species-tree.tre \
  --writetable support.tsv -o species-tree-annotated.tre
python hypothesis2/score_localpp.py species-tree.tre gene-trees.tre species-tree-localpp.tre
python hypothesis2/plot_branch_support.py species-tree.tre_subproblems.csv \
  species-tree-localpp.tre support.tsv branch-support.png > branch-support.tsv
```

Use the same species-tree topology for both scoring commands. The plotter
takes the recursion CSV directly and performs the join itself.

## Batch run

`run.sh` uses the same input matrix as H1. It runs UCE and TENT with hybrid
weighting and the 30 avian simulations without quartet weighting, each with
artificial-taxon normalization n0, n1, and n2. That gives 96 cases.

From the repository root, submit the batch with Slurm or launch it directly:

```bash
sbatch --partition=class --account=class --qos=default --cpus-per-task=4 hypothesis2/run.sh
bash hypothesis2/run.sh 4
```

The Slurm example uses the UMIACS class partition. Set the time limit and memory through Slurm submission
options. The runner uses `.venv/bin/python` if available and reuses an existing
TREE-QMC binary in `TREE-QMC/build-local/h2/` or `TREE-QMC/build/`. If neither
binary exists, it builds with CMake, which requires R with Rcpp, RInside,
and MSCquartets.
Set `TREE_QMC_BIN` to use an existing executable, `H2_PYTHON` to pick a Python
interpreter, or `H2_OUT` to change the default output directory (`runs/h2/`).
To run a single case, pass its name after the worker count, for example
`bash hypothesis2/run.sh 1 sim-1X-true-R1-n2`.

Each case writes its tree, recursion CSV, support annotations, logs,
`branch-support.png`, and `h2.tsv` (one row per scored branch).
`analyze.py` writes `summary.tsv` with both localPP rank correlations and
counts of ancestor wins, descendant wins, and ties. It also runs a one-sided
test with 10,000 permutations of localPP across the fixed recursion tree.
The test statistic is ancestor wins minus descendant wins. A single-case
run writes a case-specific summary.

After a timeout, resubmit with the same output directory. Completed cases
are skipped, and an interrupted case can reuse its completed reconstruction
and quartet-support table. After an out-of-memory error during ASTRAL scoring,
request more memory and pass `1` as the worker count to score one tree at a time. The summary still covers the full case list. Use a
new `H2_OUT` for an independent run with changed inputs or settings.
