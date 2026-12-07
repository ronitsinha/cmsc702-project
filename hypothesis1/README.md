# Hypothesis 1: low localPP when the max cut is unclear

**Answer.** Every wrong branch came from an unclear cut, but most unclear cuts
still gave a correct branch. Clarity tracks localPP and correctness, partly
through the depth effect of H2, and localPP itself predicts correctness better.

## Method

TREE-QMC picks, per subproblem, the cut maximizing
`r = GOOD weight crossing / BAD weight crossing`; each cut becomes a branch.
`tree-qmc-dump-graphs.patch` makes TREE-QMC save each subproblem's quartet
graph (the tree is unchanged). Each chosen cut is scored (higher = clearer):

- `LIFT_RANDOM`: `r / mean r of random cuts − 1`
- `GAP_SECOND`: `1 − r(best other cut) / r`; exact up to 20 taxa, local search above
- `CONSISTENCY`: fraction of 200 randomized local searches ending at the cut

Scores are compared with ASTRAL-III localPP and, on simulated data, with
whether the branch is in the true tree, by Kendall's τ-b with permutation
p-values. "Same depth" compares only branches at the same recursion depth.
"Unclear" means `GAP_SECOND < 0.12`, fixed on the UCE data beforehand.

## Results

Simulated avian data (`data/aviansim`, R1–R5 pooled, 225 branches per
condition, TREE-QMC unweighted, n2):

| Condition | Wrong | … with unclear cut | Unclear cuts wrong | Median gap, wrong / right |
|---|---|---|---|---|
| high ILS, true gene trees | 7 | 7 | 7 / 138 | 0.0025 / 0.071 |
| high ILS, estimated | 18 | 18 | 18 / 162 | 0.0049 / 0.043 |
| medium ILS, true | 8 | 8 | 8 / 111 | 0.0011 / 0.133 |
| medium ILS, estimated | 15 | 15 | 15 / 142 | 0.0018 / 0.085 |
| low ILS, true | 5 | 5 | 5 / 105 | 0.0052 / 0.177 |
| low ILS, estimated | 9 | 9 | 9 / 127 | 0.0045 / 0.091 |

Over n0, n1 and n2, all 221 wrong branches had an unclear cut. τ-b ranges over
the 6 conditions (n2):

| Score | vs. localPP | vs. correct | vs. correct, same depth |
|---|---|---|---|
| `LIFT_RANDOM` | +0.42 to +0.71 | +0.21 to +0.34 | +0.06 to +0.17 |
| `GAP_SECOND` | +0.32 to +0.48 | +0.17 to +0.29 | +0.09 to +0.16 |
| `CONSISTENCY` | −0.12 to +0.00 | −0.09 to +0.12 | +0.00 to +0.18 |
| localPP | | +0.35 to +0.49 | +0.17 to +0.38 |

Lift, gap and localPP have p < 0.05 in all 6 conditions in the first two
columns; same depth in at most 2 of 5.

Real avian data (`--hybrid --bootstrap`, ranges over n0/n1/n2):

| Data | Lift vs. localPP | Gap vs. localPP | Gap, same depth | Low-localPP branches |
|---|---|---|---|---|
| UCE (3,679 genes) | +0.56 to +0.57 | +0.42 to +0.49 | +0.30 to +0.31 | all 12 had an unclear cut (26 unclear) |
| TENT (14,446 genes) | +0.48 to +0.49 | +0.28 to +0.34 | −0.07 to +0.18 | all 7–8 had an unclear cut (26–31 unclear) |

Lift is strongly tied to depth (τ-b ≈ −0.75) and consistency to subproblem
size (≈ −0.65). TREE-QMC sometimes misses the best-ratio cut by under 1%; in
n2 this gave the weakest UCE branch (localPP 0.01) and the second weakest
TENT branch (0.07).

## Run

```bash
pip install -r requirements.txt
bash hypothesis1/run.sh 8   # 8 parallel jobs; needs cmake, R (Rcpp, RInside, MSCquartets), java
```

`run.sh` builds the patched TREE-QMC, runs UCE, TENT and the 30 simulated data
sets with n0/n1/n2, and writes `runs/h1/`: per data set `h1.tsv` (one row per
branch), plus `tests.tsv`, `wrong_vs_right.tsv` and `simulated.png`.
