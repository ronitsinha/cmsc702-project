#!/usr/bin/env python3
"""Summarize H2 rank correlations and ancestor–descendant comparisons."""

import argparse
import csv
import random
from pathlib import Path

from plot_branch_support import kendall_tau_b


def summarize(rows, rng, permutations):
    ids = [int(row["ID"]) for row in rows]
    depths = [int(row["DEPTH"]) for row in rows]
    scores = [float(row["LOCALPP"]) for row in rows]
    parents = {int(row["ID"]): int(row["PARENT"]) for row in rows}
    index = {subproblem: i for i, subproblem in enumerate(ids)}

    pairs = []
    for j, subproblem in enumerate(ids):
        parent = parents[subproblem]
        while parent != -1:
            pairs.append((index[parent], j))
            parent = parents[parent]

    higher = sum(scores[i] > scores[j] for i, j in pairs)
    lower = sum(scores[i] < scores[j] for i, j in pairs)
    tied = len(pairs) - higher - lower
    fraction = higher / (higher + lower) if higher + lower else None

    p_value = None
    if pairs:
        shuffled = scores.copy()
        at_least_observed = 0
        # Compare the net number of wins so that ties contribute zero.
        observed = higher - lower
        for _ in range(permutations):
            rng.shuffle(shuffled)
            statistic = sum(
                (shuffled[i] > shuffled[j]) - (shuffled[i] < shuffled[j])
                for i, j in pairs
            )
            at_least_observed += statistic >= observed
        p_value = (at_least_observed + 1) / (permutations + 1)

    return (
        len(rows), kendall_tau_b(ids, scores), kendall_tau_b(depths, scores),
        higher, lower, tied, fraction, p_value,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Directory containing per-case H2 outputs")
    parser.add_argument("cases", nargs="+", help="Case directory names")
    parser.add_argument("--permutations", type=int, default=10000)
    args = parser.parse_args()
    if args.permutations < 1:
        parser.error("--permutations must be positive")

    rng = random.Random(702)
    results = []
    for case in args.cases:
        with (args.output / case / "h2.tsv").open(newline="") as source:
            rows = list(csv.DictReader(source, delimiter="\t"))
        results.append((case, *summarize(rows, rng, args.permutations)))

    # A single-case smoke run leaves an existing full experiment summary intact.
    filename = f"summary-{args.cases[0]}.tsv" if len(args.cases) == 1 else "summary.tsv"
    with (args.output / filename).open("w", newline="") as destination:
        writer = csv.writer(destination, delimiter="\t", lineterminator="\n")
        writer.writerow((
            "CASE", "BRANCHES", "TAU_ID_LOCALPP", "TAU_DEPTH_LOCALPP",
            "ANCESTOR_HIGHER", "DESCENDANT_HIGHER", "TIED",
            "ANCESTOR_FRACTION_NON_TIED", "ANCESTOR_PERMUTATION_P",
        ))
        writer.writerows(results)


if __name__ == "__main__":
    main()
