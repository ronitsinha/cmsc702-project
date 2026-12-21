#!/usr/bin/env python3
"""Summarize cut balance in the simulated avian TREE-QMC recursion traces."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from statistics import mean, median


def mean_smaller_side(path):
    parent_sizes = {}
    sides = defaultdict(list)
    with path.open(newline="") as source:
        for row in csv.DictReader(source):
            size = int(row["SIZE"])
            parent_sizes[row["ID"]] = size
            if row["PARENT"] != "-1":
                # Each child includes one new placeholder for the opposite side.
                sides[row["PARENT"]].append(size - 1)

    fractions = []
    for parent, child_sizes in sides.items():
        total = sum(child_sizes)
        if len(child_sizes) != 2 or min(child_sizes) < 1 or total != parent_sizes[parent]:
            raise ValueError(f"{path}: invalid cut at subproblem {parent}")
        fractions.append(min(child_sizes) / total)
    if not fractions:
        raise ValueError(f"{path}: no cuts found")
    return mean(fractions)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path, nargs="?", default=Path("runs/h2"))
    args = parser.parse_args()

    results = []
    for normalization in ("n0", "n1", "n2"):
        paths = sorted(args.runs.glob(f"sim-*-{normalization}/treeqmc.tre_subproblems.csv"))
        if not paths:
            parser.error(f"No simulated {normalization} recursion CSVs in {args.runs}")
        smaller = median(mean_smaller_side(path) for path in paths)
        results.append((normalization, len(paths), 100 * smaller, 100 * (1 - smaller)))

    print("NORMALIZATION\tRUNS\tSMALLER_SIDE_PCT\tLARGER_SIDE_PCT")
    for normalization, count, smaller, larger in results:
        print(f"{normalization}\t{count}\t{smaller:.2f}\t{larger:.2f}")


if __name__ == "__main__":
    main()
