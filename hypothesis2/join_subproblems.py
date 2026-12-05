#!/usr/bin/env python3
"""Recover species-tree branch splits from a TREE-QMC -v 1 recursion CSV."""

import argparse
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

JOIN_COLUMNS = ("ID", "PARENT", "DEPTH")
SUPPORT_COLUMNS = ("NODE", "QSUPP")


def split_key(left, right):
    """Identify an unrooted edge independently of which side is listed first."""
    return frozenset((frozenset(left), frozenset(right)))


def index_cuts(rows):
    subsets = {row["ID"]: set(row["SUBSET"].split()) for row in rows}
    by_id = {row["ID"]: row for row in rows}
    children = defaultdict(list)
    for row in rows:
        children[row["PARENT"]].append(row["ID"])

    root, = children["-1"]
    cuts = {}
    pending = [(root, {taxon: {taxon} for taxon in subsets[root]})]
    while pending:
        subproblem, expanded = pending.pop()
        if subproblem not in children:
            continue
        left, right = children[subproblem]
        left_taxa = subsets[left] & expanded.keys()
        right_taxa = subsets[right] & expanded.keys()
        if left_taxa & right_taxa or left_taxa | right_taxa != expanded.keys():
            raise ValueError(f"Children of subproblem {subproblem} do not partition its taxa")

        left_original = set().union(*(expanded[taxon] for taxon in left_taxa))
        right_original = set().union(*(expanded[taxon] for taxon in right_taxa))
        key = split_key(left_original, right_original)
        if key in cuts:
            raise ValueError(f"Duplicate branch split at subproblem {subproblem}")
        cuts[key] = by_id[subproblem]

        # Each child inherits its side and a new placeholder for the opposite side.
        for child, retained, opposite in (
            (left, left_taxa, right_original),
            (right, right_taxa, left_original),
        ):
            new_taxa = subsets[child] - expanded.keys()
            if len(new_taxa) != 1:
                raise ValueError(f"Expected one new artificial taxon in subproblem {child}")
            new_taxon, = new_taxa
            pending.append((child, {**{taxon: expanded[taxon] for taxon in retained},
                                    new_taxon: opposite}))
    return cuts


def index_support(table, cuts):
    support = {}
    for row in table:
        if row["TREE"] != "t1":
            continue
        groups = re.fullmatch(
            r"\{([^}]+)\}\|\{([^}]+)\}#\{([^}]+)\}\|\{([^}]+)\}",
            row["QUARTET"],
        )
        if groups is None:
            raise ValueError(f"Invalid quartet groups for table node {row['NODE']}")
        # TREE-QMC prints t1 as {z}|{x}#{y}|{w} and scores x,y versus z,w.
        z, x, y, w = (set(group.split(",")) for group in groups.groups())
        key = split_key(x | y, z | w)
        if key not in cuts:
            raise ValueError(f"No matching recursive cut for table node {row['NODE']}")
        if key in support:
            raise ValueError(f"Duplicate branch split for table node {row['NODE']}")
        support[key] = row

    missing = cuts.keys() - support.keys()
    if missing:
        ids = sorted(int(cuts[key]["ID"]) for key in missing)
        raise ValueError(f"No matching t1 support row for subproblem IDs {ids}")
    return support


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("subproblems", type=Path, help="TREE-QMC <output>_subproblems.csv")
    parser.add_argument("--support-table", type=Path, help="Optional TREE-QMC --writetable output")
    args = parser.parse_args()
    try:
        with args.subproblems.open(newline="") as source:
            cuts = index_cuts(list(csv.DictReader(source)))
        support = None
        if args.support_table is not None:
            with args.support_table.open(newline="") as source:
                support = index_support(csv.DictReader(source, delimiter="\t"), cuts)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")

    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    columns = [*JOIN_COLUMNS, "SIDE_A", "SIDE_B"]
    if support is not None:
        columns.extend(SUPPORT_COLUMNS)
    writer.writerow(columns)
    for split, cut in sorted(cuts.items(), key=lambda item: int(item[1]["ID"])):
        sides = sorted(sorted(side) for side in split)
        row = [*(cut[column] for column in JOIN_COLUMNS), *(",".join(side) for side in sides)]
        if support is not None:
            row.extend(support[split][column] for column in SUPPORT_COLUMNS)
        writer.writerow(row)


if __name__ == "__main__":
    main()
