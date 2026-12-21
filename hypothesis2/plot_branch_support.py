#!/usr/bin/env python3
"""Plot ASTRAL localPP and TREE-QMC quartet support by subproblem ID and depth."""

import argparse
import csv
import sys
from itertools import combinations
from math import sqrt
from pathlib import Path

from Bio import Phylo
from Bio.Phylo.NewickIO import NewickError

from join_subproblems import index_cuts, index_support, split_key


def index_localpp(tree, cuts):
    tip_names = [tip.name for tip in tree.get_terminals()]
    taxa = set(tip_names)
    if None in taxa or len(taxa) != len(tip_names):
        raise ValueError("The scored tree must have unique, nonempty tip labels")

    scores = {}
    for clade in tree.get_nonterminals():
        side = {tip.name for tip in clade.get_terminals()}
        other = taxa - side
        if min(len(side), len(other)) < 2:
            # Skip the root and trivial splits with just one taxon on a side.
            continue

        key = split_key(side, other)
        assert key in cuts, (
            "The ASTRAL tree contains an internal split absent from the TREE-QMC recursion CSV"
        )
        score = clade.confidence
        if score is None:
            # A bifurcating root can represent the same split on two edges;
            # ASTRAL may label just one of them.
            continue
        assert 0 <= score <= 1, f"Invalid localPP for subproblem {cuts[key]['ID']}: {score}"
        assert key not in scores or scores[key] == score, (
            f"Conflicting localPP values for subproblem {cuts[key]['ID']}"
        )
        scores[key] = score

    missing = cuts.keys() - scores.keys()
    if missing:
        ids = sorted(int(cuts[key]["ID"]) for key in missing)
        raise ValueError(f"No ASTRAL localPP for subproblem IDs {ids}")
    return scores


# https://en.wikipedia.org/wiki/Kendall_rank_correlation_coefficient#Tau-b
def kendall_tau_b(x, y):
    concordant = discordant = x_ties = y_ties = 0
    for (x1, y1), (x2, y2) in combinations(zip(x, y), 2):
        if x1 == x2 and y1 == y2:
            continue
        if x1 == x2:
            x_ties += 1
        elif y1 == y2:
            y_ties += 1
        elif (x1 < x2) == (y1 < y2):
            concordant += 1
        else:
            discordant += 1
    comparable = concordant + discordant
    denominator = sqrt((comparable + x_ties) * (comparable + y_ties))
    return (concordant - discordant) / denominator if denominator else None


def plot_support(ids, depths, localpp, qsupp, taxon_count, output):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    figure = Figure(figsize=(9, 8), layout="constrained")
    FigureCanvasAgg(figure)
    figure.suptitle(f"Branch support · {len(ids)} internal branches · {taxon_count} taxa",
                    fontsize=15, fontweight="bold")
    panels = figure.subplots(2, 1, sharey=True)
    for axes, x, label in zip(panels, (ids, depths), ("Subproblem ID", "Recursion depth")):
        tau = kendall_tau_b(x, localpp)
        tau_label = f"{tau:+.3f}" if tau is not None else "undefined"
        axes.scatter(x, localpp, marker="o", facecolors="none", edgecolors="#174A7E",
                     s=48, label="ASTRAL localPP", zorder=3, clip_on=False)
        axes.scatter(x, qsupp, marker="x", color="#B34E16", s=32,
                     label="TREE-QMC QSUPP", zorder=4, clip_on=False)
        axes.set(xlabel=label, ylabel="Branch support", ylim=(0, 1),
                 title=f"{label} vs. localPP   (Kendall’s τ-b = {tau_label})")
        axes.xaxis.set_major_locator(MaxNLocator(integer=True))
        axes.grid(axis="y", alpha=0.25)
        axes.legend(loc="lower left")
    figure.savefig(output, format="png", dpi=180)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("subproblems", type=Path, help="TREE-QMC -v 1 recursion CSV")
    parser.add_argument("scored_tree", type=Path, help="ASTRAL -t 3 scored Newick")
    parser.add_argument("support_table", type=Path, help="TREE-QMC --writetable output")
    parser.add_argument("output", type=Path, help="Output PNG")
    args = parser.parse_args()

    try:
        with args.subproblems.open(newline="") as source:
            cuts = index_cuts(list(csv.DictReader(source)))
        if not cuts:
            raise ValueError("The recursion CSV contains no cuts")
        with args.support_table.open(newline="") as source:
            support = index_support(csv.DictReader(source, delimiter="\t"), cuts)
        tree = Phylo.read(args.scored_tree, "newick")
        localpp = index_localpp(tree, cuts)
        ordered = sorted(cuts, key=lambda key: int(cuts[key]["ID"]))
        ids = [int(cuts[key]["ID"]) for key in ordered]
        depths = [int(cuts[key]["DEPTH"]) for key in ordered]
        qsupp = [float(support[key]["QSUPP"]) for key in ordered]
        if any(not 0 <= score <= 1 for score in qsupp):
            raise ValueError("Expected QSUPP values between 0 and 1")
        plot_support(ids, depths, [localpp[key] for key in ordered], qsupp,
                     tree.count_terminals(), args.output)
    except (OSError, ValueError, KeyError, NewickError, ImportError, AssertionError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")

    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(("ID", "PARENT", "DEPTH", "NODE", "LOCALPP", "QSUPP"))
    for key in ordered:
        cut = cuts[key]
        row = support[key]
        writer.writerow((cut["ID"], cut["PARENT"], cut["DEPTH"],
                         row["NODE"], localpp[key], row["QSUPP"]))


if __name__ == "__main__":
    main()
