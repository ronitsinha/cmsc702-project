#!/usr/bin/env python3
"""Statistics and figure for hypothesis 1, from the h1.tsv files of run.sh.

Kendall's tau-b of each clarity score against localPP, CORRECT (branch in the
true tree), DEPTH and SIZE, with two-sided permutation p-values. Simulated
replicates are pooled per condition and branches are only compared within a
replicate; SAME_DEPTH = 1 also requires the same recursion depth, which
removes the depth effect of hypothesis 2.
Usage: analyze.py RUNS   (writes RUNS/tests.tsv, wrong_vs_right.tsv, simulated.png)
"""

import csv
import re
import sys
from pathlib import Path

import numpy as np

SCORES = ("LIFT_RANDOM", "GAP_SECOND", "CONSISTENCY")
UNCLEAR = 0.12  # gap below this = unclear cut
NAME = re.compile(r"sim-(?P<scale>[\d.]+X)-(?P<genes>true|500)-R(?P<rep>\d+)-n(?P<norm>\d)|(?P<data>\w+)-n(?P<n>\d)")
ILS = {"0.5X": "high ILS", "1X": "medium ILS", "2X": "low ILS"}
GENES = {"true": "true gene trees", "500": "estimated gene trees"}


def tau_test(x, y, strata, rng, perms=10000):
    """Kendall tau-b over pairs within the same stratum, and its permutation p-value."""
    big = np.abs(x[np.isfinite(x)]).max() + 1
    x = np.where(np.isinf(x), np.sign(x) * big, x)  # tau only uses order
    i, j = np.triu_indices(len(x), 1)
    i, j = i[strata[i] == strata[j]], j[strata[i] == strata[j]]
    sx = np.sign(x[i] - x[j])

    def tau(Y):
        sy = np.sign(Y[:, i] - Y[:, j])
        den = np.sqrt((sx != 0).sum() * (sy != 0).sum(axis=1))
        return np.where(den > 0, (sy * sx).sum(axis=1) / np.maximum(den, 1), np.nan)

    t0 = tau(y[None])[0]
    if not np.isfinite(t0):
        return t0, np.nan
    rank = np.unique(strata, return_inverse=True)[1]
    order0 = np.argsort(rank, kind="stable")
    null = []
    for k in [2000] * (perms // 2000):  # shuffle y within strata
        Y = np.empty((k, len(y)))
        Y[:, order0] = y[np.argsort(rank + rng.random((k, len(y))), axis=1)]
        null.append(tau(Y))
    return t0, (1 + np.sum(np.abs(np.concatenate(null)) >= abs(t0) - 1e-12)) / (1 + perms)


def load(runs):
    groups = {}
    for path in sorted(runs.glob("*/h1.tsv")):
        m = NAME.fullmatch(path.parent.name)
        if not m:
            continue
        key = ("sim", m["scale"], m["genes"], m["norm"]) if m["scale"] else (m["data"], "", "", m["n"])
        with path.open(newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                groups.setdefault(key, []).append({k: float(v) for k, v in r.items()} | {"REP": int(m["rep"] or 0)})
    return groups


def plot(groups, tests, output):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import NullLocator

    ink, soft, grid = "#191919", "#666666", "#e5e5e5"
    fig = Figure(figsize=(13, 7.2), layout="constrained", facecolor="white")
    FigureCanvasAgg(fig)
    fig.suptitle("Gap to the runner-up cut, branches in vs. not in the true tree (simulated avian, n2, R1–R5)",
                 fontsize=13, fontweight="bold", color=ink)
    axes = fig.subplots(2, 3, sharex=True)
    rng = np.random.default_rng(0)
    for i, genes in enumerate(GENES):
        for j, scale in enumerate(ILS):
            ax, rows = axes[i, j], groups[("sim", scale, genes, "2")]
            labels = []
            for y, correct, color, marker in ((0, 1, "#257de0", "o"), (1, 0, "#f47230", "^")):
                gap = [r["GAP_SECOND"] for r in rows if r["CORRECT"] == correct]
                ax.scatter(gap, y + rng.uniform(-0.18, 0.18, len(gap)), s=36, marker=marker, color=color,
                           edgecolors="white", linewidths=1.5, zorder=3, clip_on=False)
                labels.append(f"{'in' if correct else 'not in'} true tree\n(n={len(gap)})")
            t = tests[("sim", scale, genes, "2", "GAP_SECOND", "CORRECT", 0)]
            ax.set_title(f"{ILS[scale]} · {GENES[genes]}\nτ-b with correct = {t[0]:+.2f} (p = {t[1]:.2g})",
                         fontsize=10, color=ink)
            ax.set_xscale("symlog", linthresh=1e-3, linscale=0.5)
            ticks = [-0.01, 0, 0.001, 0.01, 0.1, 1]
            ax.set_xticks(ticks, [f"{v:g}".replace("-", "−") for v in ticks])
            ax.xaxis.set_minor_locator(NullLocator())
            ax.set_xlim(-0.04, 1.3)
            ax.axvline(UNCLEAR, color=soft, linewidth=1, zorder=1)
            ax.set_yticks([0, 1], labels)
            ax.set_ylim(-0.5, 1.5)
            ax.grid(axis="x", color=grid)
            ax.set_axisbelow(True)
            ax.spines[["top", "right"]].set_visible(False)
            ax.spines[["left", "bottom"]].set_color(grid)
            ax.tick_params(colors=soft)
    for ax in axes[1]:
        ax.set_xlabel(f"Gap to runner-up cut (line at {UNCLEAR})", color=soft)
    fig.savefig(output, dpi=170)


def main():
    runs = Path(sys.argv[1])
    groups, rng = load(runs), np.random.default_rng(1)
    tests, wrong_right = {}, []
    for key in sorted(groups, key=lambda k: (k[0] != "sim", k[3], k[1], k[2] != "true")):
        rows = groups[key]
        col = lambda c: np.array([r[c] for r in rows])
        rep, same_depth = col("REP"), col("REP") * 100 + col("DEPTH")
        has_truth = "CORRECT" in rows[0]
        targets = ("LOCALPP", "CORRECT") if has_truth else ("LOCALPP",)
        pairs = [(s, t, d) for s in SCORES for t in targets for d in (0, 1)]
        pairs += [(s, t, 0) for s in SCORES for t in ("DEPTH", "SIZE")]
        pairs += [("LOCALPP", "CORRECT", d) for d in (0, 1)] if has_truth else []
        for score, target, depth in pairs:
            tests[key + (score, target, depth)] = tau_test(col(score), col(target), same_depth if depth else rep, rng)
        if has_truth:
            wrong = [r for r in rows if r["CORRECT"] == 0]
            unclear = [r for r in rows if r["GAP_SECOND"] < UNCLEAR]
            wrong_right.append({
                "SCALE": key[1], "GENES": key[2], "NORM": f"n{key[3]}", "BRANCHES": len(rows),
                "WRONG": len(wrong), "WRONG_UNCLEAR": sum(r["GAP_SECOND"] < UNCLEAR for r in wrong),
                "UNCLEAR": len(unclear), "UNCLEAR_WRONG": sum(r["CORRECT"] == 0 for r in unclear),
                "MEDIAN_GAP_WRONG": np.median([r["GAP_SECOND"] for r in wrong]),
                "MEDIAN_GAP_RIGHT": np.median([r["GAP_SECOND"] for r in rows if r["CORRECT"] == 1])})

    with (runs / "tests.tsv").open("w") as f:
        f.write("DATA\tSCALE\tGENES\tNORM\tSCORE\tTARGET\tSAME_DEPTH\tTAU_B\tP\n")
        for k, (tau, p) in tests.items():
            f.write("\t".join(map(str, k)) + f"\t{tau:.4f}\t{p:.4g}\n")
    with (runs / "wrong_vs_right.tsv").open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(wrong_right[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(wrong_right)
    plot(groups, tests, runs / "simulated.png")
    for w in wrong_right:
        print(*w.values(), sep="\t")


if __name__ == "__main__":
    main()
