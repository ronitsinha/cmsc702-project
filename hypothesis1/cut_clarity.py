#!/usr/bin/env python3
"""Score how clear each TREE-QMC max cut is (hypothesis 1).

TREE-QMC picks, per subproblem, the cut maximizing
    r = GOOD weight crossing the cut / BAD weight crossing the cut
with at least 2 taxa per side. For the chosen cut (higher = clearer):
  LIFT_RANDOM  r / mean r of random cuts - 1
  GAP_SECOND   1 - r(best other cut) / r. Exact up to --exact-max taxa; above,
               the best one-move/swap neighbour or local-search optimum.
  CONSISTENCY  fraction of randomized local searches ending at the cut
Prints one TSV row per species-tree branch.
"""

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "hypothesis2"))
from join_subproblems import index_cuts, split_key  # noqa: E402
from plot_branch_support import index_localpp  # noqa: E402
from Bio import Phylo  # noqa: E402

TOL = 1e-12


def load_graph(path):
    """Taxa, chosen side A, GOOD and BAD matrices of one dumped subproblem."""
    lines = path.read_text().splitlines()
    n = int(lines[0].split()[1])
    rows = lambda start: np.array([[float(v) for v in line.split()] for line in lines[start:start + n]])
    return lines[2].split()[1:], set(lines[3].split()[1:]), rows(6), rows(7 + n)


def cut_weights(S, W):
    """Weight crossing each cut; S is (m, n) with entries +-1."""
    return (W.sum() - np.einsum("ij,jk,ik->i", S, W, S)) / 4


def ratio(g, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(b > TOL, g / np.where(b > TOL, b, 1), np.inf)


def canonical(s):
    return (s * s[0] > 0).tobytes()


def valid(S, n):
    plus = (S > 0).sum(axis=-1)
    return (plus >= 2) & (plus <= n - 2)


def neighbours(s, G, B, g, b):
    """Ratios after each legal one-taxon move (r1) and two-taxon swap (r2)."""
    n = len(s)
    dg, db = s * (G @ s), s * (B @ s)
    new_plus = (s > 0).sum() - s
    r1 = np.where((new_plus >= 2) & (new_plus <= n - 2), ratio(g + dg, b + db), -np.inf)
    P, M = np.flatnonzero(s > 0), np.flatnonzero(s < 0)
    dg2 = dg[P][:, None] + dg[M][None, :] + 2 * G[np.ix_(P, M)]
    db2 = db[P][:, None] + db[M][None, :] + 2 * B[np.ix_(P, M)]
    return r1, (P, M, ratio(g + dg2, b + db2), dg2, db2), dg, db


def local_search(s, G, B):
    """Best-improvement moves and swaps until no step raises the ratio."""
    s = s.copy()
    g, b = float(cut_weights(s[None], G)[0]), float(cut_weights(s[None], B)[0])
    r = float(ratio(np.array(g), np.array(b)))
    while True:
        r1, (P, M, r2, dg2, db2), dg, db = neighbours(s, G, B, g, b)
        v = int(np.argmax(r1))
        k = np.unravel_index(np.argmax(r2), r2.shape)
        if max(r1[v], r2[k]) <= r * (1 + TOL):
            return s, r
        if r1[v] >= r2[k]:
            g, b, r = g + dg[v], b + db[v], r1[v]
            s[v] = -s[v]
        else:
            g, b, r = g + dg2[k], b + db2[k], r2[k]
            s[P[k[0]]], s[M[k[1]]] = -s[P[k[0]]], -s[M[k[1]]]


def random_cuts(rng, n, m):
    out = []
    while sum(len(x) for x in out) < m:
        S = rng.choice((-1.0, 1.0), size=(2 * m, n))
        out.append(S[valid(S, n)])
    return np.concatenate(out)[:m]


def all_cuts(n, chunk=1 << 16):
    """Every legal bipartition once (taxon 0 on side +)."""
    total, bits = 1 << (n - 1), np.arange(n - 1)
    for start in range(0, total, chunk):
        codes = np.arange(start, min(start + chunk, total))[:, None]
        S = np.ones((len(codes), n))
        S[:, 1:] = np.where((codes >> bits) & 1, -1.0, 1.0)
        yield S[valid(S, n)]


def clarity(graph, rng, runs, random_n, exact_max):
    taxa, side_a, G, B = graph
    n = len(taxa)
    chosen = np.array([1.0 if t in side_a else -1.0 for t in taxa])
    g, b = float(cut_weights(chosen[None], G)[0]), float(cut_weights(chosen[None], B)[0])
    r = float(ratio(np.array(g), np.array(b)))
    rand = random_cuts(rng, n, random_n)
    rr = ratio(cut_weights(rand, G), cut_weights(rand, B))
    lift = r / rr[np.isfinite(rr)].mean() - 1  # inf when the cut crosses no BAD weight

    hits, optima = 0, {}
    for s0 in random_cuts(rng, n, runs):
        s, rs = local_search(s0, G, B)
        hits += canonical(s) == canonical(chosen)
        optima.setdefault(canonical(s), rs)
    others = [v for k, v in optima.items() if k != canonical(chosen)]

    if n <= exact_max:
        second, best = -np.inf, -np.inf
        for S in all_cuts(n):
            rr = ratio(cut_weights(S, G), cut_weights(S, B))
            best = max(best, float(rr.max()))
            same = np.abs(S @ chosen) == n
            second = max(second, float(np.where(same, -np.inf, rr).max()))
    else:
        r1, (_, _, r2, _, _), _, _ = neighbours(chosen, G, B, g, b)
        second = max([float(r1.max()), float(r2.max())] + others)
        best = max([r] + list(optima.values()))
    return {"R_CHOSEN": r, "LIFT_RANDOM": lift, "GAP_SECOND": 1 - second / r,
            "CONSISTENCY": hits / runs, "CHOSEN_IS_BEST": int(r >= best * (1 - 1e-9))}


def true_splits(path, taxa):
    out = set()
    for clade in Phylo.read(path, "newick").get_nonterminals():
        side = {t.name for t in clade.get_terminals()} & taxa
        if 2 <= len(side) <= len(taxa) - 2:
            out.add(split_key(side, taxa - side))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("graphs", type=Path, help="directory of subproblem_<ID>.txt (TQMC_DUMP_GRAPHS)")
    parser.add_argument("subproblems", type=Path, help="TREE-QMC -v 1 subproblem CSV")
    parser.add_argument("localpp_tree", type=Path, help="ASTRAL -t 3 tree")
    parser.add_argument("--true-tree", type=Path, help="true species tree: adds CORRECT")
    parser.add_argument("--runs", type=int, default=200, help="local searches per cut")
    parser.add_argument("--random", type=int, default=5000, help="random cuts per cut")
    parser.add_argument("--exact-max", type=int, default=20)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()

    with args.subproblems.open(newline="") as f:
        cuts = index_cuts(list(csv.DictReader(f)))
    localpp = index_localpp(Phylo.read(args.localpp_tree, "newick"), cuts)
    truth = args.true_tree and true_splits(args.true_tree, set().union(*next(iter(cuts))))

    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    header = None
    for split, cut in sorted(cuts.items(), key=lambda item: int(item[1]["ID"])):
        rng = np.random.default_rng([args.seed, int(cut["ID"])])
        graph = load_graph(args.graphs / f"subproblem_{cut['ID']}.txt")
        row = {k: cut[k] for k in ("ID", "DEPTH", "SIZE")} | {"LOCALPP": localpp[split]}
        if truth is not None:
            row["CORRECT"] = int(split in truth)
        row |= clarity(graph, rng, args.runs, args.random, args.exact_max)
        if header is None:
            out.writerow(header := list(row))
        out.writerow(row.values())


if __name__ == "__main__":
    main()
