# Data

Subset of the TREE-QMC paper data (Han & Molloy 2023), Dryad
doi:[10.5061/dryad.m0cfxpp6g](https://doi.org/10.5061/dryad.m0cfxpp6g), CC0.

- `aviansim/<scale>-1000-<genes>/R<n>/all_gt.tre`: simulated avian gene trees
  from `mahbub2021wqfm-aviansim.gene-trees.tar.gz`. 48 taxa, 1,000 genes.
  `scale` is the species tree scale (0.5X, 1X, 2X = high, medium, low ILS);
  `genes` is `true` (true gene trees) or `500` (estimated from 500 bp).
  Replicates R1-R5 of the Figure 4 conditions.
- `aviansim/true-species-tree.tre`: the true species tree
  (`mahbub2021wqfm-aviansim.true-species-tree.tre`).
- `tent/avian_gene_trees_14446.tre`: the 14,446 TENT gene trees of the avian
  phylogenomics project (Jarvis et al. 2014), from `jarvis2014whole.tar.gz`.

The UCE gene trees are `../avian_uce_trees_3679.tre`.
