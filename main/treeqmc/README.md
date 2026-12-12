# Species tree inference with TREE-QMC

TREE-QMC infers a species tree from an alignment. Supply a partition file to
infer a gene tree for each partition and summarize the gene trees into a species
tree. For either workflow, cite [Han and Molloy, 2023].

## Basic input

~~~text
# Infer a species tree directly from alignment sites
iqtree3 --tree-qmc -s data/alignment.fasta

# Infer separate ML gene trees, then infer a species tree from their quartets
iqtree3 --tree-qmc -s data/alignment.fasta -p data/partitions.nex
~~~

Use IQ-TREE's standard `-s` option (also `--aln` or `--msa`) for an alignment.
With `-s` alone, TREE-QMC uses its `--chars` method. Each informative alignment
site contributes evidence according to its frequency.

With `-p`, provide an IQ-TREE partition file in NEXUS or RAxML format. IQ-TREE
estimates a separate maximum likelihood topology and its branch lengths for
each partition using the same tree search as `-S`. TREE-QMC constructs the
quartet graph from those gene trees. Gene trees with fewer than four represented
taxa supply no quartet evidence.

## Gene tree weights

Partitioned TREE-QMC uses the inferred gene tree branch lengths by default.
Also cite [Han and Molloy, 2025] when using `length`, `support`, or `hybrid`.
Use `--tree-qmc-weighting none` for unweighted quartets. The `-treew FILE`
option sets each partition's overall contribution independently of branch
weighting.

| Option | Effect |
| --- | --- |
| `--tree-qmc-weighting none` | Give each resolved quartet unit weight before applying any per-tree weight. |
| `--tree-qmc-weighting length` | Weight quartets using branch lengths. This is the default for partitioned input. |
| `--tree-qmc-weighting support` | Weight quartets using ultrafast bootstrap support on the inferred gene trees. |
| `--tree-qmc-weighting hybrid` | Weight quartets using both branch lengths and ultrafast bootstrap support. |
| `-treew FILE` | Provide one finite, nonnegative numeric weight per gene tree, in partition order. Separate the weights with whitespace. A zero weight contributes no quartet evidence. |

The `support` and `hybrid` modes automatically run 1,000 ultrafast bootstrap
replicates per locus by default. Use IQ-TREE's standard `-B NUM` option to
request a different number of replicates (at least 1,000). TREE-QMC converts
bootstrap support percentages to weights on the 0 to 1 scale.

~~~text
iqtree3 --tree-qmc -s data/alignment.fasta -p data/partitions.nex --tree-qmc-weighting hybrid
~~~

## Output

Both workflows write the species topology to `PREFIX.speciestree.treefile`
in Newick format. With `data/alignment.fasta`, the default filename is
`alignment.fasta.speciestree.treefile` in the working directory. In the
partitioned workflow, add `--tree-qmc-write-gene-trees` to also write
`PREFIX.genetrees.treefile`.
It contains one ML gene tree per line in partition order, with branch lengths
and any support values computed during the ML search. Use `--prefix` (or
`-pre`) to set the location and prefix for both files. The following command
writes `results/run1.speciestree.treefile` and `results/run1.genetrees.treefile`.

~~~text
iqtree3 --tree-qmc -s data/alignment.fasta -p data/partitions.nex --prefix results/run1 --tree-qmc-write-gene-trees
~~~

Use `--redo` to replace an existing output file.

## Citations

Full references are listed in the [IQ-TREE citations](../../README.md#citations).

[Han and Molloy, 2023]: https://doi.org/10.1101/gr.277629.122
[Han and Molloy, 2025]: https://doi.org/10.1093/sysbio/syaf009
