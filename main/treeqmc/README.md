# Species tree inference with TREE-QMC

TREE-QMC infers a species tree from an alignment. Supply a partition file to
infer a gene tree for each partition and summarize the gene trees into a species
tree. For all TREE-QMC analyses, cite [Han and Molloy, 2023].

## Basic input

~~~text
# Infer a species tree from sampled quartets of an alignment
iqtree3 --tree-qmc -s data/alignment.fasta

# Infer separate ML gene trees, then infer a species tree from their quartets
iqtree3 --tree-qmc -s data/alignment.fasta -p data/partitions.nex
~~~

Use IQ-TREE's standard `-s` option (also `--aln` or `--msa`) for an alignment.
In quartet sampling mode, TREE-QMC sets its quartet budget using the number
of alignment taxa `n`.

~~~text
offset = max(n - 10, 0)
small_taxon_budget = 210 + floor(7290 * offset^2 / 400)
draws = min(choose(n, 4), max(floor(n^3 / 10), min(7500, small_taxon_budget)))
~~~

The shifted quadratic gives 665 draws at 15 taxa and 2,032 at 20 taxa.
The budget is 7,500 draws from 30 through 42 taxa and `floor(n^3 / 10)` from
43 taxa onward. When the budget equals `choose(n, 4)`, as it does through
10 taxa, TREE-QMC evaluates every quartet once. Otherwise, it draws sets of
four distinct taxa uniformly with replacement. Use `--seed NUM` to set the
random seed.

For each draw, IQ-TREE optimizes the branch lengths of all three resolved
quartet topologies using the alignment sites for those four taxa. It uses
the model parameters fitted on a starting tree for the full alignment. The
highest likelihood topology contributes its likelihood divided by the sum of
the three likelihoods. TREE-QMC skips a quartet when its two best
log-likelihoods differ by at most `0.0001`.
Also cite [Han and Molloy, 2025] when using these likelihood-weighted quartets.

Use `--tree-qmc-chars` with an alignment alone to use the character method.
Each informative site then contributes evidence according to its frequency.

With `-p`, provide an IQ-TREE partition file in NEXUS or RAxML format. IQ-TREE
estimates a separate maximum likelihood topology and its branch lengths for
each partition using the same tree search as `-S`. TREE-QMC constructs the
quartet graph from those gene trees. Gene trees with fewer than four represented
taxa supply no quartet evidence.

## Quartet sampling with partitions

Add `--tree-qmc-quartets` to sample quartets from a partitioned alignment.
IQ-TREE fits a model separately on a starting tree for each partition.
Every partition then scores the same four-taxon draws under its own fitted
model, optimizing branch lengths for all three resolutions. A partition
contributes to a draw only when it contains all four taxa.

For each resolution, TREE-QMC sums the partition log likelihoods, which is
equivalent to multiplying the likelihoods. The best resolution and its
weight are computed from the combined likelihoods using the same rule as
for unpartitioned quartet sampling.

`-treew`, `--tree-qmc-weighting`, and bootstrap options are incompatible
with `--tree-qmc-quartets`.

~~~text
iqtree3 --tree-qmc -s data/alignment.fasta -p data/partitions.nex --tree-qmc-quartets
~~~

## Substitution model

Use IQ-TREE's standard `-m MODEL` (also `--model`) to select the substitution
model. In unpartitioned quartet sampling, IQ-TREE fits the model on the full
alignment and uses ModelFinder to select a model if `-m` is omitted.
Quartet scoring requires a reversible model with one branch length per edge.

For partitioned input, an explicit model overrides model names in the
partition file. IQ-TREE fits the parameters and branch lengths for each locus
separately. With no `-m` option, IQ-TREE uses its usual partition model settings.

~~~text
iqtree3 --tree-qmc -s data/alignment.fasta -p data/partitions.nex -m GTR+G
~~~

## Gene tree weights

Partitioned TREE-QMC uses the inferred gene tree branch lengths by default.
Also cite [Han and Molloy, 2025] when using `length`, `support`, or `hybrid`.
Use `--tree-qmc-weighting none` to give each resolved quartet unit weight
within a gene tree. The `-treew FILE` option scales each partition's overall
contribution independently of branch weighting.

| Option | Effect |
| --- | --- |
| `--tree-qmc-weighting none` | Weight all quartets equally (before applying any per-tree weight). |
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

TREE-QMC writes the species topology to `PREFIX.speciestree.treefile`
in Newick format. With `data/alignment.fasta`, the default filename is
`alignment.fasta.speciestree.treefile` in the working directory. IQ-TREE writes
the direct workflow's model-fitting files with the prefix `PREFIX.quartets`. In the
partitioned workflow, add `--tree-qmc-write-gene-trees` to also write
`PREFIX.genetrees.treefile`.
It contains one tree per line in partition order, with branch lengths
and any support values computed during ML search. In partitioned quartet
mode, it contains the starting trees used for model fitting. Use `--prefix` (or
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
