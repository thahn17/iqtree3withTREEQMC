# Species tree inference with TREE-QMC

TREE-QMC infers a species tree from an alignment. Use IQ-TREE's standard `-s`
option (also `--aln` or `--msa`) to supply the alignment. For all TREE-QMC
analyses, cite [Han and Molloy, 2023].

## Unpartitioned input

### Sampled quartets (default)

The graph takes weighted quartet resolutions sampled from the full alignment.
For each draw, IQ-TREE uses the sites for those four taxa to optimize branch
lengths for all three resolved quartet topologies. It uses model parameters
fitted on a starting tree for the full alignment.

~~~text
iqtree3 --tree-qmc -s data/alignment.fasta
~~~

Use IQ-TREE's standard `-m MODEL` (also `--model`) to select the substitution
model. If `-m` is omitted, IQ-TREE uses ModelFinder to select a model for the
full alignment. The draw budget and likelihood weights are described in
[Quartet sampling settings](#quartet-sampling-settings).

### Alignment characters (optional)

Use `--tree-qmc-chars` with an alignment alone to supply the graph with
informative alignment sites. Each informative site contributes evidence
according to its frequency. Ambiguous nucleotide and protein symbols are
treated as missing states. This method rejects substitution models supplied
with `-m` or `--model`, along with bootstrap options.

~~~text
iqtree3 --tree-qmc -s data/alignment.fasta --tree-qmc-chars
~~~

## Partitioned input

Use `-p` to supply an IQ-TREE partition file in NEXUS or RAxML format. IQ-TREE
fits model parameters and branch lengths separately for each locus. An explicit
`-m MODEL` overrides the model names in the partition file. When `-m` is omitted,
ModelFinder selects a model separately for each partition without a named
model. RAxML datatype labels such as `DNA` and `BIN` specify the data type and
leave substitution model selection to ModelFinder.

### Separate gene trees (default)

The graph takes evidence from separate maximum-likelihood gene trees. IQ-TREE
uses the same tree search as `-S` to estimate a topology and branch lengths for
each partition. Gene trees with fewer than four represented taxa supply no
quartet evidence. After maximum-likelihood gene trees are generated, their quartets
are combined using TREE-QMC's default method.

~~~text
iqtree3 --tree-qmc -s data/alignment.fasta -p data/partitions.nex

# Apply GTR+G to each partition
iqtree3 --tree-qmc -s data/alignment.fasta -p data/partitions.nex -m GTR+G
~~~

#### Gene-tree weights

The gene-tree method uses inferred branch lengths by default.
Also cite [Han and Molloy, 2025] when using `length`, `support`, or `hybrid`.
Use `--tree-qmc-weighting none` to give each resolved quartet unit weight
within a gene tree. The `-treew FILE` option scales each partition's overall
contribution independently of branch weighting.

| Option | Effect |
| --- | --- |
| `--tree-qmc-weighting none` | Weight all quartets equally (before applying any per-tree weight). |
| `--tree-qmc-weighting length` | Weight quartets using branch lengths. This is the default for the gene-tree method. |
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

### Sampled quartets across partitions (optional)

Add `--tree-qmc-quartets` to supply the graph with weighted quartet
resolutions based on the combined likelihoods across partitions. IQ-TREE fits
a model separately on a starting tree for each partition. Every partition then
scores the same four-taxon draws under its own fitted model, optimizing branch
lengths for all three resolutions. A partition contributes to a draw only when
it contains all four taxa.

For each resolution, TREE-QMC sums the partition log likelihoods, which is
equivalent to multiplying the likelihoods. It uses the same rule as for
unpartitioned quartet sampling to select and weight the best resolution. See
[Quartet sampling settings](#quartet-sampling-settings).

`-treew`, `--tree-qmc-weighting`, and bootstrap options are incompatible
with `--tree-qmc-quartets`.

~~~text
iqtree3 --tree-qmc -s data/alignment.fasta -p data/partitions.nex --tree-qmc-quartets
~~~

## Quartet sampling settings

### Number of draws

Both quartet sampling methods set the budget using the number of alignment
taxa `n`.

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
random seed. TREE-QMC checks the memory required by the draw buffers before
allocating them. Use `--mem-limit FACTOR` to limit the budget to a fraction of
physical memory.

### Likelihood weights

Quartet scoring requires a reversible model with one branch length per edge.
The weight of the highest-likelihood topology is its likelihood divided by the
sum of the three likelihoods. TREE-QMC skips a quartet when its two best
log-likelihoods differ by at most `0.0001`. Also cite [Han and Molloy, 2025]
when using these likelihood-weighted quartets.

## Output

TREE-QMC writes the species topology to `PREFIX.speciestree.treefile`
in Newick format. With `data/alignment.fasta`, the default filename is
`alignment.fasta.speciestree.treefile` in the working directory.

- **Unpartitioned quartet sampling.** IQ-TREE writes the model-fitting files
  with the prefix `PREFIX.quartets`.
- **Partitioned input.** Add `--tree-qmc-write-gene-trees` to also write
  `PREFIX.genetrees.treefile`. It contains one tree per line in partition order,
  with branch lengths and any support values computed during ML search. In
  partitioned quartet mode, it contains the starting trees used for model fitting.

Use `--prefix` (or `-pre`) to set the location and prefix for these files.
The following command writes `results/run1.speciestree.treefile` and
`results/run1.genetrees.treefile`.

~~~text
iqtree3 --tree-qmc -s data/alignment.fasta -p data/partitions.nex --prefix results/run1 --tree-qmc-write-gene-trees
~~~

Use `--redo` to replace an existing output file.

## Citations

Full references are listed in the [IQ-TREE citations](../../README.md#citations).

[Han and Molloy, 2023]: https://doi.org/10.1101/gr.277629.122
[Han and Molloy, 2025]: https://doi.org/10.1093/sysbio/syaf009
