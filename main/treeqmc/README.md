# Species tree inference with TREE-QMC

TREE-QMC infers a species tree from a file of Newick gene trees or an alignment.
For either input, cite [Han and Molloy, 2023].

## Basic input

~~~text
# Infer a species tree from a set of gene trees
iqtree3 --tree-qmc data/genes.nwk

# Infer a species tree directly from alignment sites
iqtree3 --tree-qmc -s data/alignment.fasta
~~~

The gene tree file contains semicolon-terminated Newick trees. Individual
trees can span multiple lines. Use IQ-TREE's standard `-s` option (also
`--aln` or `--msa`) for an alignment. TREE-QMC automatically uses its
`--chars` method for alignment input. Each informative alignment site
contributes evidence, so repeated sites count according to their frequency.

## Gene tree weights

The gene tree example above uses unweighted TREE-QMC. Branch weighting is off
by default, which is equivalent to `--tree-qmc-weighting none`. Alignment
input always uses the unweighted `--chars` method.

The `support`, `length`, and `hybrid` settings for `--tree-qmc-weighting`
enable weighted TREE-QMC. If you select any of these settings, also cite
[Han and Molloy, 2025]. The `-treew FILE` option sets each gene tree's overall
contribution independently of branch weighting.

| Option | Effect |
| --- | --- |
| `--tree-qmc-weighting none` | Ignore branch supports and lengths. This is the default. |
| `--tree-qmc-weighting support` | Weight quartets using numeric support labels on internal branches. |
| `--tree-qmc-weighting length` | Weight quartets using branch lengths. |
| `--tree-qmc-weighting hybrid` | Use both branch supports and lengths. |
| `--tree-qmc-support-max NUM` | Set the upper end of the support scale. The default is `1`. Use `100` for percentage supports. Missing support takes the maximum. |
| `-treew FILE` | Provide one finite, nonnegative numeric weight per input gene tree, in input order. Separate the weights with whitespace. A zero weight contributes no quartet evidence. |

Branch lengths are optional. Missing or negative lengths are treated as zero.

~~~text
iqtree3 --tree-qmc data/genes.nwk --tree-qmc-weighting hybrid --tree-qmc-support-max 100
~~~

## Output

The inferred species topology is written as a Newick `.treefile`. By default,
`data/genes.nwk` produces `genes.nwk.treefile` and `data/alignment.fasta`
produces `alignment.fasta.treefile`, both in the working directory. Use IQ-TREE's
`--prefix` option (or `-pre`) to choose a different path. The following command
writes `results/species.treefile` to an existing `results` directory.

~~~text
iqtree3 --tree-qmc -s data/alignment.fasta --prefix results/species
~~~

Use `--redo` to replace an existing output file.

## Citations

Full references are listed in the [IQ-TREE citations](../../README.md#citations).

[Han and Molloy, 2023]: https://doi.org/10.1101/gr.277629.122
[Han and Molloy, 2025]: https://doi.org/10.1093/sysbio/syaf009
