# TREE-QMC

The gene tree species inference code comes from [Molloy Lab's TREE-QMC 4.1.5](https://github.com/molloy-lab/TREE-QMC), using the source snapshot supplied for this integration. The weighted quartet graph and taxon normalization are adapted from its tree_w.cpp and taxa.cpp. The recursive cut and join procedure is adapted from species_tree.cpp and graph.cpp. The bundled MQLib files provide the Burer Max-Cut solver. The MIT licenses for TREE-QMC and MQLib are included in their respective directories.

IQ-TREE passes the gene trees from its independent partition searches through an internal Newick stream. It isolates the TREE-QMC random generators from IQ-TREE's own random state and builds the gene tree method directly with CMake.

For alignment input, IQ-TREE reads the alignment and applies the character to tree rules from upstream charmat.cpp. Each distinct informative site pattern contributes its observed frequency.
The character workflow is available with `--tree-qmc-chars`. The default
alignment workflow uses IQ-TREE's likelihood-mapping code to score the three
quartet resolutions and supplies each winning resolution and its normalized
likelihood to the TREE-QMC quartet graph ([Han and Molloy, 2023]). The
partitioned workflow can use gene tree branch lengths, support, or both to
compute quartet weights. Cite [Han and Molloy, 2025] for weighted TREE-QMC
in either workflow.

[Han and Molloy, 2023]: https://doi.org/10.1101/gr.277629.122
[Han and Molloy, 2025]: https://doi.org/10.1093/sysbio/syaf009
