# TREE-QMC

The gene tree species inference code comes from [Molloy Lab's TREE-QMC 4.1.5](https://github.com/molloy-lab/TREE-QMC), using the source snapshot supplied for this integration. The weighted quartet graph and taxon normalization are adapted from its tree_w.cpp and taxa.cpp. The recursive cut and join procedure is adapted from species_tree.cpp and graph.cpp. The bundled MQLib files provide the Burer Max-Cut solver. The MIT licenses for TREE-QMC and MQLib are included in their respective directories.

IQ-TREE uses a stream interface for Newick input, isolates the random generators from IQ-TREE's own random state, and builds the gene tree method directly with CMake. The interface returns the inferred species topology as Newick.

For alignment input, IQ-TREE reads the alignment and applies the character to tree rules from upstream charmat.cpp. Each distinct informative site pattern contributes its observed frequency.
