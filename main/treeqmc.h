#ifndef IQTREE_TREEQMC_H
#define IQTREE_TREEQMC_H

#include <iosfwd>
#include <string>
#include <vector>

class Alignment;

enum class TreeQmcWeighting {
    None,
    Support,
    Length,
    Hybrid
};

struct TreeQmcOptions {
    TreeQmcWeighting weighting = TreeQmcWeighting::None;
    // Numeric internal node labels give branch support on this scale.
    // Missing support is treated as supportMax.
    double supportMin = 0.0;
    double supportMax = 1.0;
    // Optional nonnegative multipliers, one per input tree in stream order.
    // Zero weight keeps the taxa in the output but contributes no quartets.
    std::vector<double> geneTreeWeights;
};

// Infer an unrooted species topology as a semicolon-terminated Newick string.
// Reads a stream of Newick gene trees. Missing or negative branch lengths count as zero.
// Input trees with fewer than four distinct taxa supply no quartet evidence.
// Throws std::invalid_argument for invalid options or input.
std::string inferTreeQmc(std::istream &geneTrees,
                         const TreeQmcOptions &options = TreeQmcOptions());

// Infer a species topology with TREE-QMC's --chars method.
std::string inferTreeQmcFromAlignment(Alignment &alignment);

#endif
