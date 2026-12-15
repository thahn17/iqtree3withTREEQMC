#ifndef IQTREE_TREEQMC_GRAPH_HPP
#define IQTREE_TREEQMC_GRAPH_HPP

#include "tree.hpp"

namespace treeqmc {

class Graph {
public:
    Graph(const std::vector<Tree *> &trees, Taxa &subset);
    Graph(const std::vector<SampledQuartet> &quartets, Taxa &subset);
    bool get_cut(std::vector<index_t> &left, std::vector<index_t> &right) const;

private:
    weight_t sdp_cut(weight_t alpha, std::vector<index_t> &left, std::vector<index_t> &right) const;

    index_t size;
    std::vector<index_t> indices;
    std::vector<weight_t> good, bad;
};

} // namespace treeqmc

#endif
