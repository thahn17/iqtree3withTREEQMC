#ifndef IQTREE_TREEQMC_UTILITY_HPP
#define IQTREE_TREEQMC_UTILITY_HPP

#include <algorithm>
#include <cmath>
#include <cstring>
#include <queue>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace treeqmc {

using index_t = int;
using weight_t = double;

class Matrix {
public:
    static weight_t **new_mat(index_t size);
    static void delete_mat(weight_t **matrix, index_t size);
};

weight_t *init(index_t size);

} // namespace treeqmc

#endif
