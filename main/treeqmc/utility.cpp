#include "utility.hpp"

namespace treeqmc {

weight_t **Matrix::new_mat(index_t size) {
    auto matrix = new weight_t *[size];
    index_t row = 0;
    try {
        for (; row < size; ++row)
            matrix[row] = new weight_t[size]();
    } catch (...) {
        delete_mat(matrix, row);
        throw;
    }
    return matrix;
}

void Matrix::delete_mat(weight_t **matrix, index_t size) {
    for (index_t row = 0; row < size; ++row)
        delete[] matrix[row];
    delete[] matrix;
}

weight_t *init(index_t size) {
    auto values = new weight_t[size];
    std::fill_n(values, size, std::nan(""));
    return values;
}

} // namespace treeqmc
