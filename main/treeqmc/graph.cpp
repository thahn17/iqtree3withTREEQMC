#include "graph.hpp"

#include "heuristics/maxcut/burer2002.h"

namespace treeqmc {
namespace {

class CutCallback : public mqlib::MaxCutCallback {
    // TREE-QMC uses ten random restarts for each Max-Cut problem.
    bool Report(const mqlib::MaxCutSimpleSolution &, bool, double) override { return true; }
    bool Report(const mqlib::MaxCutSimpleSolution &, bool, double, int iter) override {
        return iter < 10;
    }
};

} // namespace

Graph::Graph(const std::vector<Tree *> &trees, Taxa &subset)
    : size(subset.size()), good(static_cast<size_t>(size) * size), bad(good.size()) {
    std::unordered_map<index_t, index_t> index_to_position;
    for (index_t i = 0; i < size; ++i) {
        index_to_position.emplace(subset.root_at(i), i);
        indices.push_back(subset.root_at(i));
    }

    weight_t max_weight = 0.0;
    for (const Tree *tree : trees)
        max_weight = std::max(max_weight, tree->weight());

    std::vector<index_t> positions(size);
    for (Tree *tree : trees) {
        const weight_t weight = tree->weight() / max_weight;
        if (weight == 0.0)
            continue;
        subset.weight_update(tree->get_indices());
        for (index_t i = 0; i < size; ++i)
            positions[i] = index_to_position.at(subset.root_at(i));

        weight_t ***subgraph = tree->build_wgraph(subset);
        for (index_t i = 0; i < size; ++i) {
            for (index_t j = 0; j < size; ++j) {
                if (subgraph[0][i][j] > 0.0 || subgraph[1][i][j] > 0.0) {
                    const size_t edge = static_cast<size_t>(positions[i]) * size + positions[j];
                    good[edge] += weight * subgraph[0][i][j];
                    bad[edge] += weight * subgraph[1][i][j];
                }
            }
        }
        Matrix::delete_mat(subgraph[0], size);
        Matrix::delete_mat(subgraph[1], size);
        delete[] subgraph;
    }
}

Graph::Graph(const std::vector<SampledQuartet> &quartets, Taxa &subset)
    : size(subset.size()), good(static_cast<size_t>(size) * size), bad(good.size()) {
    std::unordered_map<index_t, index_t> positions;
    for (index_t i = 0; i < size; ++i) {
        indices.push_back(subset.root_at(i));
        positions.emplace(indices.back(), i);
    }

    const auto addEdge = [this](std::vector<weight_t> &matrix, index_t a, index_t b, weight_t weight) {
        matrix[static_cast<size_t>(a) * size + b] += weight;
        matrix[static_cast<size_t>(b) * size + a] += weight;
    };
    for (const auto &quartet : quartets) {
        const index_t a = positions.at(quartet.taxa[0]), b = positions.at(quartet.taxa[1]);
        const index_t c = positions.at(quartet.taxa[2]), d = positions.at(quartet.taxa[3]);
        addEdge(bad, a, b, quartet.weight);
        addEdge(bad, c, d, quartet.weight);
        addEdge(good, a, c, quartet.weight);
        addEdge(good, a, d, quartet.weight);
        addEdge(good, b, c, quartet.weight);
        addEdge(good, b, d, quartet.weight);
    }
}

bool Graph::get_cut(std::vector<index_t> &left, std::vector<index_t> &right) const {
    weight_t lower = 0.0, upper = 6.0;
    while (lower + 0.1 < upper) {
        const weight_t alpha = (lower + upper) / 2.0;
        std::vector<index_t> a, b;
        const weight_t weight = sdp_cut(alpha, a, b);
        if (weight < 0.001 || a.size() <= 1 || b.size() <= 1) {
            upper = alpha;
        } else {
            lower = alpha;
            left = std::move(a);
            right = std::move(b);
        }
    }
    return lower > 0.0;
}

weight_t Graph::sdp_cut(weight_t alpha, std::vector<index_t> &left,
                        std::vector<index_t> &right) const {
    using Edge = mqlib::Instance::InstanceTuple;
    const size_t pair_count = static_cast<size_t>(size) * (size - 1) / 2;
    weight_t average = 0.0;
    for (index_t i = 0; i < size; ++i) {
        for (index_t j = i + 1; j < size; ++j) {
            const size_t edge = static_cast<size_t>(i) * size + j;
            average += std::abs(good[edge] - alpha * bad[edge]) / pair_count;
        }
    }
    if (average == 0.0)
        return 0.0;

    std::vector<Edge> edges;
    edges.reserve(pair_count);
    for (index_t i = 0; i < size; ++i) {
        for (index_t j = i + 1; j < size; ++j) {
            const size_t edge = static_cast<size_t>(i) * size + j;
            const weight_t weight = (good[edge] - alpha * bad[edge]) / average;
            edges.emplace_back(std::make_pair(i + 1, j + 1), weight);
        }
    }
    CutCallback callback;
    mqlib::MaxCutInstance instance(edges, size);
    mqlib::Burer2002 heuristic(instance, -1, false, &callback);
    auto solution = heuristic.get_best_solution();
    const auto &cut = solution.get_assignments();
    for (index_t i = 0; i < size; ++i) {
        auto &side = cut[i] < 0 ? left : right;
        side.push_back(indices[i]);
    }
    return solution.get_weight();
}

} // namespace treeqmc
