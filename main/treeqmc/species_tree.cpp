#include "graph.hpp"

#include "util/random.h"

#include <cctype>
#include <stdexcept>

namespace treeqmc {
namespace {

auto split_input(const std::vector<Tree *> &input, const std::vector<index_t> &,
                 const std::vector<index_t> &, index_t) {
    return std::pair<const std::vector<Tree *> &, const std::vector<Tree *> &>(input, input);
}

auto split_input(const std::vector<SampledQuartet> &input, const std::vector<index_t> &left,
                 const std::vector<index_t> &right, index_t artificial) {
    std::pair<std::vector<SampledQuartet>, std::vector<SampledQuartet>> children;
    const std::unordered_set<index_t> leftTaxa(left.begin(), left.end());
    for (const SampledQuartet &quartet : input) {
        SampledQuartet projected = quartet;
        int count = 0, leftTip = 0, rightTip = 0;
        for (int i = 0; i < 4; ++i) {
            if (leftTaxa.count(quartet.taxa[i])) {
                ++count;
                leftTip = i;
            } else {
                rightTip = i;
            }
        }
        // A quartet spanning the cut 2|2 has no remaining resolution to inform.
        if (count >= 3) {
            if (count == 3) {
                projected.taxa[rightTip] = artificial;
                projected.weight /= right.size();
            }
            children.first.push_back(projected);
        } else if (count <= 1) {
            if (count == 1) {
                projected.taxa[leftTip] = artificial;
                projected.weight /= left.size();
            }
            children.second.push_back(projected);
        }
    }
    return children;
}

} // namespace

SpeciesTree::SpeciesTree(const std::vector<Tree *> &input, Dict &dict)
    : dict(dict), artifinyms(dict.max_size()) {
    mqlib::Random::Engine().seed(1);
    Taxa subset(&dict, "200n"); // Upstream's default nonuniform normalization.
    root = construct_stree(input, subset);
}

SpeciesTree::SpeciesTree(const std::vector<SampledQuartet> &input, Dict &dict)
    : dict(dict), artifinyms(dict.max_size()) {
    mqlib::Random::Engine().seed(1);
    Taxa subset(&dict, "200n");
    root = construct_stree(input, subset);
}

template <class Input>
std::unique_ptr<Node> SpeciesTree::construct_stree(const Input &input, Taxa &subset) {
    const index_t size = subset.size();
    if (size == 1)
        return std::make_unique<Node>(subset.root_at(0));

    auto node = std::make_unique<Node>(-1);
    if (size == 3) {
        auto pair = std::make_unique<Node>(-1);
        pair->add_child(std::make_unique<Node>(subset.root_at(0)));
        pair->add_child(std::make_unique<Node>(subset.root_at(1)));
        node->add_child(std::move(pair));
        node->add_child(std::make_unique<Node>(subset.root_at(2)));
        return node;
    }

    std::vector<index_t> left, right;
    if (size == 2 || input.empty() || !Graph(input, subset).get_cut(left, right)) {
        for (index_t i = 0; i < size; ++i)
            node->add_child(std::make_unique<Node>(subset.root_at(i)));
        return node;
    }

    // Each subproblem collapses one side of the cut to an artificial taxon.
    const index_t artificial = --artifinyms;
    Taxa subset_a(subset), subset_b(subset);
    subset_a.struct_update(left, artificial);
    subset_b.struct_update(right, artificial);
    const auto inputs = split_input(input, right, left, artificial);
    const auto tree_a = construct_stree(inputs.first, subset_a);
    node->add_child(reroot_stree(tree_a.get(), artificial));
    const auto tree_b = construct_stree(inputs.second, subset_b);
    node->add_child(reroot_stree(tree_b.get(), artificial));
    return node;
}

std::unique_ptr<Node> SpeciesTree::reroot(const Node *node, const Node *previous) {
    auto copy = std::make_unique<Node>(node->index);
    if (node->parent && node->parent != previous)
        copy->add_child(reroot(node->parent, node));
    for (const Node *child : node->children) {
        if (child != previous)
            copy->add_child(reroot(child, node));
    }
    if (copy->children.size() == 1) {
        std::unique_ptr<Node> child(copy->children.front());
        copy->children.clear();
        child->parent = nullptr;
        return child;
    }
    return copy;
}

std::unique_ptr<Node> SpeciesTree::reroot_stree(const Node *node, index_t artificial) {
    const Node *leaf = artificial2node(node, artificial);
    if (!leaf || !leaf->parent)
        throw std::logic_error("TREE-QMC could not find the artificial taxon in a subproblem");
    return reroot(leaf->parent, leaf);
}

const Node *SpeciesTree::artificial2node(const Node *node, index_t artificial) const {
    if (node->children.empty())
        return node->index == artificial ? node : nullptr;
    for (const Node *child : node->children) {
        if (const Node *found = artificial2node(child, artificial))
            return found;
    }
    return nullptr;
}

std::string SpeciesTree::to_string() const {
    std::string newick;
    display_tree(root.get(), newick);
    newick += ';';
    return newick;
}

void SpeciesTree::display_tree(const Node *node, std::string &newick) const {
    if (!node->children.empty()) {
        newick += '(';
        for (const Node *child : node->children) {
            display_tree(child, newick);
            newick += ',';
        }
        newick.back() = ')';
        return;
    }

    const std::string label = dict.index2label(node->index);
    if (label.find_first_of("()[],:;\"'") == std::string::npos &&
        std::none_of(label.begin(), label.end(), [](unsigned char ch) { return std::isspace(ch); })) {
        newick += label;
        return;
    }
    newick += '\'';
    for (char ch : label) {
        newick += ch;
        if (ch == '\'')
            newick += ch;
    }
    newick += '\'';
}

} // namespace treeqmc
