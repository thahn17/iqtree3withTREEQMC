#ifndef IQTREE_TREEQMC_TREE_HPP
#define IQTREE_TREEQMC_TREE_HPP

#include "taxa.hpp"

#include <array>
#include <istream>
#include <memory>
#include <random>

namespace treeqmc {

struct Node {
    explicit Node(index_t index) : index(index) {}
    ~Node();
    void add_child(std::unique_ptr<Node> child);

    Node *parent = nullptr;
    std::vector<Node *> children;
    index_t index, size;
    weight_t support = 0.0, length = 0.0;
    bool isfake = false;

    // Dynamic programming values for weighted quartets.
    weight_t length_, support_[2], plength, tdoublet[2], tdoublet_[2];
    weight_t *ssinglet, *ssinglet_, *pdoublet[2], *ptriplet[2], *mdoublet[2], *mdoublet_[2];
    weight_t **sdoublet[2], **sdoublet_[2], **striplet[2];
};

class Tree {
public:
    static bool has_next(std::istream &input);
    Tree(std::istream &input, Dict &dict, weight_t missing_support, weight_t weight);
    Tree(const std::vector<std::vector<index_t>> &clades,
         const std::vector<index_t> &singletons, weight_t weight);
    index_t size() const;
    weight_t weight() const { return gene_weight; }
    const std::unordered_map<index_t, index_t> &get_indices() const { return indices; }
    void refine(std::mt19937 &rng);
    void prepare(char mode, weight_t low, weight_t high);
    weight_t ***build_wgraph(Taxa &subset);

private:
    std::unordered_map<index_t, index_t> indices;
    std::unordered_map<index_t, Node *> index2node;
    std::unique_ptr<Node> owned_root;
    Node *root;
    weight_t gene_weight;

    std::unique_ptr<Node> read_node(std::istream &input, Dict &dict, weight_t missing_support);
    std::unique_ptr<Node> new_leaf(index_t index);
    void refine_tree(Node *node, std::mt19937 &rng);
    void prepare_tree(Node *node, char mode, weight_t low, weight_t high);
    void clear_wstates(Node *root);
    void build_wstates(Node *root, Taxa &subset);
    void build_ssinglet(Node *root, Taxa &subset);
    void build_ssinglet_(Node *root);
    void build_sdoublet(Node *root);
    void build_sdoublet_(Node *root);
    void build_striplet(Node *root);
    void build_striplet_(Node *root);
    std::unordered_set<index_t> wg_edges(Node *root, Taxa &subset, weight_t ***graph);
    std::unordered_set<index_t> wb_edges(Node *root, Taxa &subset, weight_t ***graph);
    template <typename Function1, typename Function2>
    weight_t squartet(Function1 f1, Function2 f2, index_t size, index_t x, index_t y);
};

struct SampledQuartet {
    std::array<index_t, 4> taxa; // first pair | second pair
    weight_t weight;
};

class SpeciesTree {
public:
    SpeciesTree(const std::vector<Tree *> &input, Dict &dict);
    SpeciesTree(const std::vector<SampledQuartet> &input, Dict &dict);
    std::string to_string() const;

private:
    template <class Input>
    std::unique_ptr<Node> construct_stree(const Input &input, Taxa &subset);
    std::unique_ptr<Node> reroot(const Node *node, const Node *previous);
    std::unique_ptr<Node> reroot_stree(const Node *node, index_t artificial);
    const Node *artificial2node(const Node *node, index_t artificial) const;
    void display_tree(const Node *node, std::string &newick) const;

    Dict &dict;
    index_t artifinyms;
    std::unique_ptr<Node> root;
};

} // namespace treeqmc

#endif
