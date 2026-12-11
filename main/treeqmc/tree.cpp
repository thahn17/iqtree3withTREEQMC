#include "tree.hpp"

#include <cctype>
#include <cstdlib>
#include <stdexcept>

namespace treeqmc {
namespace {

using Traits = std::istream::traits_type;

bool is_space(int ch) {
    return ch != Traits::eof() && std::isspace(static_cast<unsigned char>(ch));
}

int next_token(std::istream &input) {
    int ch;
    while ((ch = input.peek()) != Traits::eof()) {
        if (is_space(ch)) {
            input.get();
        } else if (ch == '[') {
            input.get();
            int depth = 1;
            while (depth > 0) {
                ch = input.get();
                if (ch == Traits::eof())
                    throw std::invalid_argument("unterminated Newick comment");
                if (ch == '[')
                    ++depth;
                if (ch == ']')
                    --depth;
            }
        } else {
            return ch;
        }
    }
    return ch;
}

bool is_delimiter(int ch) {
    return ch == Traits::eof() || is_space(ch) || ch == ',' || ch == ')' ||
           ch == '(' || ch == ':' || ch == ';' || ch == '[' || ch == ']';
}

std::string read_label(std::istream &input) {
    const int first = next_token(input);
    std::string label;
    if (first == '\'' || first == '"') {
        input.get();
        for (;;) {
            int ch = input.get();
            if (ch == Traits::eof())
                throw std::invalid_argument("unterminated quoted Newick label");
            if (ch == first) {
                if (input.peek() != first)
                    break;
                input.get();
            }
            label.push_back(static_cast<char>(ch));
        }
    } else {
        while (!is_delimiter(input.peek()))
            label.push_back(static_cast<char>(input.get()));
    }
    return label;
}

bool read_number(const std::string &label, weight_t &number) {
    char *end;
    number = std::strtod(label.c_str(), &end);
    return end != label.c_str() && *end == '\0';
}

} // namespace

Node::~Node() {
    for (Node *child : children)
        delete child;
}

void Node::add_child(std::unique_ptr<Node> child) {
    children.push_back(child.get());
    child->parent = this;
    child.release();
}

bool Tree::has_next(std::istream &input) {
    const bool has_token = next_token(input) != Traits::eof();
    if (input.bad() || (!has_token && !input.eof()))
        throw std::invalid_argument("could not read the gene tree stream");
    return has_token;
}

Tree::Tree(std::istream &input, Dict &dict, weight_t missing_support, weight_t weight)
    : owned_root(read_node(input, dict, missing_support)), root(owned_root.get()),
      gene_weight(weight) {
    if (next_token(input) != ';')
        throw std::invalid_argument("expected ';' at the end of the Newick tree");
    input.get();
}

Tree::Tree(const std::vector<std::vector<index_t>> &clades,
           const std::vector<index_t> &singletons, weight_t weight)
    : owned_root(std::make_unique<Node>(-1)), root(owned_root.get()), gene_weight(weight) {
    for (index_t taxon : singletons)
        root->add_child(new_leaf(taxon));
    for (const auto &clade : clades) {
        auto group = std::make_unique<Node>(-1);
        for (index_t taxon : clade)
            group->add_child(new_leaf(taxon));
        root->add_child(std::move(group));
    }
}

std::unique_ptr<Node> Tree::new_leaf(index_t index) {
    auto leaf = std::make_unique<Node>(index);
    ++indices[index];
    index2node[index] = leaf.get();
    return leaf;
}

std::unique_ptr<Node> Tree::read_node(std::istream &input, Dict &dict, weight_t missing_support) {
    std::unique_ptr<Node> node;
    if (next_token(input) == '(') {
        input.get();
        node.reset(new Node(-1));
        node->add_child(read_node(input, dict, missing_support));
        while (next_token(input) == ',') {
            input.get();
            node->add_child(read_node(input, dict, missing_support));
        }
        if (node->children.size() < 2 || next_token(input) != ')')
            throw std::invalid_argument("expected at least two comma-separated children followed by ')'");
        input.get();

        const std::string label = read_label(input);
        weight_t support;
        // IQ-TREE appends UFBoot after any single-branch test values.
        if (read_number(label.substr(label.find_last_of('/') + 1), support)) {
            if (!std::isfinite(support))
                throw std::invalid_argument("branch support must be finite");
            node->support = support;
        } else {
            node->support = missing_support;
        }
    } else {
        const std::string label = read_label(input);
        if (label.empty())
            throw std::invalid_argument("expected a taxon label");
        node = new_leaf(dict.label2index(label));
    }

    if (next_token(input) == ':') {
        input.get();
        if (!read_number(read_label(input), node->length) || !std::isfinite(node->length))
            throw std::invalid_argument("expected a finite branch length after ':'");
    }
    return node;
}

index_t Tree::size() const {
    return static_cast<index_t>(indices.size());
}

void Tree::refine(std::mt19937 &rng) {
    refine_tree(root, rng);
}

void Tree::refine_tree(Node *node, std::mt19937 &rng) {
    for (Node *child : node->children)
        refine_tree(child, rng);

    while (node->children.size() > 2) {
        std::uniform_int_distribution<size_t> choose(0, node->children.size() - 1);
        size_t i = choose(rng), j = choose(rng);
        while (i == j)
            j = choose(rng);

        // Introduce a zero-support edge so this resolution adds no quartet evidence.
        auto split = std::unique_ptr<Node>(new Node(-1));
        split->isfake = true;
        split->children.reserve(2);
        split->children.push_back(node->children[i]);
        split->children.push_back(node->children[j]);
        node->children[i]->parent = node->children[j]->parent = split.get();
        node->children.erase(node->children.begin() + i);
        node->children.erase(node->children.begin() + (j > i ? j - 1 : j));
        node->add_child(std::move(split));
    }
}

void Tree::prepare(char mode, weight_t low, weight_t high) {
    prepare_tree(root, mode, low, high);
}

void Tree::prepare_tree(Node *node, char mode, weight_t low, weight_t high) {
    weight_t support = 1.0;
    if (node->isfake) {
        support = 0.0;
    } else if (mode == 'h' || mode == 's') {
        const weight_t raw = node->support;
        support = raw >= low && raw <= high ? (raw - low) / (high - low) : 0.0;
    }
    node->support_[0] = 1.0 - support;
    node->support_[1] = 1.0;

    // Negative estimates are treated as zero-length branches.
    node->length_ = (mode == 'h' || mode == 'l') ? std::exp(-std::max(0.0, node->length)) : 1.0;

    for (Node *child : node->children)
        prepare_tree(child, mode, low, high);
}

} // namespace treeqmc
