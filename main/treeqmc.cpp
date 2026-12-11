#include "treeqmc.h"
#include "treeqmc/tree.hpp"
#include "alignment/alignment.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <random>
#include <stdexcept>

namespace {

char weightMode(TreeQmcWeighting weighting) {
    switch (weighting) {
    case TreeQmcWeighting::None: return 'n';
    case TreeQmcWeighting::Support: return 's';
    case TreeQmcWeighting::Length: return 'l';
    case TreeQmcWeighting::Hybrid: return 'h';
    }
    throw std::invalid_argument("Unknown TREE-QMC weighting scheme");
}

std::string inferSpeciesTree(treeqmc::Dict &dict,
                             const std::vector<std::unique_ptr<treeqmc::Tree>> &trees) {
    std::vector<treeqmc::Tree *> input;
    input.reserve(trees.size());
    for (const auto &tree : trees)
        input.push_back(tree.get());
    dict.update_singletons();
    return treeqmc::SpeciesTree(input, dict).to_string();
}

enum class CharacterState { Missing, Ancestral, Observed };

CharacterState classifyState(Alignment &alignment, StateType state) {
    if (state == alignment.STATE_UNKNOWN)
        return CharacterState::Missing;
    const std::string symbol = alignment.convertStateBackStr(state);
    if (symbol == "-" || symbol == "?" || symbol == "N")
        return CharacterState::Missing;
    return symbol == "0" || symbol == " 0" ? CharacterState::Ancestral : CharacterState::Observed;
}

} // namespace

std::string inferTreeQmc(std::istream &geneTrees, const TreeQmcOptions &options) {
    const char mode = weightMode(options.weighting);
    if ((mode == 's' || mode == 'h') &&
        (!std::isfinite(options.supportMin) || !std::isfinite(options.supportMax) ||
         !std::isfinite(options.supportMax - options.supportMin) ||
         options.supportMax <= options.supportMin)) {
        throw std::invalid_argument("TREE-QMC branch support requires a finite minimum below its maximum");
    }

    const bool hasWeights = !options.geneTreeWeights.empty();
    for (double weight : options.geneTreeWeights) {
        if (!std::isfinite(weight) || weight < 0.0)
            throw std::invalid_argument("TREE-QMC gene tree weights must be finite and nonnegative");
    }

    treeqmc::Dict dict;
    std::vector<std::unique_ptr<treeqmc::Tree>> trees;
    std::mt19937 refinementRng(12345);
    size_t treeCount = 0;
    for (;; ++treeCount) {
        try {
            if (!treeqmc::Tree::has_next(geneTrees))
                break;
            if (hasWeights && treeCount >= options.geneTreeWeights.size())
                throw std::invalid_argument("no weight was provided for this tree");

            const double weight = hasWeights ? options.geneTreeWeights[treeCount] : 1.0;
            auto tree = std::make_unique<treeqmc::Tree>(geneTrees, dict, options.supportMax, weight);
            if (tree->size() >= 4 && weight > 0.0) {
                tree->refine(refinementRng);
                tree->prepare(mode, options.supportMin, options.supportMax);
                trees.push_back(std::move(tree));
            }
        } catch (const std::invalid_argument &error) {
            throw std::invalid_argument("TREE-QMC gene tree " + std::to_string(treeCount + 1) + ": " + error.what());
        }
    }
    if (hasWeights && treeCount != options.geneTreeWeights.size())
        throw std::invalid_argument("TREE-QMC received more weights than gene trees");
    if (trees.empty())
        throw std::invalid_argument("TREE-QMC needs a positive-weight gene tree with at least four distinct taxa");

    return inferSpeciesTree(dict, trees);
}

std::string inferTreeQmcFromAlignment(Alignment &alignment) {
    treeqmc::Dict dict;
    std::vector<std::unique_ptr<treeqmc::Tree>> trees;
    std::unordered_map<StateType, CharacterState> state_types;
    std::mt19937 refinementRng(12345);

    for (const Pattern &pattern : alignment) {
        if (pattern.frequency <= 0)
            continue;

        std::map<StateType, std::vector<int>> groups;
        for (size_t taxon = 0; taxon < pattern.size(); ++taxon) {
            const StateType state = pattern[taxon];
            auto found = state_types.find(state);
            if (found == state_types.end())
                found = state_types.emplace(state, classifyState(alignment, state)).first;
            if (found->second != CharacterState::Missing)
                groups[state].push_back(taxon);
        }
        // An informative character has at least two states seen in two or more taxa.
        if (std::count_if(groups.begin(), groups.end(), [](const auto &group) {
                return group.second.size() >= 2;
            }) < 2)
            continue;

        std::vector<std::vector<treeqmc::index_t>> clades;
        std::vector<treeqmc::index_t> singletons;
        for (const auto &group : groups) {
            // As in upstream --chars, taxa in state 0 attach directly to the root.
            if (group.second.size() == 1 || state_types.at(group.first) == CharacterState::Ancestral) {
                for (int taxon : group.second)
                    singletons.push_back(dict.label2index(alignment.getSeqName(taxon)));
            } else {
                clades.emplace_back();
                for (int taxon : group.second)
                    clades.back().push_back(dict.label2index(alignment.getSeqName(taxon)));
            }
        }

        // Identical columns contribute once per occurrence without duplicating their tree.
        auto tree = std::make_unique<treeqmc::Tree>(clades, singletons, pattern.frequency);
        tree->refine(refinementRng);
        tree->prepare('n', 0.0, 1.0);
        trees.push_back(std::move(tree));
    }

    if (trees.empty())
        throw std::invalid_argument("TREE-QMC --chars requires a site with at least two observed states each shared by at least two taxa");
    return inferSpeciesTree(dict, trees);
}
