#include "treeqmc.h"
#include "treeqmc/tree.hpp"
#include "alignment/alignment.h"
#include "tree/phylosupertreeunlinked.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <random>
#include <sstream>
#include <stdexcept>

namespace {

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

std::string inferFromGeneTrees(std::istream &geneTrees, char weighting,
                              const std::vector<double> &geneTreeWeights) {
    const bool useSupport = weighting == 's' || weighting == 'h';
    const bool hasWeights = !geneTreeWeights.empty();
    for (double weight : geneTreeWeights) {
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
            if (hasWeights && treeCount >= geneTreeWeights.size())
                throw std::invalid_argument("no weight was provided for this tree");

            const double weight = hasWeights ? geneTreeWeights[treeCount] : 1.0;
            auto tree = std::make_unique<treeqmc::Tree>(geneTrees, dict, useSupport ? 0.0 : 1.0, weight);
            if (tree->size() >= 4 && weight > 0.0) {
                tree->refine(refinementRng);
                tree->prepare(weighting, 0.0, useSupport ? 100.0 : 1.0);
                trees.push_back(std::move(tree));
            }
        } catch (const std::invalid_argument &error) {
            throw std::invalid_argument("TREE-QMC gene tree " + std::to_string(treeCount + 1) + ": " + error.what());
        }
    }
    if (hasWeights && treeCount != geneTreeWeights.size())
        throw std::invalid_argument("TREE-QMC received more weights than gene trees");
    if (trees.empty())
        throw std::invalid_argument("TREE-QMC needs a positive-weight gene tree with at least four distinct taxa");

    return inferSpeciesTree(dict, trees);
}

} // namespace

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

void writeTreeQmcSpeciesTree(const std::string &speciesTree, const std::string &outputPath) {
    std::ofstream output(outputPath);
    output << speciesTree << '\n';
    output.close();
    if (!output)
        outError(ERR_WRITE_OUTPUT, outputPath);
    if (verbose_mode != VB_QUIET)
        std::cout << "TREE-QMC species tree written to " << outputPath << std::endl;
}

std::string inferTreeQmcFromQuartets(PhyloTree &fittedTree) {
    if (fittedTree.isSuperTree() || fittedTree.isTreeMix() || fittedTree.isMixlen() ||
        !fittedTree.getModel() || !fittedTree.getModel()->isReversible())
        outError("TREE-QMC quartet scoring requires a fitted reversible model with one branch length per edge");

    const size_t n = fittedTree.aln->getNSeq();
    if (n < 4)
        outError("TREE-QMC quartet sampling requires at least four taxa");
    const long double distinctQuartets = static_cast<long double>(n) * (n - 1) * (n - 2) * (n - 3) / 24.0L;
    const long double cubicCount = std::floor(static_cast<long double>(n) * n * n / 10.0L);
    // The shifted quadratic reaches 7,500 at 30 taxa. Cap the offset there.
    const size_t offset = std::min<size_t>(30, std::max<size_t>(10, n)) - 10;
    const long double smallTaxonCount = 210 + 7290 * offset * offset / 400;
    const long double sampleCount = std::min(distinctQuartets, std::max(smallTaxonCount, cubicCount));
    if (sampleCount >= std::numeric_limits<int64_t>::max() / sizeof(QuartetInfo) ||
        sampleCount >= std::vector<QuartetInfo>().max_size())
        outError("Too many TREE-QMC quartet samples to store");

    treeqmc::Dict dict;
    for (size_t taxon = 0; taxon < n; ++taxon)
        dict.label2index(fittedTree.aln->getSeqName(taxon));
    dict.update_singletons();

    std::vector<treeqmc::SampledQuartet> quartets;
    {
        QuartetGroups groups{};
        std::vector<QuartetInfo> samples;
        fittedTree.computeQuartetLikelihoods(samples, groups, static_cast<int64_t>(sampleCount),
                                            sampleCount == distinctQuartets);
        quartets.reserve(samples.size());
        constexpr int splits[3][4] = {{0, 1, 2, 3}, {0, 2, 1, 3}, {0, 3, 1, 2}};
        constexpr double tieTolerance = 1e-4;
        for (const auto &sample : samples) {
            const int best = static_cast<int>(std::max_element(sample.logl, sample.logl + 3) - sample.logl);
            const double bestLogL = sample.logl[best];
            if (!std::isfinite(bestLogL))
                outError("TREE-QMC quartet scoring produced a nonfinite maximum log likelihood");

            // Divide all likelihoods by the maximum before summing to avoid underflow.
            double relativeLikelihood = 1.0;
            bool tied = false;
            for (int k = 0; k < 3; ++k) {
                if (k == best)
                    continue;
                tied |= bestLogL - sample.logl[k] <= tieTolerance;
                relativeLikelihood += std::exp(sample.logl[k] - bestLogL);
            }
            if (!std::isfinite(relativeLikelihood))
                outError("TREE-QMC quartet scoring produced an invalid likelihood weight");
            if (tied)
                continue;

            treeqmc::SampledQuartet quartet{};
            for (int i = 0; i < 4; ++i)
                quartet.taxa[i] = sample.seqID[splits[best][i]];
            quartet.weight = 1.0 / relativeLikelihood;
            quartets.push_back(quartet);
        }
    }
    return treeqmc::SpeciesTree(quartets, dict).to_string();
}

void summarizeTreeQmcPartitionTrees(PhyloSuperTreeUnlinked &trees, const Params &params) {
    try {
        char weighting = 'l';
        if (params.tree_qmc_weighting == "none")
            weighting = 'n';
        else if (params.tree_qmc_weighting == "support")
            weighting = 's';
        else if (params.tree_qmc_weighting == "hybrid")
            weighting = 'h';
        std::vector<double> geneTreeWeights;
        if (params.tree_weight_file) {
            std::ifstream weights(params.tree_weight_file);
            std::string token;
            while (weights >> token)
                geneTreeWeights.push_back(convert_double(token.c_str()));
            if (weights.bad() || !weights.eof() || geneTreeWeights.empty())
                outError("Cannot read TREE-QMC weights from " + std::string(params.tree_weight_file));
        }

        // Serialize the fitted trees in partition order with their optimized lengths.
        std::stringstream geneTrees;
        trees.printTree(geneTrees, WT_BR_LEN | WT_SORT_TAXA | WT_NEWLINE);
        geneTrees.seekg(0);
        const std::string speciesTree = inferFromGeneTrees(geneTrees, weighting, geneTreeWeights);
        if (!params.tree_qmc_gene_trees_output.empty()) {
            const std::string &path = params.tree_qmc_gene_trees_output;
            std::ofstream output(path);
            geneTrees.clear();
            geneTrees.seekg(0);
            output << geneTrees.rdbuf();
            output.close();
            if (!output)
                outError(ERR_WRITE_OUTPUT, path);
            if (verbose_mode != VB_QUIET)
                std::cout << "TREE-QMC gene trees written to " << path << std::endl;
        }
        writeTreeQmcSpeciesTree(speciesTree, params.tree_qmc_output);
    } catch (const std::exception &error) {
        outError(error.what());
    } catch (const std::string &error) {
        outError(error);
    }
}
