#include "treeqmc.h"
#include "treeqmc/tree.hpp"
#include "alignment/alignment.h"
#include "tree/phylosupertreeunlinked.h"
#include "utils/timeutil.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <random>
#include <sstream>
#include <stdexcept>
#ifndef _WIN32
#include <sys/stat.h>
#endif

namespace {

#ifdef _WIN32
bool getFileIdentity(const char *path, BY_HANDLE_FILE_INFORMATION &info) {
    HANDLE file = CreateFileA(path, FILE_READ_ATTRIBUTES, FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
                              nullptr, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr);
    if (file == INVALID_HANDLE_VALUE)
        return false;
    const bool found = GetFileInformationByHandle(file, &info);
    CloseHandle(file);
    return found;
}
#endif

bool sameFile(const std::string &output, const char *input) {
    if (output.empty() || !input || !*input)
        return false;
    if (output == input)
        return true;
#ifdef _WIN32
    BY_HANDLE_FILE_INFORMATION a{}, b{};
    return getFileIdentity(output.c_str(), a) && getFileIdentity(input, b) &&
        a.dwVolumeSerialNumber == b.dwVolumeSerialNumber &&
        a.nFileIndexHigh == b.nFileIndexHigh && a.nFileIndexLow == b.nFileIndexLow;
#else
    struct stat a{}, b{};
    return stat(output.c_str(), &a) == 0 && stat(input, &b) == 0 &&
        a.st_dev == b.st_dev && a.st_ino == b.st_ino;
#endif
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
    if (state == alignment.STATE_UNKNOWN ||
        ((alignment.seq_type == SEQ_DNA || alignment.seq_type == SEQ_PROTEIN) && state >= alignment.num_states))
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

void checkTreeQmcOutputPaths(const Params &params, const char *input) {
    if (sameFile(params.tree_qmc_output, input) || sameFile(params.tree_qmc_gene_trees_output, input))
        outError("TREE-QMC output would overwrite an input file. Choose a different --prefix.");
}

std::string inferTreeQmcFromAlignment(Alignment &alignment) {
    treeqmc::Dict dict;
    for (size_t taxon = 0; taxon < alignment.getNSeq(); ++taxon)
        dict.label2index(alignment.getSeqName(taxon));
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

namespace {

void validateQuartetModel(PhyloTree &tree) {
    if (tree.isSuperTree() || tree.isTreeMix() || tree.isMixlen() ||
        !tree.getModel() || !tree.getModel()->isReversible())
        outError("TREE-QMC quartet scoring requires a fitted reversible model with one branch length per edge");
}

std::vector<QuartetInfo> drawQuartets(size_t n, const Params &params) {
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

    const long double physicalMemory = getMemorySize();
    long double memoryLimit = physicalMemory;
    if (params.mem_limit_factor > 0)
        memoryLimit *= params.mem_limit_factor;
    if (params.lh_mem_save == LM_MEM_SAVE && params.max_mem_size > 0) {
        const long double requested = params.max_mem_size <= 1
            ? params.max_mem_size * physicalMemory : params.max_mem_size;
        if (requested > 0)
            memoryLimit = memoryLimit > 0 ? std::min(memoryLimit, requested) : requested;
    }
    const long double required = sampleCount * (sizeof(QuartetInfo) + sizeof(treeqmc::SampledQuartet));
    if (memoryLimit > 0 && required >= memoryLimit)
        outError("TREE-QMC quartet buffers require approximately " +
                 std::to_string(static_cast<uint64_t>(std::ceil(required / 1048576))) +
                 " MiB, exceeding the memory budget");

    std::vector<QuartetInfo> samples(static_cast<size_t>(sampleCount));
    if (sampleCount == distinctQuartets) {
        size_t index = 0;
        for (size_t a = 0; a < n - 3; ++a)
            for (size_t b = a + 1; b < n - 2; ++b)
                for (size_t c = b + 1; c < n - 1; ++c)
                    for (size_t d = c + 1; d < n; ++d) {
                        auto &ids = samples[index++].seqID;
                        ids[0] = a;
                        ids[1] = b;
                        ids[2] = c;
                        ids[3] = d;
                    }
        return samples;
    }

    int *stream;
    init_random(params.ran_seed, false, &stream);
    for (auto &sample : samples) {
        for (int i = 0; i < 4; ++i) {
            int *end = sample.seqID + i;
            do {
                *end = random_int(n, stream);
            } while (std::find(sample.seqID, end, *end) != end);
        }
        std::sort(sample.seqID, sample.seqID + 4);
    }
    finish_random(stream);
    return samples;
}

std::string summarizeQuartets(const Alignment &alignment, std::vector<QuartetInfo> samples) {
    treeqmc::Dict dict;
    for (size_t taxon = 0; taxon < alignment.getNSeq(); ++taxon)
        dict.label2index(alignment.getSeqName(taxon));
    dict.update_singletons();

    std::vector<treeqmc::SampledQuartet> quartets;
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
    std::vector<QuartetInfo>().swap(samples);
    return treeqmc::SpeciesTree(quartets, dict).to_string();
}

std::vector<double> readTreeWeights(const char *path) {
    if (!path)
        return {};
    std::ifstream input(path);
    std::vector<double> weights;
    for (std::string token; input >> token;)
        weights.push_back(convert_double(token.c_str()));
    if (input.bad() || !input.eof() || weights.empty())
        outError("Cannot read TREE-QMC weights from " + std::string(path));
    return weights;
}

std::string inferFromPartitionQuartets(PhyloSuperTreeUnlinked &trees, const Params &params) {
    const auto &alignment = static_cast<const SuperAlignment &>(*trees.aln);
    if (alignment.taxa_index.size() != alignment.getNSeq())
        outError("TREE-QMC quartet scoring requires a taxon map for the partitions");
    auto samples = drawQuartets(alignment.getNSeq(), params);
    std::cout << "TREE-QMC drew " << samples.size() << " shared quartets for " << trees.size() << " partitions" << std::endl;
    constexpr size_t batchSize = 65536;
    std::vector<QuartetInfo> batch;
    std::vector<size_t> drawIndices;
    bool scoredAny = false;
    for (size_t locus = 0; locus < trees.size(); ++locus) {
        PhyloTree &tree = *trees[locus];
        if (tree.aln->getNSeq() < 4)
            continue;
        validateQuartetModel(tree);
        std::cout << "TREE-QMC scoring partition " << tree.aln->name << std::endl;
        for (size_t first = 0; first < samples.size(); first += batchSize) {
            batch.clear();
            drawIndices.clear();
            for (size_t i = first; i < std::min(first + batchSize, samples.size()); ++i) {
                QuartetInfo local{};
                for (int taxon = 0; taxon < 4; ++taxon)
                    local.seqID[taxon] = alignment.taxa_index[samples[i].seqID[taxon]][locus];
                // Preserve the global taxon order so each score maps to the same resolution.
                if (std::any_of(local.seqID, local.seqID + 4, [](int id) { return id < 0; }))
                    continue;
                batch.push_back(local);
                drawIndices.push_back(i);
            }
            if (batch.empty())
                continue;
            QuartetGroups groups{};
            tree.computeQuartetLikelihoods(batch, groups, true);
            scoredAny = true;
            for (size_t i = 0; i < batch.size(); ++i) {
                const auto &scores = batch[i].logl;
                const double best = *std::max_element(scores, scores + 3);
                auto &combined = samples[drawIndices[i]].logl;
                for (int resolution = 0; resolution < 3; ++resolution) {
                    if (!std::isfinite(scores[resolution]))
                        outError("TREE-QMC quartet scoring produced a nonfinite log likelihood in partition " + tree.aln->name);
                    // Subtract a common offset before combining log likelihoods.
                    combined[resolution] += scores[resolution] - best;
                }
            }
        }
    }
    if (!scoredAny)
        outError("TREE-QMC requires a sampled quartet present in at least one partition");
    return summarizeQuartets(alignment, std::move(samples));
}

} // namespace

std::string inferTreeQmcFromQuartets(PhyloTree &fittedTree) {
    validateQuartetModel(fittedTree);
    auto samples = drawQuartets(fittedTree.aln->getNSeq(), Params::getInstance());
    QuartetGroups groups{};
    fittedTree.computeQuartetLikelihoods(samples, groups, true);
    return summarizeQuartets(*fittedTree.aln, std::move(samples));
}

void summarizeTreeQmcPartitionTrees(PhyloSuperTreeUnlinked &trees, const Params &params) {
    try {
        for (const PhyloTree *tree : trees)
            checkTreeQmcOutputPaths(params, tree->aln->aln_file.c_str());

        char weighting = 'l';
        if (params.tree_qmc_weighting == "none")
            weighting = 'n';
        else if (params.tree_qmc_weighting == "support")
            weighting = 's';
        else if (params.tree_qmc_weighting == "hybrid")
            weighting = 'h';
        std::stringstream geneTrees;
        if (!params.tree_qmc_quartets || !params.tree_qmc_gene_trees_output.empty()) {
            trees.printTree(geneTrees, WT_BR_LEN | WT_SORT_TAXA | WT_NEWLINE);
            geneTrees.seekg(0);
        }
        const std::string speciesTree = params.tree_qmc_quartets
            ? inferFromPartitionQuartets(trees, params)
            : inferFromGeneTrees(geneTrees, weighting, readTreeWeights(params.tree_weight_file));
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
