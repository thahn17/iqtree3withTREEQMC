#ifndef IQTREE_TREEQMC_H
#define IQTREE_TREEQMC_H

#include <string>

class Alignment;
class Params;
class PhyloSuperTreeUnlinked;
class PhyloTree;

// Infer a species topology with TREE-QMC's --chars method.
std::string inferTreeQmcFromAlignment(Alignment &alignment);

void checkTreeQmcOutputPaths(const Params &params, const char *input);
void writeTreeQmcSpeciesTree(const std::string &speciesTree, const std::string &outputPath);
std::string inferTreeQmcFromQuartets(PhyloTree &fittedTree);
void summarizeTreeQmcPartitionTrees(PhyloSuperTreeUnlinked &trees, const Params &params);

#endif
