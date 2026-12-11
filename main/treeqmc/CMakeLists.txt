add_library(iqtree_treeqmc STATIC
    graph.cpp
    species_tree.cpp
    taxa.cpp
    tree.cpp
    tree_w.cpp
    utility.cpp
    mqlib/src/heuristics/base_solution.cpp
    mqlib/src/heuristics/extended_solution.cpp
    mqlib/src/heuristics/maxcut/burer2002.cpp
    mqlib/src/heuristics/maxcut/max_cut_partial_solution.cpp
    mqlib/src/heuristics/maxcut/max_cut_simple_solution.cpp
    mqlib/src/heuristics/maxcut/max_cut_solution.cpp
    mqlib/src/problem/heuristic.cpp
    mqlib/src/problem/instance.cpp
    mqlib/src/problem/max_cut_heuristic.cpp
    mqlib/src/problem/max_cut_instance.cpp
)

set_target_properties(iqtree_treeqmc PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_include_directories(iqtree_treeqmc PRIVATE mqlib/include)
