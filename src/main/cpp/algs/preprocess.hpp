#ifdef MODULES
import std;
#else
#include <iostream>
#include <vector>
#include <ranges>
#include <algorithm>
#include <set>
#include <random>
#include <bitset>
#include <string>
#include <regex>
#include <vector>
#include <utility>
#include <chrono>
#endif

#include <unordered_map>
#include <queue>
#include <limits>

#include "../ds/graph/graph.hpp"
using ds::graph::Graph;
using ds::graph::SparseGraph;
using ds::graph::Node;


namespace algs {
namespace preprocess {

Cost eliminateMarkowitzDegreeOneNodes(SparseGraph &D){
    // Iterativelly eliminate all internal nodes of markowitz degree 1
    // Worst case complexity: O(n²)
    Cost total_cost = 0;
    bool running = true;
    while (running){
        running = false;
        for(auto i=0; i<D.size(); i++){
            if(D.markowitz_deg(i)==1){
                running = true;
                total_cost += D.eliminate(i);
            }
        }
    }
    return total_cost;
}



} // namespace preprocess
} // namespace algs