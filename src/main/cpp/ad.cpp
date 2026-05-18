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
#include <future>

#ifdef ILP
#include "gurobi_c++.h"
#endif


#include "util/type.cpp"
const u32 INF = std::numeric_limits<u32>::max();

using std::views::iota;

// #include "util/log.hpp"
#include "ds/graph/graph.hpp"
using ds::graph::Graph;
using ds::graph::SparseGraph;
using ds::graph::DenseGraph;
using ds::graph::Node;
using ds::graph::stupid_read_graphviz;
using ds::graph::graph_from_edgelist;
using ds::graph::sources;
using ds::graph::sinks;


#include "algs/ilp.hpp"
#include "algs/heuristic.hpp"
using algs::heuristic::forward;
using algs::heuristic::reverse;
using algs::heuristic::middleOut;
using algs::heuristic::markowitz;
using algs::heuristic::relative_markowitz;
using algs::heuristic::min_arc_count;
using algs::heuristic::min_arc_count_simple;
using algs::heuristic::pathcount;
using algs::heuristic::naumann_sa;
using algs::heuristic::mcmc_scarcity;
using algs::heuristic::mtmr;
using algs::heuristic::lmmd;
using algs::heuristic::pathlength_reduction;
using algs::heuristic::difference_min_cost;
using algs::heuristic::one_step_anticipation;
#include "util/enum.hpp"

#include "algs/dp.hpp"
using algs::dp::dp_exact_cost;

#include "app/SolverConfiguration.hpp"

int work(SparseGraph g, app::solver::SolverConfiguration conf) {
    switch (conf.alg) {
        case app::solver::FORWARD: {
            auto start = std::chrono::high_resolution_clock::now();
            auto order = topo_sort(g);
            auto fw = forward(g, order);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "fw cost = " << fw << std::endl;
            std::cout << "fw time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::REVERSE: {
            auto start = std::chrono::high_resolution_clock::now();
            auto order = topo_sort(g);
            auto rev = reverse(g, order);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "rev cost = " << rev << std::endl;
            std::cout << "rev time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms"  << std::endl;
            break; }
        case app::solver::MIDDLEOUT: {
            auto start = std::chrono::high_resolution_clock::now();
            auto order = topo_sort(g);
            auto mid = middleOut(g, order);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "mid cost = " << mid << std::endl;
            std::cout << "mid time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms"  << std::endl;
            break; }
        case app::solver::MIDDLEOUT_SCARCITY: {
            auto start = std::chrono::high_resolution_clock::now();
            auto order = topo_sort(g);
            auto mid = middleOut(g, order, true);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "mid scarcity = " << mid << std::endl;
            std::cout << "mid scarcity time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms"  << std::endl;
            break; }
        case app::solver::MARKOWITZ: {
            auto start = std::chrono::high_resolution_clock::now();
            auto mu = markowitz(g);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "mu cost = " << mu << std::endl;
            std::cout << "mu time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms"  << std::endl;
            break; }
        case app::solver::RELATIVE_MARKOWITZ: {
            auto start = std::chrono::high_resolution_clock::now();
            auto rel = relative_markowitz(g);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "rel cost = " << rel << std::endl;
            std::cout << "rel time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms"  << std::endl;
            break; }
        case app::solver::ARC_COUNT: {
            auto start = std::chrono::high_resolution_clock::now();
            const auto mult_count = min_arc_count(g);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "arc_count cost = " << mult_count << std::endl;
            std::cout << "arc_count time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms"  << std::endl;
            break; }
        case app::solver::ARC_COUNT_SIMPLE: {
            auto start = std::chrono::high_resolution_clock::now();
            const auto mult_count = min_arc_count_simple(g);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "arc_count_simple cost = " << mult_count << std::endl;
            std::cout << "arc_count_simple time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms"  << std::endl;
            break; }
        case app::solver::PATHCOUNT: {
            auto start = std::chrono::high_resolution_clock::now();
            const auto mult_count = pathcount(g);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "pathcount cost = " << mult_count << std::endl;
            std::cout << "pathcount time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms"  << std::endl;
            break; }
        case app::solver::NAUMANN_SA: {
            auto start = std::chrono::high_resolution_clock::now();
            auto cost_sa = naumann_sa(g, conf.random_seed);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "sa cost = " << cost_sa << std::endl;
            std::cout << "sa time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms"  << std::endl;
            break; }
        case app::solver::FORWARD_SCARCITY: {
            auto start = std::chrono::high_resolution_clock::now();
            auto order = topo_sort(g);
            auto fw = forward(g, order, true);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "fw scarcity = " << fw << std::endl;
            std::cout << "fw scarcity time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::REVERSE_SCARCITY: {
            auto start = std::chrono::high_resolution_clock::now();
            auto order = topo_sort(g);
            auto rev = reverse(g, order, true);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "rev scarcity = " << rev << std::endl;
            std::cout << "rev scarcity time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::MARKOWITZ_SCARCITY: {
            auto start = std::chrono::high_resolution_clock::now();
            auto mu = markowitz(g, true);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "mu scarcity = " << mu << std::endl;
            std::cout << "mu scarcity time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::RELATIVE_MARKOWITZ_SCARCITY: {
            auto start = std::chrono::high_resolution_clock::now();
            auto rel = relative_markowitz(g, true);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "rel scarcity = " << rel << std::endl;
            std::cout << "rel scarcity time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::ARC_COUNT_SCARCITY: {
            auto start = std::chrono::high_resolution_clock::now();
            const auto arc_count = min_arc_count(g, true);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "arc_count scarcity = " << arc_count << std::endl;
            std::cout << "arc_count scarcity time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms"  << std::endl;
            break; }
        case app::solver::ARC_COUNT_SIMPLE_SCARCITY: {
            auto start = std::chrono::high_resolution_clock::now();
            const auto arc_count = min_arc_count_simple(g, true);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "arc_count_simple scarcity = " << arc_count << std::endl;
            std::cout << "arc_count_simple scarcity time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms"  << std::endl;
            break; }
        case app::solver::PATHCOUNT_SCARCITY: {
            auto start = std::chrono::high_resolution_clock::now();
            const auto arc_count = pathcount(g, true);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "pathcount scarcity = " << arc_count << std::endl;
            std::cout << "pathcount scarcity time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms"  << std::endl;
            break; }
        case app::solver::MCMC_SCARCITY: {
            auto start = std::chrono::high_resolution_clock::now();
            auto rel = mcmc_scarcity(g, conf.random_seed);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "mcmc scarcity = " << rel << std::endl;
            std::cout << "mcmc scarcity time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::DP: {
            auto start = std::chrono::high_resolution_clock::now();
            auto S = sources(g);
            auto T = sinks(g);
            auto dp = dp_exact_cost(g, S, T);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "opt cost = " << dp << std::endl;
            std::cout << "opt time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::MTMR: {
            auto start = std::chrono::high_resolution_clock::now();
            auto mtmr_cost = mtmr(g);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "mtmr cost = " << mtmr_cost << std::endl;
            std::cout << "mtmr time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::LMMD: {
            auto start = std::chrono::high_resolution_clock::now();
            auto lmmd_cost = lmmd(g);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "lmmd cost = " << lmmd_cost << std::endl;
            std::cout << "lmmd time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::PATHLENGTH: {
            auto start = std::chrono::high_resolution_clock::now();
            auto pathlength = pathlength_reduction(g);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "pathlength reduction cost = " << pathlength << std::endl;
            std::cout << "pathlength reduction time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::MTMR_SCARCITY: {
            auto start = std::chrono::high_resolution_clock::now();
            auto mtmr_cost = mtmr(g);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "mtmr scarcity = " << mtmr_cost << std::endl;
            std::cout << "mtmr scarcity time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::LMMD_SCARCITY: {
            auto start = std::chrono::high_resolution_clock::now();
            auto lmmd_cost = lmmd(g);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "lmmd scarcity = " << lmmd_cost << std::endl;
            std::cout << "lmmd scarcity time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::PATHLENGTH_SCARCITY: {
            auto start = std::chrono::high_resolution_clock::now();
            auto pathlength = pathlength_reduction(g, true);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "pathlength reduction scarcity = " << pathlength << std::endl;
            std::cout << "pathlength reduction scarcity time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::DIFF_MIN_COST: {
            auto start = std::chrono::high_resolution_clock::now();
            auto dmc = difference_min_cost(g);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "dmc cost = " << dmc << std::endl;
            std::cout << "dmc time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::DIFF_MIN_COST_SCARCITY: {
            auto start = std::chrono::high_resolution_clock::now();
            auto dmc = difference_min_cost(g, true);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "dmc scarcity = " << dmc << std::endl;
            std::cout << "dmc scarcity time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::ONE_STEP_ANTICIPATION: {
            auto alpha = 1;
            auto start = std::chrono::high_resolution_clock::now();
            auto osa = one_step_anticipation(g, alpha);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "osa (alpha = " << alpha << ") cost = " << osa << std::endl;
            std::cout << "osa time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::ONE_STEP_ANTICIPATION_SCARCITY: {
            auto alpha = 1;
            auto start = std::chrono::high_resolution_clock::now();
            auto osa = one_step_anticipation(g, alpha, true);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "osa (alpha = " << alpha << ") scarcity = " << osa << std::endl;
            std::cout << "osa scarcity time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        #ifdef ILP
        case app::solver::CHEN_ILP: {
            auto start = std::chrono::high_resolution_clock::now();
            auto S = sources(g);
            auto T = sinks(g);
            auto chen_ilp_cost = algs::ilp::chen_ilp(g, S, T, conf.chen_ilp_mode, conf.time_limit, conf.threads);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "Chen ILP (mode " << chenILPModeToString(conf.chen_ilp_mode) << ") cost = " << chen_ilp_cost << std::endl;
            std::cout << "Chen ILP (mode " << chenILPModeToString(conf.chen_ilp_mode) << ")  time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::YO_ILP: {
            auto start = std::chrono::high_resolution_clock::now();
            auto S = sources(g);
            auto T = sinks(g);
            auto yo_ilp_cost = algs::ilp::yo_ilp(g, S, T, conf.yo_ilp_mode, conf.time_limit, conf.threads);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "Yo ILP (mode " <<  yoILPModeToString(conf.yo_ilp_mode) << ") cost = " << yo_ilp_cost << std::endl;
            std::cout << "Yo ILP (mode " << yoILPModeToString(conf.yo_ilp_mode) << ") time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::ORDER_ILP: {
            auto start = std::chrono::high_resolution_clock::now();
            Cost preprocessing_cost = 0;
            if (conf.order_ilp_mode == algs::ilp::ORDER_PREPROCESS) {
                preprocessing_cost += g.preprocess_markowitz_one();
                std::cout << "Order ILP (mode " << orderILPModeToString(conf.order_ilp_mode) << ") preprocessing flops = " << preprocessing_cost << std::endl;
            }
            auto S = sources(g);
            auto T = sinks(g);
            auto order_ilp_cost = algs::ilp::order_ilp(g, S, T, conf.order_ilp_mode, conf.time_limit, conf.threads);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "Order ILP (mode " << orderILPModeToString(conf.order_ilp_mode) << ") cost = " <<  order_ilp_cost << std::endl;
            std::cout << "Order ILP (mode " << orderILPModeToString(conf.order_ilp_mode) << ") time = " <<  std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::CHEN_SCARCITY_ILP: {
            auto start = std::chrono::high_resolution_clock::now();
            auto S = sources(g);
            auto T = sinks(g);
            auto chen_representation = algs::ilp::chen_scarcity_ilp(g, S, T, conf.time_limit, conf.threads);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "Chen ILP Representation = " << chen_representation << std::endl;
            std::cout << "Chen ILP Representation time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        case app::solver::NEW_SCARCITY_ILP: {
            auto start = std::chrono::high_resolution_clock::now();
            auto S = sources(g);
            auto T = sinks(g);
            auto new_representation = algs::ilp::new_scarcity_ilp(g, S, T, conf.time_limit, conf.threads);
            auto stop = std::chrono::high_resolution_clock::now();
            std::cout << "New ILP Representation = " << new_representation << std::endl;
            std::cout << "New ILP Representation time = " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "ms" << std::endl;
            break; }
        #endif
    }
    return 0;
}

int main(int argc, char* argv[]) {

    app::solver::SolverConfiguration conf(argc, argv);
    if (conf.exit) return conf.status_code;

    auto edges = stupid_read_graphviz(conf.input_path);

    int mx = 0;
    for (auto [u, v] : edges) mx = std::max({mx, u, v});
    const size_t n = (mx >= 0) ? size_t(mx) + 1 : 0;

    auto g = SparseGraph(n);
    graph_from_edgelist(g, edges);

    std::cout << "n        = " << g.num_vertices() << std::endl;
    std::cout << "m        = " << g.num_edges() << std::endl;

    // rudimentary timing harness
    // gurobi runs are killed, feasible solutions may print if they are found
    if (conf.time_limit > 0) {
        std::future<int> future = std::async(work, g, conf);
        if (future.wait_for(std::chrono::seconds(conf.time_limit)) == std::future_status::timeout) {
            std::cout << "Timeout: " << conf.time_limit << " seconds." << std::endl;
            return 1;

        }
        else {
            return future.get();
        }
    }
    else {
        return work(g, conf);
    }
}
