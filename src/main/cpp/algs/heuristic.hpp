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
#include <cassert>

#include "../ds/graph/graph.hpp"
using ds::graph::cut_t;
using ds::graph::Graph;
using ds::graph::SparseGraph;
using ds::graph::Node;
using ds::graph::is_in_cut;


namespace algs {
namespace heuristic {

auto markowitz(SparseGraph &g, bool scarcity = false) -> Cost {
    const size_t n = g.size();
    std::vector<unsigned char> alive(n, 1);
    Cost total = 0;
    auto min = g.num_edges();
    while (true) {
        bool found = false;
        size_t best_v = 0;
        long best_score = 0;

        for (size_t v = 0; v < n; ++v) {
            if (!alive[v]) continue;
            if (g.indeg(v) == 0 || g.outdeg(v) == 0) continue;

            const long score = g.markowitz_deg(v);
            if (!found || score < best_score || (score == best_score && g.deg(v) < g.deg(best_v))) { // use degree as tiebreaker
                found = true;
                best_v = v;
                best_score = score;
            }
        }

        if (!found) break;

        total += g.eliminate(best_v);
        alive[best_v] = 0;
        if (scarcity && g.num_edges() < min) min = g.num_edges();
    }

    return (scarcity) ? min : total;
}




/*
 *
 * RELATIVE MARKOWITZ
 *
 */

static size_t out_reach(const SparseGraph& g, size_t s,
                        const std::vector<unsigned char>& alive) {
    const size_t n = g.size();
    std::vector<unsigned char> vis(n, 0);
    std::vector<size_t> st;

    vis[s] = 1;
    st.push_back(s);

    size_t cnt = 0;
    while (!st.empty()) {
        auto u = st.back();
        st.pop_back();
        if (g.is_sink(u)) ++cnt;

        for (u32 w : g.adj[u]) {
            if (!alive[w] || vis[w]) continue;
            vis[w] = 1;
            st.push_back(w);
        }
    }
    return cnt;
}

static size_t in_reach(const SparseGraph& g, size_t s,
                       const std::vector<unsigned char>& alive) {
    const size_t n = g.size();
    std::vector<unsigned char> vis(n, 0);
    std::vector<size_t> st;

    vis[s] = 1;
    st.push_back(s);

    size_t cnt = 0;
    while (!st.empty()) {
        auto u = st.back();
        st.pop_back();
        if (g.is_source(u)) ++cnt;

        for (u32 w : g.radj[u]) {
            if (!alive[w] || vis[w]) continue;
            vis[w] = 1;
            st.push_back(w);
        }
    }
    return cnt;
}

static Cost last_elim_cost(const SparseGraph& g, size_t v,
                           const std::vector<unsigned char>& alive) {
    return Cost(in_reach(g, v, alive)) * Cost(out_reach(g, v, alive));
}

static long rel_mw(const SparseGraph& g, size_t v,
                       const std::vector<unsigned char>& alive) {
    const long mw   = (long)g.markowitz_deg(v);
    const long last = (long)last_elim_cost(g, v, alive);
    return mw - last;
}

auto relative_markowitz(SparseGraph& g, bool scarcity = false) -> Cost {
    const size_t n = g.size();
    std::vector<unsigned char> alive(n, 1);
    Cost total = 0;
    auto min = g.num_edges();
    while (true) {
        bool found = false;
        size_t best_v = 0;
        long best_score = 0;

        for (size_t v = 0; v < n; ++v) {
            if (!alive[v]) continue;
            if (g.indeg(v) == 0 || g.outdeg(v) == 0) continue;

            const long score = rel_mw(g, v, alive);
            if (!found || score < best_score|| (score == best_score && g.markowitz_deg(v) < g.markowitz_deg(best_v))) { // use markowitz degree as tiebreaker
                found = true;
                best_v = v;
                best_score = score;
            }
        }

        if (!found) break;

        total += g.eliminate(best_v);
        alive[best_v] = 0;
        if (scarcity && g.num_edges() < min) min = g.num_edges();
    }

    return (scarcity) ? min : total;
}
/*
 *
 * END OF RELATIVE
 *
 *
 */

/*
 *
 * MIN ARC COUNT (and MIN ARC COUNT SIMPLE)
 *
 */

static auto intermediates(const SparseGraph &d) -> std::set<size_t> {
    std::set<size_t> the_intermediates{};
    for (size_t v = 0; v < d.size(); ++v) {
        if (d.is_existing_internal(v)) { the_intermediates.insert(v); }
    }
    return the_intermediates;
}
/*
 * @brief for using markowitz degree as a tiebreaker
 * @return the subset of candidates achieving the minimum markowitz degree
 */
static auto argmins_markowitz(const SparseGraph &d, const std::set<size_t> &candidates) -> std::set<size_t> {
    std::set<size_t> argmins{};
    auto md_min = std::numeric_limits<size_t>::max();
    for (const auto &v : candidates) {
        const auto md_v = d.markowitz_deg(v);
        if (md_v <= md_min) {
            if (md_v < md_min) {
                argmins.clear();
                md_min = md_v;
            }
            argmins.insert(v);
        }
    }
    assert(!argmins.empty());
    return argmins;
}
/*
 * @return the subset of candidates achieving the minimum elimination edgecount delta
 */
static auto argmins_arc_count(const SparseGraph &d, const std::set<size_t> &candidates) -> std::set<size_t> {
    std::set<size_t> argmins{};
    auto ac_min = std::numeric_limits<long>::max();
    for (const auto &v : candidates) {
        const auto ac_v = d.elim_edgecount_delta(v);
        if (ac_v <= ac_min) {
            if (ac_v < ac_min) {
                argmins.clear();
                ac_min = ac_v;
            }
            argmins.insert(v);
        }
    }
    assert(!argmins.empty());
    return argmins;
}
/*
 * @return the subset of candidates achieving the minimum value of markowitz degree minus degree (as an approximation of edgecount delta)
 */
static auto argmins_arc_count_simple(const SparseGraph &d, const std::set<size_t> &candidates) -> std::set<size_t> {
    std::set<size_t> argmins{};
    auto acs_min = std::numeric_limits<long>::max();
  //std::cout << "candidates = "; for (const auto &v : &candidates) std::cout << " " << v; std::cout << std::endl;
    for (const auto &v : candidates) {
        const long acs_v = static_cast<long>(d.markowitz_deg(v)) - d.deg(v);
        if (acs_v <= acs_min) {
            if (acs_v < acs_min) {
                argmins.clear();
                acs_min = acs_v;
            }
            argmins.insert(v);
        }
    }
    assert(!argmins.empty());
    return argmins;
}

/**
 * @brief greedily chooses a vertex whose elimination minimizes the number of arcs in the resulting DAG
 * *
 * An implementation of Lowest-Fill-in-First (V_LF) from sec 3.1.2 in Naumann's thesis
 */
auto min_arc_count(SparseGraph &d, bool scarcity = false) -> Cost {
    Cost total_mults = 0;
    auto min_edgecount = d.num_edges();
    auto ints_d = intermediates(d);
    while (!ints_d.empty()) {
        const auto v_best = *argmins_markowitz(d, argmins_arc_count(d, ints_d)).begin();
        ints_d.erase(v_best);
        total_mults += d.eliminate(v_best);
        if (scarcity && d.num_edges() < min_edgecount) { min_edgecount = d.num_edges(); }
    }
    return (scarcity) ? min_edgecount : total_mults;
}

/**
 * @brief A variant of min_arc_count that ignores any pred->succ arcs that may already exist
 * *
 * Described in sec 3.1.2 in Naumann's thesis, designed to approximate the previous heuristic while staying in O(|V|^2)
 */
auto min_arc_count_simple(SparseGraph &d, bool scarcity = false) -> Cost {
    Cost total_mults = 0;
    auto min_edgecount = d.num_edges();
    auto ints_d = intermediates(d);
    while (!ints_d.empty()) {
        const auto v_best = *argmins_markowitz(d, argmins_arc_count_simple(d, ints_d)).begin();
        ints_d.erase(v_best);
        total_mults += d.eliminate(v_best);
        if (scarcity && d.num_edges() < min_edgecount) { min_edgecount = d.num_edges(); }
    }
    return (scarcity) ? min_edgecount : total_mults;
}

/*
 *
 * END MIN ARC COUNT (and MIN ARC COUNT SIMPLE)
 *
 */


/*
 *
 * PATHCOUNT
 *
 */

/**
 * NB: these values can grow exponentially in the size of d---this version uses double which should be sufficient for the purposes of the heuristic
 * @return a vector containing the number of paths through each node
 */
static auto countpaths(const SparseGraph &d) -> std::vector<double> {
    std::vector<double> pathsin(d.size(), 0), pathsout(d.size(), 0), paths(d.size(), 0);
    const auto thetopsort = topo_sort(d);
    for (const auto &v : thetopsort) {
        if (d.indeg(v) == 0) pathsin[v] = 1;
        else {
            for (const auto &u : d.in_neighbors(v)) {
                assert(pathsin[u] > 0); // consistency check
                pathsin[v] += pathsin[u];
            }
        }
    }
    for (auto const &v : thetopsort | std::views::reverse) {
        if (d.outdeg(v) == 0) pathsout[v] = 1;
        else {
            for (const auto &w : d.out_neighbors(v)) {
                assert(pathsout[w] > 0); // consistency check
                pathsout[v] += pathsout[w];
            }
        }
    }
    for (size_t v = 0; v < d.size(); ++v) {
        paths[v] = pathsin[v] * pathsout[v];
    }
    return paths;
}


/*
 * @return the subset of candidates achieving the minimum of markowitz_degree()/pathcount
 */
static auto argmins_pathcount(const SparseGraph &d, const std::set<size_t> &candidates) -> std::set<size_t> {
    std::set<size_t> argmins{};
    auto cost_min = std::numeric_limits<double>::max();
    const auto &thepathcounts = countpaths(d);
    for (const auto &v : candidates) {
        const double cost_v = static_cast<double>(d.markowitz_deg(v)) / thepathcounts[v];
        if (cost_v <= cost_min) {
            if (cost_v < cost_min) {
                argmins.clear();
                cost_min = cost_v;
            }
            argmins.insert(v);
        }
    }
    assert(!argmins.empty());
    return argmins;
}

/**
 * @brief chooses a vertex minimizing the ratio markowitz_degree(v)/{total number of paths containing v}
 * *
 * An implementation of Extended-Lowest-Markowitz-Degree-First (V_ELM) from sec 3.1.4 in Naumann's thesis
 */
auto pathcount(SparseGraph &d, bool scarcity = false) -> Cost {
    Cost total_mults = 0;
    auto min_edgecount = d.num_edges();
    auto ints_d = intermediates(d);
    while (!ints_d.empty()) {
        const auto v_best = *argmins_markowitz(d, argmins_pathcount(d, ints_d)).begin();
        ints_d.erase(v_best);
        total_mults += d.eliminate(v_best);
        if (scarcity && d.num_edges() < min_edgecount) { min_edgecount = d.num_edges(); }
    }
    return (scarcity) ? min_edgecount : total_mults;
}

/*
 *
 * END PATHCOUNT
 *
 */


/*
 *
 * NAUMANN'S TSP-BASED SIMULATED ANNEALING
 *
 */

/**
 * @brief computes the cost of applying a vertex elimination sequence to a DAG
 *
 * @param g the DAG (elims are performed on a local copy)
 * @param seq The vertex elimination sequence (i1, ..., ip)
 * @return the total cost of applying seq to g
 */
static auto seq_cost(const SparseGraph& g, const std::vector<size_t> seq) -> Cost {
    auto temp_g = g;
    Cost c = 0;
    for (const auto &v : seq) {
        if (!temp_g.is_source(v) && !temp_g.is_sink(v)) {
            c = c + temp_g.eliminate(v);
        }
    }
    return c;
}

/**
 * @brief reversal rearrangement
 * * Reverses a (uniformly) random contiguous subsequence within a vector.
 * @param seq The original sequence (i1, ..., ip)
 * @return A new sequence with a reversed subsequence
 */
static auto random_reversal(const std::vector<size_t>& seq, std::mt19937& gen) -> std::vector<size_t> {
    auto seq_new = seq;
    const size_t p = seq_new.size();
    if (p <= 1) { return seq_new; } // Nothing to reverse
    std::uniform_int_distribution<size_t> dist(0,p-1);
    const size_t idx1 = dist(gen);
    auto idx2 = idx1;
    while(idx1==idx2) { idx2 = dist(gen); }
    std::reverse(seq_new.begin() + std::min(idx1, idx2),
                 seq_new.begin() + std::max(idx1, idx2) + 1);
    return seq_new;
}

/**
 * @brief Transportation rearrangement - Performs a transport operation as defined in Naumann's paper.
 * * This implementation is not uniform over all possible output permutations
 * (small sequences with more insertion points have their likelihood divided
 * over many more possible insertion points, but is almost definitely the
 * version that naumann used (adapted from "Numerical Recipes"):
 * A valid block is chosen first (uniformly at random),
 * then an insertion point (one that does not abut either end of the sequence)
 * is chosen from among all valid insertion points.
 *
 * @param seq The original elimination sequence.
 * @return A new vector with a subsequence transported.
 */
static auto random_transportation(const std::vector<size_t>& seq, std::mt19937& gen) -> std::vector<size_t> {
    auto seq_new = seq;
    const size_t p = seq_new.size();
    if (p < 3) return seq_new;

    // choose random subsequence (block) to be transported, delimited by the "slots" on either side.
    // there must be a slot between two other elements into which to transport the block
    //   0     1     2     3     4     5    6=p-1 7=p
    //[  |  a  |  b  |  c  |  d |  e  |  f  |  g  |  ]
    //the while condition enforces valid target slots:
    //[  |  a  |  b  |  c  |  d |  e  |  f  |  g  |  ]
    //   x     ^     ^     ^     ^     ^     ^     x
    size_t bl, br;
    std::uniform_int_distribution<size_t> dist_subseq(0, p);
    do {
        bl = dist_subseq(gen);
        br = dist_subseq(gen);
        if (br < bl) std::swap(bl, br);
    } while (bl == br || (bl <= 1 && br >= p - 1)); // otherwise there is no valid target location

    // compute the number of valid insertion points, and choose from among them uniformly at random
    const size_t left_slots = (bl <= 1) ? 0 : (bl - 1);
    const size_t right_slots = (br >= p - 1) ? 0 : (p - 1 - br);
    std::uniform_int_distribution<size_t> dist_insert(1, left_slots + right_slots);
    const size_t insert = dist_insert(gen);

    // compute the insertion index and perform the rotation
    const size_t ii = (insert<= left_slots) ? insert : br + (insert - left_slots);
    if (ii < bl) { // transport to the left
        std::rotate(seq_new.begin() + ii, seq_new.begin() + bl, seq_new.begin() + br);
    } else { // transport to the right
        std::rotate(seq_new.begin() + bl, seq_new.begin() + br, seq_new.begin() + ii);
    }
    return seq_new;
}

/**
 * @brief choose between reverse and transport operations uniformly at random
 * NOTE: the paper says that we should "randomly change the elimination sequence
 * using the two rearrangements suggested above", but does not specify
 * explicitly from what distribution.
 * We implement what's done in the "Numerical Recipes" reference,
 * which is to choose from among the two types of rearrangement with equal probability.
 *
 * @param seq The original sequence (i1, ..., ip)
 * @return A new sequence guaranteed to be different from seq
 */
static auto random_rearrange(const std::vector<size_t>& seq, std::mt19937& gen) -> std::vector<size_t> {
    std::uniform_int_distribution<> coin(0, 1);
    return (coin(gen) == 0) ? random_reversal(seq, gen) : random_transportation(seq, gen);
}
static auto METROP(const long &delta, const double &t, std::mt19937& gen) -> bool {
    if (delta <= 0) { return true; }
    static std::uniform_real_distribution<double> dist(0.0, 1.0);
    const auto acceptance_probability = std::exp(-delta/t);
 // std::cout << "acceptance_probability = " << acceptance_probability << "....";
    const auto roll = dist(gen);
    return roll < acceptance_probability;
}

/**
 * @brief Simulated Annealing for min ops vertex elim, based on an algorithm for TSP
 * Naumann's algorithm is based on the TSP algorithm from
 * [20] W. Press, A. Teukolsky, W. Vetterling, and B. Flannery,
 * Numerical Recipes in C, Cambridge University Press, Cambridge, UK, 1992,
 * which we use as our reference.
 *
 * @param seq The original sequence (i1, ..., ip)
 * @return A new sequence guaranteed to be different from seq
 */
auto naumann_sa(const SparseGraph& g, const int random_seed, bool scarcity = false) -> Cost {
    const auto FM = topo_sort(g);
    const Cost FMcost = seq_cost(g,FM);
    const std::vector<size_t> RM(FM.rbegin(), FM.rend());
    const Cost RMcost = seq_cost(g,RM);
    std::mt19937 gen(random_seed);
    auto c = std::max(RMcost,FMcost); // the algorithm specifically calls for starting at a higher-cost permutation
    auto min = c;
    auto cprev = c;
    auto ES = (RMcost > FMcost) ? RM : FM;
    auto ESmin = ES;
    const auto logc = std::log(c);
    auto t = c/logc;
    const auto p = g.num_internal_vertices();
    const auto ol = static_cast<size_t>(
        std::lround(p*(2*std::atan(1.0) - std::atan(p/30.0 - 1)))
    );
    const auto il = static_cast<size_t>(
        std::lround(p*(2*atan(1.0) - atan(p/100.0)) + 50.0)
    );
    assert(ol > 0 && il > 0);
    size_t olc = 0;
    while (olc < ol) {
        size_t accepted = 0;
        size_t zeros = 0;
        olc++;
        for (size_t ilc = 0; ilc < il; ++ilc) {
            const auto EST = random_rearrange(ES, gen);
            c = seq_cost(g,EST); // the paper says c = seq_cost(g,ES) here, but that is a bug
            if (c==cprev) { zeros++; }
            if (METROP(static_cast<long>(c)-static_cast<long>(cprev),t, gen)) {
                ES = EST;
                accepted++;
                cprev = c;
            }
            if (c<min) {
                min = c;
                ESmin = ES;
            }
        }
        if (accepted==zeros || accepted==0) break;
        t = c/(olc*logc);
    }
    return min;
}

/*
 *
 * END OF NAUMANN'S TSP-BASED SIMULATED ANNEALING
 *
 *
 */



/*
 *
 * MARKOV CHAIN MONTE-CARLO SCARCITY
 *
|G| denotes the number of edges in G,
G-v denotes the DAG obtained by eliminating an intermediate v,
G+u denotes the DAG obtained by backtracking (undoing the most recent vertex elimination u)
1   Repeat the following some number (5, say) of times:
2       initialize G = the original computational graph, δu = 0
3       For some number of steps (10*|V|, say):
4           compute δj for all transitions j: δv=|G-v|-|G| for every intermediate v, and δu=|G+u|-|G| if there is a previous vertex elimination u to undo
5           If there is any transition j such that δj<0:
6               choose a transition from among those j such that δj<0 (exclusively), with probability proportional to EXP(-δj)
7           Otherwise:
8               choose any transition j, with probability proportional to EXP(-(δj+1))
9           perform the chosen transition, i.e., set G=G-v or backtrack (either G=G+u, or stay in place if there is no such u)
10 Return a (partial) vertex elimination sequence realizing the minimum |G| achieved at any step in any run
 */

static auto mcmc_choose_transition(const SparseGraph& g,const long& delta_u, std::mt19937& rng) -> size_t {
    const auto n = g.size();
    std::vector<long> deltas(n+1);        // delta in edge count for each possible elimination (as well as undoing the most recent elimination)
    std::vector<double> proportions(n+1); // (non-normalized "probabilities")
    // calculate the edgecount delta associated with eliminating each intermediate
    auto min_delta = delta_u;
    for (size_t v = 0; v < n; ++v) {
        if (g.indeg(v) == 0 || g.outdeg(v) == 0) continue;
        deltas[v] = -(g.indeg(v)+g.outdeg(v)); // first count the number of new (non-absorption) arcs created
        for (const auto& pred : g.radj[v]) {
            for (const auto& succ : g.adj[v]) {
                if (!g.is_adj(pred,succ)) deltas[v]++;
            }
        }
        if (deltas[v] < min_delta) min_delta = deltas[v];
    }
    deltas[n] = delta_u;
    if (min_delta < 0) {
        // choose a transition from among those j such that δj<0 (exclusively), with probability proportional to EXP(-δj)
        std::transform(deltas.begin(), deltas.end(), proportions.begin(),
                       [](long delta) { return delta <= -1 ? std::exp(-delta) : 0.0; });
    } else {
        // choose any transition j, with probability proportional to EXP(-(δj+1))
        std::transform(deltas.begin(), deltas.end(), proportions.begin(),
                       [](long delta) { return std::exp(-(delta+1)); });
    }
    // remove all probability mass from all transitions that don't represent valid eliminations
    for (size_t v = 0; v < n; ++v) {
        if (g.indeg(v) == 0 || g.outdeg(v) == 0) proportions[v] = 0;
    }
    std::discrete_distribution<unsigned int> dist(proportions.begin(), proportions.end());
    return dist(rng);
}

static auto mcmc_walk(const SparseGraph& g_orig, const size_t& max_steps, std::mt19937& rng) -> Cost {
    struct FillArc {
        const size_t src;
        const size_t tgt;
        FillArc(const size_t &asrc, const size_t &atgt) : src(asrc), tgt(atgt) {}
    };
    struct Elim_Record {
        size_t v;
        std::vector<size_t> preds;
        std::vector<size_t> succs;
        std::vector<FillArc> fillin;
    };
    auto D = g_orig;
    std::vector<Elim_Record> elim_records;
    auto minimum_edge_count = D.num_edges();
    std::vector<size_t> elims_best{};
    for (size_t step_num = 0; step_num < max_steps; step_num++) {
        const auto delta_undo = (!elim_records.empty()) ?   elim_records.back().preds.size()
                                                          + elim_records.back().succs.size()
                                                          - elim_records.back().fillin.size()
                                                       : 0;
        const auto v = mcmc_choose_transition(D,delta_undo, rng);
        if (v < D.size()) { // (make a record of the impacts of elimination, then) eliminate the vertex
            auto &er = elim_records.emplace_back();
            er.v = v;
            er.preds.assign(D.in_neighbors(v).begin(), D.in_neighbors(v).end());
            er.succs.assign(D.out_neighbors(v).begin(), D.out_neighbors(v).end());
            for (const auto &pred : D.in_neighbors(v)) {
                for (const auto &succ : D.out_neighbors(v)) {
                    if (!D.is_adj(pred, succ)) {
                        er.fillin.emplace_back(pred, succ);
                    }
                }
            }
            D.eliminate(v);
        }
        else { // backtrack
            if (!elim_records.empty()) { // undo the most recent elimination
                for (const auto &fill_arc : elim_records.back().fillin) { D.remove_edge(fill_arc.src, fill_arc.tgt); }
                for (const auto &pred : elim_records.back().preds) { D.add_edge(pred,elim_records.back().v); }
                for (const auto &succ : elim_records.back().succs) { D.add_edge(elim_records.back().v,succ); }
                elim_records.pop_back();
            }
        }

        if (D.num_edges() < minimum_edge_count) {
            minimum_edge_count = D.num_edges();
            elims_best.clear();
            elims_best.reserve(elim_records.size());
            for (const auto &er : elim_records) { elims_best.push_back(er.v); }
        }
    }
    // certify that minimum_edge_count is achievable
    auto g_certify = g_orig;
    for (const auto& v : elims_best) {
        g_certify.eliminate(v);
    }
    assert(g_certify.num_edges()==minimum_edge_count);
    return minimum_edge_count;
}

auto mcmc_scarcity(const SparseGraph& g, const int random_seed, bool scarcity = true,
                   const size_t num_runs=5, const size_t step_count_multiplier = 50) -> Cost {
    auto min_edgecount_seen = g.num_edges();
    std::mt19937 rng(random_seed);
    for (size_t run_num = 1; run_num <= num_runs; run_num++) {
        min_edgecount_seen = std::min(min_edgecount_seen,mcmc_walk(g,step_count_multiplier*g.num_edges(), rng));
    }
    return min_edgecount_seen;
}
/*
 *
 * END OF MARKOV CHAIN MONTE-CARLO SCARCITY
 *
 *
 */


/// Forward heuristic, assuming graph is already topologically sorted
auto forward(Graph auto &g, std::vector<size_t> &order, bool scarcity = false) -> Cost {
    auto cost = Cost{0};
    auto min = g.num_edges();

    const auto n = g.size();

    for (auto v : order) {
        if (g.indeg(v) == 0 || g.outdeg(v) == 0)
            continue;

        cost += g.eliminate(v);
        if (scarcity && g.num_edges() < min) min = g.num_edges();
    }

    return (scarcity) ? min : cost;
}

auto reverse(Graph auto &g, std::vector<size_t> &order, bool scarcity = false) -> Cost {
    auto cost = Cost{0};
    auto min = g.num_edges();

    const auto n = g.size();

    for (auto v : order | std::views::reverse) {
        if (g.indeg(v) == 0 || g.outdeg(v) == 0)
            continue;

        cost += g.eliminate(v);
        if (scarcity && g.num_edges() < min) min = g.num_edges();
    }

    return (scarcity) ? min : cost;
}

/// middleOut heuristic, assuming graph is already topologically sorted
auto middleOut(Graph auto &g, std::vector<size_t> &order, bool scarcity = false) -> Cost {
          std::vector<bool> in_sep = g.min_sep_undir();
          std::vector<bool> in_left = g.find_left_comp(in_sep);

          auto cost = Cost{0};
          auto min = g.num_edges();

          const auto n = g.size();

          //elim left in reverse
          for (auto v : order | std::views::reverse) {
              if (g.indeg(v) == 0 || g.outdeg(v) == 0)
                  continue;
              if (in_left[v]) {
                  cost += g.eliminate(v);
                  if (scarcity && g.num_edges() < min) min = g.num_edges();
              }
          }

          //elim non-separator non-left in topo
          for (auto v : order) {
              if (g.indeg(v) == 0 || g.outdeg(v) == 0)
                  continue;
              if (!in_left[v] && !in_sep[v]) {
                  cost += g.eliminate(v);
                  if (scarcity && g.num_edges() < min) min = g.num_edges();
              }
          }

          //elim non-separator non-left in topo
          for (auto v : order) {
              if (g.indeg(v) == 0 || g.outdeg(v) == 0)
                  continue;
              if (in_sep[v]) {
                  cost += g.eliminate(v);
                  if (scarcity && g.num_edges() < min) min = g.num_edges();
              }
          }

          return (scarcity) ? min : cost;
}

/*
* Greedy Maximum Total Mark Reduction
* The total Markowitz degree is the sum of Markowitz degrees.
* This heuristic greedily eliminates the vertex which produces lowest total Markowitz degree
* in the resulting graph. Markowitz degree is used as a tiebreaker.
*/

auto mtmr_score(const SparseGraph& g, size_t v,
                       const std::vector<unsigned char>& alive) {

    // returns total Markowitz degree of the DAG resulting from eliminating v

    auto score = g.total_mark() - g.markowitz_deg(v);
    for (u32 u : g.radj[v]) {
        int change = -1;
        for (u32 w: g.adj[v]) {
            if (!g.is_adj(u, w)) change++;
        }
        score += (g.indeg(u)*change);
    }

    for (u32 u : g.adj[v]) {
        int change = -1;
        for (u32 w: g.radj[v]) {
            if (!g.is_adj(w, u)) change++;
        }
        score += (g.outdeg(u)*change);
    }
    return score;
}

auto mtmr(Graph auto &g, bool scarcity = false) -> Cost {
    const auto n = g.size();
    Cost cost = 0;
    auto min = g.num_edges();
    std::vector<unsigned char> alive(n, 1);
    while (true) {
        bool found = false;
        size_t best_v = 0;
        long best_score = 0;

        for (size_t v = 0; v < n; ++v) {
            if (!alive[v]) continue;
            if (g.indeg(v) == 0 || g.outdeg(v) == 0) continue;

            const long score = mtmr_score(g, v, alive);
            if (!found || score < best_score || (score == best_score && g.markowitz_deg(v) < g.markowitz_deg(best_v))) {
                found = true;
                best_v = v;
                best_score = score;
            }
        }

        if (!found) break;

        cost += g.eliminate(best_v);
        alive[best_v] = 0;
        if (scarcity && g.num_edges() < min) min = g.num_edges();
    }

    return (scarcity) ? min : cost;
}

/*
* Lowest Mark Minimal Damage
* The damage d(j) of eliminating j is total-mark(G/j) - (total-mark(G) - mark(j)).
* This heuristic greedily chooses the vertex with smallest mark(j) + d(j).
*/
auto lmmd(Graph auto &g, bool scarcity = false) -> Cost {
    const auto n = g.size();
    Cost cost = 0;
    auto min = g.num_edges();
    std::vector<unsigned char> alive(n, 1);
    while (true) {
        bool found = false;
        size_t best_v = 0;
        long best_score = 0;

        for (size_t v = 0; v < n; ++v) {
            if (!alive[v]) continue;
            if (g.indeg(v) == 0 || g.outdeg(v) == 0) continue;

            const long score = 2*g.markowitz_deg(v) + mtmr_score(g, v, alive) - g.total_mark();
            if (!found || score < best_score || (score == best_score && g.markowitz_deg(v) < g.markowitz_deg(best_v))) {    // uses markowitz degree as tiebreaker
                found = true;
                best_v = v;
                best_score = score;
            }
        }

        if (!found) break;

        cost += g.eliminate(best_v);
        alive[best_v] = 0;
        if (scarcity && g.num_edges() < min) min = g.num_edges();
    }

    return (scarcity) ? min : cost;
}

/*
* pathlength reduction
* Greedily minimize total pathlength in the dag.
*/

// somewhat different than traditional total pathlength. See 9.2 of G&W.
auto total_pathlength(Graph auto &g) -> long {
    auto order = topo_sort(g);
    std::vector<size_t> num_paths(g.size(), 0);
    std::vector<size_t> total_len(g.size(), 0);
    long total = 0;

    for (auto v : order) {
        for (auto u : g.radj[v]) {
            if (g.is_source(u)) {
                num_paths[v]++;
                total_len[v]++;
            }
            else {
                num_paths[v] += num_paths[u];
                total_len[v] += num_paths[u] + total_len[u];
            }
        }
        if (g.is_sink(v)) total += total_len[v];
    }
    return total;
}
auto pathlength_reduction(Graph auto &g, bool scarcity = false) -> Cost {
    const auto n = g.size();
    Cost cost = 0;
    auto min = g.num_edges();
    std::vector<unsigned char> alive(n, 1);
    while (true) {
        bool found = false;
        size_t best_v = 0;
        long best_score = 0;

        for (size_t v = 0; v < n; ++v) {
            if (!alive[v]) continue;
            if (g.indeg(v) == 0 || g.outdeg(v) == 0) continue;

            auto g1 = g;
            g1.eliminate(v);
            const long score = total_pathlength(g1);
            if (!found || score < best_score || (score == best_score && g.markowitz_deg(v) < g.markowitz_deg(best_v))) {    // uses markowitz degree as tiebreaker
                found = true;
                best_v = v;
                best_score = score;
            }
        }

        if (!found) break;

        cost += g.eliminate(best_v);
        alive[best_v] = 0;
        if (scarcity && g.num_edges() < min) min = g.num_edges();
    }

    return (scarcity) ? min : cost;
}


/*
    Difference to minimum elimination cost
    Greedy by markowitz - min cost
*/
auto difference_min_cost(SparseGraph &g, bool scarcity = false) -> Cost {
    // greedy markowitz - min_markowitz heuristic
    // running time : ~n.k.O(dinic) with k biggest cut
    auto cost = Cost{0};
    const auto n = g.size();
    auto min_edges = g.num_edges();

    std::vector<std::pair<cut_t, cut_t>> cuts(n);
    auto sgt = g.get_flow_graph();
    auto layers = sgt.get_layers();

    auto mini = -1;
    auto mini_cost = n*n;
    auto c = 0;
    auto num_internal = 0;
    for(auto i=0;i<n; i++){
        if(g.is_existing_internal(i)){
            num_internal++;
            cuts[i] = sgt.dinic_cut_left_and_right(i, layers);
            c = g.markowitz_deg(i) - cuts[i].first.first * cuts[i].second.first;
            if(c<mini_cost || (c == mini_cost && g.markowitz_deg(i) < g.markowitz_deg(mini))){  // use Markowitz degree as tiebreaker
                c=mini_cost;
                mini = i;
            }
        }
    }
    auto old_mini = mini;
    for(auto i=0; i<num_internal; i++){
        cost += g.eliminate(mini);
        if (scarcity && g.num_edges() < min_edges) min_edges = g.num_edges();
        sgt.eliminate(2*mini+2);
        sgt.eliminate(2*mini+3);
        old_mini = mini;
        mini = -1;
        mini_cost = n*n;
        c = 0;

        for(auto j=0; j<n; j++){
            if(g.is_existing_internal(j)){
                if(is_in_cut(old_mini, cuts[j].first.second)){
                    cuts[j].first = sgt.dinic_min_cut(0, 2*j+2, layers);
                }
                if(is_in_cut(old_mini, cuts[j].second.second)){
                    cuts[j].second = sgt.dinic_min_cut(2*j+3, 1, layers);
                }
                c = g.markowitz_deg(j) - cuts[j].first.first * cuts[j].second.first;
                if(c<mini_cost || (c == mini_cost && g.markowitz_deg(j) < g.markowitz_deg(mini))){ // use markowitz degree as tiebreaker
                    c=mini_cost;
                    mini = j;
                }
            }
        }
    }
    return (scarcity) ? min_edges : cost;
}
//End of Difference to minimum elimination cost

/*
    one step anticipation
    Greedy alpha(markowitz(u) - min cost(u)) + sum(v!=u)(min cost(v) in D_u - min cost(v) in D)
*/
auto oneStepAux(size_t n, SparseGraph &sgt, std::vector<size_t> &layers, 
                std::vector<std::pair<cut_t, cut_t>> &cuts, std::vector<bool> &exist, size_t u){
    auto step = 0;
    auto sgut = sgt.copy(); sgut.eliminate(2*u+2); sgut.eliminate(2*u+3);
    for(auto v=0; v<n; v++){
        if(exist[v] && v!=u){
            bool in1 = is_in_cut(u, cuts[v].first.second);
            bool in2 = is_in_cut(u, cuts[v].second.second);
            if(!in1 && in2){
                step += cuts[v].first.first * (sgut.dinic_max_flow(2*v+3, 1, layers) - cuts[v].second.first);
            }else if(in1 && !in2){
                step += (sgut.dinic_max_flow(0, 2*v+2, layers) - cuts[v].first.first) * cuts[v].second.first;
            }
        }
    }
    return step;
}

auto one_step_anticipation(SparseGraph &g, float alpha=1, bool scarcity=false) -> Cost {
    // greedy for u: alpha.(markowitz(u)-min_markowitz(u)) Sum(v!=u)(min_markowitz_u(v)-min_markowitz(v)) heuristic
    // running time : O(n.k²m) ?
    auto cost = Cost{0};
    const auto n = g.size();
    auto min_edges = g.num_edges();

    std::vector<std::pair<cut_t, cut_t>> cuts(n);
    std::vector<bool> exist = std::vector<bool>(n, true);
    auto sgt = g.get_flow_graph();
    auto layers = sgt.get_layers();

    auto mini = -1;
    auto mini_cost = std::numeric_limits<u32>::max();
    auto c = 0;
    auto num_internal = 0;

    for(auto i=0;i<n; i++){
        if(g.is_existing_internal(i)){
            num_internal++;
            cuts[i] = sgt.dinic_cut_left_and_right(i, layers);
        }else{
            exist[i] = false;
        }
    }
    for(auto i=0;i<n; i++){
        if(exist[i]){
            c = alpha*(g.markowitz_deg(i) - cuts[i].first.first * cuts[i].second.first) + oneStepAux(n, sgt, layers, cuts, exist, i);
            if(c<mini_cost || (c == mini_cost && g.markowitz_deg(i) < g.markowitz_deg(mini))){
                c=mini_cost;
                mini = i;
            }
        }
    }
    auto old_mini = mini;
    for(auto i=0; i<num_internal; i++){
        //std::cout << i << " " << mini << "\n";
        cost += g.eliminate(mini);
        if (scarcity && g.num_edges() < min_edges) min_edges = g.num_edges();
        exist[mini] = false;

        sgt.eliminate(2*mini+2);
        sgt.eliminate(2*mini+3);
        old_mini = mini;
        mini = -1;
        mini_cost = std::numeric_limits<u32>::max();
        c = 0;

        for(auto j=0; j<n; j++){
            if(exist[j]){
                if(is_in_cut(old_mini, cuts[j].first.second)){
                    cuts[j].first = sgt.dinic_min_cut(0, 2*j+2, layers);
                }
                if(is_in_cut(old_mini, cuts[j].second.second)){
                    cuts[j].second = sgt.dinic_min_cut(2*j+3, 1, layers);
                }
            }
        }
        for(auto j=0; j<n; j++){
            if(exist[j]){
                c = alpha*(g.markowitz_deg(j) - cuts[j].first.first * cuts[j].second.first) + oneStepAux(n, sgt, layers, cuts, exist, j);
                if(c<mini_cost || (c == mini_cost && g.markowitz_deg(j) < g.markowitz_deg(mini))){  // use Markowitz deg as tiebreaker
                    c=mini_cost;
                    mini = j;
                }
            }
        }
    }
    return (scarcity) ? min_edges : cost;
}
// End of one step anticipation

} // namespace heuristic
} // namespace algs
