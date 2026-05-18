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
namespace dp {

static inline u64 reach_key(u32 Wmask, uint16_t s, uint16_t t) {
    return u64(Wmask) | (u64(s) << 32) | (u64(t) << 48);
}


static bool reach_restricted_cached(const SparseGraph& g,
                                   const std::vector<int>& idx_in_U,
                                   u32 Wmask, size_t s, size_t t,
                                   std::unordered_map<u64, unsigned char>& memo) {
    if (s == t) return true;

    const auto key = reach_key(Wmask, (uint16_t)s, (uint16_t)t);
    if (auto it = memo.find(key); it != memo.end()) return it->second;

    std::vector<unsigned char> vis(g.size(), 0);
    std::vector<size_t> st;
    st.push_back(s);

    while (!st.empty()) {
        size_t u = st.back();
        st.pop_back();

        for (u32 w : g.adj[u]) {
            if (w == t) {
                memo[key] = 1;
                return true;
            }
            int id = idx_in_U[w];
            if (id >= 0 && ((Wmask >> id) & 1u) && !vis[w]) {
                vis[w] = 1;
                st.push_back(w);
            }
        }
    }

    memo[key] = 0;
    return false;
}

static Cost cost_for(const SparseGraph& g,
                     const std::vector<int>& idx_in_U,
                     const std::vector<unsigned char>& in_S_or_T,
                     u32 Wmask, size_t v,
                     std::unordered_map<u64, unsigned char>& reach_memo) {
    const size_t n = g.size();

    auto in_W = [&](size_t x) -> bool {
        int id = idx_in_U[x];
        return (id >= 0) && ((Wmask >> id) & 1u);
    };

    size_t sum_out = 0; // predecessors of v among nodes not in W
    size_t sum_inn = 0; // successors of v among nodes not in W

    for (size_t x = 0; x < n; ++x) {
        if (in_W(x)) continue; // only x not in U (=W)

        if (reach_restricted_cached(g, idx_in_U, Wmask, x, v, reach_memo)) ++sum_out;
        if (reach_restricted_cached(g, idx_in_U, Wmask, v, x, reach_memo)) ++sum_inn;
    }

    return Cost(sum_out) * Cost(sum_inn);
}

#include <cstdint>
#include <limits>
#include <unordered_map>

i64 dp_exact_cost(const SparseGraph& g,
                           const std::vector<size_t>& S,
                           const std::vector<size_t>& T) {

    const size_t N = g.num_vertices();
    // if (N > 22) return -1;

    const size_t n = g.size();

    std::vector<unsigned char> in_ST(n, 0);
    for (auto v : S) if (v < n) in_ST[v] = 1;
    for (auto v : T) if (v < n) in_ST[v] = 1;

    std::vector<size_t> U;
    U.reserve(n);
    for (size_t v = 0; v < n; ++v)
        if (!in_ST[v]) U.push_back(v);

    const size_t m = U.size();

    std::vector<int> idx_in_U(n, -1);
    for (size_t i = 0; i < m; ++i) idx_in_U[U[i]] = (int)i;

    const u32 FULL = (m == 0) ? 0u : ((1u << m) - 1u);

    auto reach_key = [](u32 Wmask, uint16_t s, uint16_t t) -> u64 {
        return u64(Wmask) | (u64(s) << 32) | (u64(t) << 48);
    };

    std::unordered_map<u64, unsigned char> reach_memo;

    auto reach = [&](auto&& self, u32 Wmask, size_t s, size_t t) -> bool {
        if (s == t) return true;
        const u64 key = reach_key(Wmask, (uint16_t)s, (uint16_t)t);
        if (auto it = reach_memo.find(key); it != reach_memo.end()) return it->second;

        std::vector<unsigned char> vis(n, 0);
        std::vector<size_t> st;
        st.push_back(s);

        while (!st.empty()) {
            size_t u = st.back();
            st.pop_back();
            for (u32 w : g.adj[u]) {
                if (w == t) return (reach_memo[key] = 1);
                int id = idx_in_U[w];
                if (id >= 0 && ((Wmask >> id) & 1u) && !vis[w]) {
                    vis[w] = 1;
                    st.push_back(w);
                }
            }
        }
        return (reach_memo[key] = 0);
    };

    auto cost = [&](u32 Wmask, size_t v_bit) -> Cost {
        auto in_W = [&](size_t x) -> bool {
            int id = idx_in_U[x];
            return id >= 0 && ((Wmask >> id) & 1u);
        };

        const size_t v = U[v_bit];
        size_t sum_out = 0;
        size_t sum_inn = 0;

        for (size_t x = 0; x < n; ++x) {
            if (in_W(x)) continue;
            if (reach(reach, Wmask, x, v)) ++sum_out;
            if (reach(reach, Wmask, v, x)) ++sum_inn;
        }
        return Cost(sum_out) * Cost(sum_inn);
    };

    const Cost INF = std::numeric_limits<Cost>::max() / 4;
    std::vector<Cost> OPT(size_t(1u << m), INF);
    OPT[0] = 0;

    // optional cost memo: cost[mask][bit]
    std::vector<Cost> cost_memo(size_t(1u << m) * (m ? m : 1),
                                std::numeric_limits<Cost>::max());

    auto get_cost = [&](u32 mask, size_t bit) -> Cost {
        Cost& slot = cost_memo[size_t(mask) * (m ? m : 1) + bit];
        if (slot != std::numeric_limits<Cost>::max()) return slot;
        slot = cost(mask, bit);
        return slot;
    };

    for (u32 mask = 1; mask <= FULL; ++mask) {
        Cost best = INF;
        for (size_t bit = 0; bit < m; ++bit) {
            if (!((mask >> bit) & 1u)) continue;
            u32 prev = mask & ~(1u << bit);
            Cost cand = OPT[prev] + get_cost(mask, bit);
            if (cand < best) best = cand;
        }
        OPT[mask] = best;
    }

    const Cost ans = OPT[FULL];
    if (ans > Cost(std::numeric_limits<i64>::max())) return -1;
    return (i64)ans;
}

} // namespace algs
} // namespace dp
