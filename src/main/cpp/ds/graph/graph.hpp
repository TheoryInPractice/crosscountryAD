#pragma once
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
#include <fstream>

#include "../../util/type.cpp"
// #include "../../util/log.hpp"
using std::views::iota;

namespace ds {
namespace graph {

#ifndef FAST
template <typename... T>
void logging(std::format_string<T...> fmt, T &&...args) {
    std::println(std::cerr, fmt, std::forward<T>(args)...);
}
#else
#define logging(...) (void)0;
#endif


using cut_t = std::pair<u32, std::vector<bool>>;
const u32 INF = std::numeric_limits<u32>::max();

enum SsspMode {
    FORWARD,
    REVERSE
};


struct Dinic {
    struct Edge {
        size_t to;
        size_t rev;
        u32 cap;
    };

    size_t n;
    std::vector<std::vector<Edge>> adj;
    std::vector<size_t> level, ptr, layers;
    size_t s,t;

    Dinic(size_t n) : n(n), adj(n), level(n), ptr(n), layers(n) {}

     void add_edge(size_t u, size_t v, u32 cap) {
        Edge a = {v, (size_t)adj[v].size(), cap};
        Edge b = {u, (size_t)adj[u].size(), 0};
        adj[u].push_back(a);
        adj[v].push_back(b);
    }

    bool bfs() {
        fill(level.begin(), level.end(), -1);
        std::queue<size_t> q;
        q.push(s);
        level[s] = 0;
        while (!q.empty()) {
            size_t u = q.front(); q.pop();
            for (auto &e : adj[u]) {
                if (e.cap > 0 && level[e.to] == -1 && layers[e.to]<=layers[t]) {
                    level[e.to] = level[u] + 1;
                    q.push(e.to);
                }
            }
        }
        return level[t] != -1;
    }

    u32 dfs(size_t u, u32 pushed) {
        if (pushed == 0) return 0;
        if (u == t) return pushed;
        for (size_t &cid = ptr[u]; cid < adj[u].size(); cid++) {
            Edge &e = adj[u][cid];
            if (e.cap > 0 && level[e.to] == level[u] + 1) {
                u32 tr = dfs(e.to, std::min(pushed, e.cap));
                if (tr == 0) continue;
                e.cap -= tr;
                adj[e.to][e.rev].cap += tr;
                return tr;
            }
        }
        return 0;
    }

    u32 max_flow(size_t source, size_t sink, std::vector<size_t> &l) {
        layers = l;
        s = source;
        t = sink;
        auto flow = 0;
        while (bfs()) {
            fill(ptr.begin(), ptr.end(), 0);
            while (auto pushed = dfs(s, INF)) {
                flow += pushed;
            }
        }
        return flow;
    }

    std::vector<bool> reachable() {
        std::vector<bool> vis(n, false);
        std::queue<size_t> q;

        q.push(s);
        vis[s] = true;

        while (!q.empty()) {
            size_t u = q.front(); q.pop();
            for (auto &e : adj[u]) {
                if (e.cap > 0 && !vis[e.to]) {
                    vis[e.to] = true;
                    q.push(e.to);
                }
            }
        }

        return vis;
    }

    cut_t min_cut(size_t source, size_t sink, std::vector<size_t> &l){
        std::pair<u32, std::vector<bool>> res;
        auto k = max_flow(source, sink, l);
        res.first = k;
        res.second = reachable();
        return res;
    }   
};


bool is_in_cut(size_t u, std::vector<bool> &reachable){
    return reachable[2*u +2] && !reachable[2*u +3];
}

struct SparseGraph {
    std::vector<std::vector<u32>> adj;
    std::vector<std::vector<u32>> radj;

    explicit SparseGraph(size_t n) : adj(n), radj(n) {}


    auto size() const -> size_t {
        return adj.size();
    }

    auto num_vertices() const -> size_t {
        size_t cnt = 0;
        for (size_t v = 0; v < adj.size(); ++v) {
            if (!adj[v].empty() || !radj[v].empty())
                ++cnt;
        }
        return cnt;
    }

    auto num_internal_vertices() const -> size_t {
        size_t cnt = 0;
        for (size_t v = 0; v < adj.size(); ++v) {
            if (!adj[v].empty() && !radj[v].empty())
                ++cnt;
        }
        return cnt;
    }

    auto num_edges() const -> size_t {
        size_t m = 0;
        for (auto const& out : adj) m += out.size();
        return m;
    }

    auto num_internal_edges() const -> size_t {
        size_t m = 0;
        for (size_t v = 0; v < adj.size(); ++v) {
            if (!is_source(v)) m += outdeg(v);
            else {
                for (auto const& u : adj[v]) {
                    if (!is_sink(u)) m += 1;
                }
            }
        }
        return m;
    }

    void add_edge(size_t u, size_t v) {
        adj[u].push_back(v);
        radj[v].push_back(u);
    }

    void remove_edge(const size_t &u, const size_t &v) {
        std::erase(adj[u], v);
        std::erase(radj[v], u);
    }

    auto indeg(size_t u) const -> size_t {
        return radj[u].size();
    }

    auto outdeg(size_t u) const -> size_t {
        return adj[u].size();
    }

    auto deg(size_t u) const -> size_t {
        return indeg(u) + outdeg(u);
    }

    auto is_source(size_t u) const -> bool {
        return !indeg(u) && outdeg(u);
    }

    auto is_sink(size_t u) const -> bool {
        return indeg(u) && !outdeg(u);
    }

    auto is_existing_internal(size_t u) const -> bool{
        return !adj[u].empty() && !radj[u].empty();
    }

    auto markowitz_deg(size_t u) const -> size_t {
        return indeg(u) * outdeg(u);
    }

    auto total_mark() const -> size_t {
        size_t total = 0;
        for (size_t v = 0; v < size(); v++) {
            total += markowitz_deg(v);
        }
        return total;
    }

    auto is_adj(size_t u, size_t v) const -> bool {
        return std::find(adj[u].begin(), adj[u].end(), v) != adj[u].end();
    }

    auto in_neighbors(size_t u) const -> const std::vector<u32>& {
        return radj[u];
    }

    auto out_neighbors(size_t u) const -> const std::vector<u32>& {
        return adj[u];
    }

    auto sssp(size_t u, SsspMode mode = FORWARD) const -> std::vector<int> {
        std::vector<int> distances(size(), -1);
        distances[u] = 0;
        std::queue<size_t> q;
        q.push(u);
        while (!q.empty()) {
            size_t v = q.front();
            q.pop();
            for (const auto& w : ((mode == FORWARD) ? adj[v] : radj[v])) {
                if (distances[w] == -1) {
                    distances[w] = distances[v] + 1;
                    q.push(w);
                }
            }
        }
        return distances;
    }

    /**
     * @return the amount of fill (non-absorbed newly-created arcs) that would be generated by eliminating v
     */
    auto elim_fill_amount(const size_t &v) const -> size_t {
        size_t fill = 0;
        for (const auto &pred : in_neighbors(v)) {
            for (const auto &succ : out_neighbors(v)) {
                if (!is_adj(pred, succ)) {
                    fill++;
                }
            }
        }
        return fill;
    }

    /**
     * @return the total edgecount delta that would result from eliminating v
     */
    auto elim_edgecount_delta(const size_t &v) const -> long {
        return static_cast<long>(elim_fill_amount(v)) - (indeg(v) + outdeg(v));
    }

    auto eliminate(size_t v) -> Cost {
        const auto cost = Cost(markowitz_deg(v));
        logging("Eliminating vertex {} of cost {} * {} = {}",v, indeg(v), outdeg(v), cost);

        auto fixup = [&](std::vector<u32> &adj) -> void {
            std::ranges::sort(adj);
            std::optional<u32> prev = std::nullopt;
            std::erase_if(adj, [&](u32 n) -> bool {
                if (n == v || std::make_optional(n) == prev) {
                    return true;
                }
                prev = {n};
                return false;
            });
        };

        for (size_t u_in : radj[v]) {
            for (size_t u_out : adj[v]) {
                adj[u_in].push_back(u_out);
                radj[u_out].push_back(u_in);
            }
            fixup(adj[u_in]);
        }

        for (size_t u_out : adj[v]) {
            fixup(radj[u_out]);
        }

        adj[v].clear();
        radj[v].clear();

        return cost;
    }

    SparseGraph get_flow_graph() const {
        //build and return graph to be used for finding minimum vertex cuts.
        SparseGraph flow_graph(2*size() + 2);

        // vertex 0 is global source
        // vertex 1 is global sink
        // vertex i mapped to 2*i + 2 (u_in) and 2*i + 3 (u_out)


        for (size_t u = 0; u < size(); u++) {
            flow_graph.add_edge(2*u + 2, 2*u + 3); // add edge from u_in to u_out
            for (size_t v : adj[u]) {
                flow_graph.add_edge(2*u + 3, 2*v + 2); // add edge from u_out to v_in
            }
            if (!adj[u].empty() && radj[u].empty()) {flow_graph.add_edge(0, 2*u + 2);} // u is a source
            if (adj[u].empty() && !radj[u].empty()) {flow_graph.add_edge(2*u + 3, 1);} // u is a sink
        }
        return flow_graph;
    }

    bool ek_bfs(size_t s, size_t t, std::vector<std::vector<u32>>& cap, std::vector<u32>& parent) const {

        fill(parent.begin(), parent.end(), INF);
        std::queue<u32> q;
        q.push(s);
        while (!q.empty()) {
            auto u = q.front();
            q.pop();
            for (auto v : adj[u]) {
                if (parent[v] == INF && cap[u][v] > 0) {
                    parent[v] = u;
                    if (v == t) return true;
                    q.push(v);
                }
            }
            for (auto v : radj[u]) { // explore back edges in residual graph
                if (parent[v] == INF && cap[u][v] > 0) {
                    parent[v] = u;
                    if (v == t) return true;
                    q.push(v);
                }
            }
        }
        return false;
    }

    // it is the user's responsibility to provide an appropriately defined capacity for every edge and reverse edge
    // using n^2 capacity maps for now
    u32 max_flow(size_t s, size_t t, std::vector<std::vector<u32>> cap) const {

        u32 flow = 0;
        std::vector<u32> parent(size());
        while (ek_bfs(s, t, cap, parent)) { // while an augmenting path exists
            u32 df = INF;
            size_t v = t;
            while (v != s) { // compute change in flow
                size_t u = parent[v];
                df = std::min(df, cap[u][v]);
                v = u;
            }
            v = t;
            while (v != s) { // update capacities
                size_t u = parent[v];
                cap[u][v] -= df;
                cap[v][u] += df;
                v = u;
            }
            flow += df;
        }
        return flow;
    }


    // returns the minimum edge cut, cut[u][v] is true if edge (u,v) in cut, false otherwise
    // finds the maximum flow (exactly same as max_flow), and then returns the cut edges
    // the cut edges are those crossing from reachable from s to not reachable from s given cap
    std::vector<std::vector<bool>> min_cut(size_t s, size_t t, std::vector<std::vector<u32>> cap) const {
        std::vector<std::vector<bool>> cut(size(), std::vector<bool>(size(), 0));
        std::vector<u32> parent(size());
        while (ek_bfs(s, t, cap, parent)) { // while an augmenting path exists
            u32 df = INF;
            size_t v = t;
            while (v != s) { // compute change in flow
                size_t u = parent[v];
                df = std::min(df, cap[u][v]);
                v = u;
            }
            v = t;
            while (v != s) { // update capacities
                size_t u = parent[v];
                cap[u][v] -= df;
                cap[v][u] += df;
                v = u;
            }
          }
          for (auto u = 0; u < size(); u++) {
              for (auto v : adj[u]) {
                cut[u][v] = (parent[u] != INF && parent[v] == INF);
                // u is reachable if parent[u] is another vertex, not reachable if INF
                // an edge in the cut if it crosses from reachable to not reachable
              }
          }
        return cut;
    }
      // finds the minimum weight S-T separator of undir(G)
      // returns in_sep, in_sep[v] is true if v is in the separator, false otherwise
      std::vector<bool> min_sep_undir() const {
          // first part is based on get_flow_graph, differences marked *KEY*
          // vertex 0 is global source
          // vertex 1 is global sink
          // vertex i mapped to 2*i + 2 (u_in) and 2*i + 3 (u_out)

          SparseGraph flow_graph(2*size() + 2);
          for (size_t u = 0; u < size(); u++) {
              flow_graph.add_edge(2*u + 2, 2*u + 3); // add edge from u_in to u_out
              for (size_t v : adj[u]) {
                  flow_graph.add_edge(2*u + 3, 2*v + 2); // add edge from u_out to v_in
                  flow_graph.add_edge(2*v + 3, 2*u + 2); // *KEY* add edge from v_out to u_in, reverse of dir arc
              }
              if (!adj[u].empty() && radj[u].empty()) {flow_graph.add_edge(0, 2*u + 2);} // u is a source
              if (adj[u].empty() && !radj[u].empty()) {flow_graph.add_edge(2*u + 3, 1);} // u is a sink
          }
          std::vector<std::vector<u32>> cap(flow_graph.size(), std::vector<u32>(flow_graph.size(), 0));
          for (u32 u = 0; u < size(); u++) {
              if (is_source(u)) cap[0][2*u+2] = INF; // *KEY* edges go from global source to s_in, so s can be in sep
              if (is_sink(u)) cap[2*u+3][1] = INF; // *KEY*  similarly, edges go from t_out to global sink, so t can be in sep
              cap[2*u + 2][2*u + 3] = 1;
              for (const auto v : adj[u]) {
                  cap[2*u + 3][2*v + 2] = INF;
                  cap[2*v + 3][2*u + 2] = INF; //*KEY* add capacity for reverse of each directed arc
              }
          }

          //find min edge cut on the new directed graph, derive the separator vertices
          std::vector<std::vector<bool>> cut = flow_graph.min_cut(0, 1, cap);
          std::vector<bool> in_sep(size());
          for (u32 u = 0; u < size(); u++) {
              in_sep[u] = cut[2*u + 2][2*u + 3]; //a vertex is in the separator if its internal edge is in the cut
              //if (cut[2*u+2][2*u+3])printf("snip %d\n", u);
            }
          return in_sep;
      }

        //finds the interior vertices reachable from S in G\sep
        //in_left[v] is true if v is interior vertex reachable from S in G\sep
        //based off of SSSP code
        std::vector<bool> find_left_comp(std::vector<bool>& in_sep) const {
            std::vector<bool> in_left(size());
            std::queue<size_t> q;
            //could add a seen vector to be efficient, but obviously cannot loop since this is SSSP for DAG
            for (u32 u = 0; u < size(); u++) {
                if (is_source(u) && !in_sep[u]) q.push(u);
                in_left[u] = false;
            }
            while (!q.empty()) {
                size_t v = q.front();
                q.pop();
                if (!is_source(v)) in_left[v] = true; //as of now, only interior vertices, no sources
                for (const auto u : adj[v]) {
                    if (!in_sep[u]) q.push(u);
                }
            }
            return in_left;
        }


    std::vector<std::pair<u32, u32>> get_separator_lower_bounds() const {
        SparseGraph flow_graph = get_flow_graph();
        std::vector<std::pair<u32, u32>> sep_sizes(size());

        // prep capacities
        // default 0
        // 1 for edge from u_in to u_out
        // INF for other edges in flow graph
        std::vector<std::vector<u32>> cap(flow_graph.size(), std::vector<u32>(flow_graph.size(), 0));
        for (u32 u = 0; u < size(); u++) {
            if (is_source(u)) cap[0][2*u+2] = INF;
            if (is_sink(u)) cap[2*u+3][1] = INF;
            cap[2*u +2][2*u + 3] = 1;
            for (const auto v : adj[u]) {
                cap[2*u + 3][2*v + 2] = INF;
            }
        }
        for (u32 u = 0; u < size(); u++) {
            if (!markowitz_deg(u)) { sep_sizes[u] = {0, 0}; }
            else {
                sep_sizes[u] = {flow_graph.max_flow(0, 2*u + 2, cap), flow_graph.max_flow(2*u + 3, 1, cap)};
            }
        }
        return sep_sizes;
    }
    
    SparseGraph copy(){
        // Copy the graph
        SparseGraph res = SparseGraph(size());
        for(auto i=0; i<size(); i++){
            for(auto j:adj[i]){
                res.add_edge(i,j);
            }
        }
        return res;
    }

    Dinic get_dinic(){
        // create a Dinic flow graph ready for dinic's optimized algorithm
        Dinic dinic = Dinic(size());
        for(auto i=0; i<size(); i++){
            for(auto j:adj[i]){
                dinic.add_edge(i,j,1);
            }
        }
        return dinic;
    }

    std::vector<size_t> get_layers(){
        // Compute the layers of the graph in O(n+m) (see notes for more precision)
        // This is used for Dinic's algorithm times optimization
        std::vector<size_t> layers(size(), -1);
        std::queue<size_t> q;
        std::vector<size_t> sinks;
        size_t l = 0;
        for(auto i=0; i<size(); i++){
            if(is_sink(i)){
                sinks.push_back(i);
            }else if(is_source(i)){
                l = 1;
                layers[i] = 0;
                for(const auto u : adj[i]){
                    if(layers[u]==-1){
                        layers[u] = 1;
                        q.push(u);
                    }
                }
            }
        }
        while (!q.empty()) {
            size_t u = q.front(); q.pop();
            for (const auto v : adj[u]) {
                if (layers[v] == -1 && !is_sink(v)) {
                    layers[v] = layers[u] + 1;
                    l = std::max(l, layers[v]);
                    q.push(v);
                }
            }
        }
        for(auto t:sinks){
            layers[t] = l+1;
        }
        return layers;
    }

    u32 dinic_max_flow(size_t s, size_t t, std::vector<size_t> &layers){
        // return the max flow between s and t using Dinic's algorithm
        Dinic dinic = get_dinic();
        return dinic.max_flow(s,t, layers);
    }

    cut_t dinic_min_cut(size_t s, size_t t, std::vector<size_t> &layers){
        // return the s-t min cut (same format as dinic, namly, reachability format) 
        Dinic dinic = get_dinic();
        return dinic.min_cut(s, t, layers);
    }

    std::pair<cut_t, cut_t> dinic_cut_left_and_right(size_t u, std::vector<size_t> &layers){
        // Return the s-u and u-t min cut
        std::pair<cut_t, cut_t> res;
        Dinic dinic = get_dinic();
        res.first = dinic.min_cut(0, 2*u+2, layers);
        res.second = dinic.min_cut(2*u+3, 1, layers);
        return res;
    }

            /*Preprocessing*/
    auto preprocess_markowitz_one() -> Cost {
        Cost cost = 0;
        bool found = true;
        while (found) {
            found = false;
            for (u32 u = 0; u < size(); u++) {
                if ((indeg(u) == 1) && (outdeg(u) == 1)) {
                    found = true;
                    cost += eliminate(u);
                    break;
                }
            }
        }
        return cost;
    }

    bool is_Pout_valid(size_t v){
        // Return whether P⁺(v) include in T and |P⁺(v)|<=1
        bool seen_sink = false;
        for(const auto w : adj[v]){
            bool is_w_sink = is_sink(w); 
            bool is_included = true;
            for(const auto u:radj[v]){
                if(!is_adj(u,w) && !(is_source(u) && is_w_sink)){
                    is_included = false;
                    break;
                }
            }
            if(!is_included){
                if(is_w_sink){
                    if(seen_sink){return false;}
                    else{seen_sink = true;}
                }else{
                    return false;
                }
            }
        }
        return true;
    }

    bool is_Pin_valid(size_t v){
        // Return whether P⁻(v) include in S and |P⁻(v)|<=1
        bool seen_source = false;
        for(const auto u : radj[v]){
            bool is_u_source = is_source(u);
            bool is_included = true;
            for(const auto w:adj[v]){
                if(!is_adj(u,w) && !(is_u_source && is_sink(w))){
                    is_included = false;
                    break;
                }
            }
            if(!is_included){
                if(is_u_source){
                    if(seen_source){return false;}
                    else{seen_source = true;}
                }else{
                    return false;
                }
            }
        }
        return true;
    }

    auto get_all_cuts(SparseGraph &flow, std::vector<size_t> &layers){
        // return all s-u and u-t cut for all internal u
        std::vector<std::pair<cut_t, cut_t>> cuts(size());
        for(auto i=0;i<size(); i++){
            if(is_existing_internal(i)){
                cuts[i] = flow.dinic_cut_left_and_right(i, layers);
            }
        }
        return cuts;
    }

    void update_cuts(std::vector<size_t> &eliminated,
                    std::vector<std::pair<cut_t, cut_t>> &cuts,
                    SparseGraph &flow_graph,
                    std::vector<size_t> &layers){
        // Update the cuts according to the meantime eliminated nodes
        for(auto v=0; v<size(); v++){
            if(is_existing_internal(v)){
                bool in_s = false;
                bool in_t = false;
                for(auto u:eliminated){
                    in_s = in_s || is_in_cut(u, cuts[v].first.second);
                    in_t = in_t || is_in_cut(u, cuts[v].second.second);
                }
                if(in_s){cuts[v].first = flow_graph.dinic_min_cut(0, 2*v+2, layers);}
                if(in_t){cuts[v].second = flow_graph.dinic_min_cut(2*v+3, 1, layers);}
            }
        }
    }

    auto preprocess_cut_based(){
        //Apply preprocess_cut_based rule using memory for optimized time complexity
        auto flow_graph = get_flow_graph();
        auto layers = flow_graph.get_layers();
        auto cuts = get_all_cuts(flow_graph, layers);

        auto eliminated = -1;
        Cost cost = 0;
        bool found = true;
        while(found){
            found = false;
            for(auto v=0; v<size(); v++){
                if(is_existing_internal(v)
                        && (markowitz_deg(v)==cuts[v].first.first*cuts[v].second.first) 
                        && (is_Pin_valid(v) || is_Pout_valid(v))){
                    cost += eliminate(v);
                    flow_graph.eliminate(2*v+2);
                    flow_graph.eliminate(2*v+3);
                    eliminated = v;
                    found = true;
                    std::cout << v << " eliminated\n";
                    break;
                }
            }
            if(!found){break;}
            std::vector<size_t> el(1, eliminated);
            update_cuts(el, cuts, flow_graph, layers);
        }
        return cost;
    }

    auto preprocess_all(){
        auto cost = preprocess_markowitz_one();
        auto flow_graph = get_flow_graph();
        auto layers = flow_graph.get_layers();
        auto cuts = get_all_cuts(flow_graph, layers);

        std::vector<size_t> eliminated;
        bool found = true;
        while(found){
            found = false;
            // Try min_cut preprocessing
            for(auto v=0; v<size(); v++){
                if(is_existing_internal(v)
                        && (markowitz_deg(v)==cuts[v].first.first*cuts[v].second.first) 
                        && (is_Pin_valid(v) || is_Pout_valid(v))){
                    cost += eliminate(v);
                    flow_graph.eliminate(2*v+2);
                    flow_graph.eliminate(2*v+3);
                    eliminated.push_back(v);
                    found = true;
                    break;
                }
            }
            // Try markowitz_degree one preprocess
            for (auto u=0; u<size(); u++) {
                if ((indeg(u) == 1) && (outdeg(u) == 1)) {
                    found = true;
                    cost += eliminate(u);
                    flow_graph.eliminate(2*u+2);
                    flow_graph.eliminate(2*u+3);
                    eliminated.push_back(u);
                    break;
                }
            }

            if(!found){break;}
            update_cuts(eliminated, cuts, flow_graph, layers);
            eliminated.clear();
        }
        return cost;
    }


};

// todo: dynamic bitsets
template <size_t N>
struct DenseGraph {
    std::array<std::bitset<N>, N> adj;
    std::array<std::bitset<N>, N> radj;

    size_t size() const {
        return N;
    }

    void add_edge(size_t u, size_t v) {
        adj[u][v] = true;
        radj[v][u] = true;
    }

    auto indeg(size_t u) const -> size_t {
        return radj[u].count();
    }

    auto outdeg(size_t u) const -> size_t {
        return adj[u].count();
    }

    auto markowitz_deg(size_t u) const -> size_t {
        return indeg(u) * outdeg(u);
    }

    auto eliminate(size_t u) -> Cost {
        const auto cost = Cost(markowitz_deg(u));
        logging("Eliminating vertex {} of cost {} * {} = {}", u, indeg(u), outdeg(u), cost);

        for (size_t v_in : iota(0uz, N)) {
            if (!adj[v_in][u])
                continue;

            adj[v_in] |= adj[u];
            adj[v_in][u] = false;
        }
        for (size_t v_out : iota(0uz, N)) {
            if (!radj[v_out][u])
                continue;

            radj[v_out] |= radj[u];
            radj[v_out][u] = false;
        }

        return cost;
    }
};

struct Node {
    size_t m_deg;
    size_t v;

    auto operator<=>(const Node &) const = default;
};

template <typename T>
concept Graph = requires(T &g, const T &cg, size_t v) {
    { cg.size() } -> std::same_as<size_t>;
    { cg.indeg(v) } -> std::same_as<size_t>;
    { cg.outdeg(v) } -> std::same_as<size_t>;
    { cg.markowitz_deg(v) } -> std::same_as<size_t>;
    { g.add_edge(v, v) } -> std::same_as<void>;
    { g.eliminate(v) } -> std::same_as<Cost>;
};

void random_graph(Graph auto &g, size_t m) {
    auto rng = std::mt19937{std::random_device{}()};
    auto distr = std::uniform_int_distribution<size_t>(0, g.size() - 1);

    auto edges = std::set<std::pair<size_t, size_t>>{};

    for (size_t i = 0; i < m; i++) {
        retry:
        auto u = distr(rng);
        auto v = distr(rng);
        if (u == v) goto retry;
        if (u > v) std::swap(u, v);

        if (!edges.emplace(std::pair{u, v}).second)
            goto retry;

        g.add_edge(u, v);
    }
}

void graph_from_edgelist(Graph auto &g,
                         const std::vector<std::pair<int,int>> &edges) {
    for (auto [u, v] : edges) {
        if (u < 0 || v < 0 ||
            (size_t)u >= g.size() || (size_t)v >= g.size()) {
            // std::println(std::cerr, "Skipping OOB edge {} -> {} (n={})", u, v, g.size());
            continue;
        }
        if (g.is_adj((size_t)u, (size_t)v)) continue; // disregard duplicate edges
        g.add_edge((size_t)u, (size_t)v);
    }
}

std::vector<std::pair<int,int>> stupid_read_graphviz(std::string filepath) {
    std::regex pattern(
        R"(^\s*(?:[A-Za-z_]+)?(-?\d+)(?:_1)?\s*->\s*(?:[A-Za-z_]+)?(-?\d+)(?:_1)?\s*(?:\[[^\]]*\])?\s*;?\s*$)"
    );

    std::string line;
    std::vector<std::pair<int,int>> results;
    std::vector<std::pair<i64, i64>> edges;
    edges.reserve(128);

    std::vector<i64> verts;
    verts.reserve(128);

    std::ifstream file(filepath);
    while (std::getline(file, line)) {
        std::smatch match;
        if (!std::regex_match(line, match, pattern)) continue;

        const auto a = std::stoll(match[1].str());
        const auto b = std::stoll(match[2].str());
        edges.emplace_back(a, b);
        verts.push_back(a);
        verts.push_back(b);
    }

    std::ranges::sort(verts);
    verts.erase(std::unique(verts.begin(), verts.end()), verts.end());

    std::unordered_map<i64, int> id;
    id.reserve(verts.size());
    for (int i = 0; i < (int)verts.size(); ++i) {
        id.emplace(verts[i], i);
    }

    results.reserve(edges.size());
    for (auto [a, b] : edges) {
        results.emplace_back(id.at(a), id.at(b));
    }
    return results;
}
std::vector<size_t> topo_sort(SparseGraph g) {
    const size_t n = g.size();

    for (auto& out : g.adj) {
        std::ranges::sort(out);
        out.erase(std::unique(out.begin(), out.end()), out.end());
    }

    std::vector<size_t> indeg(n, 0);
    for (size_t u = 0; u < n; ++u)
        for (u32 v : g.adj[u])
            ++indeg[v];

    std::vector<size_t> q;
    q.reserve(n);
    for (size_t v = 0; v < n; ++v)
        if (indeg[v] == 0) q.push_back(v);

    std::vector<size_t> order;
    order.reserve(n);

    for (size_t head = 0; head < q.size(); ++head) {
        size_t u = q[head];
        order.push_back(u);
        for (u32 v : g.adj[u]) {
            if (--indeg[v] == 0) q.push_back(v);
        }
    }

    if (order.size() != n) return {}; // cycle
    return order;
}

template <size_t N>
std::vector<size_t> topo_sort(const DenseGraph<N>& g) {
    std::vector<size_t> indeg(N, 0);
    for (size_t v = 0; v < N; ++v)
        indeg[v] = g.radj[v].count();

    std::vector<size_t> q;
    q.reserve(N);
    for (size_t v = 0; v < N; ++v)
        if (indeg[v] == 0) q.push_back(v);

    std::vector<size_t> order;
    order.reserve(N);

    for (size_t head = 0; head < q.size(); ++head) {
        size_t u = q[head];
        order.push_back(u);

        for (size_t v = 0; v < N; ++v) {
            if (!g.adj[u][v]) continue;
            if (--indeg[v] == 0) q.push_back(v);
        }
    }

    if (order.size() != N) return {}; // cycle
    return order;
}
std::vector<size_t> sources(const SparseGraph& g) {
    std::vector<size_t> S;
    for (size_t v = 0; v < g.size(); ++v) if (g.indeg(v) == 0) S.push_back(v);
    return S;
}
std::vector<size_t> sinks(const SparseGraph& g) {
    std::vector<size_t> T;
    for (size_t v = 0; v < g.size(); ++v) if (g.outdeg(v) == 0) T.push_back(v);
    return T;
}


} // namespace graph
} // namespace ds
