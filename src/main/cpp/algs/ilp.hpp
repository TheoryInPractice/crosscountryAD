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

#include "gurobi_c++.h"

#include "../ds/graph/graph.hpp"
using ds::graph::SparseGraph; 

namespace algs {
namespace ilp {

 /*
  *
  * Chen et al. ILP
  *
 */

std::string itos(int i) {std::stringstream s; s << i; return s.str(); }
enum ChenILPMode {
    BASIC,
    DISTANCE_AND_REACHABILITY,
    LOWER_BOUNDS,
    SYMMETRY,
    IMPROVED_DISTANCE_AND_REACHABILITY,
};

Cost chen_ilp(const SparseGraph& g,
                const std::vector<size_t>& S,
                const std::vector<size_t>& T,
                ChenILPMode mode = BASIC,
                int timeout = 0,
                int threads = 1             ) {

    const size_t N = g.num_vertices();
    // if (N > 22) return -1;
    const size_t N_internal = g.num_internal_vertices();

    const size_t n = g.size();
    std::vector<unsigned char> in_ST(n, 0);
    for (auto v : S) if (v < n) in_ST[v] = 1;
    for (auto v : T) if (v < n) in_ST[v] = 1;

    Cost ret = -1;
    try {

        // Create an environment
        GRBEnv env = GRBEnv(true);
        env.set("LogFile", "mip1.log");
        env.set(GRB_IntParam_OutputFlag, 0);
        env.start();

        // Create an empty model
        GRBModel model = GRBModel(env);
        if (timeout > 0) model.set(GRB_DoubleParam_TimeLimit, timeout);
        model.set(GRB_IntParam_Threads, threads);

        // Variables

        // c_ijt = 1 iff (i, j) is an edge at time t
        // d_ijt = 1 iff (i, j) is deleted at time t
        // f_ijt = 1 iff (i, j) is created (paid for) at time t
        // x_it = 1 iff vertex i is eliminated at time t
        GRBVar ***c = new GRBVar**[n];
        GRBVar ***d = new GRBVar**[n];
        GRBVar ***f = new GRBVar**[n];
        GRBVar **x = new GRBVar*[n];
        for (int i = 0; i < n; i++) {
            c[i] = new GRBVar*[n];
            d[i] = new GRBVar*[n];
            f[i] = new GRBVar*[n];
            x[i] = new GRBVar[N_internal + 1];
            for (int j = 0; j < n; j++) {
                c[i][j] = new GRBVar[N_internal + 1];
                d[i][j] = new GRBVar[N_internal + 1];
                f[i][j] = new GRBVar[N_internal + 1];
                for (int t = 0; t < N_internal + 1; t++){
                    double c_lb = 0.0, d_lb = 0.0, f_lb = 0.0;
                    double c_ub = 1.0, d_ub = 1.0, f_ub = 1.0;
                    if (t == 0) {
                        d_ub = 0.0;
                        f_ub = 0.0;
                        if (g.is_adj(i, j)){c_lb = 1.0;}
                        else {c_ub = 0.0;};
                    }
                    c[i][j][t] = model.addVar(c_lb, c_ub, 0, GRB_BINARY, "c_"+itos(i)+","+itos(j)+","+itos(t));
                    d[i][j][t] = model.addVar(d_lb, d_ub, 0, GRB_BINARY, "d_"+itos(i)+","+itos(j)+","+itos(t));
                    f[i][j][t] = model.addVar(f_lb, f_ub, 0, GRB_BINARY, "f_"+itos(i)+","+itos(j)+","+itos(t));
                    if (j == 0) {
                        double x_lb = 0.0, x_ub = (t == 0 or in_ST[i]) ? 0.0 : 1.0;
                        x[i][t] = model.addVar(x_lb, x_ub, 0, GRB_BINARY, "x_"+itos(i)+","+itos(t));
                    }
                }
            }
        }

        // Constraints

        // Exactly one vertex eliminated at every timestep, except t = 0
        for (int t = 0; t < N_internal + 1; t++){
            GRBLinExpr eq = 0.0;
            for (int i = 0; i < n; i++) {
                eq += x[i][t];
            }
            model.addConstr(eq, GRB_EQUAL, (t == 0) ? 0.0 : 1.0);
        }

        // Each internal vertex eliminated exactly once
        // Sources and sinks are not eliminated
        for (int i = 0; i < n; i++) {
            GRBLinExpr eq = 0.0;
            for (int t = 0; t < N_internal + 1; t++){
                eq += x[i][t];
            }
            model.addConstr(eq, GRB_EQUAL, (in_ST[i]) ? 0.0 : 1.0);
        }

        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                for (int t = 1; t < N_internal+1; t++){
                    // (i, j) must be deleted at time t if it exists at t - 1 and i or j is eliminated at t.
                    model.addConstr(d[i][j][t], GRB_GREATER_EQUAL, x[i][t] + c[i][j][t-1] - 1);
                    model.addConstr(d[i][j][t], GRB_GREATER_EQUAL, x[j][t] + c[i][j][t-1] - 1);

                    // (i, j) is not deleted unless at least one of i or j is eliminated
                    model.addConstr(d[i][j][t], GRB_LESS_EQUAL, x[i][t] + x[j][t]);

                    // (i, j) is not deleted unless it exists
                    model.addConstr(d[i][j][t], GRB_LESS_EQUAL, c[i][j][t-1]);


                    // (i, j) is paid for at t if (i, k) and (k, j) are deleted at t
                    if (mode == 0) {
                        for (int k = 0; k < n; k++) {
                            model.addConstr(f[i][j][t], GRB_GREATER_EQUAL, d[i][k][t] + d[k][j][t] - 1);
                        }
                    } // else handle replacing this constraint later

                    // (i, j) exists if it is paid for
                    model.addConstr(c[i][j][t], GRB_GREATER_EQUAL, f[i][j][t]);

                    // (i, j) does not exist if it is deleted
                    model.addConstr(c[i][j][t], GRB_LESS_EQUAL, 1 - d[i][j][t]);

                    // the following two constraints are as formulated in Chen et al.
                    model.addConstr(c[i][j][t], GRB_LESS_EQUAL, c[i][j][t-1] + f[i][j][t] + d[i][j][t]);
                    model.addConstr(c[i][j][t], GRB_GREATER_EQUAL, c[i][j][t-1] - (f[i][j][t] + d[i][j][t]));

                }
            }
        }

        // Basic objective: minimize sum of f_ijt variables
        GRBLinExpr obj_expr = 0.0;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                for (int t = 1; t < N_internal + 1; t++) {
                    obj_expr += f[i][j][t];
                }
            }
        }
        model.setObjective(obj_expr, GRB_MINIMIZE);

        // optimized constraints

        // (i, j) is paid for at t if (i, k) and (k, j) are deleted at t
        // if j is not reachable from i, we never pay for (i, j)
        // if i, j have distance d then we can only pay for (i, j) after eliminating >= d - 1 vertices
        if (mode != BASIC && mode != IMPROVED_DISTANCE_AND_REACHABILITY) {
            for (int i = 0; i < n; i++) {
                auto i_distances = g.sssp(i);   // index q stores distance from i to q
                for (int j = 0; j < n; j++) {
                    if (i_distances[j] <= 0) {continue;} // if j is not reachable from i, we never pay for (i, j)
                    for (int t = i_distances[j] - 1; t < N_internal+1; t++) {
                        
                        for (int k = 0; k < n; k++) {
                            model.addConstr(f[i][j][t], GRB_GREATER_EQUAL, d[i][k][t] + d[k][j][t] - 1);
                        }
                    }
                }
            }
        }


        // further improvement: require an i -> k -> j path.
        if (mode == IMPROVED_DISTANCE_AND_REACHABILITY) {
            for (int i = 0; i < n; i++) {
                auto i_distances = g.sssp(i);   // index q stores distance from i to q
                for (int k = 0; k < n; k++) {
                    if (i_distances[k] <= 0) {continue;}
                    auto k_distances = g.sssp(k);
                    for (int j = 0; j < n; j++) {
                        if (k_distances[j] <= 0) {continue;}
                        for (int t = i_distances[j] - 1; t < N_internal + 1; t++){
                            model.addConstr(f[i][j][t], GRB_GREATER_EQUAL, d[i][k][t] + d[k][j][t] - 1);
                        }
                    }
                }
            }
        }

        // lower bounds
        if (mode >= LOWER_BOUNDS) {
            GRBLinExpr reachability_lb = 0.0;
            for (int i = 0; i < n; i++) {
                auto i_distances = g.sssp(i);
                auto distances_i = g.sssp(i, ds::graph::REVERSE);

                // compute cost of eliminating i last and add to lower bound
                if (!in_ST[i]) {
                    int sources = 0, sinks = 0;
                    for (auto s : S) {
                        if (distances_i[s] > 0) sources++;
                    }
                    for (auto s : T) {
                        if (i_distances[s] > 0) sinks++;
                    }
                    GRBLinExpr term = (sources*sinks*x[i][N_internal]);
                    reachability_lb += term;
                }
                for (int j = 0; j < n; j++) {
                    if (i_distances[j] <= 0) continue;
                    for (int t = i_distances[j] - 1; t< N_internal; t++) {
                        reachability_lb += f[i][j][t]; // add payment for (i, j) at (t < last step) to reachability lower bound
                    }
                }
            }

            model.addConstr(obj_expr, GRB_GREATER_EQUAL, reachability_lb);

            auto sep_lower_bound_pairs = g.get_separator_lower_bounds();
            std::vector<Cost> sep_lower_bounds(n);
            for (int i = 0; i < n; i++) {
                sep_lower_bounds[i] = sep_lower_bound_pairs[i].first*sep_lower_bound_pairs[i].second;
            }
            for (int s = 2; s < N_internal+1; s++) {
                GRBLinExpr lb;
                for (int t = 1; t < N_internal+1; t++) {
                    if (t < s) {
                        for (int i = 0; i < n; i++) {
                            auto i_distances = g.sssp(i);
                            for (int j = 0; j < n; j++) {
                                if (i_distances[j] <= 0 || t < i_distances[j] - 1) continue;
                                lb += f[i][j][t];
                            }
                        }

                    }
                    else {
                        for (int k = 0; k < n; k++) {
                            if (in_ST[k]) continue;
                            lb += (sep_lower_bounds[k]*x[k][t]);
                        }
                    }
                }
                model.addConstr(obj_expr, GRB_GREATER_EQUAL, lb);
            }
        }

        // symmetry breaking
        // if i, j are both internal vertices, non-adjacent at time t, then the following two sequences are equivalent
        // eliminate i at t and j at t + 1, or
        // eliminate j at t and i at t + 1
        if (mode >= SYMMETRY) {
            for (int i = 0; i < n-1; i++) {
                if (in_ST[i]) continue;
                for (int j = i+1; j < n; j++) {
                    if (in_ST[j]) continue;
                    for (int t = 1; t < N_internal; t++) {
                        model.addConstr(x[j][t] + x[i][t+1] - c[i][j][t-1] - c[j][i][t-1], GRB_LESS_EQUAL, 1);
                    }
                }
            }
        }

        // Optimize model
        model.optimize();

        // for (int t = 0; t < N_internal + 1; t++) {
        //     std::println("Edges at t = {}:", t);
        //     for (int i = 0; i < n; i++) {
        //         for (int j = 0; j < n; j++) {
        //             if (c[i][j][t].get(GRB_DoubleAttr_X) == 1) {
        //                 std::println("  ({}, {})", i, j);
        //             }
        //         }
        //         if (x[i][t].get(GRB_DoubleAttr_X) == 1) {
        //             std::println("Vertex {} eliminated at step {}", i, t);
        //         }
        //     }
        //     std::println("");
        // }

        // cout << "Obj: " << model.get(GRB_DoubleAttr_ObjVal) << endl;
        ret = model.get(GRB_DoubleAttr_ObjVal);
        if (!model.get(GRB_IntAttr_SolCount)) ret = 0;

        // clean up heap mallocs
        for (int i = 0; i < n; i++){
            for (int j = 0; j < n; j++){
                delete[] c[i][j];
                delete[] d[i][j];
                delete[] f[i][j];
            }
            delete[] c[i];
            delete[] d[i];
            delete[] f[i];
            delete[] x[i];
        }
        delete[] c;
        delete[] d;
        delete[] f;
        delete[] x;

    } catch(GRBException e) {
        std::cout << "Error code = " << e.getErrorCode() << std::endl;
        std::cout << e.getMessage() << std::endl;
    } catch(...) {
        std::cout << "Exception during optimization" << std::endl;
    }
    return ret;

}   // end chen_ilp

 /*
  *
  * End Chen et al. ILP
  *
 */

  /*
  *
  * New ILP
  *
 */
enum YoILPMode {
    YO_BASIC,
    YO_DISTANCE_AND_REACHABILITY,
    YO_LOWER_BOUNDS,
    YO_SYMMETRY,
};
Cost yo_ilp(const SparseGraph& g,
                const std::vector<size_t>& S,
                const std::vector<size_t>& T,
                YoILPMode mode = YO_BASIC,
                int timeout = 0,
                int threads = 1         ) {

    const size_t N = g.num_vertices();
    // if (N > 22) return -1;
    const size_t N_internal = g.num_internal_vertices();

    const size_t n = g.size();
    std::vector<unsigned char> in_ST(n, 0);
    for (auto v : S) if (v < n) in_ST[v] = 1;
    for (auto v : T) if (v < n) in_ST[v] = 1;

    Cost ret = -1;
    try {

        // Create an environment
        GRBEnv env = GRBEnv(true);
        env.set("LogFile", "mip1.log");
        env.set(GRB_IntParam_OutputFlag, 0);
        env.start();

        // Create an empty model
        GRBModel model = GRBModel(env);
        if (timeout > 0) model.set(GRB_DoubleParam_TimeLimit, timeout);
        model.set(GRB_IntParam_Threads, threads);

        // Variables

        // x_it = 1 iff i is eliminated at time t
        // e_ijt = 1 iff (i, j) is an arc at time t
        // y_ijt = 1 iff (i, j) is paid for at time t
        GRBVar **x = new GRBVar*[n];
        GRBVar ***e = new GRBVar**[n];
        GRBVar ***y = new GRBVar**[n];
        for (int i = 0; i < n; i++) {
            x[i] = new GRBVar[N_internal + 1];
            e[i] = new GRBVar*[n];
            y[i] = new GRBVar*[n];
            for (int j = 0; j < n; j++) {
                e[i][j] = new GRBVar[N_internal + 1];
                y[i][j] = new GRBVar[N_internal + 1];
                for (int t = 0; t < N_internal + 1; t++){
                    double e_lb = 0.0;
                    double e_ub = 1.0;
                    if (t == 0) {
                        if (g.is_adj(i, j)) {e_lb = 1.0;}
                        else {e_ub = 0.0;}
                    }
                    e[i][j][t] = model.addVar(e_lb, e_ub, 0, GRB_BINARY, "e_"+itos(i)+","+itos(j)+","+itos(t));
                    y[i][j][t] = model.addVar(0.0, 1.0, 0, GRB_BINARY, "y_"+itos(i)+","+itos(j)+","+itos(t));
                    if (j == 0) {
                        x[i][t] = model.addVar(0.0, 1.0, 0, GRB_BINARY, "x_"+itos(i)+","+itos(t));
                    }
                }
            }
        }

        // Objective: minimize sum of y_ijt variables
        GRBLinExpr obj_expr = 0.0;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                for (int t = 1; t < N_internal + 1; t++) {
                    obj_expr += y[i][j][t];
                }
            }
        }
        model.setObjective(obj_expr, GRB_MINIMIZE);

        // Constraints

        // Exactly one vertex eliminated at every timestep, except t = 0
        for (int t = 0; t < N_internal + 1; t++){
            GRBLinExpr eq = 0.0;
            for (int i = 0; i < n; i++) {
                eq += x[i][t];
            }
            model.addConstr(eq, GRB_EQUAL, (t == 0) ? 0.0 : 1.0);
        }

        // Each internal vertex eliminated exactly once
        // Sources and sinks are not eliminated
        for (int i = 0; i < n; i++) {
            GRBLinExpr eq = 0.0;
            for (int t = 0; t < N_internal + 1; t++){
                eq += x[i][t];
            }
            model.addConstr(eq, GRB_EQUAL, (in_ST[i]) ? 0.0 : 1.0);
        }

        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                for (int t = 0; t < N_internal+1; t++){

                    // if (i, j) exists and neither i nor j is eliminated, then (i, j) still exists
                    if (t < N_internal) {
                        model.addConstr(1 - e[i][j][t] + x[i][t] + x[j][t], GRB_GREATER_EQUAL, 1 - e[i][j][t+1]);
                    }

                    if (mode == YO_BASIC) { // otherwise handle these constraints later
                        for (int k = 0; k < n; k++) {

                            // if (i, k), (k, j) exist and k is eliminated, then (i, j) exists at next time step
                            if (t < N_internal) {
                                model.addConstr((1 - e[i][k][t]) + (1 - e[k][j][t]) + (1 - x[k][t]), GRB_GREATER_EQUAL, 1 - e[i][j][t+1]);
                            }

                            // if (i, k), (k, j) exist and k is eliminated, then (i, j) is paid for
                            model.addConstr((1 - e[i][k][t]) + (1 - e[k][j][t]) + (1 - x[k][t]), GRB_GREATER_EQUAL, 1 - y[i][j][t]);
                        }
                    }
                }
            }
        }

        // optimized constraints
        // elimination of k cannot create edge (i, j) unless there is an i -> k -> j path.
        // if i, j have distance d then >= d - 1 eliminations are required to create (i, j)
        for (int i = 0; i < n; i++) {
            auto i_distances = g.sssp(i, ds::graph::FORWARD);
            for (int k = 0; k < n; k++) {
                if (i_distances[k] <= 0) {continue;}
                auto k_distances = g.sssp(k, ds::graph::FORWARD);
                for (int j = 0; j < n; j++) {
                    if (k_distances[j] <= 0) {continue;}
                    for (int t = i_distances[j] - 1; t < N_internal+1; t++) {
                        // if (i, k), (k, j) exist and k is eliminated, then (i, j) exists at next time step
                        if (t < N_internal) {
                            model.addConstr((1 - e[i][k][t]) + (1 - e[k][j][t]) + (1 - x[k][t]), GRB_GREATER_EQUAL, 1 - e[i][j][t+1]);
                        }

                        // if (i, k), (k, j) exist and k is eliminated, then (i, j) is paid for
                        model.addConstr((1 - e[i][k][t]) + (1 - e[k][j][t]) + (1 - x[k][t]), GRB_GREATER_EQUAL, 1 - y[i][j][t]);
                    }
                }
            }
        }

        // lower bounds
        if (mode >= YO_LOWER_BOUNDS) {
            GRBLinExpr reachability_lb = 0.0;
            for (int i = 0; i < n; i++) {
                auto i_distances = g.sssp(i);
                auto distances_i = g.sssp(i, ds::graph::REVERSE);

                // compute cost of eliminating i last and add to lower bound
                if (!in_ST[i]) {
                    int sources = 0, sinks = 0;
                    for (auto s : S) {
                        if (distances_i[s] > 0) sources++;
                    }
                    for (auto s : T) {
                        if (i_distances[s] > 0) sinks++;
                    }
                    GRBLinExpr term = (sources*sinks*x[i][N_internal]);
                    reachability_lb += term;
                }
                for (int j = 0; j < n; j++) {
                    if (i_distances[j] <= 0) continue;
                    for (int t = i_distances[j] - 1; t< N_internal; t++) {
                        reachability_lb += y[i][j][t]; // add payment for (i, j) at (t < last step) to reachability lower bound
                    }
                }
            }

            model.addConstr(obj_expr, GRB_GREATER_EQUAL, reachability_lb);

            auto sep_lower_bound_pairs = g.get_separator_lower_bounds();
            std::vector<Cost> sep_lower_bounds(n);
            for (int i = 0; i < n; i++) {
                sep_lower_bounds[i] = sep_lower_bound_pairs[i].first*sep_lower_bound_pairs[i].second;
            }
            for (int s = 2; s < N_internal+1; s++) {
                GRBLinExpr lb;
                for (int t = 1; t < N_internal+1; t++) {
                    if (t < s) {
                        for (int i = 0; i < n; i++) {
                            auto i_distances = g.sssp(i);
                            for (int j = 0; j < n; j++) {
                                if (i_distances[j] <= 0 || t < i_distances[j] - 1) continue;
                                lb += y[i][j][t];
                            }
                        }

                    }
                    else {
                        for (int k = 0; k < n; k++) {
                            if (in_ST[k]) continue;
                            lb += (sep_lower_bounds[k]*x[k][t]);
                        }
                    }
                }
                model.addConstr(obj_expr, GRB_GREATER_EQUAL, lb);
            }
        }

        // symmetry breaking
        // if i, j are both internal vertices, non-adjacent at time t, then the following two sequences are equivalent
        // eliminate i at t and j at t + 1, or
        // eliminate j at t and i at t + 1
        if (mode >= YO_SYMMETRY) {
            for (int i = 0; i < n-1; i++) {
                if (in_ST[i]) continue;
                for (int j = i+1; j < n; j++) {
                    if (in_ST[j]) continue;
                    for (int t = 0; t < N_internal; t++) {
                        model.addConstr(x[j][t] + x[i][t+1] - e[i][j][t] - e[j][i][t], GRB_LESS_EQUAL, 1);
                    }
                }
            }
        }



        // Optimize model
        model.optimize();

        // cout << "Obj: " << model.get(GRB_DoubleAttr_ObjVal) << endl;
        ret = model.get(GRB_DoubleAttr_ObjVal);
        if (!model.get(GRB_IntAttr_SolCount)) ret = 0;

        // clean up heap mallocs
        for (int i = 0; i < n; i++){
            for (int j = 0; j < n; j++){
                delete[] e[i][j];
                delete[] y[i][j];
            }
            delete[] e[i];
            delete[] y[i];
            delete[] x[i];
        }
        delete[] e;
        delete[] y;
        delete[] x;

    } catch(GRBException e) {
        std::cout << "Error code = " << e.getErrorCode() << std::endl;
        std::cout << e.getMessage() << std::endl;
    } catch(...) {
        std::cout << "Exception during optimization" << std::endl;
    }
    return ret;
}   // end Yo ILP


 /*
  *
  * End New ILP
  *
 */

 /*
  *
  * Start Total Order ILP
  *
 */
enum OrderILPMode {
    ORDER_BASIC,
    ORDER_REACHABILITY,
    ORDER_LOWER_BOUNDS,
    ORDER_PREPROCESS,
    
};
Cost order_ilp(const SparseGraph& g,
                const std::vector<size_t>& S,
                const std::vector<size_t>& T,
                OrderILPMode mode = ORDER_BASIC,
                int timeout = 0,
                int threads = 1       ) {

                    
    const size_t N = g.num_vertices();
    // if (N > 22) return -1;
    const size_t N_internal = g.num_internal_vertices();

    const size_t n = g.size();
    std::vector<unsigned char> in_ST(n, 0);
    for (auto v : S) if (v < n) in_ST[v] = 1;
    for (auto v : T) if (v < n) in_ST[v] = 1;

    Cost ret = -1;
    try {

        // Create an environment
        GRBEnv env = GRBEnv(true);
        env.set("LogFile", "mip1.log");
        env.set(GRB_IntParam_OutputFlag, 0);
        env.start();

        // Create an empty model
        GRBModel model = GRBModel(env);
        if (timeout > 0) model.set(GRB_DoubleParam_TimeLimit, timeout);
        model.set(GRB_IntParam_Threads, threads);

        // Variables 

        // x_ij = 1 iff i eliminated before j or i == j
        // e_ij = 1 iff (i, j) exists at any point in elimination process
        // z_ijk = 1 iff (i, k) and (k, j) exist when k is eliminated
        GRBVar **x = new GRBVar*[n];
        GRBVar **e = new GRBVar*[n];
        GRBVar ***z = new GRBVar**[n];
        for (int i = 0; i < n; i++) {
            x[i] = new GRBVar[n];
            e[i] = new GRBVar[n];
            z[i] = new GRBVar*[n];
            for (int j = 0; j < n; j++) {
                z[i][j] = new GRBVar[n];

                double x_lb = 0.0, x_ub = 1.0, e_lb = 0.0, e_ub = 1.0;
                if (g.is_adj(i, j)) e_lb = 1.0;
                if (in_ST[i] && i != j) x_ub = 0.0;
                if (!in_ST[i] && in_ST[j]) x_lb = 1.0;
                if (i == j) x_lb = 1.0;

                x[i][j] = model.addVar(x_lb, x_ub, 0, GRB_BINARY, "x_"+itos(i)+","+itos(j));
                e[i][j] = model.addVar(e_lb, e_ub, 0, GRB_BINARY, "e_"+itos(i)+","+itos(j));
                for (int k = 0; k < n; k++) {
                    z[i][j][k] = model.addVar(0.0, 1.0, 0, GRB_BINARY, "z_"+itos(i)+","+itos(j)+","+itos(k));
                }
            }
        }

        // Objective: minimize sum of z_ijk variables
        GRBLinExpr obj_expr = 0.0;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                for (int k = 0; k < n; k++) {
                    obj_expr += z[i][j][k];
                }
            }
        }
        model.setObjective(obj_expr, GRB_MINIMIZE);

        // constraints

        // x_ij variables impose partial order on all vertices
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                for (int k = 0; k < n; k++) {
                    model.addConstr(x[i][j] + x[j][k], GRB_LESS_EQUAL, 1 + x[i][k]);
                }
            }
        }

        // x_ij variables impose total order on internal vertices
        for (int i = 0; i < n-1; i++) {
            for (int j = i+1; j < n; j++) {
                if (!in_ST[i] && !in_ST[j]) {
                    model.addConstr(x[i][j], GRB_EQUAL, 1 - x[j][i]);
                }
            }
        }

        // e_ij = 1 if k is eliminated before i and j, and (i, k), (k, j) exist
        // z_ijk = 1 if k is eliminated before i and j, and (i, k), (k, j) exist
        for (int k = 0; k < n; k++) {
            if (in_ST[k]) continue;
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    model.addConstr(x[k][i] + x[k][j] + e[i][k] + e[k][j], GRB_LESS_EQUAL, 3 + e[i][j]);
                    model.addConstr(x[k][i] + x[k][j] + e[i][k] + e[k][j], GRB_LESS_EQUAL, 3 + z[i][j][k]);
                }
            }
        }

        // e[i][j] = 0 if j is not reachable from i
        // z[i][j][k] = 0 if there is no i -> k -> j path
        if (mode >= ORDER_REACHABILITY) {
            for (int i = 0; i < n; i++) {
                auto i_distances = g.sssp(i);
                for (int j = 0; j < n; j++) {
                    auto distances_j = g.sssp(j, ds::graph::REVERSE);
                    if (i_distances[j] <= 0) {
                        model.addConstr(e[i][j], GRB_EQUAL, 0);   
                    }
                    for (int k = 0; k < n; k++) {
                        if (i_distances[k] <= 0 || distances_j[k] <= 0) {
                            model.addConstr(z[i][j][k], GRB_EQUAL, 0);
                        }
                    }
                }
            }
        }

        
        if (mode >= ORDER_LOWER_BOUNDS) {
            // separator lower bounds
            auto sep_lower_bound_pairs = g.get_separator_lower_bounds();
            for (int k = 0; k < n; k++) {
                Cost lb = sep_lower_bound_pairs[k].first*sep_lower_bound_pairs[k].second;
                GRBLinExpr sum = 0.0;
                for (int i = 0; i < n; i++) {
                    for (int j = 0; j < n; j++) {
                        sum += z[i][j][k];
                    }
                }
                model.addConstr(sum, GRB_GREATER_EQUAL, lb);
            }

            //edge count lower bound
            auto internal_edge_count = g.num_internal_edges();
            GRBLinExpr sum = 0.0;
            for (int k = 0; k < n; k++) {
                for (int i = 0; i < n; i++) {
                    for (int j = 0; j < n; j++) {
                        sum += z[i][j][k];
                    }
                }
            }
            model.addConstr(sum, GRB_GREATER_EQUAL, internal_edge_count/2);
        }
       
        // Optimize model
        model.optimize();

        if (model.get(GRB_IntAttr_Status) != GRB_OPTIMAL) {
            std::cout << "Optimization did not result in an optimal solution." << std::endl;
            std::cout << "Status: " << model.get(GRB_IntAttr_Status) << std::endl;
        }

        // cout << "Obj: " << model.get(GRB_DoubleAttr_ObjVal) << endl;
        ret = model.get(GRB_DoubleAttr_ObjVal);
        if (!model.get(GRB_IntAttr_SolCount)) ret = 0;

        // clean up heap mallocs
        for (int i = 0; i < n; i++){
            for (int j = 0; j < n; j++){
                delete[] z[i][j];
            }
            delete[] z[i];
            delete[] x[i];
            delete[] e[i];
        }
        delete[] z;
        delete[] x;
        delete[] e;

    } catch(GRBException e) {
        std::cout << "Error code = " << e.getErrorCode() << std::endl;
        std::cout << e.getMessage() << std::endl;
    } catch(...) {
        std::cout << "Exception during optimization" << std::endl;
    } 
    return ret;
}   // end Order ILP

 /*
  *
  * End Total Order ILP
  *
 */

 /*
  *
  * Chen et al. Scarcity ILP
  *
 */

uint64_t chen_scarcity_ilp(const SparseGraph& g,
                const std::vector<size_t>& S,
                const std::vector<size_t>& T,
                int timeout = 0,
                int threads = 1) {

    const size_t N = g.num_vertices();
    // if (N > 22) return -1;
    const size_t N_internal = g.num_internal_vertices();

    const size_t n = g.size();
    std::vector<unsigned char> in_ST(n, 0);
    for (auto v : S) if (v < n) in_ST[v] = 1;
    for (auto v : T) if (v < n) in_ST[v] = 1;

    Cost ret = -1;
    try {

        // Create an environment
        GRBEnv env = GRBEnv(true);
        env.set("LogFile", "mip1.log");
        env.set(GRB_IntParam_OutputFlag, 0);
        env.start();

        // Create an empty model
        GRBModel model = GRBModel(env);
        if (timeout > 0) model.set(GRB_DoubleParam_TimeLimit, timeout);
        model.set(GRB_IntParam_Threads, threads);

        // Variables

        // c_ijt = 1 iff (i, j) is an edge at time t
        // d_ijt = 1 iff (i, j) is deleted at time t
        // f_ijt = 1 iff (i, j) created (possibly redundantly) at time t
        // b_ijt = 1 iff (i, j) redundantly created at time t
        // x_it = 1 iff vertex i is eliminated at time t
        GRBVar ***c = new GRBVar**[n];
        GRBVar ***d = new GRBVar**[n];
        GRBVar ***f = new GRBVar**[n];
        GRBVar ***b = new GRBVar**[n];
        GRBVar **x = new GRBVar*[n];
        for (int i = 0; i < n; i++) {
            c[i] = new GRBVar*[n];
            d[i] = new GRBVar*[n];
            f[i] = new GRBVar*[n];
            b[i] = new GRBVar*[n];
            x[i] = new GRBVar[N_internal + 1];
            for (int j = 0; j < n; j++) {
                c[i][j] = new GRBVar[N_internal + 1];
                d[i][j] = new GRBVar[N_internal + 1];
                f[i][j] = new GRBVar[N_internal + 1];
                b[i][j] = new GRBVar[N_internal + 1];
                for (int t = 0; t < N_internal + 1; t++){
                    double c_lb = 0.0, d_lb = 0.0, f_lb = 0.0, b_lb = 0.0;
                    double c_ub = 1.0, d_ub = 1.0, f_ub = 1.0, b_ub = 1.0;
                    if (t == 0) {
                        d_ub = 0.0;
                        f_ub = 0.0;
                        b_ub = 0.0;
                        if (g.is_adj(i, j)){c_lb = 1.0;}
                        else {c_ub = 0.0;};
                    }
                    c[i][j][t] = model.addVar(c_lb, c_ub, 0, GRB_BINARY, "c_"+itos(i)+","+itos(j)+","+itos(t));
                    d[i][j][t] = model.addVar(d_lb, d_ub, 0, GRB_BINARY, "d_"+itos(i)+","+itos(j)+","+itos(t));
                    f[i][j][t] = model.addVar(f_lb, f_ub, 0, GRB_BINARY, "f_"+itos(i)+","+itos(j)+","+itos(t));
                    b[i][j][t] = model.addVar(b_lb, b_ub, 0, GRB_BINARY, "b_"+itos(i)+","+itos(j)+","+itos(t));
                    if (j == 0) {
                        double x_lb = 0.0, x_ub = (t == 0 or in_ST[i]) ? 0.0 : 1.0;
                        x[i][t] = model.addVar(x_lb, x_ub, 0, GRB_BINARY, "x_"+itos(i)+","+itos(t));
                    }
                }
            }
        }

        // Objective: maximize sum across tij of d_ijt - (f_ijt - b_ijt)
        GRBLinExpr obj_expr = 0.0;
        for (int t = 1; t < N_internal+1; t++) {
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    obj_expr += d[i][j][t] - f[i][j][t] + b[i][j][t];
                }
            }
        }
        model.setObjective(obj_expr, GRB_MAXIMIZE);

        // Constraints

        // At most one vertex eliminated at every timestep. No vertex eliminated at t = 0
        for (int t = 0; t < N_internal + 1; t++){
            GRBLinExpr eq = 0.0;
            for (int i = 0; i < n; i++) {
                eq += x[i][t];
            }
            model.addConstr(eq, GRB_LESS_EQUAL, (t == 0) ? 0.0 : 1.0);
        }

        // Each internal vertex eliminated at most once
        // Sources and sinks are not eliminated
        for (int i = 0; i < n; i++) {
            GRBLinExpr eq = 0.0;
            for (int t = 0; t < N_internal + 1; t++){
                eq += x[i][t];
            }
            model.addConstr(eq, GRB_LESS_EQUAL, (in_ST[i]) ? 0.0 : 1.0);
        }

        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                for (int t = 1; t < N_internal+1; t++){

                    // (i, j) must be deleted at time t if it exists at t - 1 and i or j is eliminated at t.
                    model.addConstr(d[i][j][t], GRB_GREATER_EQUAL, x[i][t] + c[i][j][t-1] - 1);
                    model.addConstr(d[i][j][t], GRB_GREATER_EQUAL, x[j][t] + c[i][j][t-1] - 1);

                    // (i, j) is not deleted unless at least one of i or j is eliminated
                    model.addConstr(d[i][j][t], GRB_LESS_EQUAL, x[i][t] + x[j][t]);

                    // (i, j) is not deleted unless it exists
                    model.addConstr(d[i][j][t], GRB_LESS_EQUAL, c[i][j][t-1]);

                    // (i, j) exists if it is created
                    model.addConstr(c[i][j][t], GRB_GREATER_EQUAL, f[i][j][t]);

                    // (i, j) does not exist if it is deleted
                    model.addConstr(c[i][j][t], GRB_LESS_EQUAL, 1 - d[i][j][t]);

                    // the following two constraints are as formulated in Chen et al.
                    model.addConstr(c[i][j][t], GRB_LESS_EQUAL, c[i][j][t-1] + f[i][j][t] + d[i][j][t]);
                    model.addConstr(c[i][j][t], GRB_GREATER_EQUAL, c[i][j][t-1] - (f[i][j][t] + d[i][j][t]));

                    // (i, j) is created if both (i, k) and (k, j) are deleted
                    for (int k = 0; k < n; k++) {
                        if (!in_ST[k]){
                            model.addConstr(f[i][j][t], GRB_GREATER_EQUAL, d[i][k][t] + d[k][j][t] - 1);
                        }
                    }
                    // (i, j) is not created if no arc out of i is deleted
                    // (i, j) is not created if no arc into j is deleted
                    GRBLinExpr outi = 0.0, inj = 0.0;
                    for (int k = 0; k < n; k++) {
                        outi += d[i][k][t];
                        inj += d[k][j][t];
                    }
                    model.addConstr(f[i][j][t], GRB_LESS_EQUAL, outi);
                    model.addConstr(f[i][j][t], GRB_LESS_EQUAL, inj);

                    // (i, j) is redundantly created if it is created and it already exists
                    model.addConstr(b[i][j][t], GRB_GREATER_EQUAL, f[i][j][t] + c[i][j][t-1] - 1);

                    // (i, j) is not redundantly created if it is not created
                    model.addConstr(b[i][j][t], GRB_LESS_EQUAL, f[i][j][t]);

                    // (i, j) is not redundantly created if it does not already exist
                    model.addConstr(b[i][j][t], GRB_LESS_EQUAL, c[i][j][t-1]);

                }
            }
        }
        // vertices eliminated in consecutive timesteps
        for (int t = 1; t < N_internal; t++) {
            GRBLinExpr sumt = 0.0, sumtplusone = 0.0;
            for (int i = 0; i < n; i++) {
                if (!in_ST[i]) {
                    sumt += x[i][t];
                    sumtplusone += x[i][t+1];
                }
            }
            model.addConstr(sumt, GRB_GREATER_EQUAL, sumtplusone);
        }

        // Optimize model
        model.optimize();

        // cout << "Obj: " << model.get(GRB_DoubleAttr_ObjVal) << endl;
        ret = g.num_edges() - model.get(GRB_DoubleAttr_ObjVal);
        if (!model.get(GRB_IntAttr_SolCount)) ret = 0;

        // clean up heap mallocs
        for (int i = 0; i < n; i++){
            for (int j = 0; j < n; j++){
                delete[] c[i][j];
                delete[] d[i][j];
                delete[] f[i][j];
                delete[] b[i][j];
            }
            delete[] c[i];
            delete[] d[i];
            delete[] f[i];
            delete[] b[i];
            delete[] x[i];
        }
        delete[] c;
        delete[] d;
        delete[] f;
        delete[] b;
        delete[] x;

    } catch(GRBException e) {
        std::cout << "Error code = " << e.getErrorCode() << std::endl;
        std::cout << e.getMessage() << std::endl;
    } catch(...) {
        std::cout << "Exception during optimization" << std::endl;
    }
    return ret;

}   // end chen_scarcity_ilp

 /*
  *
  * End Chen et al. Scarcity ILP
  *
 */

 /*
  *
  * New Scarcity ILP
  *
 */

uint64_t new_scarcity_ilp(const SparseGraph& g,
                const std::vector<size_t>& S,
                const std::vector<size_t>& T,
                int timeout = 0,
                int threads = 1) {
    
    const size_t N = g.    num_vertices();
    // if (N > 22) return -1;
    const size_t N_internal = g.num_internal_vertices();

    const size_t n = g.size();
    std::vector<unsigned char> in_ST(n, 0);
    for (auto v : S) if (v < n) in_ST[v] = 1;
    for (auto v : T) if (v < n) in_ST[v] = 1;

    Cost ret = -1;
    try {

        // Create an environment
        GRBEnv env = GRBEnv(true);
        env.set("LogFile", "mip1.log");
        env.set(GRB_IntParam_OutputFlag, 0);
        env.start();

        // Create an empty model
        GRBModel model = GRBModel(env);
        if (timeout > 0) model.set(GRB_DoubleParam_TimeLimit, timeout);
        model.set(GRB_IntParam_Threads, threads);

        // Variables

        // x_i = 1 iff x is eliminated
        // y_ij = 1 iff (i, j) is an arc in the final graph
        // z_ij = 1 iff there exists an i --> j path with every internal vertex eliminated
        GRBVar *x = new GRBVar[n];
        GRBVar **y = new GRBVar*[n];
        GRBVar **z = new GRBVar*[n];
        for (int i = 0; i < n; i++) {
            x[i] = model.addVar(0.0, (in_ST[i]) ? 0.0 : 1.0, 0.0, GRB_BINARY, "x_"+itos(i));
            y[i] = new GRBVar[n];
            z[i] = new GRBVar[n];
            for (int j = 0; j < n; j++) {
                y[i][j] = model.addVar(0.0, 1.0, 0.0, GRB_BINARY, "y_"+itos(i)+","+itos(j));
                z[i][j] = model.addVar(0.0, 1.0, 0.0, GRB_BINARY, "z_"+itos(i)+","+itos(j));
            }
        }

        // Objective: minimize sum of y_ij variables
        GRBLinExpr obj_expr = 0.0;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                obj_expr += y[i][j];
            }
        }
        model.setObjective(obj_expr, GRB_MINIMIZE);

        // Constraints

        // If i, j adjacent, then there is a path with all internal vertices eliminated (vacuously)
        for (int i = 0; i < n; i++) {
            for (const auto& j : g.out_neighbors(i)) {
                model.addConstr(z[i][j], GRB_EQUAL, 1.0);
            }
        }

        // If k is an out nbr of i, k is eliminated, and there is an eliminated k -> j path,
        // then there is an eliminated i -> j path.
        for (int i = 0; i < n; i++) {
            for (const auto& k : g.out_neighbors(i)) {
                for (int j = 0; j < n; j++) {
                    model.addConstr(z[i][j], GRB_GREATER_EQUAL, z[k][j] + x[k] - 1);
                }
            }
        }

        // If there is an eliminated i -> j path and neither i nor j is eliminated,
        // then (i, j) is an arc in the final graph
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                model.addConstr(y[i][j], GRB_GREATER_EQUAL, z[i][j] - x[i] - x[j]);
            }
        }

        // Optimize model
        model.optimize();

        // cout << "Obj: " << model.get(GRB_DoubleAttr_ObjVal) << endl;
        ret = model.get(GRB_DoubleAttr_ObjVal);
        if (!model.get(GRB_IntAttr_SolCount)) ret = 0;

        // clean up heap mallocs
        for (int i = 0; i < n; i++){
            delete[] y[i];
            delete[] z[i];
        }
        delete[] x;
        delete[] y;
        delete[] z;

    } catch(GRBException e) {
        std::cout << "Error code = " << e.getErrorCode() << std::endl;
        std::cout << e.getMessage() << std::endl;
    } catch(...) {
        std::cout << "Exception during optimization" << std::endl;
    }
    return ret;

}   // end new_scarcity_ilp

 /*
  *
  * End New Scarcity ILP
  *
 */

} // namespace algs
} // namespace ilp
