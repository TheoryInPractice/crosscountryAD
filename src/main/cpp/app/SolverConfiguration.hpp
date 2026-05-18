#pragma once

#include "../external/CLI11.hpp"
#include "../util/log.hpp"
#include "../algs/ilp.hpp"

namespace app {
namespace solver {

enum Algorithm {
    FORWARD,
    REVERSE,
    MARKOWITZ,
    RELATIVE_MARKOWITZ,
    ARC_COUNT,
    ARC_COUNT_SIMPLE,
    PATHCOUNT,
    NAUMANN_SA,
    FORWARD_SCARCITY,
    REVERSE_SCARCITY,
    MARKOWITZ_SCARCITY,
    RELATIVE_MARKOWITZ_SCARCITY,
    ARC_COUNT_SCARCITY,
    ARC_COUNT_SIMPLE_SCARCITY,
    PATHCOUNT_SCARCITY,
    MCMC_SCARCITY,
    DP,
    MTMR,
    LMMD,
    PATHLENGTH,
    MTMR_SCARCITY,
    LMMD_SCARCITY,
    PATHLENGTH_SCARCITY,
    DIFF_MIN_COST,
    DIFF_MIN_COST_SCARCITY,
    ONE_STEP_ANTICIPATION,
    ONE_STEP_ANTICIPATION_SCARCITY,
    CHEN_ILP,
    YO_ILP,
    ORDER_ILP,
    CHEN_SCARCITY_ILP,
    NEW_SCARCITY_ILP,
    MIDDLEOUT,
    MIDDLEOUT_SCARCITY,
};

class SolverConfiguration {
    public:
        bool exit = false;
        int status_code = 0;

        std::string input_path;
        Algorithm alg = FORWARD;
        int time_limit = 0;
        int threads = 1;
        int random_seed = 42;
        algs::ilp::ChenILPMode chen_ilp_mode = algs::ilp::BASIC;
        algs::ilp::YoILPMode yo_ilp_mode = algs::ilp::YO_BASIC;
        algs::ilp::OrderILPMode order_ilp_mode = algs::ilp::ORDER_BASIC;
    
        SolverConfiguration(int argc, char* argv[]) {
            CLI::App app{"AD Solver"};

            app.add_option("input_path", input_path, "Input file path or prefix")->required();
            app.add_option("-a,--algorithm", alg, "Algorithm to use (default: forward)")
            ->option_text("ALGORITHM")
            ->transform(CLI::CheckedTransformer(alg_map_, CLI::ignore_case));
            app.add_option("--time-limit", time_limit, "Time limit in seconds")->option_text("TIME_LIMIT_SEC");
            app.add_option("--threads", threads, "Number of threads (for gurobi)")->option_text("THREADS_GUROBI");
        
            // For Chen ILP
            app.add_option("--chen_ilp_mode", chen_ilp_mode, "Mode for Chen ILP (default: basic)")
            ->option_text("CHEN_ILP_MODE")
            ->transform(CLI::CheckedTransformer(chen_ilp_map_, CLI::ignore_case));
            
            // For Yo ILP
            app.add_option("--yo_ilp_mode", yo_ilp_mode, "Mode for Yo ILP (default: basic)")
            ->option_text("YO_ILP_MODE")
            ->transform(CLI::CheckedTransformer(yo_ilp_map_, CLI::ignore_case));  

            // For Order ILP
            app.add_option("--order_ilp_mode", order_ilp_mode, "Mode for order ILP (default: basic)")
            ->option_text("ORDER_ILP_MODE")
            ->transform(CLI::CheckedTransformer(order_ilp_map_, CLI::ignore_case));  

            // For randomness
            app.add_option("--random-seed", random_seed, "Random Seed (default: 42)")
            ->option_text("RANDOM_SEED")
            ->default_val(42);
        
            try {
                app.parse(argc, argv);
            } catch (CLI::ParseError const& e) {
                exit = true;
                status_code = app.exit(e);
            }
        }

    private:
        std::map<std::string, Algorithm> alg_map_{
            {"forward", FORWARD},                
            {"reverse", REVERSE},              
            {"markowitz", MARKOWITZ},           
            {"relative-markowitz", RELATIVE_MARKOWITZ},  
            {"arc-count", ARC_COUNT},  
            {"arc-count-simple", ARC_COUNT_SIMPLE},  
            {"pathcount", PATHCOUNT},
            {"naumann-sa", NAUMANN_SA},  
            {"forward-scarcity", FORWARD_SCARCITY},                
            {"reverse-scarcity", REVERSE_SCARCITY},              
            {"markowitz-scarcity", MARKOWITZ_SCARCITY},           
            {"relative-markowitz-scarcity", RELATIVE_MARKOWITZ_SCARCITY},  
            {"arc-count-scarcity", ARC_COUNT_SCARCITY},  
            {"arc-count-simple-scarcity", ARC_COUNT_SIMPLE_SCARCITY},  
            {"pathcount-scarcity", PATHCOUNT_SCARCITY},
            {"mcmc-scarcity", MCMC_SCARCITY},
            {"dp", DP},
            {"mtmr", MTMR},
            {"lmmd", LMMD},
            {"pathlength", PATHLENGTH},
            {"mtmr-scarcity", MTMR_SCARCITY},
            {"lmmd-scarcity", LMMD_SCARCITY},
            {"pathlength-scarcity", PATHLENGTH_SCARCITY},
            {"diff-min-cost", DIFF_MIN_COST},
            {"diff-min-cost-scarcity", DIFF_MIN_COST_SCARCITY},
            {"one-step-anticipation", ONE_STEP_ANTICIPATION},
            {"one-step-anticipation-scarcity", ONE_STEP_ANTICIPATION_SCARCITY},   
            {"chen-ilp", CHEN_ILP},
            {"yo-ilp", YO_ILP},
            {"order-ilp", ORDER_ILP},
            {"chen-scarcity-ilp", CHEN_SCARCITY_ILP},
            {"new-scarcity-ilp", NEW_SCARCITY_ILP},
            {"middleout", MIDDLEOUT},
            {"middleout-scarcity", MIDDLEOUT_SCARCITY},    
        };
        char const* algorithm_options = "forward, reverse, markowitz, relative-markowitz, arc-count, arc-count-simple, pathcount, naumann-sa, forward-scarcity, reverse-scarcity, markowitz-scarcity, relative-markowitz-scarcity, arc-count-scarcity, arc-count-simple-scarcity, pathcount-scarcity, dp, mtmr, lmmd, pathlength, mtmr-scarcity, lmmd-scarcity, pathlength-scarcity, chen-ilp, yo-ilp, order-ilp, chen-scarcity-ilp, new-scarcity-ilp, middleout, middleout-scarcity, mcmc-scarcity, diff-min-cost, diff-min-cost-scarcity, one-step-anticipation, one-step-anticipation-scarcity";
        
        
        std::map<std::string, algs::ilp::ChenILPMode> chen_ilp_map_{
            {"basic", algs::ilp::BASIC},
            {"reachability", algs::ilp::DISTANCE_AND_REACHABILITY},
            {"lower-bounds", algs::ilp::LOWER_BOUNDS},
            {"symmetry", algs::ilp::SYMMETRY},
            {"improved-reachability", algs::ilp::IMPROVED_DISTANCE_AND_REACHABILITY}
        };
        char const* chen_ilp_options = "basic, reachability, lower-bounds, symmetry, improved-reachability";
        
        std::map<std::string, algs::ilp::YoILPMode> yo_ilp_map_{
            {"basic", algs::ilp::YO_BASIC},
            {"reachability", algs::ilp::YO_DISTANCE_AND_REACHABILITY},
            {"lower-bounds", algs::ilp::YO_LOWER_BOUNDS},
            {"symmetry", algs::ilp::YO_SYMMETRY}
        };
        char const* yo_ilp_options = "basic, reachability, lower-bounds, symmetry";
        
        std::map<std::string, algs::ilp::OrderILPMode> order_ilp_map_{
            {"basic", algs::ilp::ORDER_BASIC},
            {"reachability", algs::ilp::ORDER_REACHABILITY},
            {"lower-bounds", algs::ilp::ORDER_LOWER_BOUNDS},
            {"preprocess", algs::ilp::ORDER_PREPROCESS}
        };
        char const* order_ilp_options = "basic, reachability, lower-bounds, preprocess";
        

};
} // namespace solver
} // namespace app
