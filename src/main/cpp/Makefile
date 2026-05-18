build: ad.cpp
	g++-14 -std=gnu++23 ad.cpp util/log.hpp util/type.cpp ds/graph/graph.hpp algs/ilp.hpp algs/heuristic.hpp algs/dp.hpp external/CLI11.hpp app/SolverConfiguration.hpp -DILP -I"${GUROBI_HOME}/include" -L"${GUROBI_HOME}/lib" -lgurobi_c++ -lgurobi130
	mv a.out ad

fast: ad.cpp
	g++-14 -std=gnu++23 ad.cpp util/log.hpp util/type.cpp ds/graph/graph.hpp algs/ilp.hpp algs/heuristic.hpp algs/dp.hpp external/CLI11.hpp app/SolverConfiguration.hpp -DILP -DFAST -O3 -I"${GUROBI_HOME}/include" -L"${GUROBI_HOME}/lib" -lgurobi_c++ -lgurobi130
	mv a.out ad

chpc: ad.cpp
	g++ -std=gnu++23 ad.cpp util/log.hpp util/type.cpp ds/graph/graph.hpp algs/ilp.hpp algs/heuristic.hpp algs/dp.hpp external/CLI11.hpp app/SolverConfiguration.hpp -DILP -DFAST -O3 -I"${GUROBI_HOME}/include" -Wl,--copy-dt-needed-entries -L"${GUROBI_HOME}/lib" -lgurobi_c++ -lgurobi130
	mv a.out ad

dumb: ad.cpp
	g++-14 -std=gnu++23 ad.cpp util/log.hpp util/type.cpp ds/graph/graph.hpp algs/ilp.hpp algs/heuristic.hpp algs/dp.hpp external/CLI11.hpp app/SolverConfiguration.hpp -DFAST -O3
	mv a.out ad

clean:
	rm -f a.out ad
