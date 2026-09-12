# CrosscountryAD

Software for cross-country automatic differentiation algorithms, and integer programs.

## Requirements
 - C++23 and GCC 14
 - Gurobi 13

## Usage
 - `cd src/main/cpp`
 - `make`
 - `./ad ../../../Graphs/<graph-dir>/<graph.dot> -a <alg>`

The algorithm options and other CLI options can be found in `src/main/cpp/app/SolverConfiguration.hpp`.
