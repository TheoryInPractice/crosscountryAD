#pragma once
#include <string>
#include <string_view>

#include "../algs/ilp.hpp"

constexpr std::string_view chenILPModeToString(algs::ilp::ChenILPMode mode) {
    switch (mode) {
        case algs::ilp::BASIC:
            return "basic";
        case algs::ilp::DISTANCE_AND_REACHABILITY:
            return "reachability";
        case algs::ilp::LOWER_BOUNDS:
            return "lower bounds";
        case algs::ilp::SYMMETRY:
            return "symmetry";
        case algs::ilp::IMPROVED_DISTANCE_AND_REACHABILITY:
            return "improved reachability";
        default:
            return "unknown";
    }
}

constexpr std::string_view yoILPModeToString(algs::ilp::YoILPMode mode) {
    switch (mode) {
        case algs::ilp::YO_BASIC:
            return "basic";
        case algs::ilp::YO_DISTANCE_AND_REACHABILITY:
            return "reachability";
        case algs::ilp::YO_LOWER_BOUNDS:
            return "lower bounds";
        case algs::ilp::YO_SYMMETRY:
            return "symmetry";
        default:
            return "unknown";
    }
}

constexpr std::string_view orderILPModeToString(algs::ilp::OrderILPMode mode) {
    switch (mode) {
        case algs::ilp::ORDER_BASIC:
            return "basic";
        case algs::ilp::ORDER_REACHABILITY:
            return "reachability";
        case algs::ilp::ORDER_LOWER_BOUNDS:
            return "lower bounds";
        case algs::ilp::ORDER_PREPROCESS:
            return "preprocess";
        default:
            return "unknown";
    }
}
