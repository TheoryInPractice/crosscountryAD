#pragma once
#ifdef MODULES
import std;
#else
#include <iostream>
#endif

// namespace util {
// namespace logging {

// #ifndef FAST
// template <typename... T>
// void log(std::format_string<T...> fmt, T &&...args) {
//     std::println(std::cerr, fmt, std::forward<T>(args)...);
// }
// #else
// #define log(...) (void)0;
// #endif

// }
// }