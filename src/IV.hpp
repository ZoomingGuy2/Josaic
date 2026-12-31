// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_IV_HPP
#define JOSAIC_IV_HPP

#include "Input.hpp"

#include <string>
#include <utility>
#include <vector>

namespace josaic::engine {

struct IvPoints {
    std::string                            model;
    std::vector<std::pair<double, double>> points; // voltage, current
};
// The curve of one line: IV model largest-current file [options]
IvPoints calculate_iv(const tokens_t& line, const Input& input);

// Calculates and writes the curves of all .iv lines.
void write_iv_curves(const Input& input);

} // namespace josaic::engine

#endif // JOSAIC_IV_HPP
