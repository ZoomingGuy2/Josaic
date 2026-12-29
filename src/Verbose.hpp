// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_VERBOSE_HPP
#define JOSAIC_VERBOSE_HPP

#include "Input.hpp"
#include "Matrix.hpp"
#include "TypeDefines.hpp"

#include <string>
#include <vector>

namespace josaic::engine {

namespace Verbose {
    void handle_verbosity(const int64_t& vl, const Input& iObj, const Matrix& mObj);

    void print_circuit_stats(const Input& iObj, const Matrix& mObj);

    void print_parameters(const Input& iObj);

    void print_expanded_netlist(const Input& iObj);
} // namespace Verbose

} // namespace josaic::engine

#endif // JOSAIC_VERBOSE_HPP
