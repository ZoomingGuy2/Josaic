// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_VERBOSE_HPP
#define JOSAIC_VERBOSE_HPP

#include "Input.hpp"
#include "Matrix.hpp"
#include "Simulation.hpp"

// What the option -V prints
namespace josaic::engine::Verbose {

void print_circuit(const Input& input, const Matrix& matrix);
void print_run(const Input& input, const Simulation& simulation);

} // namespace josaic::engine::Verbose

#endif // JOSAIC_VERBOSE_HPP
