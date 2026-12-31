// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_RUN_HPP
#define JOSAIC_RUN_HPP

#include "Input.hpp"
#include "Matrix.hpp"
#include "Output.hpp"
#include "Simulation.hpp"

#include <functional>

// One run, from the expanded netlist to the output, for the program and the library.
namespace josaic::engine {

// The devices are there when built() is called, but not yet the output requests.
void prepare_run(Input& input, Matrix& matrix, const std::function<void()>& built = [] {});

// The netlist is the largest thing that only a retry with a smaller timestep needs. It is released, and expand_again()
// returns it if it is needed after all. Without that function it stays.
struct RunSteps {
    std::function<Input()>                 expand_again;
    std::function<void(const Simulation&)> finished;
};
void simulate_run(Input& input, Matrix& matrix, SimulationOptions options, const RunSteps& steps, Output& output);

} // namespace josaic::engine

#endif // JOSAIC_RUN_HPP
