// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "Run.hpp"

#include "RelevantTrace.hpp"

namespace josaic::engine {

void prepare_run(Input& input, Matrix& matrix, const std::function<void()>& built) {
    read_transient(input.controls, input.transSim, input.parameters);
    input.netlist.release_layout();
    matrix.create_matrix(input);
    built();
    find_relevant_traces(input, matrix);
}

void simulate_run(Input& input, Matrix& matrix, SimulationOptions options, const std::function<Input()>& expand_again,
                  const std::function<void(const Simulation&)>& finished, Output& output) {
    if (expand_again) {
        options.reloadRetryData = [&expand_again](Input& retried) { retried.netlist.take_expansion(expand_again().netlist); };
        input.netlist.release_retry_data();
    }
    Simulation simulation(input, matrix, std::move(options));
    finished(simulation);
    // The results have the requested histories. The rest makes room for the output.
    simulation.release_runtime_storage();
    matrix.release_simulation_storage();
    input.netlist.release_retry_data();
    output.write_output(input, matrix, simulation);
}

} // namespace josaic::engine
