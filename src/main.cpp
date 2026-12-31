// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "CliOptions.hpp"
#include "FileNames.hpp"
#include "IV.hpp"
#include "Input.hpp"
#include "JemallocConf.hpp"
#include "Matrix.hpp"
#include "Output.hpp"
#include "Run.hpp"
#include "Verbose.hpp"

#include <functional>
#include <iostream>
#include <new>
#include <stdexcept>

using namespace josaic::engine;

namespace {

int report(const std::string& message) {
    std::cerr << "\nE: " << message << "\n" << std::endl;
    return -1;
}

Input read(const CliOptions& options) {
    Input input(options);
    input.parse_input(options.cir_file_name);
    input.netlist.expand_maindesign(input.parameters);
    return input;
}

void run(const CliOptions& options) {
    auto input = read(options);
    write_iv_curves(input);
    Matrix matrix;
    prepare_run(input, matrix, [&] {
        input.netlist.sanity_check();
        Verbose::print_circuit(input, matrix);
    });
    // The standard input can't be read again.
    std::function<Input()> again;
    if (options.cir_file_name) {
        auto quiet    = options;
        quiet.minimal = true;
        again         = [quiet] { return read(quiet); };
    }
    Output output;
    simulate_run(input, matrix, SimulationOptions::standard(options.threads, options.engine),
                 {again, [&](const Simulation& simulation) { Verbose::print_run(input, simulation); }}, output);
    output.write_files(input);
}

} // namespace

int main(int argc, const char** argv) {
#if defined(JOSAIC_HAS_JEMALLOC)
    tune_jemalloc_for_peak_rss();
#endif
    try {
        CliOptions::version_info();
        run(CliOptions::parse(FileNames::arguments(argc, argv)));
        return 0;
    } catch (const std::out_of_range&) {
        return report("Out of range error. This is a bug.\nE: Please contact the developer.");
    } catch (const std::bad_alloc&) {
        return report("Not enough memory for this simulation.");
    } catch (const std::exception& error) {
        return report(error.what());
    }
}
