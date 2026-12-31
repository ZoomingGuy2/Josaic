// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "AnalysisType.hpp"
#include "CliOptions.hpp"
#include "Errors.hpp"
#include "FileNames.hpp"
#include "IV.hpp"
#include "Input.hpp"
#include "Matrix.hpp"
#include "Model.hpp"
#include "Misc.hpp"
#include "Noise.hpp"
#include "Output.hpp"
#include "Parameters.hpp"
#include "Simulation.hpp"
#include "Transient.hpp"
#include "Verbose.hpp"
#include "JemallocConf.hpp"

#include <iostream>

using namespace josaic::engine;

namespace {
int report(const std::string& message) {
    std::cerr << "\nE: " << message << std::endl;
    std::cerr << std::endl;
    return -1;
}
} // namespace

int main(int argc, const char** argv) {
#if defined(JOSAIC_HAS_JEMALLOC)
    tune_jemalloc_for_peak_rss();
#endif
    try {
        // Before anything. Display versioning info.
        CliOptions::version_info();
        // Parse input arguments for command line interface
        const auto               names = FileNames::arguments(argc, argv);
        std::vector<const char*> arguments;
        for (const auto& name : names) { arguments.push_back(name.c_str()); }
        auto  cli_options = CliOptions::parse(static_cast<int64_t>(arguments.size()), arguments.data());
        // Generate input object based on cli arguements
        Input iObj(cli_options);
        // Parse input file as specified by the cli arguments
        iObj.parse_input(cli_options.cir_file_name);
        // Bind parameters and models separately for each subcircuit instance.
        iObj.netlist.expand_maindesign(iObj.parameters);
        // Simulate IV curves if need be
        IV ivObj(iObj);
        // Identify the simulation parameters
        Transient::identify_simulation(iObj.controls, iObj.transSim, iObj.parameters);
        // Drop cold parse-time layout before the matrix and transient histories
        // are allocated. The expanded netlist and model table remain for retry.
        iObj.netlist.release_layout();
        // Create matrix object
        Matrix mObj;
        // Create the matrix in csr format
        mObj.create_matrix(iObj);
        // Do sanity check
        iObj.netlist.sanity_check(mObj.components);
        // Do verbosity
        Verbose::handle_verbosity(iObj.argVerb, iObj, mObj);
        //  Find the relevant traces to store
        find_relevant_traces(iObj, mObj);
        // Create a simulation object
        auto runtime = SimulationOptions::standard(cli_options.threads, cli_options.blocks, cli_options.reference);
        runtime.reduceCoupledInductors=cli_options.coupledReduction;
        if (cli_options.cir_file_name) {
            // The expanded netlist is the largest retry-only structure. The CLI
            // drops it during the transient and reparses the original input if
            // a timestep retry actually needs it again.
            runtime.reloadRetryData = [&cli_options](Input& input) {
                Input reloaded(cli_options);
                reloaded.argMin = true;
                reloaded.parse_input(cli_options.cir_file_name);
                reloaded.netlist.expand_maindesign(reloaded.parameters);
                input.netlist.expNetlist = std::move(reloaded.netlist.expNetlist);
                input.netlist.models_new = std::move(reloaded.netlist.models_new);
                input.netlist.nodeAliases = std::move(reloaded.netlist.nodeAliases);
            };
            iObj.netlist.release_retry_data();
        }
        Simulation sObj(iObj, mObj, runtime);
        if (iObj.argVerb) {
            const auto& stats = sObj.statistics();
            std::cout << "Solver unknowns: " << stats.solverUnknowns << " / " << stats.originalUnknowns
                      << "\nEliminated driven inductors: " << stats.eliminatedBranches
                      << "\nCompact junctions/resistors: " << stats.compactJunctions << " / " << stats.compactResistors << "\n";
            std::cout << "Direct reduced layout: " << (stats.directLayout ? "yes" : "no")
                      << "\nIndependent blocks/workers: " << stats.independentBlocks << " / " << stats.workers << "\n";
            std::cout << "Condensed / symmetric blocks: " << stats.condensedBlocks << " / " << stats.symmetricBlocks
                      << "\nNodal fallbacks: " << stats.nodalFallbacks
                      << "\nSymmetric fallbacks: " << stats.symmetricFallbacks
                      << "\nSIMD junctions: " << stats.vectorizedJunctions << "\n";
            if (stats.domains) {
                std::cout << "Domains / groups / separators: " << stats.domains << " / " << stats.domainGroups << " / " << stats.separators
                          << "\nGroups awake: " << 100 * stats.awakeShare << "%"
                          << "\nSteps with a junction beyond its gap: " << stats.gapSteps
                          << "\nThreads: " << stats.workers << ", together in " << 100 * stats.sharedSteps << "% of the steps\n";
            } else if (!stats.domainsDeclined.empty()) { std::cout << "Domain solver not used: " << stats.domainsDeclined << "\n"; }
            std::cout << "Effective timestep (s): " << Misc::precise_to_string(iObj.transSim.tstep())
                      << "\nComputed samples: " << sObj.results.simulatedSteps << "\n";
        }
        // The transient result already owns the requested histories; release
        // solver and matrix/component storage before output buffers grow.
        sObj.release_runtime_storage();
        mObj.release_simulation_storage();
        iObj.netlist.release_retry_data();
        // Create an output object
        Output     oObj(iObj, mObj, sObj, true);
        // Finish
        return 0;
    } catch (std::runtime_error& formattedMessage) {
        // Catch any thrown error messages
        return report(formattedMessage.what());
    } catch (std::out_of_range&) {
        // Catch any Out of Range exceptions and print something user readable
        return report("Out of range error. This is a bug.\nE: Please contact the developer.");
    } catch (const std::bad_alloc&) {
        return report("Not enough memory for this simulation.");
    } catch (const std::exception& error) {
        return report(error.what());
    }
}
