// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "AnalysisType.hpp"
#include "CliOptions.hpp"
#include "Errors.hpp"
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

#include <iostream>

using namespace josaic::engine;

int main(int argc, const char** argv) {
    try {
        if (argc < 2) { throw std::runtime_error("Expected variant bitmask: reduction=1, compact=2, direct=4, parallel=8, tune=16, nodal=32, symmetric=64, vector=128"); }
        const int variant = std::stoi(argv[1]);
        --argc; ++argv;
        // Before anything. Display versioning info.
        CliOptions::version_info();
        // Parse input arguments for command line interface
        auto  cli_options = CliOptions::parse(argc, argv);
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
        Simulation sObj(iObj, mObj, {bool(variant & 1), bool(variant & 2), bool(variant & 4), bool(variant & 8), 0, bool(variant & 16), bool(variant & 32), bool(variant & 64), bool(variant & 128)});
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
            std::cout << "Effective timestep (s): " << Misc::precise_to_string(iObj.transSim.tstep())
                      << "\nComputed samples: " << sObj.results.timeAxis.size() << "\n";
        }
        // Create an output object
        Output     oObj(iObj, mObj, sObj);
        // Finish
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "\nE: " << error.what() << "\n";
        return 1;
    }
}
