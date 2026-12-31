// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "Verbose.hpp"

#include "Misc.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace josaic::engine {
namespace {

template <class Value> void print_line(const std::string& name, const Value& value) {
    std::cout << std::left << std::setw(26) << name + ":" << value << "\n";
}

void print_counts(const Input& input, const Matrix& matrix) {
    const auto& c = matrix.components;
    std::cout << "Printing circuit statistics:\n";
    print_line("Main design lines", input.netlist.maindesignLines);
    print_line("Subcircuit count", input.netlist.subcktTotal);
    print_line("Component count", c.devices.size());
    print_line("Non-zero count", matrix.nz.size());
    print_line("MxN size", std::to_string(matrix.rp.size()) + "x" + std::to_string(matrix.rp.size()));
    const std::pair<const char*, size_t> counts[] = {
        {"JJ", c.of<JJ>().size()},
        {"Inductor", c.of<Inductor>().size()},
        {"Mutual inductance", c.mutualinductances.size()},
        {"Resistor", c.of<Resistor>().size()},
        {"Capacitor", c.of<Capacitor>().size()},
        {"Current source", c.currentsources.size()},
        {"Voltage source", c.of<VoltageSource>().size()},
        {"Phase source", c.of<PhaseSource>().size()},
        {"TX line", c.of<TransmissionLine>().size()},
        {"CCCS", c.of<CCCS>().size()},
        {"CCVS", c.of<CCVS>().size()},
        {"VCCS", c.of<VCCS>().size()},
        {"VCVS", c.of<VCVS>().size()}};
    for (const auto& [name, count] : counts) {
        if (count != 0) { print_line(std::string(name) + " count", count); }
    }
    std::cout << std::endl;
}

void print_parameters(const Input& input) {
    if (input.parameters.empty()) { return; }
    tokens_t lines;
    for (const auto& [name, parameter] : input.parameters) {
        std::ostringstream line;
        line << name.scope.value_or("") << " : " << name.name << " = ";
        if (parameter.value) { line << std::scientific << std::setprecision(6) << *parameter.value; }
        else { line << "default expression: " << parameter.expression; }
        lines.push_back(line.str());
    }
    std::sort(lines.begin(), lines.end());
    std::cout << "Printing parsed parameters\n";
    for (const auto& line : lines) { std::cout << line << "\n"; }
    std::cout << std::endl;
}

void print_netlist(const Input& input) {
    std::cout << "Printing expanded netlist:\n";
    for (const auto& element : input.netlist.expNetlist) { std::cout << Misc::vector_to_string(element.first) << "\n"; }
    std::cout << std::endl;
}

} // namespace

void Verbose::print_circuit(const Input& input, const Matrix& matrix) {
    if (input.argVerb >= 3) { print_netlist(input); }
    if (input.argVerb >= 2) { print_parameters(input); }
    if (input.argVerb >= 1) { print_counts(input, matrix); }
}

void Verbose::print_run(const Input& input, const Simulation& simulation) {
    if (input.argVerb == 0) { return; }
    const auto& s = simulation.statistics();
    std::cout << "Solver unknowns: " << s.solverUnknowns << " / " << s.originalUnknowns
              << "\nEliminated driven inductors: " << s.eliminatedBranches
              << "\nCompact junctions/resistors: " << s.compactJunctions << " / " << s.compactResistors
              << "\nDirect reduced layout: " << (s.directLayout ? "yes" : "no")
              << "\nIndependent blocks/workers: " << s.independentBlocks << " / " << s.workers
              << "\nCondensed / symmetric blocks: " << s.condensedBlocks << " / " << s.symmetricBlocks
              << "\nNodal fallbacks: " << s.nodalFallbacks
              << "\nSymmetric fallbacks: " << s.symmetricFallbacks
              << "\nSIMD junctions: " << s.vectorizedJunctions << "\n";
    if (s.domains != 0) {
        std::cout << "Domains / groups / separators: " << s.domains << " / " << s.domainGroups << " / " << s.separators
                  << "\nGroups awake: " << 100 * s.awakeShare << "%"
                  << "\nSteps with a junction beyond its gap: " << s.gapSteps
                  << "\nThreads: " << s.workers << ", together in " << 100 * s.sharedSteps << "% of the steps\n";
    } else if (!s.domainsDeclined.empty()) { std::cout << "Domain solver not used: " << s.domainsDeclined << "\n"; }
    std::cout << "Effective timestep (s): " << Misc::precise_to_string(input.transSim.tstep)
              << "\nComputed samples: " << simulation.results.simulatedSteps << "\n";
}

} // namespace josaic::engine
