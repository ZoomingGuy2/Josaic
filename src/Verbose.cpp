// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "Verbose.hpp"

#include "Misc.hpp"

#include <iomanip>
#include <iostream>

using namespace josaic::engine;

void Verbose::handle_verbosity(const int64_t& vl, const Input& iObj, const Matrix& mObj) {
    switch (vl) {
        case 0: break;
        case 1: print_circuit_stats(iObj, mObj); break;
        case 2:
            print_parameters(iObj);
            print_circuit_stats(iObj, mObj);
            break;
        case 3:
            print_expanded_netlist(iObj);
            print_parameters(iObj);
            print_circuit_stats(iObj, mObj);
            break;
        default: warn::with("Verbosity", "No such verbosity level: " + std::to_string(vl) + "\nContinuing with maximum verbosity."); break;
    }
}

void Verbose::print_circuit_stats(const Input& iObj, const Matrix& mObj) {
    std::cout << "Printing circuit statistics:" << std::endl;
    // Print the total main design lines
    std::cout << std::left << std::setw(26) << "Main design lines:" << iObj.netlist.maindesignLines << "\n";
    // Print the total number of subcircuits lines
    std::cout << std::left << std::setw(26) << "Subcircuit count:" << iObj.netlist.subcktTotal << "\n";
    // Print the total component count
    std::cout << std::left << std::setw(26) << "Component count:" << mObj.components.devices.size() << "\n";
    // Print the total non-zero count
    std::cout << std::left << std::setw(26) << "Non-zero count:" << mObj.nz.size() << "\n";
    // Print matrix dimensions
    std::cout << std::left << std::setw(26) << "MxN size:" << mObj.rp.size() << "x" << mObj.rp.size() << "\n";
    // Print the total jj count
    if (mObj.components.of<JJ>().size() != 0) {
        std::cout << std::left << std::setw(26) << "JJ count:" << mObj.components.of<JJ>().size() << "\n";
    }
    // Print the total inductor count
    if (mObj.components.of<Inductor>().size() != 0) {
        std::cout << std::left << std::setw(26) << "Inductor count:" << mObj.components.of<Inductor>().size() << "\n";
    }
    // Print the total Mutual inductance count
    if (mObj.components.mutualinductances.size() != 0) {
        std::cout << std::left << std::setw(26)
                  << "Mutual inductance count:" << mObj.components.mutualinductances.size() << "\n";
    }
    // Print the total resistor count
    if (mObj.components.of<Resistor>().size() != 0) {
        std::cout << std::left << std::setw(26) << "Resistor count:" << mObj.components.of<Resistor>().size() << "\n";
    }
    // Print the total capacitor count
    if (mObj.components.of<Capacitor>().size() != 0) {
        std::cout << std::left << std::setw(26) << "Capacitor count:" << mObj.components.of<Capacitor>().size()
                  << "\n";
    }
    // Print the total Current source count
    if (mObj.components.currentsources.size() != 0) {
        std::cout << std::left << std::setw(26) << "Current source count:" << mObj.components.currentsources.size()
                  << "\n";
    }
    // Print the total Voltage source count
    if (mObj.components.of<VoltageSource>().size() != 0) {
        std::cout << std::left << std::setw(26) << "Voltage source count:" << mObj.components.of<VoltageSource>().size() << "\n";
    }
    // Print the total Phase source count
    if (mObj.components.of<PhaseSource>().size() != 0) {
        std::cout << std::left << std::setw(26) << "Phase source count:" << mObj.components.of<PhaseSource>().size() << "\n";
    }
    // Print the total TX line count
    if (mObj.components.of<TransmissionLine>().size() != 0) {
        std::cout << std::left << std::setw(26) << "TX line count:" << mObj.components.of<TransmissionLine>().size() << "\n";
    }
    // Print the total CCCS count
    if (mObj.components.of<CCCS>().size() != 0) {
        std::cout << std::left << std::setw(26) << "CCCS count:" << mObj.components.of<CCCS>().size() << "\n";
    }
    // Print the total CCVS count
    if (mObj.components.of<CCVS>().size() != 0) {
        std::cout << std::left << std::setw(26) << "CCVS count:" << mObj.components.of<CCVS>().size() << "\n";
    }
    // Print the total VCCS count
    if (mObj.components.of<VCCS>().size() != 0) {
        std::cout << std::left << std::setw(26) << "VCCS count:" << mObj.components.of<VCCS>().size() << "\n";
    }
    // Print the total VCVS count
    if (mObj.components.of<VCVS>().size() != 0) {
        std::cout << std::left << std::setw(26) << "VCVS count:" << mObj.components.of<VCVS>().size() << "\n";
    }
    std::cout << std::endl;
}

void Verbose::print_parameters(const Input& iObj) {
    if (iObj.parameters.size() != 0) {
        std::cout << "Printing parsed parameters" << std::endl;
        tokens_t sortedParams;
        for (auto i : iObj.parameters) {
            std::stringstream value;
            if (i.second.get_value()) { value << std::scientific << std::setprecision(6) << *i.second.get_value(); }
            else { value << "default expression: " << i.second.get_expression(); }
            sortedParams.emplace_back(i.first.subcircuit().value_or("") + " : " + i.first.name() + " = " + value.str());
        }
        std::sort(sortedParams.begin(), sortedParams.end());
        for (auto i : sortedParams) { std::cout << i << std::endl; }
        std::cout << std::endl;
    }
}

void Verbose::print_expanded_netlist(const Input& iObj) {
    std::cout << "Printing expanded netlist:" << std::endl;
    // Print the entire expanded netlist to standard output
    for (const auto& i : iObj.netlist.expNetlist) { std::cout << Misc::vector_to_string(i.first) << std::endl; }
    std::cout << std::endl;
}
