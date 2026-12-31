// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "IV.hpp"

#include "Errors.hpp"
#include "FileNames.hpp"
#include "Matrix.hpp"
#include "Misc.hpp"
#include "Parameters.hpp"
#include "Simulation.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>

namespace josaic::engine {
namespace {

struct Request {
    std::string model;
    string_o    subcircuit;
    double      largest = 0, step = 25E-7; // currents
    double      tstep = 0.05E-12, tstop = 500E-12;
    double_o    tstart, gate;
};

Request read_request(const tokens_t& line, const Input& input) {
    const auto text = [&] { return Misc::vector_to_string(line); };
    if (line.size() < 4) { fail::iv(text()); }
    const auto name = Misc::tokenize(line[1], ".|");
    Request    r;
    r.model = name.at(0);
    if (name.size() > 1) { r.subcircuit = name[1]; }
    if (input.netlist.modelLines.count({r.model, r.subcircuit}) == 0) {
        fail::with("Controls", "The requested model was not found.\n" + r.model + (r.subcircuit ? "|" + *r.subcircuit : "") + "\nPlease ensure the model exists in the netlist.\n");
    }
    r.largest = parse_param(line[2], input.parameters);
    if (!std::isfinite(r.largest) || r.largest <= 0.0) { fail::iv("IV Imax must be > 0: " + text()); }
    const std::map<std::string, std::function<void(double)>> options = {
        {"GTJJ", [&](double x) { r.gate = x; }},   {"STEP", [&](double x) { r.step = x; }},   {"ISTEP", [&](double x) { r.step = x; }},
        {"TSTEP", [&](double x) { r.tstep = x; }}, {"TSTOP", [&](double x) { r.tstop = x; }}, {"TSTART", [&](double x) { r.tstart = x; }}};
    for (size_t k = 4; k < line.size(); ++k) {
        const auto equals = line[k].find('=');
        const auto option = options.find(line[k].substr(0, equals));
        if (equals == std::string::npos || option == options.end()) { fail::iv("Unknown IV option: " + line[k]); }
        option->second(parse_param(line[k].substr(equals + 1), input.parameters));
    }
    if (r.gate && !std::isfinite(*r.gate)) { fail::iv("GTJJ must be a finite voltage"); }
    if (!std::isfinite(r.step) || r.step <= 0.0) { fail::iv("IV STEP must be > 0: " + text()); }
    return r;
}

// One junction with a current source, last in the netlist. set_bias() gives it its values.
Input test_circuit(const Request& r, const Input& input) {
    Input  test  = input;
    double start = r.tstart.value_or(r.tstop / 2);
    test.controls = {{"PRINT", "V(B01)"}};
    // A type-level model IV uses that definition's defaults, independently of
    // any instantiated copies and their overrides. Resolve only this scope.
    if (r.subcircuit) {
        std::vector<ParameterName> defaults;
        for (const auto& parameter : test.parameters) {
            if (parameter.first.scope == r.subcircuit) { defaults.push_back(parameter.first); }
        }
        parse_parameters(test.parameters, defaults);
    }
    test.netlist.models.add(parse_model(test.netlist.modelLines.at({r.model, r.subcircuit}), r.subcircuit, test.parameters));
    tokens_t junction = {"B01", "1", "0", r.model, "AREA=1"};
    if (r.gate) { junction.emplace_back("GC=GTVG"); }
    test.netlist.expNetlist = {{junction, r.subcircuit}};
    if (r.gate) {
        std::ostringstream gate;
        gate << std::scientific << std::uppercase << *r.gate;
        test.netlist.expNetlist.push_back({{"VGTC", "GTVG", "0", "DC", gate.str()}, std::nullopt});
    }
    test.netlist.expNetlist.push_back({{"IB01", "0", "1", "PWL(0", "0", "10P", "0", "50P", "0)"}, std::nullopt});
    if (!std::isfinite(r.tstep) || r.tstep <= 0 || !std::isfinite(r.tstop) || !std::isfinite(start) || start < 50E-12 || start >= r.tstop) {
        fail::iv("IV timing requires finite TSTEP > 0 and TSTOP > TSTART >= 50ps");
    }
    const bool startup = input.transSim.startup;
    test.transSim = {r.tstep, r.tstop, start, r.tstep, 0, startup};
    test.transSim.validate_output();
    if (test.argVerb != 0) {
        std::cout << "Model IV " << r.model << ": requested timestep (s): " << Misc::precise_to_string(r.tstep)
                  << "; stop (s): " << Misc::precise_to_string(r.tstop) << "; average start (s): " << Misc::precise_to_string(start) << "\n";
    }
    test.argMin = true;
    return test;
}

// The average voltage once the current has gone from one value to the other. Every point starts from zero.
double voltage_at(Input& test, double from, double to) {
    auto& bias = test.netlist.expNetlist.back().first;
    bias.at(6) = Misc::precise_to_string(from);
    bias.at(8) = Misc::precise_to_string(to) + ")";
    Matrix matrix;
    matrix.create_matrix(test);
    find_relevant_traces(test, matrix);
    const auto       variable = static_cast<size_t>(matrix.components.nth<JJ>(0).variable);
    const Simulation simulation(test, matrix);
    const auto&      times    = simulation.results.timeAxis;
    const auto&      voltages = simulation.results.xVector.at(variable).value();
    const auto       first    = std::lower_bound(times.begin(), times.end(), test.transSim.prstart) - times.begin();
    const auto       count    = static_cast<std::ptrdiff_t>(voltages.size()) - first;
    if (count < 2) { fail::iv("IV requires at least two averaging samples"); }
    double sum = 0;
    for (auto v = voltages.begin() + first; v != voltages.end(); ++v) { sum += *v; }
    if (test.argVerb != 0) {
        std::cout << "Model IV point: current (A): " << Misc::precise_to_string(to)
                  << "; effective timestep (s): " << Misc::precise_to_string(test.transSim.tstep) << "; average samples: " << count << "\n";
    }
    return sum / static_cast<double>(count);
}

} // namespace

IvPoints calculate_iv(const tokens_t& line, const Input& input) {
    const auto request = read_request(line, input);
    auto       test    = test_circuit(request, input);
    IvPoints   curve{line[1], {}};
    double     current = 0;
    // Up from zero and back from the largest current, first in one direction and then in the other
    const auto sweep = [&](double from, double target) {
        while (current != target) {
            current = current < target ? std::min(current + request.step, target) : std::max(current - request.step, target);
            curve.points.emplace_back(voltage_at(test, from, current), current);
        }
    };
    for (const double end : {request.largest, -request.largest}) {
        sweep(0, end);
        sweep(end, 0);
    }
    return curve;
}

void write_iv_curves(const Input& input) {
    for (const auto& line : input.controls) {
        if (line.front() != "IV") { continue; }
        // Bare IV output names are relative to the main input file.
        auto path = FileNames::path(line.size() > 3 ? line[3] : "");
        if (!path.has_parent_path() && input.fileParentPath) { path = FileNames::path(*input.fileParentPath) / path; }
        const auto name = FileNames::text(path);
        input.ensure_safe_output(name);
        const auto    curve = calculate_iv(line, input);
        std::ofstream file(path);
        if (!file.is_open()) { fail::open(name); }
        file << std::setprecision(6) << std::scientific << "V,I\n";
        for (const auto& [voltage, current] : curve.points) { file << voltage << "," << current << "\n"; }
        file.close();
        if (!file) { fail::write(name); }
    }
}

} // namespace josaic::engine
