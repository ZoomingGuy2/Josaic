// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "Errors.hpp"

#include <iostream>
#include <stdexcept>

namespace josaic::engine {

namespace {
thread_local std::vector<std::string>* collected = nullptr;
} // namespace

void fail::with(const std::string& area, const std::string& message) { throw std::runtime_error(area + "\n" + message); }
void fail::usage(const std::string& reason) {
    with("Command Line Interface", reason + "\nUsage: josaic [options] input_netlist\n\nFor further help use the -h switch");
}
void fail::argument_count(const std::string& waveform, const std::string& definition, const std::string& given) {
    with("Function", "Total arguments specified do not match the required for " + waveform + ".\n" + given
                         + " specified.\nPlease refer to the " + waveform + " definition:\n" + definition);
}
void fail::model(const std::string& what) {
    with("Model",
         "Bad model definition found.\n"
        "Infringing line: " + what);
}
void fail::noise(const std::string& what) {
    with("Function", "Invalid noise source parameters.\n" + what);
}
void fail::component(const std::string& what) {
    with("Components",
         "Invalid component declaration detected.\n"
        "Infringing line: " + what + "\n"
        "Please refer to the documentation for the correct notation.");
}
void fail::expression(const std::string& what) {
    with("Parsing",
         "Invalid or incomplete expression: " + what + "\n"
        "Check the operands, operators and function arguments.");
}
void fail::output_request(const std::string& what) {
    with("Controls",
         "Invalid request for output found.\n" + what + "\n"
        "Please correct the control command.");
}
void fail::duplicate_label(const std::string& what) {
    with("Components",
         "Duplicate label " + what + " detected.\n"
        "The program will now terminate. Please recheck the netlist.");
}
void fail::transient(const std::string& what) {
    with("Controls", "Invalid transient analysis specified. " + what + "\n");
}
void fail::iv(const std::string& what) {
    with("Controls",
         "Invalid request for IV curve generation found.\n" + what + "\n"
        "Please refer to the manual for proper syntax.");
}
void fail::argument(const std::string& what) {
    with("Command Line Interface", "Invalid argument. " + what);
}
void fail::solver(const std::string& what) {
    with("Simulation", "KLU solver failed. " + what);
}
void fail::matrix(const std::string& what) {
    with("Simulation", "Invalid sparse matrix. " + what);
}
void fail::storage(const std::string& what) {
    with("Simulation",
         "Cannot allocate transient result storage.\n"
        "Requested samples per retained history: " + what + "\n"
        "Reduce retained traces or run size.");
}
void fail::singular() {
    with("Simulation",
         "Matrix is singular. Matrix will have no solution.\n"
        "Please check the components in the netlist.\n"
        "Simulation stopped.");
}
void fail::unknown_variables(const std::string& what) {
    with("Parsing",
         "The following variables were not found/defined.\n"
        "Please ensure that these variables exist within the netlist.\n"
        "Variables: \n" + what);
}
void fail::declaration(const std::string& what) {
    with("Parsing",
         "Missing parameter declaration in: " + what + "\n"
        "Please ensure that a valid .PARAM definition is declared.");
}
void fail::write(const std::string& what) {
    with("Output", "Failed to write or close output: " + what);
}
void fail::model_parenthesis(const std::string& what) {
    with("Model",
         "Model parameter has non-closing parenthesis.\n"
        "Model line: " + what);
}
void fail::number(const std::string& what) {
    with("Miscellaneous", "Cannot convert string to double: " + what);
}
void fail::source(const std::string& what) {
    with("Function", what + "\n"
        "A source is a constant, such as DC 1m, or a waveform with its values in parentheses, such as PWL(0 0 10p 1m).\n"
        "Waveforms: PWL, PULSE, SIN, EXP, PWS, CUS, NOISE, PNOISE, FNOISE, ICNOISE.");
}
void fail::custom(const std::string& what) {
    with("Function", "Invalid CUS waveform.\n" + what);
}
void fail::line(const std::string& what) {
    with("Components",
         "Invalid definition for transmission line found.\n"
        "Infringing line: " + what + "\n"
        "A line needs a delay and an impedance, both above zero and without spaces: TD=10p Z0=5");
}
void fail::open(const std::string& what) {
    with("Output",
         "Cannot open the requested file for output.\n"
        "Please ensure write permission for the file: " + what);
}
void fail::control(const std::string& what) {
    with("Input",
         "The control \"" + what + "\" is not known.\n"
        "Please consult the syntax guide for a list of available controls.");
}
void fail::piecewise(const std::string& what) {
    with("Function", "Invalid PWL/PWS parameters. " + what);
}
void fail::pulse(const std::string& what) {
    with("Function", "Invalid PULSE parameters. " + what);
}
void fail::plot(const std::string& what) {
    with("Controls",
         "Unknown plot type " + what + "\n"
        "Cannot fulfill the requested trace.");
}
void fail::parenthesis(const std::string& what) {
    with("Parsing",
         "Mismatched parenthesis in expression: " + what + "\n"
        "Please correct the expression before trying again.");
}
void fail::subcircuit_nodes() {
    with("Input",
         "Missing subcircuit io.\n"
        "Please recheck the netlist and try again.");
}
void fail::subcircuit_mismatch(const std::string& what) {
    with("Input",
         "The IO of line \"" + what + "\" does not match the subcircuit IO.\n"
        "Please check the line and ensure correct IO and that parameters do not contain spaces.");
}
void fail::custom_file(const std::string& what) {
    with("Function",
         "CUS waveform file was not found.\n" + what + " specified.\n"
        "Program will terminate.");
}
void fail::trace(const std::string& what) {
    with("Controls",
         "Unknown device/node " + what + "\n"
        "Cannot store results for this device/node.\n"
        "Cannot fulfill the requested trace.");
}
void fail::coupling(const std::string& what) {
    with("Components",
         "Invalid mutual coupling definition found.\n"
        "Infringing line: " + what);
}
void fail::missing_model(const std::string& what) {
    with("Components",
         "The specified model is not defined.\n"
        "Missing model: " + what);
}
void fail::missing_inductor(const std::string& what) {
    with("Components",
         "Invalid mutual coupling defined.\n"
        "Missing inductor " + what + "\n"
        "Please ensure that " + what + " exists.");
}
void fail::unknown_option(const std::string& what) {
    with("Command Line Interface",
         "Unknown option '" + what + "' specified. Please refer to the help menu.");
}
void fail::overwrite(const std::string& what) {
    with("Command Line Interface",
         "Output file name is the same as input file name.\n"
        "This will cause irreversible changes to input file.\n"
        "Please choose a different output file name. " + what);
}

void warn::message(const std::string& text) {
    if (collected) {
        collected->push_back(text);
        return;
    }
    std::cerr << "\nW: " << text << "\n\n" << std::flush;
}
void warn::with(const std::string& area, const std::string& message) { warn::message(area + "\n" + message); }
void warn::no_effect(const std::string& waveform, const std::string& quantity) {
    with("Function", waveform + " " + quantity + " is 0.0, this renders the function redundant.\nProgram will continue but "
                         + waveform + " command is redundant.");
}
void warn::model_parameter(const std::string& what) {
    with("Model",
         "Unknown model parameter specified.\n"
        "Model line: " + what + "\n"
        "Continuing with default model parameters.\n"
        "Please consult the syntax guide for more information.");
}
void warn::subcircuit_controls(const std::string& what) {
    with("Input",
         "Subcircuit " + what + " contains controls.\n"
        "Controls are reserved for the main design.\n"
        "These controls will be ignored.");
}

WarningCollector::WarningCollector(std::vector<std::string>& warnings) : previous_(collected) { collected = &warnings; }
WarningCollector::~WarningCollector() { collected = previous_; }

} // namespace josaic::engine
