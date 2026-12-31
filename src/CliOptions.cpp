// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "CliOptions.hpp"

#include "Errors.hpp"
#include "FileNames.hpp"
#include "Misc.hpp"

#include <cctype>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <map>

namespace josaic::engine {
namespace {

constexpr const char* help = R"(Josaic help interface
=====================
-a, --analysis=0|1   What is written of the nodes if the netlist asks for nothing:
                     0 voltages, 1 phases (default).
-o, --output=FILE    Output file for the results (.csv, .dat, .raw). Without a name: output.csv.
-i, --input          Reads the netlist from the standard input until .end or the end of the input.
                     Any input file is ignored.
-j, --threads=N      Threads that share the work of one simulation (default 1). Same results.
-A, --accuracy       Uses the exact delays of transmission lines (default: rounded to timesteps).
-b, --blocks         Solves whole circuit blocks instead of small domains solved in advance.
-r, --reference      Uses the full scalar reference solver.
-m, --minimal        Disables most output.
-s, --sanity[=SUBCKT] (EXPERIMENTAL) Checks that every node of the main design connects exactly two
                     cells. Subcircuits are checked too if they are named (e.g. -s SUBCKT1 -s SUBCKT2).
-V, --verbose=LEVEL  Verbose mode, from 0 to 3 (default level 1). 2 and 3 add detail.
-h, --help           Displays this help menu.
-v, --version        Displays the Josaic version info only.

Example command: josaic -o ./output.csv test.cir

)";

// Which words an option may take as its value.
enum class Takes { Nothing, Number, Word, NameBeforeFile };

struct Option {
    Takes takes;
    void (*apply)(CliOptions&, const string_o&);
};

void set_analysis(CliOptions& o, const string_o& value) {
    if (!value) { fail::with("Command Line Interface", "No analysis value specified. Use -a 0 (voltage) or -a 1 (phase).\nPlease refer to the help menu (-h) or manual for further information."); }
    if (value != "0" && value != "1") { fail::usage("Invalid analysis type specified. 0 - Voltage, 1 - Phase."); }
    o.analysis_type = value == "0" ? AnalysisType::Voltage : AnalysisType::Phase;
}
void set_minimal(CliOptions& o, const string_o& value) {
    const auto level = value.value_or("1");
    if (level != "0" && level != "1") { fail::usage("Invalid minimal output specified. 0 - Off, 1 - On."); }
    o.minimal = level == "1";
}
void set_threads(CliOptions& o, const string_o& value) {
    const auto text  = value.value_or("");
    const bool plain = !text.empty() && text.find_first_not_of("0123456789") == std::string::npos;
    const auto count = plain ? std::strtoul(text.c_str(), nullptr, 10) : 0;
    if (count < 1 || count > 1024) { fail::argument("Thread count must be an integer from 1 to 1024"); }
    o.threads = static_cast<unsigned>(count);
}
void set_verbose(CliOptions& o, const string_o& value) {
    const auto level = value.value_or("1");
    if (level.size() != 1 || level[0] < '0' || level[0] > '3') { fail::argument("Verbose level must be 0, 1, 2 or 3"); }
    o.verbose = level[0] - '0';
}
void set_output(CliOptions& o, const string_o& value) {
    o.output_file = OutputFile(value ? *value : FileNames::text(std::filesystem::current_path() / "output.csv"));
}
void check_nodes(CliOptions& o, const string_o& value) {
    o.sanityCheck = true;
    if (value) { o.sanityCheckSubckts.insert(Misc::upper(*value)); }
}

const std::map<std::string, char> letters = {
    {"--analysis", 'a'}, {"--help", 'h'}, {"--coupled-reduction", 'c'}, {"--reference", 'r'}, {"--blocks", 'b'}, {"--accuracy", 'A'},
    {"--accurate-delays", 'A'}, {"--input", 'i'}, {"--minimal", 'm'}, {"--output", 'o'}, {"--parallel", 'p'}, {"--sanity", 's'},
    {"--verbose", 'V'}, {"--version", 'v'}, {"--threads", 'j'}, {"--solver", 'x'}};

const std::map<char, Option> options = {
    {'a', {Takes::Word, set_analysis}},
    {'o', {Takes::Word, set_output}},
    {'j', {Takes::Number, set_threads}},
    {'m', {Takes::Number, set_minimal}},
    {'V', {Takes::Number, set_verbose}},
    {'s', {Takes::NameBeforeFile, check_nodes}},
    {'i', {Takes::Nothing, [](CliOptions&, const string_o&) {}}}, // see parse()
    {'c', {Takes::Nothing, [](CliOptions&, const string_o&) {}}}, // on for years
    {'r', {Takes::Nothing, [](CliOptions& o, const string_o&) { o.engine = Engine::Reference; }}},
    {'b', {Takes::Nothing, [](CliOptions& o, const string_o&) { if (o.engine != Engine::Reference) { o.engine = Engine::Blocks; } }}},
    {'A', {Takes::Nothing, [](CliOptions& o, const string_o&) { o.accurateDelays = true; }}},
    {'h', {Takes::Nothing, [](CliOptions&, const string_o&) { std::cout << help; std::exit(0); }}},
    {'v', {Takes::Nothing, [](CliOptions&, const string_o&) { std::exit(0); }}},
    {'p', {Takes::Nothing, [](CliOptions&, const string_o&) { fail::with("Command Line Interface", "Parallel simulation is unsupported. Use separate processes for independent runs."); }}},
    {'x', {Takes::Word, [](CliOptions&, const string_o&) { fail::usage("Solver selection has been retired. KLU is the supported solver."); }}}};

// Whether the word after an option is its value. Optional numbers must not swallow a following filename.
bool is_value(Takes takes, const std::string& word, bool last) {
    const bool sign   = !word.empty() && (word[0] == '-' || word[0] == '+');
    const auto at     = sign ? size_t{1} : size_t{0};
    const bool number = word.size() > at && std::isdigit(static_cast<unsigned char>(word[at])) != 0;
    switch (takes) {
        case Takes::Nothing: return false;
        case Takes::Number: return number;
        case Takes::Word: return !word.empty() && (word[0] != '-' || number);
        case Takes::NameBeforeFile: return !last && !word.empty() && (word[0] != '-' || number);
    }
    return false;
}

void print_files(const CliOptions& o) {
    std::cout << "Input: " << o.cir_file_name.value_or("standard input") << "\n" << std::endl;
    if (o.output_file) { std::cout << "Output: " << o.output_file->name << "\n" << std::endl; }
}

// Reads the option at i and its value, and moves i to the last word that it took. Returns its letter.
char read_option(CliOptions& o, const std::vector<std::string>& arguments, size_t& i) {
    const auto& argument = arguments[i];
    const auto  equal    = argument.find('=');
    const auto  name     = argument.substr(0, equal);
    const auto  known    = letters.find(name);
    const char  letter   = known != letters.end() ? known->second : name.size() == 2 ? name[1] : '\0';
    const auto  option   = options.find(letter);
    if (option == options.end()) { fail::unknown_option(name); }
    const auto takes = option->second.takes;
    string_o   value;
    if (equal != std::string::npos) {
        if (takes == Takes::Nothing) { fail::argument(name + " takes no value"); }
        value = argument.substr(equal + 1);
    } else if (i + 1 < arguments.size() && is_value(takes, arguments[i + 1], i + 2 == arguments.size())) {
        value = arguments[++i];
    }
    option->second.apply(o, value);
    return letter;
}
} // namespace

CliOptions CliOptions::parse(const std::vector<std::string>& arguments) {
    if (arguments.size() <= 1) { fail::usage("Missing input arguments"); }
    CliOptions o;
    bool       standardInput = false, onlyFiles = false;
    for (size_t i = 1; i < arguments.size(); ++i) {
        const auto& argument = arguments[i];
        if (argument.empty()) { fail::argument("Empty argument"); }
        if (!onlyFiles && argument == "--") { onlyFiles = true; continue; }
        if (onlyFiles || argument.front() != '-') {
            if (o.cir_file_name) { fail::argument("Multiple input files"); }
            o.cir_file_name = argument;
            continue;
        }
        standardInput = read_option(o, arguments, i) == 'i' || standardInput;
    }
    if (standardInput) { o.cir_file_name.reset(); }
    if (!o.cir_file_name && !(o.minimal && standardInput)) {
        warn::with("Command Line Interface", "No input file was specified.\nContinuing by reading from standard input.");
    }
    if (o.output_file && o.cir_file_name == o.output_file->name) { fail::overwrite(""); }
    if (!o.minimal) { print_files(o); }
    return o;
}

void CliOptions::version_info() {
    std::cout << "\nJosaic: Josephson Junction Superconductive SPICE Circuit Simulator\n"
              << "Based on JoSIM, Copyright (C) 2020 by Johannes Delport (jdelport@sun.ac.za)\n"
              << "v" << VERSION << "." << GIT_COMMIT_HASH << " compiled on " << __DATE__ << " at " << __TIME__ << "\n";
#ifndef NDEBUG
    std::cout << "(Debug)\n";
#endif
    std::cout << std::endl;
}

} // namespace josaic::engine
