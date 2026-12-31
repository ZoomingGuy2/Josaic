// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "Input.hpp"

#include "Errors.hpp"
#include "FileNames.hpp"
#include "Misc.hpp"
#include "ProgressBar.hpp"
#include "Rng.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <tuple>

namespace josaic::engine {
namespace {

bool blank(char c) { return std::isspace(static_cast<unsigned char>(c)) != 0; }

// Where the next "CUS(name" has its name, or two times npos.
std::pair<size_t, size_t> waveform_file(const std::string& text, const std::string& capitals, size_t from) {
    constexpr auto none = std::string::npos;
    const auto     skip = [&](size_t at) { while (at < text.size() && blank(text[at])) { ++at; } return at; };
    const auto     word = [&](size_t at) { return std::isalnum(static_cast<unsigned char>(text[at])) != 0 || text[at] == '_'; };
    for (size_t at = from; (at = capitals.find("CUS", at)) != none; ++at) {
        const auto open = skip(at + 3);
        if ((at > 0 && word(at - 1)) || open >= text.size() || text[open] != '(') { continue; }
        const auto begin = skip(open + 1), end = std::min(text.find_first_of(" \t\n\v\f\r,)", begin), text.size());
        if (end > begin) { return {begin, end}; }
    }
    return {none, none};
}

// Everything is in capitals but the names of files.
void capitalize(tokens_t& line) {
    if (line.front() == ".FILE" || line.front() == "FILE") { return; }
    const bool curve = (line.front() == ".IV" || line.front() == "IV") && line.size() > 3;
    const auto file  = curve ? line[3] : "";
    const auto text  = Misc::vector_to_string(line);
    auto       result = Misc::upper(text);
    const auto capitals = result;
    for (auto [begin, end] = waveform_file(text, capitals, 0); begin != std::string::npos; std::tie(begin, end) = waveform_file(text, capitals, end)) {
        result.replace(begin, end - begin, text, begin, end - begin);
    }
    line = Misc::tokenize(result);
    if (curve) { line[3] = file; }
}

} // namespace

OutputFile::OutputFile(std::string file) : name(std::move(file)), format(FileFormat::Raw) {
    const auto ending = Misc::upper(FileNames::text(FileNames::path(name).extension()));
    if (ending == ".CSV") { format = FileFormat::Csv; }
    else if (ending == ".DAT") { format = FileFormat::Dat; }
    else if (!ending.empty() && ending != ".RAW") { fail::with("Command Line Interface", "Unknown output type " + ending + ". Use CSV, DAT or RAW."); }
}

Input::Input(const CliOptions& options)
    : cli_output_file(options.output_file), argAnal(options.analysis_type), argVerb(options.verbose), argMin(options.minimal),
      accurateDelays(options.accurateDelays) {
    netlist.sanityCheck        = options.sanityCheck;
    netlist.sanityCheckSubckts = options.sanityCheckSubckts;
}

std::vector<tokens_t> Input::read_file(const std::string& name) {
    std::ifstream stream(FileNames::path(name), std::ios::in | std::ios::binary);
    if (!stream.is_open()) {
        fail::with("Input", "Input file " + name + " cannot be found or opened.\nPlease ensure that the file exists and can be opened.\n\nFor further help use the -h switch");
    }
    const auto path = std::filesystem::weakly_canonical(FileNames::path(name));
    const auto text = FileNames::text(path);
    for (const auto& ancestor : activeIncludes_) {
        if (!ancestor.empty() && std::filesystem::equivalent(path, FileNames::path(ancestor))) {
            fail::with("Input", "Cyclic include: " + text + ".\nThis file is already active in the include chain.");
        }
    }
    if (activeIncludes_.empty()) { fileParentPath = FileNames::text(path.parent_path()); }
    if (std::find(inputFiles.begin(), inputFiles.end(), text) == inputFiles.end()) { inputFiles.push_back(text); }
    activeIncludes_.push_back(text);
    return read_lines(stream, name);
}

std::vector<tokens_t> Input::read_lines(std::istream& stream, const string_o& fileName) {
    struct Leave {
        std::vector<std::string>& active;
        ~Leave() { active.pop_back(); }
    } leave{activeIncludes_};
    std::vector<tokens_t> lines;
    for (std::string line; std::getline(stream, line);) {
        line.erase(std::remove(line.begin(), line.end(), '\r'), line.end());
        line = Misc::trim(line);
        if (line.empty() || line.front() == '*' || line.front() == '#') { continue; }
        auto words = Misc::tokenize(line);
        if (words.front().front() != '+') { words.front() = Misc::upper(words.front()); }
        if (words.front() == ".END" || words.front() == "END") { break; }
        read_line(lines, std::move(words), fileName);
    }
    if (lines.empty()) {
        fail::with("Input", "The file \"" + fileName.value_or("") + "\" contains no lines.\nPlease check the input file and ensure that the file is not empty.");
    }
    for (auto& line : lines) { capitalize(line); }
    return lines;
}

void Input::read_line(std::vector<tokens_t>& lines, tokens_t words, const string_o& fileName) {
    const auto text = [&] { auto all = Misc::vector_to_string(words); all.pop_back(); return all; };
    auto&      first = words.front();
    if (first == ".INCLUDE" || first == "INCLUDE") {
        if (words.size() != 2) { fail::with("Input", "Include requires exactly one filename: " + text()); }
        const auto directory = fileName ? FileNames::path(*fileName).parent_path()
                             : fileParentPath ? FileNames::path(*fileParentPath) : std::filesystem::current_path();
        const auto included = read_file(FileNames::text(directory / FileNames::path(words[1])));
        lines.insert(lines.end(), included.begin(), included.end());
    } else if (first.front() == '+') { // goes on with the line before
        if (lines.empty()) { fail::with("Input", "Continuation has no preceding line: " + text()); }
        first.erase(0, 1);
        lines.back().insert(lines.back().end(), words.begin() + (first.empty() ? 1 : 0), words.end());
    } else {
        if (first == ".FILE" || first == "FILE") { name_output(words); }
        lines.push_back(std::move(words));
    }
}

void Input::name_output(const tokens_t& words) {
    if (words.size() < 2) { fail::with("Controls", "Invalid request for file output found.\n" + words.front() + "\nPlease correct the control command."); }
    // A bare name is relative to the netlist, any other one to the current directory.
    auto path = FileNames::path(words[1]);
    if (!path.has_parent_path() && fileParentPath) { path = FileNames::path(*fileParentPath) / path; }
    output_files.emplace_back(FileNames::text(path));
}

void Input::parse_input(const string_o& fileName) {
    if (fileName) { return parse_lines(read_file(*fileName)); }
    activeIncludes_.emplace_back(); // the root for the files that it includes
    parse_lines(read_lines(std::cin, std::nullopt));
}

void Input::parse_text(const std::string& text) {
    std::istringstream stream(text);
    activeIncludes_.emplace_back();
    parse_lines(read_lines(stream, std::nullopt));
}

void Input::open_subcircuit(const tokens_t& line, string_o& subcircuit) {
    if (line.size() < 2) { fail::with("Input", "Missing subcircuit name.\nPlease recheck the netlist and try again."); }
    if (line.size() < 3) { fail::subcircuit_nodes(); }
    subcircuit = line[1];
    if (netlist.subcircuits.count(line[1]) != 0) {
        warn::with("Input", "Subcircuit " + line[1] + " already exists.\nOverwriting the existing definition.\nPlease avoid subcircuit redefinitions.");
    }
    // Header defaults are parameters, not additional pins.
    const auto end = parameter_start(line, 2);
    if (end == 2) { fail::subcircuit_nodes(); }
    const auto parameter = line.begin() + static_cast<std::ptrdiff_t>(end);
    netlist.subcircuits[line[1]] = {{line.begin() + 2, parameter}, {}};
    if (parameter == line.end()) { return; }
    tokens_t declaration{".PARAM"};
    declaration.insert(declaration.end(), parameter, line.end());
    create_parameter(declaration, parameters, subcircuit);
}

// A line with a dot, which is gone by now, or any other one of a .control section.
void Input::parse_control(tokens_t& line, string_o& subcircuit) {
    static const tokens_t known = {"PRINT", "TRAN", "SAVE", "PLOT", "END", "TEMP", "NEB", "SPREAD", "FILE", "IV", "OPTION"};
    const auto& word = line.front();
    if (word == "PARAM") { create_parameter(line, parameters, subcircuit); }
    else if (word == "MODEL") { netlist.modelLines[{line.at(1), subcircuit}] = line; }
    else if (subcircuit) { warn::subcircuit_controls(*subcircuit); }
    else if (std::find(known.begin(), known.end(), word) == known.end()) { fail::control(word); }
    else { controls.push_back(line); }
}

void Input::parse_lines(std::vector<tokens_t> lines) {
    string_o    subcircuit;
    bool        inControl = false; // between .control and .endc
    ProgressBar bar(!argMin, "Parsing Input", lines.size());
    for (size_t i = 0; i < lines.size(); ++i) {
        bar.update(static_cast<double>(i));
        auto&      line = lines[i];
        const bool dot  = line.front().front() == '.';
        const auto word = line.front();
        if (word == ".SUBCKT") { open_subcircuit(line, subcircuit); }
        else if (word == ".ENDS") { subcircuit.reset(); }
        else if (word == ".CONTROL" || word == ".ENDC") { inControl = word == ".CONTROL"; }
        else if (dot || inControl) {
            if (dot) { line.front().erase(0, 1); }
            parse_control(line, subcircuit);
        }
        else if (subcircuit) { netlist.subcircuits[*subcircuit].lines.push_back(std::move(line)); }
        else { netlist.maindesign.push_back(std::move(line)); }
    }
    if (const auto seed = run_seed()) { Rng::start_run(*seed); } else { Rng::start_run_auto(); }
    bar.complete();
    if (argVerb != 0) { std::cout << "RNG seed: " << Rng::base_seed() << "\n"; }
    if (netlist.maindesign.empty()) { fail::with("Input", "Missing main design in netlist.\nThis design will not simulate without a main design."); }
    if (cli_output_file) { ensure_safe_output(cli_output_file->name); }
    for (const auto& output : output_files) { ensure_safe_output(output.name); }
}

void Input::ensure_safe_output(const std::string& filename) const {
    const auto output = std::filesystem::weakly_canonical(FileNames::path(filename));
    for (const auto& name : inputFiles) {
        const auto      source = FileNames::path(name);
        std::error_code error;
        const bool      same = std::filesystem::equivalent(output, source, error);
        if (output == source || (!error && same)) { fail::overwrite(filename); }
    }
}

std::optional<uint64_t> Input::run_seed() const {
    // "SEED=123" or "SEED 123", the first one counts
    string_o seed;
    for (const auto& line : controls) {
        if (line.front() != "OPTION") { continue; }
        for (size_t k = 1; k < line.size() && !seed; ++k) {
            if (line[k].rfind("SEED=", 0) == 0) { seed = line[k].substr(5); }
            else if (line[k] == "SEED" && k + 1 < line.size()) { seed = line[k + 1]; }
        }
    }
    if (!seed || *seed == "AUTO") { return std::nullopt; }
    uint64_t    whole = 0;
    const char* end   = seed->data() + seed->size();
    if (const auto [last, error] = std::from_chars(seed->data(), end, whole); error == std::errc{} && last == end) { return whole; }
    const double value = parse_param(*seed, parameters);
    if (!(value >= 0.0) || value >= std::ldexp(1.0, 64) || std::floor(value) != value) { fail::control("OPTION SEED"); }
    return static_cast<uint64_t>(value);
}

} // namespace josaic::engine
