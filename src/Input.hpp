// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_INPUT_HPP
#define JOSAIC_INPUT_HPP

#include "AnalysisType.hpp"
#include "CliOptions.hpp"
#include "Netlist.hpp"
#include "OutputFile.hpp"
#include "Transient.hpp"
#include "TypeDefines.hpp"

#include <cstdint>
#include <iosfwd>
#include <optional>
#include <string>
#include <vector>

namespace josaic::engine {
// The kinds of noise that `.option noise=` adds to the thermal noise of everything with a temperature.
struct NoiseKinds {
    bool quantum = false; // zero-point fluctuations of all resistances
    bool shot    = false; // the current through a junction's own resistance consists of single electrons
    bool flicker = false; // critical currents drift, with a 1/f spectrum
};

// A netlist and how to simulate it.
class Input {
  public:
    static constexpr double usualBandwidth = 1E12;

    Netlist                   netlist;
    Transient                 transSim;
    std::optional<double>     globalTemp;
    double                    neB = usualBandwidth;
    NoiseKinds                noiseKinds;
    std::vector<tokens_t>     controls; // without their dot
    param_map                 parameters;
    std::optional<OutputFile> cli_output_file;
    std::vector<OutputFile>   output_files;
    string_o                  fileParentPath;
    std::vector<std::string>  inputFiles;
    AnalysisType              argAnal;
    int64_t                   argVerb;
    bool                      argMin;
    bool                      accurateDelays = false;

    explicit Input(AnalysisType analysis = AnalysisType::Phase, int64_t verbose = 0, bool minimal = false)
        : argAnal(analysis), argVerb(verbose), argMin(minimal) {}
    explicit Input(const CliOptions& options);

    // A file, or the standard input without one
    void parse_input(const string_o& fileName = std::nullopt);
    // A netlist that is no file. The files that it names are relative to fileParentPath, or to the current directory.
    void parse_text(const std::string& text);
    void ensure_safe_output(const std::string& filename) const;
    // Of an .option line. Nothing: a random one
    std::optional<uint64_t> run_seed() const;

  private:
    std::vector<std::string> activeIncludes_;
    std::vector<tokens_t>    read_file(const std::string& name);
    std::vector<tokens_t>    read_lines(std::istream& stream, const string_o& fileName);
    void                     read_line(std::vector<tokens_t>& lines, tokens_t words, const string_o& fileName);
    void                     name_output(const tokens_t& words);
    void                     parse_lines(std::vector<tokens_t> lines);
    void                     parse_control(tokens_t& line, string_o& subcircuit);
    void                     open_subcircuit(const tokens_t& line, string_o& subcircuit);
};
} // namespace josaic::engine

#endif // JOSAIC_INPUT_HPP
