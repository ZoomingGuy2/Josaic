// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_INPUT_HPP
#define JOSAIC_INPUT_HPP

#include "AnalysisType.hpp"
#include "CliOptions.hpp"
#include "Errors.hpp"
#include "FileOutputType.hpp"
#include "LineInput.hpp"
#include "Misc.hpp"
#include "Netlist.hpp"
#include "ParameterName.hpp"
#include "Transient.hpp"
#include "TypeDefines.hpp"

#include <algorithm>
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

class Input {
  public:
    Netlist                                      netlist;
    Transient                                    transSim;
    std::optional<double>                        globalTemp;
    double                                       neB = 1E12;
    NoiseKinds                                   noiseKinds;
    std::vector<tokens_t>                        fileLines, controls;
    std::vector<std::string>                     relevantX;
    std::unordered_map<ParameterName, Parameter> parameters;
    std::optional<OutputFile>                    cli_output_file;
    std::vector<OutputFile>                      output_files;
    std::optional<std::string>                   fileParentPath;
    std::vector<std::string>                     inputFiles;
    AnalysisType                                 argAnal;
    int64_t                                      argVerb;
    bool                                         argMin;
    bool                                         accurateDelays = false;

    Input(AnalysisType at = AnalysisType::Phase, int64_t verb = 0, bool min = false)
        : argAnal(at), argVerb(verb), argMin(min) {};

    Input(CliOptions& cli_options) {
        argAnal                    = cli_options.analysis_type;
        argVerb                    = cli_options.verbose;
        argMin                     = cli_options.minimal;
        accurateDelays             = cli_options.accurateDelays;
        cli_output_file            = cli_options.output_file;
        netlist.sanityCheck        = cli_options.sanityCheck;
        netlist.sanityCheckSubckts = cli_options.sanityCheckSubckts;
    }

    std::vector<tokens_t> read_input(LineInput& input, string_o fileName = std::nullopt);
    void                  parse_input(string_o fileName = std::nullopt);
    // A netlist that is no file. The files that it names are relative to fileParentPath, or to the current directory.
    void                  parse_text(const std::string& netlist);
    void                  syntax_check_controls(std::vector<tokens_t>& controls);
    void                  ensure_safe_output(const std::string& filename) const;
    std::optional<uint64_t> run_seed() const { return find_seed_option(); }

  private:
    void parse_lines(std::vector<tokens_t> fileLines);
    std::vector<std::string> activeIncludes_;
    std::optional<uint64_t> find_seed_option() const;
};
} // namespace josaic::engine

#endif // JOSAIC_INPUT_HPP
