// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_CLIOPTIONS_HPP
#define JOSAIC_CLIOPTIONS_HPP

#include "AnalysisType.hpp"
#include "OutputFile.hpp"
#include "TypeDefines.hpp"

#include <optional>
#include <string>
#include <vector>
#include <unordered_set>

namespace josaic::engine {

enum class Engine { Domains, Blocks, Reference };

struct CliOptions {
    string_o                        cir_file_name; // none: the standard input
    std::optional<OutputFile>       output_file;
    AnalysisType                    analysis_type  = AnalysisType::Phase;
    Engine                          engine         = Engine::Domains;
    unsigned                        threads        = 1;
    int                             verbose        = 0;
    bool                            minimal        = false;
    bool                            accurateDelays = false;
    bool                            sanityCheck    = false;
    std::unordered_set<std::string> sanityCheckSubckts;

    // The help and the version end the program.
    static CliOptions parse(const std::vector<std::string>& arguments);
    static void       version_info();
};

} // namespace josaic::engine

#endif // JOSAIC_CLIOPTIONS_HPP
