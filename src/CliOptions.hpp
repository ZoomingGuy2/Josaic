// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_CLIOPTIONS_HPP
#define JOSAIC_CLIOPTIONS_HPP

#include "AnalysisType.hpp"
#include "FileOutputType.hpp"
#include "TypeDefines.hpp"

#include <algorithm>
#include <optional>
#include <string>
#include <unordered_set>

namespace josaic::engine {

struct CliOptions {
  private:
    tokens_t                        argv_to_tokens(const int64_t& argc, const char** argv);
    vector_pair_t<char_o, string_o> argument_pairs(const tokens_t& tokens);

  public:
    string_o                        cir_file_name;
    std::optional<OutputFile>       output_file;

    AnalysisType                    analysis_type = AnalysisType::Phase;

    unsigned                        threads       = 1;
    int64_t                         verbose       = 0;
    bool                            minimal       = false;
    bool                            parallel      = false;
    bool                            sanityCheck   = false;
    bool                            coupledReduction = false;
    bool                            reference = false;
    bool                            accurateDelays = false;
    bool                            blocks = false;
    std::unordered_set<std::string> sanityCheckSubckts;

    // helper functions
    static CliOptions               parse(int64_t argc, const char** argv);
    static void                     display_help();
    static void                     version_info();
};

} // namespace josaic::engine

#endif // JOSAIC_CLIOPTIONS_HPP
