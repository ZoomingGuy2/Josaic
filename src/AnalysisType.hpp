// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_ANALYSISTYPE_HPP
#define JOSAIC_ANALYSISTYPE_HPP

#include <stdexcept>

namespace josaic::engine {

enum class AnalysisType : int64_t { Voltage = 0, Phase = 1 };

constexpr AnalysisType analysis_type_from_int(AnalysisType type) {
    switch (type) {
        case AnalysisType::Voltage: return AnalysisType::Voltage;
        case AnalysisType::Phase: return AnalysisType::Phase;
        default: throw std::runtime_error("Invalid analysis type");
    }
}

} // namespace josaic::engine

#endif // JOSAIC_ANALYSISTYPE_HPP
