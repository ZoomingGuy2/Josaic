// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_ANALYSISTYPE_HPP
#define JOSAIC_ANALYSISTYPE_HPP

namespace josaic::engine {

// What is written of the nodes if the netlist asks for nothing. The calculation is the same.
enum class AnalysisType { Voltage, Phase };

} // namespace josaic::engine

#endif // JOSAIC_ANALYSISTYPE_HPP
