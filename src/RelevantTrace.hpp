// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_RELEVANTTRACES_HPP
#define JOSAIC_RELEVANTTRACES_HPP

#include "TypeDefines.hpp"

#include <optional>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace josaic::engine {

class Matrix;
class Input;

// What an output reads from the results of a run. Nodes are missing where they are ground.
struct PhaseAcross { int_o positive, negative; };
struct VoltageAcross { int_o positive, negative; };  // the derivative of the phase
struct Unknown { int64_t index; };                   // a branch current, or the voltage of a junction
struct SourceCurrent { int64_t source; };            // what a current source supplies
using Signal = std::variant<PhaseAcross, VoltageAcross, Unknown, SourceCurrent>;

enum class Quantity : char { Voltage = 'V', Phase = 'P', Current = 'I' };

// One column of the output files.
struct RelevantTrace {
    std::string           label;
    Quantity              quantity;
    int64_t               file; // the .file line above the request, -1: none
    Signal                signal;
    std::optional<Signal> subtract;
};

template <class... Cases> struct match : Cases... { using Cases::operator()...; };
template <class... Cases> match(Cases...) -> match<Cases...>;

// Calls use(index) for every unknown whose history the signal reads.
template <class Use> void for_each_unknown(const Signal& signal, Use&& use) {
    const auto across = [&](const auto& nodes) {
        if (nodes.positive) { use(*nodes.positive); }
        if (nodes.negative) { use(*nodes.negative); }
    };
    std::visit(match{[&](const PhaseAcross& s) { across(s); }, [&](const VoltageAcross& s) { across(s); },
                     [&](const Unknown& s) { use(s.index); }, [](const SourceCurrent&) {}}, signal);
}
template <class Use> void for_each_signal(const std::vector<RelevantTrace>& traces, Use&& use) {
    for (const auto& trace : traces) {
        use(trace.signal);
        if (trace.subtract) { use(*trace.subtract); }
    }
}

// Reads the output requests. Without any, all nodes are written.
void find_relevant_traces(const Input& iObj, Matrix& mObj);

} // namespace josaic::engine

#endif // JOSAIC_RELEVANTTRACES_HPP
