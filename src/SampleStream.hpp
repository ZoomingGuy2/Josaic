// SPDX-License-Identifier: MIT
#ifndef JOSAIC_SAMPLE_STREAM_HPP
#define JOSAIC_SAMPLE_STREAM_HPP

#include "Simulation.hpp"

namespace josaic::engine {

// An opt-in observer of committed, unfiltered output rows. The simulator
// knows nothing about the caller's definition of a failed candidate.
class SampleStream {
    struct Probe {
        RelevantTrace trace;
        std::array<double, 2> phase{};
    };
    Results* history = nullptr;
    std::vector<Probe> probes;
    std::vector<std::string> names;
    std::vector<double> values;
    std::vector<int64_t> rows;
    AnalysisType mode{};
    double h = 0;
    size_t next = 0, stored = 0;

    double read(Probe& probe, int64_t step, size_t index);

  public:
    struct Rejected {};
    std::function<bool(double, const std::vector<std::string>&, const std::vector<double>&, bool, bool)> accept;

    void begin(const Input& input, const Matrix& matrix, Results& results);
    void defer() { history = nullptr; }
    bool live() const { return history != nullptr; }
    void before(size_t node, const std::array<double, 2>& phase) {
        if (auto i = history->phaseBefore.find(node); i != history->phaseBefore.end()) { i->second = phase; }
    }
    void sample(int64_t step);
};

} // namespace josaic::engine
#endif
