// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_OUTPUT_SAMPLES_HPP
#define JOSAIC_OUTPUT_SAMPLES_HPP

// Which simulated steps the output files are made of. The simulation uses this to keep only those, and the output
// writer to find them again, so both must agree on every step.

#include "Constants.hpp"
#include "RelevantTrace.hpp"
#include "Transient.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace josaic::engine::detail {

// Use the same BDF2 conversions during screening and full output.
inline double output_voltage(double h, double phase, double previous, double earlier) {
    return ((3.0 * Constants::SIGMA) / (2.0 * h)) * (phase - (4.0 / 3.0) * previous + (1.0 / 3.0) * earlier);
}

inline double output_phase(double h, double voltage, double previous, double earlier) {
    return ((2.0 * h) / (3.0 * Constants::SIGMA)) * voltage + (4.0 / 3.0) * previous - (1.0 / 3.0) * earlier;
}

// Steps on either side of a row that the output filter covers; 0 without a filter.
inline int64_t half_filter(const Transient& tran) {
    const double window = std::min(tran.prfirwindow(), tran.tstop());
    return static_cast<int64_t>(window <= 0. ? 0 : .5 * window / tran.tstep());
}

// In phase mode a voltage follows from the phases of three steps, unless the solver supplies it for a junction.
inline bool is_solved_voltage(const RelevantTrace& trace) { return trace.deviceLabel.value().at(3) == 'B' && trace.variableIndex.has_value(); }

// For each row of the output, the first step that reaches its print point. time(i) is the time of step i.
template <class Time> std::vector<int64_t> output_rows(const Transient& tran, int64_t steps, Time time) {
    const auto reaches_print_point = [&](double sample, double requested) {
        // Treat roundoff at an exact grid tie consistently. The tolerance is
        // a few ulps of time, not a fraction of the physical timestep.
        const double scale = std::max({std::abs(sample), std::abs(requested), tran.tstep()});
        return sample >= requested - 8 * std::numeric_limits<double>::epsilon() * scale;
    };
    // The first step from i on that reaches a print point. Steps well before it need not be looked at.
    const auto seek = [&](int64_t i, double requested) {
        const double guess = requested / tran.tstep() - 2;
        if (guess > static_cast<double>(i) && guess < 1e14) { i = std::min(steps, static_cast<int64_t>(guess)); }
        while (i < steps && !reaches_print_point(time(i), requested)) { ++i; }
        return i;
    };
    std::vector<int64_t> rows;
    int64_t i = seek(0, tran.prstart());
    if (i == steps) { return rows; }
    // Ask for all the memory at once: a request that can never be met must fail here and not bring the machine down.
    const double most = static_cast<double>(steps - i), spacing = tran.prstep() / tran.tstep();
    rows.reserve(static_cast<size_t>(spacing > 1 ? std::min(most, most / spacing + 2) : most));
    while (i < steps) {
        rows.push_back(i);
        i = seek(i + 1, std::fma(static_cast<double>(rows.size()), tran.prstep(), tran.prstart()));
    }
    return rows;
}

// Every step that some row reads in a phase-mode run, in ascending order. Empty: all steps.
inline std::vector<int64_t> output_steps(const Transient& tran, int64_t steps, const std::vector<RelevantTrace>& traces) {
    if (tran.prstart() == 0 && tran.prstep() == tran.tstep()) { return {}; }
    const auto differentiated = [](const RelevantTrace& t) { return t.storageType == StorageType::Voltage && !is_solved_voltage(t); };
    const bool past = std::any_of(traces.begin(), traces.end(), [&](const RelevantTrace& t) { return differentiated(t) || (t.subtract && differentiated(*t.subtract)); });
    const int64_t half = half_filter(tran);
    const auto rows = output_rows(tran, steps, [&](int64_t i) { return static_cast<double>(i) * tran.tstep(); });
    std::vector<int64_t> needed;
    int64_t next = 0, count = 0;
    const auto each_step = [&](auto&& take) {
        next = 0;
        for (const auto row : rows) { for (next = std::max(next, row - half - (past ? 2 : 0)); next <= std::min(row + half, steps - 1); ++next) { take(next); } }
    };
    each_step([&](int64_t) { ++count; });
    if (count == steps) { return needed; }
    needed.reserve(static_cast<size_t>(count));
    each_step([&](int64_t step) { needed.push_back(step); });
    return needed;
}

} // namespace josaic::engine::detail
#endif // JOSAIC_OUTPUT_SAMPLES_HPP
