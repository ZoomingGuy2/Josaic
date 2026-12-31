// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_COMPACTDEVICES_HPP
#define JOSAIC_COMPACTDEVICES_HPP

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace josaic::engine {

struct WhiteNoise;

// Only numeric indices, coefficients and histories used during timestepping.
// Names, parser objects, optional waveforms and general CPR models stay cold.
// A node that is ground has the index after the last unknown.
struct CompactResistor {
    int64_t   positive, negative, current;
    double    lastPhase = 0;
    WhiteNoise* noise   = nullptr;
};

struct CompactJunction {
    struct Noise { WhiteNoise* source = nullptr; std::array<double, 3> amplitudes{}; }; // by region
    struct Region { size_t index; bool changed; };                                     // changed: the stamp

    int64_t device = 0, positive = 0, negative = 0, variable = 0, current = 0;
    bool    variableResistance = false;
    double  critical = 0, harmonic = 0, offset = 0, capacitance = 0;
    double  lower = 0, upper = 0, transitionCurrent = 0, subgap = 0, transition = 0, normal = 0, stamp = 0;
    double  lastPhase = 0, lastVoltage = 0, voltageBefore = 0, it = 0;
    Noise   noise;

    // Below, in or beyond the transition at the gap.
    Region follow(double voltage) {
        if (!variableResistance) { return {0, false}; }
        const double before = stamp, size = std::abs(voltage);
        if (size >= lower && size < upper) {
            stamp = transition;
            it    = voltage < 0 ? -transitionCurrent : transitionCurrent;
            return {1, stamp != before};
        }
        const bool below = size < lower;
        stamp = below ? subgap : normal;
        it    = 0.0;
        return {below ? size_t{0} : size_t{2}, stamp != before};
    }
};

struct JJ;
// Whether a junction needs more than a CompactJunction.
bool general_junction(const JJ& d);
// All but the nodes, the device and the history.
CompactJunction compact_junction(JJ& d);

} // namespace josaic::engine

#endif // JOSAIC_COMPACTDEVICES_HPP
