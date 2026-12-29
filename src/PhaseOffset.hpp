// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_PHASEOFFSET_HPP
#define JOSAIC_PHASEOFFSET_HPP

#include <cmath>

namespace josaic::engine::detail {
// Below this phase, phase - offset loses digits that matter: a junction with PHI=PI starts at the top of its potential, and
// a phase below 2e-16 would be rounded away, so that nothing pushed the junction further down.
constexpr double smallPhase = 1e-6;
// Adds to sin(phase - offset) what it lacks because of that rounding.
inline double offset_sine(double sine, double phase, double offset) {
    if (offset == 0.0 || !(std::abs(phase) < smallPhase)) { return sine; }
    const double difference = phase - offset;
    return sine + (phase - (difference + offset)) * std::cos(difference);
}
} // namespace josaic::engine::detail

#endif
