// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_SMOOTHGAP_HPP
#define JOSAIC_SMOOTHGAP_HPP

#include <cmath>

namespace josaic::engine {

// Quasiparticle current of a junction with RTYPE=2: a smooth transition from the subgap leakage to the normal branch,
//
//     I(V) = [1 - f(V)] * leak * V + f(V) * [normal * V - excess],   f(V) = 1 / (1 + exp(-(V - gap) / width)),
//
// for V >= 0, and odd in V. The normal branch runs parallel to V / Rn, below it by excess = (1 - ICFCT) / 2 * Vg / Rn, so
// that the curve has the gap, the width and the step of a real junction. Such curves go back to R. E. Jewett, "Josephson
// junctions in SPICE2G5", University of California, Berkeley (1982).
struct SmoothGap {
    double gap = 0, width = 0, leak = 0, normal = 0, excess = 0;
    static constexpr double rounds = 14;                       // below gap - rounds * width, f is under 1e-6 and left out
    double begin() const { return gap - rounds * width; }
    struct Line { double slope, offset; };                     // I = slope * V + offset near the voltage it was asked for
    Line at(double voltage) const {
        const double v = std::fabs(voltage);
        if (v < begin()) { return {leak, 0}; }
        const double f = 1 / (1 + std::exp((gap - v) / width)), more = (normal - leak) * v - excess;
        const double slope = leak + f * (normal - leak) + f * (1 - f) / width * more, offset = leak * v + f * more - slope * v;
        return {slope, voltage < 0 ? -offset : offset};
    }
};

} // namespace josaic::engine
#endif // JOSAIC_SMOOTHGAP_HPP
