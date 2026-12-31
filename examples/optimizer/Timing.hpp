// SPDX-License-Identifier: MIT
// Example application policy. This file has no dependency on the simulator.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace optimizer {

enum class Edge { Rising, Falling };

// Absolute target time, or delay from another measured crossing. Units are seconds.
struct Arrival {
    double target;
    double maxSkew = 5e-12;

    bool accepts(double time, double reference = 0) const {
        const double center = reference + target;
        if (!std::isfinite(time) || !std::isfinite(center)) { return false; }
        if (maxSkew == 0) { return time == center; }
        // Allow one rounding step when constructing the inclusive endpoints.
        const double inf = std::numeric_limits<double>::infinity();
        return time >= std::nextafter(center - maxSkew, -inf) && time <= std::nextafter(center + maxSkew, inf);
    }
};

struct PulseRule {
    double begin, end;       // observe one clock slot in seconds
    Arrival arrival;         // allowed skew is independent of the observation slot
    double threshold;        // where to measure time and slew
    double level;            // required peak (trough for a falling edge)
    double minSlew;          // magnitude in trace units per second
    Edge edge = Edge::Rising;
    double maxSlew = std::numeric_limits<double>::infinity();

    void validate() const {
        if (!std::isfinite(begin) || !std::isfinite(end) || begin >= end || !std::isfinite(arrival.target) ||
            !std::isfinite(arrival.maxSkew) || arrival.maxSkew < 0 ||
            !std::isfinite(threshold) || !std::isfinite(level) ||
            (edge == Edge::Rising ? level < threshold : level > threshold) ||
            !std::isfinite(minSlew) || minSlew < 0 || !(maxSlew >= minSlew)) {
            throw std::invalid_argument("Invalid time window, level or slew bounds");
        }
    }
};

struct Measurement {
    std::size_t crossings = 0;
    double time = std::numeric_limits<double>::quiet_NaN();
    double skew = std::numeric_limits<double>::quiet_NaN(); // positive means late
    double slew = 0;
    double peak = std::numeric_limits<double>::quiet_NaN();
    bool passed = false;
};

// Check one clock slot of a completed run. The slot is (begin, end], so an edge
// on a shared boundary belongs to the earlier one.
inline Measurement measure(const PulseRule& rule, const std::vector<double>& t, const std::vector<double>& y,
                           double reference = 0) {
    rule.validate();
    if (t.size() < 2 || y.size() != t.size() || t.front() > rule.begin || t.back() < rule.end) {
        throw std::invalid_argument("Output samples must cover the clock slot");
    }
    const double sign = rule.edge == Edge::Rising ? 1 : -1;
    const double threshold = sign * rule.threshold;
    Measurement m;
    double peak = threshold;
    for (std::size_t i = std::upper_bound(t.begin(), t.end(), rule.begin) - t.begin(); i < t.size(); ++i) {
        const double a = sign * y[i - 1], b = sign * y[i], dt = t[i] - t[i - 1];
        if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(t[i]) || !(dt > 0)) {
            throw std::invalid_argument("Invalid output sample");
        }
        if (a < threshold && b >= threshold) {
            const double at = t[i - 1] + dt * ((threshold - a) / (b - a));
            // Keep counting extra crossings for diagnostics.
            if (at > rule.begin && at <= rule.end && ++m.crossings == 1) {
                m.time = at;
                m.skew = at - (reference + rule.arrival.target);
                m.slew = (b - a) / dt;
            }
        }
        if (m.crossings) {
            peak = std::max(peak, t[i] <= rule.end ? b : a + (b - a) * ((rule.end - t[i - 1]) / dt));
        }
        if (t[i] >= rule.end) { break; }
    }
    if (m.crossings) { m.peak = sign * peak; }
    m.passed = m.crossings == 1 && rule.arrival.accepts(m.time, reference) && m.slew >= rule.minSlew &&
               m.slew <= rule.maxSlew && peak >= sign * rule.level;
    return m;
}

} // namespace optimizer
