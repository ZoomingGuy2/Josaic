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

// Keep only the last sample and the measurements for one clock slot. The same
// detector handles live output and rescoring a waveform already in memory.
class PulseDetector {
    PulseRule rule;
    Measurement m;
    double reference = 0, previous = 0, value = 0;
    bool started = false, closed = false, rejected = false;

  public:
    explicit PulseDetector(PulseRule settings) : rule(settings) { rule.validate(); }

    void reset(double referenceTime = 0) {
        reference = referenceTime;
        m = {};
        started = closed = rejected = false;
    }

    // False means no later sample can satisfy this rule on the current trajectory.
    bool observe(double time, double sample) {
        if (closed) { return m.passed; }
        if (!std::isfinite(time) || !std::isfinite(sample) || (started && time <= previous)) {
            throw std::invalid_argument("Invalid output sample");
        }
        const double sign = rule.edge == Edge::Rising ? 1 : -1;
        const double a = value, b = sign * sample, start = previous;
        value = b;
        previous = time;
        if (!started && time > rule.begin) { throw std::invalid_argument("Output starts after the clock slot begins"); }
        started = true;
        if (time <= rule.begin) { return true; }

        // Observe (begin, end]. A shared boundary belongs to the earlier slot.
        const double threshold = sign * rule.threshold;
        const double dt = time - start;
        if (a < threshold && b >= threshold) {
            const double at = start + dt * ((threshold - a) / (b - a));
            if (at > rule.begin && at <= rule.end && ++m.crossings == 1) {
                m.time = at;
                m.skew = at - (reference + rule.arrival.target);
                m.slew = (b - a) / dt;
                m.peak = rule.threshold;
                if (!rule.arrival.accepts(at, reference) || m.slew < rule.minSlew || m.slew > rule.maxSlew) {
                    rejected = true;
                }
            }
        }
        if (m.crossings) {
            const double atEnd = time <= rule.end ? b : a + (b - a) * ((rule.end - start) / dt);
            m.peak = sign * std::max(sign * m.peak, atEnd);
            if (m.crossings > 1) { rejected = true; }
        } else if (time > reference + rule.arrival.target && !rule.arrival.accepts(time, reference)) {
            // Test the straddling interval first. A valid edge may fall between samples.
            rejected = true;
        }
        if (time >= rule.end) {
            closed = true;
            m.passed = !rejected && m.crossings == 1 && sign * m.peak >= sign * rule.level;
            return m.passed;
        }
        return !rejected;
    }

    const Measurement& result() const {
        if (!closed && !rejected) { throw std::invalid_argument("Output ends before the clock slot closes"); }
        return m;
    }
};

inline Measurement measure(const PulseRule& rule, const std::vector<double>& t, const std::vector<double>& y,
                           double reference = 0) {
    if (t.size() < 2 || y.size() != t.size() || t.front() > rule.begin || t.back() < rule.end) {
        throw std::invalid_argument("Output samples must cover the clock slot");
    }
    PulseDetector detector(rule);
    detector.reset(reference);
    const auto start = std::upper_bound(t.begin(), t.end(), rule.begin);
    for (std::size_t i = start - t.begin() - 1; i < t.size(); ++i) {
        detector.observe(t[i], y[i]); // keep counting extra crossings for diagnostics
        if (t[i] >= rule.end) { break; }
    }
    return detector.result();
}

} // namespace optimizer
