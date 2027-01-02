// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_FUNCTION_HPP
#define JOSAIC_FUNCTION_HPP

#include "Input.hpp"
#include "Noise.hpp"
#include "Rng.hpp"

#include <cstddef>
#include <limits>
#include <optional>
#include <string>
#include <variant>
#include <vector>

namespace josaic::engine {

// The waveforms. Each has its value at a time, and
// - held_until(x): the value stays exactly as it is at x until then, x itself if nothing is known
// - zero_before_start(): whether it is zero at negative times
struct Constant {
    double level = 0;
    double value(double) const { return level; }
    double held_until(double) const { return std::numeric_limits<double>::infinity(); }
    bool   zero_before_start() const;
};

// Points in time. The same time twice is a jump: from that time on the later value holds.
struct Points {
    std::vector<double> times, values;
    size_t              segment = 0; // the last one read, where the next search starts
    size_t              find_segment(double x);
    double              held_until(double x) const;
};
struct Lines : Points { // PWL
    double value(double x);
    bool   zero_before_start() const { return true; }
};
struct Swings : Points { // PWS: half periods of a cosine
    double value(double x);
    bool   zero_before_start() const;
};

struct Pulse {
    double low, high, delay, rise, fall, width, period;
    double value(double x) const;
    double held_until(double x) const;
    bool   zero_before_start() const;
};

struct Sine {
    double offset, amplitude, frequency, delay, damping, phase, cycles; // cycles, 0: without end
    double value(double x) const;
    double held_until(double x) const;
    bool   zero_before_start() const;
};

struct Exponential {
    double low, high, riseDelay, rise, fallDelay, fall;
    double value(double x) const;
    double held_until(double x) const;
    bool   zero_before_start() const { return false; }
};

// Samples of a file, one per `spacing`.
struct Samples {
    enum class Between { Hold, Line, Cubic };
    std::vector<double> values, curvatures; // the latter, half the second derivatives, only for Cubic
    double              spacing, delay;
    Between             between;
    bool                periodic;
    double              value(double x) const;
    double              held_until(double x) const;
    bool                zero_before_start() const { return false; }
};

// State of a random source: after `delay`, a straight line between random numbers, one per `interval`.
struct NoiseLine {
    double from, to, begin, end, delay, interval;
    template <class Draw> void advance(double x, Draw&& draw) {
        while (x >= end) {
            from  = to;
            to    = draw();
            begin = end;
            end   = begin + interval;
        }
    }
};

// A time and, for sources that share their interval, where in the interval it is.
struct NoiseTime {
    double time, begin = std::numeric_limits<double>::quiet_NaN(), end = begin, fraction = 0;
};

// Current of a resistance. Its numbers are normal deviates divided by `scale`, which then pass the stages.
struct WhiteNoise {
    double                  amplitude; // spectral density at low frequencies
    double                  scale;
    std::vector<NoiseStage> stages; // they make it quantum noise
    NoiseStream             stream;
    NoiseLine               line;

    WhiteNoise(double amplitude, double delay, double interval, std::vector<NoiseStage> stages = {}, NoiseStream stream = NoiseStream::Thermal);
    double draw();
    // Further stages, before the first number is used.
    void   shape(const std::vector<NoiseStage>& more);
    double value(double x);
    double value(NoiseTime& x);
    double held_until(double x) const { return x; }
    bool   zero_before_start() const { return false; }
};

// Noise with the power density amplitude^2 / f^exponent between 1 / longest and half the rate of its random numbers: a
// sum of processes that each forget their state after another time.
struct ColoredNoise {
    struct Shape { double amplitude, exponent, delay, interval, longest; int processes; };
    struct Process { double decay, strength, state; };
    double               offset;
    NoiseStream          stream;
    std::vector<Process> processes;
    NoiseLine            line;

    explicit ColoredNoise(const Shape& shape, double offset = 0, NoiseStream stream = NoiseStream::Thermal);
    double next();
    double value(double x);
    double held_until(double x) const { return x; }
    bool   zero_before_start() const { return false; }
};
// Relative fluctuation of a critical current with the power density `power` / f from 1 Hz up.
ColoredNoise flicker_noise(double power, double step);

// The waveform of a source.
class Function {
  public:
    using Waveform = std::variant<Constant, Lines, Swings, Pulse, Sine, Exponential, Samples, WhiteNoise, ColoredNoise>;
    Waveform waveform;

    Function() = default;
    Function(Waveform w) // NOLINT(google-explicit-constructor): a waveform is a function
        : waveform(std::move(w)) {}
    double value(double x) { return std::visit([x](auto& w) { return w.value(x); }, waveform); }
    double held_until(double x) const { return std::visit([x](const auto& w) { return w.held_until(x); }, waveform); }
    bool   zero_before_start() const { return std::visit([](const auto& w) { return w.zero_before_start(); }, waveform); }
    bool   stochastic() const { return std::holds_alternative<WhiteNoise>(waveform) || std::holds_alternative<ColoredNoise>(waveform); }
    // The value is constant at and after this time.
    std::optional<double> constant_after() const;
    // The same text for waveforms with the same values at all times. Empty: unlike any other.
    std::string identity() const;
};

// What follows the nodes of a source: "[DC] value" or "name(values)".
struct SourceDefinition {
    std::string name;          // of the waveform, in capitals; empty for a constant
    std::string values;        // the constant, or what stands between the parentheses
    std::string unused;        // words that belong to neither
    bool        closed = true; // the parentheses
    explicit SourceDefinition(const std::string& definition);
};
// Messages show the line, if it is given, instead of the definition alone.
Function parse_function(const std::string& definition, const Input& iObj, const string_o& subckt, const std::string& line = "");

} // namespace josaic::engine

#endif // JOSAIC_FUNCTION_HPP
