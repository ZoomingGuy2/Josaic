// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "Function.hpp"

#include "Constants.hpp"
#include "Errors.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>

namespace josaic::engine {
namespace {

constexpr double forever = std::numeric_limits<double>::infinity();

bool zero(double value) { return value == 0.0 && !std::signbit(value); }

} // namespace

bool Constant::zero_before_start() const { return zero(level); }

size_t Points::find_segment(double x) {
    // The caller has handled endpoints. Forward simulation only advances this
    // cursor; source probes and repeated runs may move time backwards.
    if (x < times[segment]) {
        segment = static_cast<size_t>(std::upper_bound(times.begin(), times.end(), x) - times.begin() - 1);
    } else {
        while (segment + 2 < times.size() && x >= times[segment + 1]) { ++segment; }
    }
    return segment;
}

double Points::held_until(double x) const {
    if (x < times.front()) { return times.front(); }
    // Flat segments with the same value follow each other.
    auto k = static_cast<size_t>(std::upper_bound(times.begin(), times.end(), x) - times.begin() - 1);
    while (k + 1 < times.size() && values[k + 1] == values[k]) { ++k; }
    return k + 1 == times.size() ? forever : std::max(x, times[k]);
}

double Lines::value(double x) {
    if (x >= times.back()) { return values.back(); }
    if (x < times.front()) { return 0.0; }
    const auto i = find_segment(x);
    return values[i] + ((values[i + 1] - values[i]) / (times[i + 1] - times[i])) * (x - times[i]);
}

double Swings::value(double x) {
    if (x < times.front()) { return values.front(); }
    if (x >= times.back()) { return values.back(); }
    const auto   i = find_segment(x);
    const double u = (x - times[i]) / (times[i + 1] - times[i]);
    return values[i] + (values[i + 1] - values[i]) * 0.5 * (1.0 - std::cos(Constants::PI * u));
}
bool Swings::zero_before_start() const { return zero(values.front()); }

double Pulse::value(double x) const {
    if (x < delay) { return low; }
    const double elapsed = x - delay;
    const double cycles  = elapsed / period;
    // Preserve ordinary pulse rounding; avoid an undefined cast for large cycle counts.
    const double time = cycles < std::ldexp(1.0, 63) ? elapsed - static_cast<double>(static_cast<int64_t>(cycles)) * period
                                                     : std::fmod(elapsed, period);
    if (time < rise) { return low + (high - low) * time / rise; }
    if (time < rise + width) { return high; }
    if (time < rise + width + fall) { return high + (low - high) * (time - rise - width) / fall; }
    return low;
}
double Pulse::held_until(double x) const {
    if (x < delay) { return delay; }
    const double cycle = std::floor((x - delay) / period), begin = delay + cycle * period, time = x - begin;
    if (!std::isfinite(begin)) { return x; }
    double end = 0.0;
    if (time > rise && time < rise + width) { end = begin + std::min(rise + width, period); }
    else if (time > rise + width + fall && time < period) { end = begin + period; }
    // Wake a little early: value() finds the position in the period with other roundings.
    return std::max(x, end - 1e-12 * std::abs(end));
}
bool Pulse::zero_before_start() const { return delay >= 0.0 && zero(low); }

double Sine::value(double x) const {
    if (x < delay) { return offset; }
    const double t = x - delay;
    if (cycles > 0.0 && frequency > 0.0 && t >= cycles / frequency) { return offset; }
    return offset + amplitude * std::sin(2.0 * Constants::PI * frequency * t + phase) * std::exp(-damping * t);
}
double Sine::held_until(double x) const {
    if (x < delay) { return delay; }
    return cycles > 0.0 && frequency > 0.0 && x - delay >= cycles / frequency ? forever : x;
}
bool Sine::zero_before_start() const { return delay >= 0.0 && zero(offset); }

double Exponential::value(double x) const {
    if (x < riseDelay) { return low; }
    const double risen = low + (high - low) * (1 - std::exp(-(x - riseDelay) / rise));
    return x < fallDelay ? risen : risen + (low - high) * (1 - std::exp(-(x - fallDelay) / fall));
}
double Exponential::held_until(double x) const { return std::max(x, riseDelay); }

double Samples::value(double x) const {
    if (x < delay) { return 0.0; }
    const double duration = static_cast<double>(values.size()) * spacing;
    double       local    = x - delay;
    if (periodic) { local = std::fmod(local, duration); }
    else if (local >= duration) { return 0.0; }
    const size_t index = std::min(static_cast<size_t>(local / spacing), values.size() - 1);
    const double from  = values[index];
    if (index + 1 == values.size()) { return from; }
    const double rise = values[index + 1] - from, past = local - static_cast<double>(index) * spacing;
    switch (between) {
        case Between::Hold: return from;
        case Between::Line: return from + past / spacing * rise;
        case Between::Cubic: {
            const double c = curvatures[index], next = curvatures[index + 1];
            const double slope = rise / spacing - (2.0 * c + next) * spacing / 3.0;
            return from + past * (slope + past * (c + past * ((next - c) / (3.0 * spacing))));
        }
    }
    return from;
}
double Samples::held_until(double x) const { return std::max(x, delay); }

WhiteNoise::WhiteNoise(double density, double delay, double interval, std::vector<NoiseStage> filter, NoiseStream numbers)
    : amplitude(density), scale(std::sqrt(2.0) * std::sqrt(interval)), stages(std::move(filter)), stream(numbers),
      line{0.0, draw(), delay, delay + interval, delay, interval} {}

double WhiteNoise::draw() {
    double x = Rng::normal01_noise(stream) / scale;
    for (auto& stage : stages) { x = stage(x); }
    return x;
}
void WhiteNoise::shape(const std::vector<NoiseStage>& more) {
    for (auto stage : more) {
        line.to = stage(line.to);
        stages.push_back(stage);
    }
}
double WhiteNoise::value(double x) {
    NoiseTime time{x};
    return value(time);
}
double WhiteNoise::value(NoiseTime& x) {
    if (x.time < line.delay) { return 0.0; }
    line.advance(x.time, [this] { return draw(); });
    if (line.begin != x.begin || line.end != x.end) {
        x = {x.time, line.begin, line.end, (x.time - line.begin) / (line.end - line.begin)};
    }
    return amplitude * (line.from + (line.to - line.from) * x.fraction);
}

ColoredNoise::ColoredNoise(const Shape& shape, double constant, NoiseStream numbers) : offset(constant), stream(numbers), line{} {
    const double amplitude = shape.amplitude, exponent = shape.exponent, delay = shape.delay, interval = shape.interval, longest = shape.longest;
    const int    count     = shape.processes;
    const double lowest = 1.0 / longest, highest = 0.5 / interval;
    if (!std::isfinite(lowest) || !std::isfinite(highest) || !(lowest > 0) || !(highest > lowest) || !std::isfinite(delay + interval)
        || !(delay + interval > delay)) {
        fail::noise("Colored noise requires finite positive band edges with TCORR>2*TSTEP");
    }
    const double logTwoPi = std::log(2 * Constants::PI);
    const double logFast = -logTwoPi - std::log(highest), logSlow = -logTwoPi - std::log(lowest);
    const double logStep = (logSlow - logFast) / count;
    const double logAmplitude = amplitude > 0 ? 2 * std::log(amplitude) : 0;
    // Integral identity: 4*C*integral(tau^alpha/(1+(2*pi*f*tau)^2), dlog(tau))
    // equals A1^2/f^alpha, C=A1^2*(2*pi)^alpha*sin(pi*alpha/2)/(2*pi).
    // Fold the missing fast/slow tails into the corresponding endpoint pole.
    const double logC = exponent > 0 && exponent < 2
        ? logAmplitude + (exponent - 1) * logTwoPi + std::log(std::sin(Constants::PI * std::min(exponent, 2 - exponent) / 2)) : 0;
    const auto variance = [&](int k, double logTau, double logCorrection) {
        const bool first = k == 0, last = k == count - 1;
        if (!(amplitude > 0)) { return 0.0; }
        if (exponent == 0) { return first ? std::exp(logAmplitude - std::log(4.0) - logTau + logCorrection) : 0.0; }
        if (exponent == 2) { return last ? std::exp(logAmplitude + 2 * std::log(Constants::PI) + logTau + logCorrection) : 0.0; }
        double sum = std::exp(logC + (exponent - 1) * logTau + std::log(logStep) + logCorrection);
        if (first) { sum += std::exp(logC + exponent * logFast - std::log(exponent) - logTau + logCorrection); }
        if (last) { sum += std::exp(logC + (exponent - 2) * logSlow - std::log(2 - exponent) + logTau + logCorrection); }
        return sum;
    };
    double first = 0;
    for (int k = 0; k < count; ++k) {
        const double logTau = logFast + (k + .5) * logStep, tau = std::exp(logTau);
        if (!std::isfinite(tau) || tau <= 0) { fail::noise("Colored relaxation time is not representable"); }
        // Exact AR(1) sampling raises a continuous OU pole's DC PSD by q*coth(q).
        // Compensate that gain before interpolation, rather than renormalizing
        // an arbitrary reference frequency at a rolling band edge.
        const double ratio = interval / tau, q = ratio / 2;
        const double power = variance(k, logTau, q == 0 ? 0 : std::log(std::tanh(q) / q));
        if (!std::isfinite(power)) { fail::noise("Colored variance is not representable"); }
        const double size = std::sqrt(power);
        processes.push_back({std::exp(-ratio), size * std::sqrt(-std::expm1(-2 * ratio)), size * Rng::normal01_noise(stream)});
        first += processes.back().state;
    }
    line = {first, next(), delay, delay + interval, delay, interval};
}
double ColoredNoise::next() {
    double sum = 0.0;
    for (auto& p : processes) {
        p.state = p.decay * p.state + p.strength * Rng::normal01_noise(stream);
        sum += p.state;
    }
    return sum;
}
double ColoredNoise::value(double x) {
    if (x < line.delay) { return offset; }
    line.advance(x, [this] { return next(); });
    return offset + (line.from + (line.to - line.from) * ((x - line.begin) / (line.end - line.begin)));
}

ColoredNoise flicker_noise(double power, double step) {
    // Faster fluctuations than 100 ps drown in the thermal noise.
    return ColoredNoise({std::sqrt(power), 1.0, 0.0, std::max(100e-12, step), 1.0, 20}, 0.0, NoiseStream::Flicker);
}

std::optional<double> Function::constant_after() const {
    if (std::holds_alternative<Constant>(waveform)) { return -forever; }
    const auto* line = std::get_if<Lines>(&waveform);
    if (!line) { return std::nullopt; }
    const double last  = line->values.back();
    size_t       first = line->times.size() - 1;
    // A flat final segment reaches the endpoint value at its start. Keep the endpoint sample for signed zero, whose
    // interpolated sign can differ from the endpoint.
    while (last != 0.0 && first != 0 && line->values[first - 1] == last) { --first; }
    return line->times[first];
}

std::string Function::identity() const {
    std::vector<double> parts{static_cast<double>(waveform.index())};
    const auto          note = [&](std::initializer_list<double> values) { parts.insert(parts.end(), values); };
    if (const auto* level = std::get_if<Constant>(&waveform)) { note({level->level}); }
    else if (const auto* lines = std::get_if<Lines>(&waveform)) {
        parts.insert(parts.end(), lines->times.begin(), lines->times.end());
        parts.insert(parts.end(), lines->values.begin(), lines->values.end());
    }
    else if (const auto* p = std::get_if<Pulse>(&waveform)) { note({p->low, p->high, p->delay, p->rise, p->fall, p->width, p->period}); }
    else if (const auto* s = std::get_if<Sine>(&waveform)) { note({s->offset, s->amplitude, s->frequency, s->delay, s->damping, s->phase, s->cycles}); }
    else { return {}; }
    std::string text(parts.size() * sizeof(double), '\0');
    std::memcpy(text.data(), parts.data(), text.size());
    return text;
}

} // namespace josaic::engine
