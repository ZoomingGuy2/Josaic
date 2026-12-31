// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_BLOCKDEVICES_HPP
#define JOSAIC_BLOCKDEVICES_HPP

// The devices of the block solver and what they add to the right-hand side at every step. Indices count the unknowns
// of a block, and ground follows the last one.

#include "CompactDevices.hpp"
#include "Constants.hpp"
#include "CpuFeatures.hpp"
#include "Function.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#if defined(JOSAIC_X86) && defined(JOSAIC_HAVE_VECTOR_SINE) && (defined(__GNUC__) || defined(__clang__))
#    define JOSAIC_AVX2_DEVICES 1
#endif

namespace josaic::engine::blocks {

struct Junction {
    CompactJunction d;
    size_t          coefficient = 0; // of its stamp in the matrix
    double          cap1 = 0, cap2 = 0;
    double          phaseBefore = 0, latestVoltage = 0, phase = 0; // two steps ago, now and predicted
};
struct Capacitor { int64_t positive, negative, current; std::array<double, 3> last{}; };
struct VoltageSource { int64_t current; size_t source; double phase = 0, last = 0; };
struct PhaseSource { int64_t current; size_t source; };

struct Step {
    const double* x;       // the previous solution
    double*       rhs;
    double*       nz;
    const double* sources; // values now
    double        advance;      // phase per volt of the predictor
    double        voltageScale; // phase per volt of the sources
    bool          checkAdvance;   // of the phase: more than 0.2 * 2 pi is too much
    bool          deriveVoltage;  // the unknowns do not include the voltages of the junctions
};
constexpr double largestAdvance = 0.20 * Constants::TWO_PI;

inline void stamp(CompactResistor& d, const Step& s, Function::NoiseInterpolation& time) {
    if (d.noise) {
        const double noise = d.noise->thermal_value(time);
        s.rhs[d.positive] -= noise;
        s.rhs[d.negative] += noise;
    }
    const double phase = s.x[d.positive] - s.x[d.negative];
    s.rhs[d.current] = (4.0 / 3.0) * phase - (1.0 / 3.0) * d.lastPhase;
    d.lastPhase = phase;
}
inline void stamp(Capacitor& d, const Step& s) {
    const double phase = s.x[d.positive] - s.x[d.negative];
    s.rhs[d.current] = (8.0 / 3.0) * phase - (22.0 / 9.0) * d.last[0] + (8.0 / 9.0) * d.last[1] - (1.0 / 9.0) * d.last[2];
    d.last = {phase, d.last[0], d.last[1]};
}
inline void stamp(VoltageSource& d, const Step& s) {
    const double next = s.voltageScale * s.sources[d.source] + (4.0 / 3.0) * d.phase - (1.0 / 3.0) * d.last;
    d.last  = d.phase;
    d.phase = next;
    s.rhs[d.current] = next;
}

enum class Prepared { Same, NewStamp, StepTooLarge };
// All but the supercurrent, which finish() adds once its sine is known.
inline Prepared prepare(Junction& j, const Step& s, Function::NoiseInterpolation& time) {
    auto&        d     = j.d;
    const double phase = s.x[d.positive] - s.x[d.negative], past = (4.0 / 3.0) * phase - (1.0 / 3.0) * d.lastPhase;
    const double voltage = s.deriveVoltage ? (phase - ((4.0 / 3.0) * d.lastPhase - (1.0 / 3.0) * j.phaseBefore)) * (1.0 / s.advance)
                                           : s.x[d.variable];
    const double predicted = (5.0 / 2.0) * voltage - 2.0 * d.lastVoltage + (1.0 / 2.0) * d.voltageBefore;
    j.phase = past + s.advance * predicted;
    if (s.checkAdvance && std::abs(j.phase - phase) > largestAdvance) { return Prepared::StepTooLarge; }
    j.phaseBefore     = d.lastPhase;
    d.lastPhase       = phase;
    d.voltageBefore   = d.lastVoltage;
    j.latestVoltage   = voltage;
    s.rhs[d.variable] = past;
    const auto region = d.follow(predicted);
    if (region.changed) { s.nz[j.coefficient] = d.stamp; }
    if (d.noise.function) {
        d.noise.function->ampValuesRef()[0] = d.noise.amplitudes[region.index];
        const double noise = d.noise.function->thermal_value(time);
        s.rhs[d.positive] -= noise;
        s.rhs[d.negative] += noise;
    }
    return region.changed ? Prepared::NewStamp : Prepared::Same;
}
inline void finish(Junction& j, double sine, double* rhs) {
    auto& d = j.d;
    rhs[d.current] = d.stamp * (d.critical * (d.harmonic * sine) - j.cap1 * j.latestVoltage + j.cap2 * d.lastVoltage + d.it);
    d.lastVoltage  = j.latestVoltage;
}

// Lines of the same delay. The waves that travel along them are in a ring of that many steps, where adjacent entries
// belong to different lines, so that each step streams them.
class Lines {
  public:
    struct End { int64_t row, positive, negative; };
    struct Line {
        std::array<End, 2>    ends;
        double                exact = 0;          // delay in steps
        bool                  fractional = false; // calculated with that instead of the rounded one
        std::array<double, 2> last{}, before{};
        bool within_step() const { return fractional && exact < 1; }
    };
    std::vector<Line> lines;

    Lines(int64_t delay, int64_t samples) : delay_(delay), samples_(samples) {}
    int64_t delay() const { return delay_; }
    void    allocate() {
        if (delay_ < samples_) { waves_.resize(static_cast<size_t>(delay_) * lines.size()); }
    }

    void stamp(int64_t sample, const Step& s) {
        const auto count = lines.size(), delay = static_cast<size_t>(delay_);
        Wave*      outgoing = sample > 0 && !waves_.empty() ? waves_.data() + next_ * count : nullptr;
        if (outgoing && ++next_ == delay) { next_ = 0; }
        const Wave* ring     = waves_.empty() ? nullptr : waves_.data();
        const Wave* incoming = ring && sample >= delay_ ? ring + next_ * count : nullptr;
        // The newer of the two waves between which a fractional delay falls may be the first one.
        const Wave* newer    = ring && sample + 1 >= delay_ ? ring + ((next_ + 1) % delay) * count : nullptr;
        for (size_t k = 0; k < count; ++k) {
            auto& d = lines[k];
            const auto of = [k](auto* waves) { return waves ? waves + k : nullptr; };
            if (d.within_step()) { stamp_within_step(d, sample, s, of(outgoing)); }
            else { stamp_line(d, sample, s, {of(outgoing), of(incoming), of(newer)}); }
        }
    }

  private:
    using Wave = std::array<double, 2>;
    int64_t           delay_, samples_;
    size_t            next_ = 0;
    std::vector<Wave> waves_;

    static double history(const Line& d, size_t end) { return (4.0 / 3.0) * d.last[end] - (1.0 / 3.0) * d.before[end]; }
    static void   take(Line& d, size_t end, double phase) {
        d.before[end] = d.last[end];
        d.last[end]   = phase;
    }
    static double phase(const Line& d, const Step& s, size_t end) { return s.x[d.ends[end].positive] - s.x[d.ends[end].negative]; }

    // The outgoing wave may be in the same place as one of the others, which then arrive only once it is there.
    struct Places { Wave* outgoing; const Wave *incoming, *newer; };
    static double from(const Wave* wave, size_t end) { return wave ? (*wave)[1 - end] : 0.0; }

    static void stamp_line(Line& d, int64_t sample, const Step& s, const Places& waves) {
        // How much of the wave comes from the older one of two steps
        const double older = d.fractional ? d.exact - std::floor(d.exact) : 0.0;
        if (sample > 0) {
            const Wave phases{phase(d, s, 0), phase(d, s, 1)};
            if (waves.outgoing) {
                // Substitute the line equation for the solved port current:
                // Z' I + phi - history = 2 phi - 2 history - incoming.  The
                // old slot content is the incoming wave of the previous step.
                const Wave old = *waves.outgoing, other{from(waves.incoming, 1), from(waves.incoming, 0)};
                for (const size_t end : {0, 1}) {
                    const double arrived = d.fractional ? older * old[1 - end] + (1.0 - older) * other[1 - end] : old[1 - end];
                    (*waves.outgoing)[end] = 2.0 * phases[end] - 2.0 * history(d, end) - arrived;
                }
            }
            for (const size_t end : {0, 1}) { take(d, end, phases[end]); }
        }
        for (const size_t end : {0, 1}) {
            const double arrives = d.fractional ? older * from(waves.incoming, end) + (1.0 - older) * from(waves.newer, end) : from(waves.incoming, end);
            s.rhs[d.ends[end].row] = history(d, end) + arrives;
        }
    }

    // A delay of less than a step connects both ends at once: see DeviceBuilder::transmission_line().
    static void stamp_within_step(Line& d, int64_t sample, const Step& s, Wave* outgoing) {
        const double alpha = d.exact, beta = 1.0 - alpha, denominator = 1.0 - beta * beta;
        Wave         wave{};
        if (sample > 0) {
            const Wave old = outgoing ? *outgoing : Wave{};
            Wave       sum{};
            for (const size_t end : {0, 1}) {
                const double latest = phase(d, s, end);
                sum[end] = 2.0 * latest - 2.0 * history(d, end) - alpha * old[1 - end];
                take(d, end, latest);
            }
            for (const size_t end : {0, 1}) { wave[end] = (sum[end] - beta * sum[1 - end]) / denominator; }
            if (outgoing) { *outgoing = wave; }
        }
        for (const size_t end : {0, 1}) {
            s.rhs[d.ends[end].row] = history(d, end) + (sample > 0 ? (alpha / denominator) * (wave[1 - end] + beta * wave[end]) : 0.0);
        }
    }
};

} // namespace josaic::engine::blocks

#endif // JOSAIC_BLOCKDEVICES_HPP
