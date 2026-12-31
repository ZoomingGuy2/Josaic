// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

// The solver that covers every circuit: it solves the whole matrix at every step. The fast ones are checked against it.

#include "Constants.hpp"
#include "Errors.hpp"
#include "LinearSolver.hpp"
#include "Noise.hpp"
#include "PhaseOffset.hpp"
#include "ProgressBar.hpp"
#include "Simulation.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <new>
#include <stdexcept>

using namespace josaic::engine;

namespace {
bool all_finite(const std::vector<double>& values) {
    return std::all_of(values.begin(), values.end(), [](double value) { return std::isfinite(value); });
}
} // namespace

bool josaic::engine::general_junction(const JJ& d) {
    const auto& m = d.model;
    return d.tunnel || m.conduction == Conduction::Smooth || d.shot || d.icNoise || d.gate || m.tDep || m.cpr.size() != 1;
}

CompactJunction josaic::engine::compact_junction(JJ& d) {
    const auto&     m = d.model;
    CompactJunction j;
    j.variable           = d.variable;
    j.current            = d.current;
    j.variableResistance = m.conduction == Conduction::Stepped;
    j.critical           = m.ic;
    j.harmonic           = m.cpr.front();
    j.offset             = m.phiOff;
    j.capacitance        = m.c;
    j.lower              = d.lower;
    j.upper              = d.upper;
    j.transitionCurrent  = d.lower * ((1 / m.r0) - d.gLarge);
    j.subgap             = d.entry(1 / m.r0);
    j.transition         = d.entry(d.gLarge);
    j.normal             = d.entry(1 / m.rn);
    j.stamp              = d.stamp.values.back();
    if (!d.noise) { return j; }
    const auto   amplitude  = [&](double resistance) { return Noise::determine_spectral_amplitude(resistance, *d.temperature); };
    const double subgap     = amplitude(m.r0);
    const double transition = m.conduction == Conduction::Stepped ? amplitude(d.gLarge == 0 ? std::numeric_limits<double>::infinity() : 1.0 / d.gLarge) : subgap;
    j.noise = {d.noise.get(), {subgap, transition, amplitude(m.rn)}};
    return j;
}

void Simulation::prepare_compact(Matrix& matrix) {
    auto&       c         = matrix.components;
    const auto  ground    = matrix.branchIndex;
    const auto& junctions = c.of<JJ>();
    compactJunctions_.clear();
    compactResistors_.clear();
    genericJunctions_.clear();
    compactJunctions_.reserve(junctions.size());
    compactResistors_.reserve(c.of<Resistor>().size());
    for (const auto index : c.of<Resistor>()) {
        auto& d = c.get<Resistor>(index);
        compactResistors_.push_back({d.port.positive.value_or(ground), d.port.negative.value_or(ground), d.current, d.lastPhase, d.noise.get()});
    }
    // The noise of the junctions is drawn in their order, so those with noise stay together.
    const bool mixed = std::any_of(junctions.begin(), junctions.end(), [&](int64_t index) { return general_junction(c.get<JJ>(index)); });
    for (const auto index : junctions) {
        auto& d = c.get<JJ>(index);
        if (general_junction(d) || (mixed && d.noise)) {
            genericJunctions_.push_back(index);
            continue;
        }
        auto j = compact_junction(d);
        j.device        = index;
        j.positive      = d.port.positive.value_or(ground);
        j.negative      = d.port.negative.value_or(ground);
        j.lastPhase     = d.lastPhase;
        j.lastVoltage   = d.lastVoltage;
        j.voltageBefore = d.voltageBefore;
        j.it            = d.offset;
        compactJunctions_.push_back(j);
    }
    statistics_.compactJunctions = compactJunctions_.size();
    statistics_.compactResistors = compactResistors_.size();
}

Simulation::Sparse Simulation::equations(Matrix& mObj) {
    if (driven_.active()) { return {driven_.rp, driven_.ci, driven_.nz}; }
    return {mObj.rp, mObj.ci, mObj.nz};
}

void Simulation::factorize(Matrix& mObj) {
    if (driven_.active()) { driven_.refresh(mObj); }
    const auto [rp, ci, nz] = equations(mObj);
    linear_->factor(rp, ci, nz);
    needsLU_ = false;
}

void Simulation::prepare_elimination(const Matrix& mObj) {
    const auto& c = mObj.components;
    nonlinearInductors_.clear();
    for (const auto index : c.of<Inductor>()) {
        if (c.get<Inductor>(index).alpha > 0) { nonlinearInductors_.push_back(index); }
    }
    driven_.build(mObj, retainedIndices_, !options_.referenceMode && nonlinearInductors_.empty());
    statistics_.originalUnknowns   = static_cast<size_t>(mObj.branchIndex);
    statistics_.solverUnknowns     = driven_.active() ? driven_.rp.size() - 1 : statistics_.originalUnknowns;
    statistics_.eliminatedBranches = driven_.branches();
}

Simulation::Outcome Simulation::run_scalar(Matrix& mObj) {
    prepare_elimination(mObj);
    nonlinearFailure_ = "junction phase advance or nonlinear convergence";
    // Lines read the past of their ports from the histories, so these must hold every step.
    if (!mObj.components.of<TransmissionLine>().empty()) {
        results.storedSteps.clear();
        requested_.clear();
        reserve_outputs();
    }
    LinearSolver linear(true);
    linear_ = &linear;
    factorize(mObj);
    if (run_steps(mObj)) { return Outcome::Complete; }
    if (!nonlinearInductors_.empty() && nonlinearRetries_++ >= 8) {
        fail::solver("Nonlinear inductor timestep retry limit reached (8 reductions): " + nonlinearFailure_);
    }
    return Outcome::StepTooLarge;
}

void Simulation::store_step(int64_t step) {
    const auto& stored = results.storedSteps;
    if (!stored.empty() && (nextStored_ == stored.size() || stored[nextStored_] != step)) { return; }
    ++nextStored_;
    for (const auto index : retainedIndices_) { results.xVector[index]->push_back(x_[index]); }
    for (size_t k = 0; k < results.sourceCurrents.size(); ++k) {
        if (results.sourceCurrents[k]) { results.sourceCurrents[k]->push_back(sourceValues_[k]); }
    }
}

// False if the timestep is too large.
bool Simulation::run_steps(Matrix& mObj) {
    ProgressBar bar(!minOut_, "Simulating", static_cast<size_t>(simSize_));
    const auto  unknowns = static_cast<size_t>(mObj.branchIndex);
    x_.assign(unknowns + 1, 0.0);
    sourceValues_.assign(mObj.sourcegen.size(), 0.0);
    nextStored_ = 0;
    const auto calculate = [&](int64_t i) { return setup_b(mObj, i, static_cast<double>(i) * stepSize_) && solve_step(mObj); };
    capacitorIC_ = initialize_capacitors(mObj);
    if (capacitorIC_) {
        mObj.create_device_values();
        needsLU_ = true;
        store_step(0);
    }
    prepare_compact(mObj);
    for (int64_t i = -startup_steps(); i < 0; ++i) {
        if (!calculate(i)) { return false; }
        for (auto& [node, phases] : results.phaseBefore) { phases = {x_[static_cast<size_t>(node)], phases[0]}; }
    }
    for (int64_t i = capacitorIC_ ? 1 : 0; i < simSize_; ++i) {
        if (!calculate(i)) { return false; }
        bar.update(static_cast<double>(i));
        store_step(i);
    }
    bar.complete();
    return true;
}

double Simulation::across(const Port& port) const {
    return (port.positive ? x_[static_cast<size_t>(*port.positive)] : 0.0) - (port.negative ? x_[static_cast<size_t>(*port.negative)] : 0.0);
}

void Simulation::inject(const Port& port, double current) {
    if (port.positive) { b_[static_cast<size_t>(*port.positive)] -= current; }
    if (port.negative) { b_[static_cast<size_t>(*port.negative)] += current; }
}

namespace {
// The phase that a second-order backward difference formula takes from the past two steps.
double extrapolated(double last, double before) { return (4.0 / 3.0) * last - (1.0 / 3.0) * before; }
double extrapolate(double& stored, double latest) { return extrapolated(latest, std::exchange(stored, latest)); }
} // namespace

bool Simulation::setup_b(Matrix& mObj, int64_t i, double time) {
    std::fill(b_.begin(), b_.end(), 0.0);
    b_.resize(x_.size(), 0.0);
    if (!linearize_inductors(mObj)) { return false; }
    // Check that the phase does not advance by more than 0.20 * 2 * pi in a step, once the circuit has started.
    const bool checkAdvance = static_cast<double>(i) / static_cast<double>(simSize_) > 0.01;
    if (!compact_junctions(mObj, time, checkAdvance) || !generic_junctions(mObj, time, checkAdvance)) { return false; }
    if (needsLU_) { factorize(mObj); }
    currentsources(mObj, time);
    phase_devices(mObj, time);
    for (const auto k : mObj.components.of<TransmissionLine>()) { transmission_line(mObj.components.get<TransmissionLine>(k), i, time); }
    b_.back() = 0.0; // ground
    return true;
}

bool Simulation::linearize_inductors(Matrix& mObj) {
    for (const auto index : nonlinearInductors_) {
        auto&        d       = mObj.components.get<Inductor>(index);
        const double current = x_[static_cast<size_t>(d.current)], scale = 1.0 / Constants::SIGMA;
        const double slope   = d.differential_inductance(current);
        const double rhs     = scale * (d.flux(current) - slope * current);
        if (!std::isfinite(rhs) || !std::isfinite(slope) || !std::isfinite(scale * slope)) {
            nonlinearFailure_ = d.label + ": flux or differential inductance exceeds the numerical range";
            return false;
        }
        if (d.linearize(current)) {
            mObj.update_coefficient(static_cast<size_t>(index), d.self, d.stamp.values[d.self]);
            needsLU_ = true;
        }
        b_[static_cast<size_t>(d.current)] = rhs;
    }
    return true;
}

bool Simulation::compact_junctions(Matrix& mObj, double time, bool checkAdvance) {
    const double advance = (1.0 / Constants::SIGMA) * ((2.0 * stepSize_) / 3.0);
    for (auto& d : compactJunctions_) {
        const double phase = x_[static_cast<size_t>(d.positive)] - x_[static_cast<size_t>(d.negative)];
        const double voltage = x_[static_cast<size_t>(d.variable)];
        const double predicted = (5.0 / 2.0) * voltage - 2.0 * d.lastVoltage + (1.0 / 2.0) * d.voltageBefore;
        const double past = extrapolate(d.lastPhase, phase);
        const double next = past + advance * predicted;
        if (checkAdvance && std::abs(next - phase) > 0.20 * Constants::TWO_PI) { return false; }
        b_[static_cast<size_t>(d.variable)] = past;
        const auto region = d.follow(predicted);
        if (region.changed) {
            auto& values = mObj.components.get<JJ>(d.device).stamp.values;
            values.back() = d.stamp;
            mObj.update_coefficient(static_cast<size_t>(d.device), values.size() - 1, d.stamp);
            needsLU_ = true;
        }
        if (d.noise.source) {
            d.noise.source->amplitude = d.noise.amplitudes[region.index];
            const double noise = d.noise.source->value(time);
            b_[static_cast<size_t>(d.positive)] -= noise;
            b_[static_cast<size_t>(d.negative)] += noise;
        }
        const double supercurrent = d.critical * (d.harmonic * detail::offset_sine(std::sin(next - d.offset), next, d.offset));
        b_[static_cast<size_t>(d.current)] = d.stamp * (supercurrent - ((2.0 * d.capacitance) / stepSize_) * voltage
                                                        + (d.capacitance / (2.0 * stepSize_)) * d.lastVoltage + d.it);
        d.voltageBefore = std::exchange(d.lastVoltage, voltage);
    }
    return true;
}

bool Simulation::generic_junctions(Matrix& mObj, double time, bool checkAdvance) {
    for (const auto index : genericJunctions_) {
        auto&        d       = mObj.components.get<JJ>(index);
        const auto&  m       = d.model;
        const double latest  = across(d.port), voltage = x_[static_cast<size_t>(d.variable)];
        const double predicted = (5.0 / 2.0) * voltage - 2.0 * d.lastVoltage + (1.0 / 2.0) * d.voltageBefore;
        const double past      = extrapolate(d.lastPhase, latest);
        d.phase = past + ((1.0 / Constants::SIGMA) * ((2.0 * stepSize_) / 3.0)) * predicted;
        if (checkAdvance && std::abs(d.phase - latest) > 0.20 * Constants::TWO_PI) { return false; }
        b_[static_cast<size_t>(d.variable)] = past;
        if (m.conduction != Conduction::Constant && d.update_value(predicted)) {
            mObj.update_coefficient(static_cast<size_t>(index), d.stamp.values.size() - 1, d.stamp.values.back());
            needsLU_ = true;
        }
        if (d.noiseCurve) { d.follow_voltage(predicted); }
        if (d.noise) { inject(d.port, d.noise_current(time)); }
        double gate = 1.0;
        if (d.gate) {
            const double signal = x_[static_cast<size_t>(*d.gate)];
            const double control = Constants::SIGMA * (3.0 * signal - 4.0 * d.gatePhases[0] + d.gatePhases[1]) / (2.0 * stepSize_);
            d.gatePhases = {signal, d.gatePhases[0]};
            gate = std::clamp(1.0 - std::abs(control) / m.gate_width(), 0.0, 1.0);
        }
        // Fractional noise of the critical current. It cannot turn its sign.
        const double drift = d.icNoise ? std::max(-0.99, d.icNoise->value(time)) : 0.0;
        const double supercurrent = d.tunnel ? m.ic * (d.past.advance(*d.tunnel, latest, d.phase) + drift * std::sin(d.phase))
                                             : d.supercurrent(d.phase, gate * (1.0 + drift));
        b_[static_cast<size_t>(d.current)] = d.stamp.values.back() * (supercurrent - ((2.0 * m.c) / stepSize_) * voltage
                                                                      + (m.c / (2.0 * stepSize_)) * d.lastVoltage + d.offset);
        d.voltageBefore = std::exchange(d.lastVoltage, voltage);
    }
    return true;
}

void Simulation::currentsources(Matrix& mObj, double time) {
    for (const auto& d : mObj.components.currentsources) {
        const double value = mObj.sourcegen[static_cast<size_t>(d.source)].value(time);
        sourceValues_[static_cast<size_t>(d.source)] = value;
        inject(d.port, value);
    }
}

void Simulation::phase_devices(Matrix& mObj, double time) {
    auto& c = mObj.components;
    for (auto& d : compactResistors_) {
        if (d.noise) {
            const double noise = d.noise->value(time);
            b_[static_cast<size_t>(d.positive)] -= noise;
            b_[static_cast<size_t>(d.negative)] += noise;
        }
        b_[static_cast<size_t>(d.current)] = extrapolate(d.lastPhase, x_[static_cast<size_t>(d.positive)] - x_[static_cast<size_t>(d.negative)]);
    }
    for (const auto k : c.of<Capacitor>()) {
        auto&        d     = c.get<Capacitor>(k);
        auto&        last  = d.lastPhases;
        const double phase = across(d.port);
        b_[static_cast<size_t>(d.current)] = (8.0 / 3.0) * phase - (22.0 / 9.0) * last[0] + (8.0 / 9.0) * last[1] - (1.0 / 9.0) * last[2];
        last = {phase, last[0], last[1]};
    }
    for (const auto k : c.of<VoltageSource>()) {
        auto&        d     = c.get<VoltageSource>(k);
        const double value = mObj.sourcegen[static_cast<size_t>(d.source)].value(time), before = std::exchange(d.lastPhase, across(d.port));
        b_[static_cast<size_t>(d.current)] = ((2 * stepSize_) / (3 * Constants::SIGMA)) * value + (4.0 / 3.0) * d.lastPhase - (1.0 / 3.0) * before;
    }
    for (const auto k : c.of<PhaseSource>()) {
        const auto& d = c.get<PhaseSource>(k);
        b_[static_cast<size_t>(d.current)] = mObj.sourcegen[static_cast<size_t>(d.source)].value(time);
    }
    for (const auto k : c.of<CCVS>()) {
        auto& d = c.get<CCVS>(k);
        b_[static_cast<size_t>(d.current)] = extrapolate(d.lastPhase, across(d.port));
    }
    for (const auto k : c.of<VCCS>()) {
        auto& d = c.get<VCCS>(k);
        b_[static_cast<size_t>(d.current)] = extrapolate(d.lastPhase, across(d.port2));
    }
}

// Each end receives the wave that left the other one a delay ago: its current times the impedance plus its voltage,
// written as phases like everything here.
void Simulation::transmission_line(TransmissionLine& d, int64_t i, double time) {
    const std::array<Port, 2>    ports{d.port, d.port2};
    const std::array<int64_t, 2> rows{d.current, d.current2};
    const double scale  = (d.value / Constants::SIGMA) * ((2.0 * stepSize_) / 3.0);
    const auto   history = [&](int64_t unknown, int64_t step) { return (*results.xVector[static_cast<size_t>(unknown)])[static_cast<size_t>(step)]; };
    const auto   current = [&](size_t end, int64_t step) { return step < 0 ? 0.0 : history(rows[end], step); };
    const auto   phase   = [&](size_t end, int64_t step) {
        const auto at = [&](const int_o& node) {
            if (!node) { return 0.0; }
            if (step >= 0) { return history(*node, step); }
            // Recover the launch voltage at t=0 from its consistent phase history.
            return capacitorIC_ && !d.fractional ? results.phaseBefore.at(*node).at(static_cast<size_t>(-1 - step)) : 0.0;
        };
        return at(ports[end].positive) - at(ports[end].negative);
    };
    const auto wave = [&](size_t end, int64_t step) {
        return scale * current(end, step) + phase(end, step) - (4.0 / 3.0) * phase(end, step - 1) + (1.0 / 3.0) * phase(end, step - 2);
    };
    // With linear interpolation between the steps. Nothing has left before the first.
    const auto interpolated = [](double position, auto&& value) {
        const auto   index    = static_cast<int64_t>(std::floor(position));
        const double fraction = position - static_cast<double>(index), older = index >= 0 ? value(index) : 0.0;
        if (fraction == 0.0) { return older; }
        return (1.0 - fraction) * older + fraction * (index >= -1 ? value(index + 1) : 0.0);
    };
    std::array<double, 2> noise{};
    for (const size_t end : {0, 1}) {
        if (i > 0) { d.before[end] = std::exchange(d.last[end], phase(end, i - 1)); }
        if (d.noise[end]) { noise[end] = scale * d.noise[end]->value(time); }
    }
    for (const size_t end : {0, 1}) {
        const size_t from = 1 - end;
        double&      b    = b_[static_cast<size_t>(rows[end])];
        b = extrapolated(d.last[end], d.before[end]);
        if (d.loss) {
            if (i <= 0) { continue; }
            const int64_t left = i - d.steps;
            b += d.wave[end].pass(d.loss->wave, left >= 0 ? wave(from, left) : 0.0);
            if (d.noise[end]) { b += d.noiseWave[end].pass(d.loss->noise, noise[end]); }
        } else if (d.within_step()) {
            const double alpha = d.exactSteps, beta = 1.0 - alpha;
            b += (alpha / (1.0 - beta * beta)) * (wave(from, i - 1) + beta * wave(end, i - 1));
        } else if (d.fractional) {
            const double position = static_cast<double>(i) - d.exactSteps;
            if (position <= -1.0) { continue; }
            const auto past = [&](double back) { return interpolated(position - back, [&](int64_t step) { return phase(from, step); }); };
            b = scale * interpolated(position, [&](int64_t step) { return current(from, step); }) + b + past(0) - (4.0 / 3.0) * past(1) + (1.0 / 3.0) * past(2);
        } else if (i >= d.steps) {
            const int64_t left = i - d.steps;
            b = scale * current(from, left) + (4.0 / 3.0) * d.last[end] - (1.0 / 3.0) * d.before[end] + phase(from, left)
                - (4.0 / 3.0) * phase(from, left - 1) + (1.0 / 3.0) * phase(from, left - 2);
        }
    }
}

void Simulation::solve_linear(std::vector<double>& solution) {
    if (driven_.active()) {
        solution.assign(b_.size(), 0.0);
        driven_.project(b_, solution);
        linear_->solve(driven_.rhs);
        driven_.expand(b_, solution);
    } else {
        solution.assign(b_.begin(), b_.end());
        linear_->solve(solution);
    }
}

bool Simulation::solve_step(Matrix& mObj) {
    solve_linear(next_);
    if (!nonlinearInductors_.empty() && !solve_nonlinear(mObj)) { return false; }
    if (!all_finite(next_)) { fail::solver("Non-finite solution; model or numerical range exceeded"); }
    x_.swap(next_);
    return true;
}

namespace {

// False if something is beyond the numerical range.
bool flux_error(const Components& c, const std::vector<int64_t>& inductors, const std::vector<double>& x, FluxError& error) {
    bool       finite = all_finite(x);
    const auto at     = [&](const int_o& node) { return node ? x[static_cast<size_t>(*node)] : 0.0; };
    error.residuals.clear();
    error.tolerances.clear();
    for (const auto index : inductors) {
        const auto&  d       = c.get<Inductor>(index);
        const double current = x[static_cast<size_t>(d.current)], own = d.flux(current);
        const double phase   = (at(d.port.positive) - at(d.port.negative)) / (1.0 / Constants::SIGMA);
        double mutual = 0.0, magnitude = std::abs(phase) + std::abs(own);
        for (const auto& [other, inductance] : d.mutual) {
            const double flux = inductance * x[static_cast<size_t>(c.get<Inductor>(other).current)];
            mutual += flux;
            magnitude += std::abs(flux);
        }
        error.residuals.push_back(phase - own - mutual);
        // Flux tolerance: absolute scale is far below a flux quantum, while
        // the relative part follows the individual canceling flux terms.
        error.tolerances.push_back(1e-26 + 1e-12 * magnitude);
        finite = finite && std::isfinite(error.residuals.back()) && std::isfinite(magnitude)
              && std::isfinite((1.0 / Constants::SIGMA) * d.differential_inductance(current));
    }
    return finite;
}

double largest(const std::vector<double>& residuals, const std::vector<double>& tolerances) {
    double maximum = 0.0;
    for (size_t k = 0; k < residuals.size(); ++k) { maximum = std::max(maximum, std::abs(residuals[k]) / tolerances[k]); }
    return maximum;
}

} // namespace

// Newton's method with damping, from the solution of the equations linearized at the previous step.
bool Simulation::solve_nonlinear(Matrix& mObj) {
    const auto failed = [&](const char* message) {
        nonlinearFailure_ = message;
        return false;
    };
    auto& [error, trial, newton, damped] = newton_;
    for (int iteration = 0;; ++iteration) {
        if (!flux_error(mObj.components, nonlinearInductors_, next_, error)) { return failed("non-finite nonlinear flux or differential inductance"); }
        const double previous = largest(error.residuals, error.tolerances);
        if (previous <= 1.0) { return true; }
        if (iteration == 40) { return failed("nonlinear inductor Newton iteration limit reached"); }
        x_.swap(next_); // linearize at the latest approximation
        const bool linearized = linearize_inductors(mObj);
        x_.swap(next_);
        if (!linearized) { return failed("non-finite nonlinear inductor linearization"); }
        if (needsLU_) { factorize(mObj); }
        solve_linear(newton);
        double damping = 1.0;
        for (int backtrack = 0;; ++backtrack, damping *= 0.5) {
            if (backtrack > 16) { return failed("nonlinear inductor Newton damping did not reduce the flux residual"); }
            damped.resize(next_.size());
            for (size_t k = 0; k < damped.size(); ++k) { damped[k] = (1.0 - damping) * next_[k] + damping * newton[k]; }
            if (!flux_error(mObj.components, nonlinearInductors_, damped, trial)) { continue; }
            const double size = largest(trial.residuals, error.tolerances);
            if (size <= 1.0 || size < previous * (1.0 - 1e-4 * damping)) { break; }
        }
        next_.swap(damped);
    }
}
