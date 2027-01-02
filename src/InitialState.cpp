// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "Simulation.hpp"
#include "Constants.hpp"
#include "Errors.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <optional>

#include <suitesparse/klu.h>

using namespace josaic::engine;

namespace {
[[noreturn]] void initial_error(const std::string& message) {
    fail::matrix("Capacitor IC: " + message);
}

// Initial voltages are algebraic unknowns; h*dV/dt supplies capacitor currents.
struct InitialSystem {
    std::vector<std::map<int64_t, double>> rows;
    std::vector<double> rhs;
    explicit InitialSystem(int64_t size) : rows(size), rhs(size, 0.0) {}
    void add(int64_t row, int64_t column, double value) { rows.at(row)[column] += value; }
    void difference(int64_t row, int_o positive, int_o negative, double factor, int64_t offset = 0) {
        if (positive) { add(row, offset + *positive, factor); }
        if (negative) { add(row, offset + *negative, -factor); }
    }
    std::vector<double> solve() const {
        std::vector<int64_t> rp{0}, ci;
        std::vector<double> nz;
        for (const auto& row : rows) {
            for (const auto& entry : row) {
                if (!std::isfinite(entry.second)) { initial_error("non-finite initial coefficient"); }
                if (entry.second != 0) { ci.push_back(entry.first); nz.push_back(entry.second); }
            }
            rp.push_back(static_cast<int64_t>(nz.size()));
        }
        auto solution = rhs;
        klu_l_common common{};
        klu_l_defaults(&common);
        auto* symbolic = klu_l_analyze(static_cast<int64_t>(rows.size()), rp.data(), ci.data(), &common);
        auto* numeric = symbolic ? klu_l_factor(rp.data(), ci.data(), nz.data(), symbolic, &common) : nullptr;
        const bool solved = numeric && klu_l_tsolve(symbolic, numeric, rows.size(), 1, solution.data(), &common);
        klu_l_free_numeric(&numeric, &common);
        klu_l_free_symbolic(&symbolic, &common);
        if (!solved) { initial_error("incompatible or underdetermined initial constraints"); }
        if (!std::all_of(solution.begin(), solution.end(), [](double x) { return std::isfinite(x); })) {
            initial_error("non-finite initial solution");
        }
        return solution;
    }
};

// Select independent constraints before sparse LU. Controlled-source feedback
// needs general linear relations, rather than only pairwise voltage offsets.
class InitialConstraints {
    using Row = std::map<int64_t, double>;
    InitialSystem selected_;
    std::vector<Row> basis_;
    std::vector<double> rhs_;
    int64_t rank_ = 0;
    static constexpr double roundoff = 64 * std::numeric_limits<double>::epsilon();

    static void subtract(Row& row, const Row& other, int64_t pivot, double factor) {
        row.erase(pivot);
        for (const auto& entry : other) {
            if (entry.first == pivot) { continue; }
            const double before = row[entry.first], product = factor * entry.second;
            const double after = before - product;
            if (!std::isfinite(after)) { initial_error("initial constraint exceeds the numerical range"); }
            if (std::abs(after) <= roundoff * (std::abs(before) + std::abs(product))) { row.erase(entry.first); }
            else { row[entry.first] = after; }
        }
    }

    static bool finite(const Row& row) {
        return std::all_of(row.begin(), row.end(), [](const auto& entry) { return std::isfinite(entry.second); });
    }
    static void drop_zeros(Row& row) {
        for (auto it = row.begin(); it != row.end();) { it = it->second == 0 ? row.erase(it) : std::next(it); }
    }
    // Largest coefficient 1.
    static void normalize(Row& row, double& rhs, const std::string& label) {
        if (!finite(row)) { initial_error(label + ": non-finite initial coefficient"); }
        if (!std::isfinite(rhs)) { initial_error(label + ": non-finite initial constraint"); }
        drop_zeros(row);
        double scale = row.empty() ? 1.0 : 0.0;
        for (const auto& entry : row) { scale = std::max(scale, std::abs(entry.second)); }
        for (auto& entry : row) { entry.second /= scale; }
        rhs /= scale;
        if (!std::isfinite(rhs)) { initial_error(label + ": initial constraint exceeds the numerical range"); }
    }

  public:
    explicit InitialConstraints(int64_t size) : selected_(size), basis_(size), rhs_(size, 0.0) {}
    std::optional<double> implied(Row row) const {
        double value = 0.0;
        drop_zeros(row);
        while (!row.empty()) {
            const auto pivot = row.begin()->first;
            if (basis_[pivot].empty()) { return std::nullopt; }
            const double factor = row.begin()->second;
            value += factor * rhs_[pivot];
            subtract(row, basis_[pivot], pivot, factor);
        }
        if (!std::isfinite(value)) { initial_error("non-finite source curvature"); }
        return value;
    }
    void add(Row row, double rhs, const std::string& label, bool required = true) {
        normalize(row, rhs, label);
        const auto original = row;
        const double originalRhs = rhs;
        double magnitude = std::abs(rhs);
        while (!row.empty() && !basis_[row.begin()->first].empty()) {
            const auto pivot = row.begin()->first;
            const double factor = row.begin()->second;
            magnitude += std::abs(factor * rhs_[pivot]);
            rhs -= factor * rhs_[pivot];
            if (!std::isfinite(rhs) || !std::isfinite(magnitude)) {
                initial_error(label + ": initial constraint exceeds the numerical range");
            }
            subtract(row, basis_[pivot], pivot, factor);
        }
        if (row.empty()) {
            if (required && std::abs(rhs) > 1e-12 + 1e-10 * magnitude) {
                initial_error(label + ": inconsistent initial voltage or phase/source constraints");
            }
            return;
        }
        const auto pivot = row.begin()->first;
        const double divisor = row.begin()->second;
        for (auto& entry : row) { entry.second /= divisor; }
        rhs_[pivot] = rhs / divisor;
        if (!std::isfinite(rhs_[pivot]) || !finite(row)) { initial_error(label + ": ill-conditioned initial constraints"); }
        basis_[pivot] = std::move(row);
        selected_.rows[rank_] = original;
        selected_.rhs[rank_++] = originalRhs;
    }

    std::vector<double> solve(const std::vector<bool>& required) {
        // Reduce only for uniqueness checks. Auxiliary capacitor-current
        // derivatives may be free; voltages, currents and their seeded histories
        // must not depend on those arbitrary derivatives.
        for (int64_t pivot = basis_.size(); pivot-- > 0;) {
            auto& row = basis_[pivot];
            if (row.empty()) {
                if (required[pivot]) { initial_error("incompatible or underdetermined initial constraints"); }
                continue;
            }
            auto it = row.upper_bound(pivot);
            while (it != row.end()) {
                const auto column = it->first;
                if (!basis_[column].empty()) { subtract(row, basis_[column], column, it->second); }
                it = row.upper_bound(column);
            }
            if (required[pivot] && row.size() != 1) {
                initial_error("incompatible or underdetermined initial constraints");
            }
        }
        for (size_t column = 0; column < basis_.size(); ++column) {
            if (basis_[column].empty()) { selected_.add(rank_, column, 1.0); ++rank_; }
        }
        return selected_.solve();
    }
};

double difference(const std::vector<double>& values, int_o positive, int_o negative) {
    return (positive ? values.at(*positive) : 0.0) - (negative ? values.at(*negative) : 0.0);
}
struct Change { double value, slope; }; // slope: per timestep

// Finds node phases, voltages and currents at time zero that satisfy the circuit and the initial capacitor voltages.
// The state is (V, I, h*dV/dt, h*dI/dt). Capacitor-current derivatives complete the differentiated current laws but are
// not needed for transient histories.
class InitialState {
  public:
    std::vector<double> phases, state;
    std::vector<Change> sources;

    InitialState(Matrix& matrix, double step)
        : matrix_(matrix), devices_(matrix.components), step_(step), nodes_(matrix.nm.size()), count_(matrix.branchIndex),
          equations_(2 * count_), curvature_(nodes_) {
        if (!(step_ * 1e-4 > 0)) { initial_error("timestep is too small to resolve source startup"); }
        for (auto& source : matrix.sourcegen) { sources.push_back(sample(source)); }
        find_phases();
        add_current_laws();
        add_resistances();
        add_storage();
        add_sources();
        add_controlled_sources();
        choose_required();
        iterate();
    }
    double slope(int_o node) const { return node ? state[count_ + *node] : 0.0; }
    double phase_at(int_o node, double steps) const {
        return node ? phases[*node] + (steps * step_ / Constants::SIGMA) * (state[*node] + 0.5 * steps * state[count_ + *node]) : 0.0;
    }
    double phase_across(const Port& port, double steps) const { return phase_at(port.positive, steps) - phase_at(port.negative, steps); }
    std::array<double, 2> past(int_o node) const { return {phase_at(node, -1), phase_at(node, -2)}; }

  private:
    Matrix&            matrix_;
    Components&        devices_;
    double             step_;
    int64_t            nodes_, count_;
    InitialSystem      equations_;
    InitialConstraints curvature_; // h^2*d2V/dt2, where sources set it
    std::vector<bool>  required_;

    template <class T, class Body> void each(Body body) {
        for (auto index : devices_.of<T>()) { body(devices_.get<T>(index)); }
    }
    // The same equation for the values and for their slopes.
    template <class Body> void twice(Body body) { body(int64_t{0}); body(count_); }

    // The probe is a copy, so that the source keeps its cursor and its random stream.
    template <class Waveform> Change sample(Waveform& function) const {
        const double value = function.value(0.0), later = step_ * 1e-4;
        auto probe = function;
        const double slope = (probe.value(later) - value) * (step_ / later);
        if (!std::isfinite(value) || !std::isfinite(slope)) { initial_error("non-finite source startup"); }
        return {value, slope};
    }
    // h*f', h^2*f'' and h^3*f''' from right-hand probes, at most h/2 from zero.
    std::array<double, 3> derivatives(int64_t source) const {
        const double value = sources[source].value, delta = step_ / 8;
        auto probe = matrix_.sourcegen[source];
        const double a = probe.value(delta) - value, b = probe.value(2 * delta) - value;
        const double c = probe.value(3 * delta) - value, d = probe.value(4 * delta) - value;
        return {(48 * a - 36 * b + 16 * c - 3 * d) * (8.0 / 12),
                (-104 * a + 114 * b - 56 * c + 11 * d) * (64.0 / 12),
                (18 * a - 24 * b + 14 * c - 3 * d) * 256.0};
    }
    static std::map<int64_t, double> across(const Port& port) {
        InitialSystem equation(1);
        equation.difference(0, port.positive, port.negative, 1.0);
        return equation.rows[0];
    }

    void find_phases() {
        InitialConstraints constraints(nodes_);
        each<VoltageSource>([&](const auto& d) { curvature_.add(across(d.port), derivatives(d.source)[1], d.label); });
        each<PhaseSource>([&](const auto& d) {
            constraints.add(across(d.port), sources[d.source].value, d.label);
            const auto phase = derivatives(d.source);
            const double volts = Constants::SIGMA / step_;
            sources[d.source] = {volts * phase[0], volts * phase[1]};
            curvature_.add(across(d.port), volts * phase[2], d.label);
            if (!std::isfinite(sources[d.source].value) || !std::isfinite(sources[d.source].slope)) {
                initial_error(d.label + ": non-finite phase-source startup derivative");
            }
        });
        each<VCVS>([&](const auto& d) {
            InitialSystem equation(1);
            equation.difference(0, d.port.positive, d.port.negative, 1.0);
            equation.difference(0, d.port2.positive, d.port2.negative, -d.value);
            constraints.add(equation.rows[0], 0.0, d.label);
            curvature_.add(equation.rows[0], 0.0, d.label);
        });
        const auto shorted = [&](const auto& d) {
            constraints.add(across(d.port2), 0.0, d.label);
            curvature_.add(across(d.port2), 0.0, d.label);
        };
        each<CCCS>(shorted);
        each<CCVS>(shorted);
        each<Inductor>([&](const auto& d) { constraints.add(across(d.port), 0.0, d.label + " (zero initial inductor current)"); });
        each<JJ>([&](const auto& d) { constraints.add(across(d.port), 0.0, d.label, false); });
        for (int64_t node = 0; node < nodes_; ++node) { constraints.add({{node, 1.0}}, 0.0, "initial node phase", false); }
        phases = constraints.solve(std::vector<bool>(nodes_, true));
    }

    static void inject(InitialSystem& system, int64_t count, const Port& port, const Change& current) {
        if (port.positive) { system.rhs[*port.positive] -= current.value; system.rhs[count + *port.positive] -= current.slope; }
        if (port.negative) { system.rhs[*port.negative] += current.value; system.rhs[count + *port.negative] += current.slope; }
    }
    void add_current_laws() {
        for (int64_t row = 0; row < nodes_; ++row) {
            for (auto k = matrix_.rp[row]; k < matrix_.rp[row + 1]; ++k) {
                twice([&](int64_t at) { equations_.add(at + row, at + matrix_.ci[k], matrix_.nz[k]); });
            }
        }
        for (const auto& d : devices_.currentsources) { inject(equations_, count_, d.port, sources[d.source]); }
    }
    void add_resistances() {
        const auto resistance = [&](double ohms, int64_t current, const Port& port) {
            twice([&](int64_t at) {
                equations_.difference(at + current, port.positive, port.negative, 1.0, at);
                equations_.add(at + current, at + current, -ohms);
            });
        };
        each<Resistor>([&](auto& d) {
            resistance(d.value, d.current, d.port);
            if (d.noise) { inject(equations_, count_, d.port, sample(*d.noise)); }
        });
        each<TransmissionLine>([&](const auto& d) {
            resistance(d.value, d.current, d.port);
            resistance(d.value, d.current2, d.port2);
        });
    }
    void add_storage() {
        each<Capacitor>([&](const auto& d) {
            const auto row = d.current;
            equations_.add(row, row, 1.0);
            equations_.difference(row, d.port.positive, d.port.negative, -d.value / step_, count_);
            if (const auto curvature = curvature_.implied(across(d.port))) {
                equations_.add(count_ + row, count_ + row, 1.0);
                equations_.rhs[count_ + row] = (d.value / step_) * *curvature;
            }
        });
        each<Inductor>([&](const auto& d) {
            const auto row = count_ + d.current;
            equations_.add(d.current, d.current, 1.0);
            equations_.add(row, row, d.value);
            equations_.difference(row, d.port.positive, d.port.negative, -step_);
            for (const auto& mutual : d.mutual) {
                equations_.add(row, count_ + devices_.get<Inductor>(mutual.first).current, mutual.second);
            }
        });
    }
    void add_sources() {
        const auto add = [&](const auto& d) {
            twice([&](int64_t at) { equations_.difference(at + d.current, d.port.positive, d.port.negative, 1.0, at); });
            equations_.rhs[d.current] = sources[d.source].value;
            equations_.rhs[count_ + d.current] = sources[d.source].slope;
        };
        each<VoltageSource>(add);
        each<PhaseSource>(add);
    }
    void add_controlled_sources() {
        const auto difference = [&](int64_t row, const Port& port, double factor, int64_t at) {
            equations_.difference(at + row, port.positive, port.negative, factor, at);
        };
        each<VCVS>([&](const auto& d) { twice([&](int64_t at) {
            difference(d.current, d.port, 1.0, at);
            difference(d.current, d.port2, -d.value, at);
        }); });
        each<VCCS>([&](const auto& d) { twice([&](int64_t at) {
            equations_.add(at + d.current, at + d.current, 1.0);
            difference(d.current, d.port2, -d.value, at);
        }); });
        each<CCCS>([&](const auto& d) { twice([&](int64_t at) { difference(d.current, d.port2, 1.0, at); }); });
        each<CCVS>([&](const auto& d) { twice([&](int64_t at) {
            difference(d.current, d.port, 1.0, at);
            equations_.add(at + d.current, at + d.current, -d.value);
            difference(d.current2, d.port2, 1.0, at);
        }); });
    }
    void choose_required() {
        required_.assign(2 * count_, false);
        std::fill(required_.begin(), required_.begin() + count_ + nodes_, true);
        each<Inductor>([&](const auto& d) { required_[count_ + d.current] = true; });
    }

    // How a junction's supercurrent is scaled, by its gate and by noise.
    struct Scale { double gateVoltage, gate; Change noise; };
    Scale scale_of(JJ& d) const {
        const double voltage = d.gate ? state[*d.gate] : 0.0;
        return {voltage, std::clamp(1.0 - std::abs(voltage) / d.model.gate_width(), 0.0, 1.0),
                d.icNoise ? sample(*d.icNoise) : Change{0.0, 0.0}};
    }
    void add_junction(InitialSystem& system, JJ& d) const {
        const auto [positive, negative] = d.port;
        const double voltage = difference(state, positive, negative), phase = difference(phases, positive, negative);
        if (d.model.conduction != Conduction::Constant) { d.update_value(voltage); }
        const Scale scale = scale_of(d);
        const auto row = d.current;
        system.add(d.variable, d.variable, 1.0);
        system.add(count_ + d.variable, count_ + d.variable, 1.0);
        system.add(row, row, -1.0);
        system.difference(row, positive, negative, d.conductance);
        system.difference(row, positive, negative, d.model.c / step_, count_);
        system.rhs[row] = -d.supercurrent(phase, scale.gate * (1.0 + std::max(-0.99, scale.noise.value))) - d.offset;
        if (d.noise) { inject(system, count_, d.port, thermal_noise(d, phase)); }
        const auto curvature = curvature_.implied(across(d.port));
        if (d.model.c != 0 && !curvature) { return; }
        add_junction_slope(system, d, phase, scale);
        if (curvature) { system.rhs[count_ + row] += -(d.model.c / step_) * *curvature; }
    }
    Change thermal_noise(JJ& d, double phase) const {
        const Change thermal = sample(*d.noise);
        if (!d.shotNoise) { return thermal; }
        const Change other = sample(*d.shotNoise); // see JJ::noise_current(); both currents start from zero
        return {thermal.value * std::cos(phase / 2) + other.value * std::sin(phase / 2),
                thermal.slope * std::cos(phase / 2) + other.slope * std::sin(phase / 2)};
    }
    void add_junction_slope(InitialSystem& system, const JJ& d, double phase, const Scale& s) const {
        const auto row = count_ + d.current;
        const double noise = std::max(-0.99, s.noise.value), scale = s.gate * (1.0 + noise);
        const double derivative = (d.supercurrent(phase + 1e-6, scale) - d.supercurrent(phase - 1e-6, scale)) / 2e-6;
        system.add(row, row, -1.0);
        system.difference(row, d.port.positive, d.port.negative, d.conductance, count_);
        system.difference(row, d.port.positive, d.port.negative, step_ * derivative / Constants::SIGMA);
        const double direction = s.gateVoltage != 0 ? s.gateVoltage : slope(d.gate);
        if (d.gate && s.gate > 0 && direction != 0) {
            system.add(row, count_ + *d.gate, -d.supercurrent(phase, 1.0 + noise) * std::copysign(1.0, direction) / d.model.gate_width());
        }
        if (s.noise.value > -0.99 || (s.noise.value == -0.99 && s.noise.slope > 0)) {
            system.rhs[row] -= d.supercurrent(phase, s.gate) * s.noise.slope;
        }
    }

    std::vector<double> solve_once() {
        auto system = equations_;
        each<JJ>([&](JJ& d) { add_junction(system, d); });
        InitialConstraints independent(2 * count_);
        for (int64_t row = 0; row < 2 * count_; ++row) { independent.add(system.rows[row], system.rhs[row], "source/circuit"); }
        each<Capacitor>([&](const auto& d) { if (d.initialVoltage) { independent.add(across(d.port), *d.initialVoltage, d.label); } });
        each<Capacitor>([&](const auto& d) { if (!d.initialVoltage) { independent.add(across(d.port), 0.0, d.label, false); } });
        each<JJ>([&](const auto& d) { if (d.model.c > 0) { independent.add(across(d.port), 0.0, d.label, false); } });
        return independent.solve(required_);
    }
    // The conduction and the gates of junctions depend on the voltages.
    void iterate() {
        state.assign(2 * count_, 0.0);
        for (int iteration = 0; iteration < 32; ++iteration) {
            const auto solved = solve_once();
            double change = 0.0;
            for (int64_t node = 0; node < nodes_; ++node) {
                for (const auto k : {node, count_ + node}) {
                    change = std::max(change, std::abs(solved[k] - state[k]) / (1e-12 + std::abs(solved[k])));
                }
            }
            state = solved;
            if (change < 1e-10 || devices_.of<JJ>().empty()) { return; }
        }
        initial_error("junction initial-state selection did not converge");
    }
};

// Sets what a device remembers of the steps before time zero.
struct SeedHistory {
    const InitialState&  initial;
    std::vector<double>& x;
    Results&             results;

    template <class T> void operator()(T&) const {}
    void operator()(Capacitor& d) const { d.lastPhases = {initial.phase_across(d.port, -1), initial.phase_across(d.port, -2), initial.phase_across(d.port, -3)}; }
    void operator()(VCCS& d) const { d.lastPhase = initial.phase_across(d.port2, -1); }
    void operator()(Resistor& d) const { d.lastPhase = initial.phase_across(d.port, -1); }
    void operator()(VoltageSource& d) const { d.lastPhase = initial.phase_across(d.port, -1); }
    void operator()(CCVS& d) const { d.lastPhase = initial.phase_across(d.port, -1); }
    void operator()(TransmissionLine& d) const {
        d.last = {initial.phase_across(d.port, -1), initial.phase_across(d.port2, -1)};
        for (const auto& node : {d.port.positive, d.port.negative, d.port2.positive, d.port2.negative}) {
            if (node) { results.phaseBefore[*node] = initial.past(node); }
        }
    }
    void operator()(JJ& d) const {
        const double voltage = difference(initial.state, d.port.positive, d.port.negative);
        const double change  = initial.slope(d.port.positive) - initial.slope(d.port.negative);
        if (d.tunnel) { d.past.rest_at(*d.tunnel, initial.phase_across(d.port, 0)); }
        d.lastPhase     = initial.phase_across(d.port, -1);
        d.lastVoltage   = voltage - change;
        d.voltageBefore = voltage - 2 * change;
        d.gatePhases    = initial.past(d.gate);
        x[d.variable]   = voltage;
    }
};
} // namespace

bool Simulation::initialize_capacitors(Matrix& matrix) {
    auto& components = matrix.components;
    const auto& capacitors = components.of<Capacitor>();
    if (std::none_of(capacitors.begin(), capacitors.end(),
                     [&](int64_t index) { return components.get<Capacitor>(index).initialVoltage.has_value(); })) { return false; }
    if (startup_) { initial_error("explicit initial voltage requires .TRAN ... DST"); }
    const InitialState initial(matrix, stepSize_);
    for (const auto& device : components.currentsources) { sourceValues_[device.source] = initial.sources[device.source].value; }
    x_.assign(initial.state.begin(), initial.state.begin() + matrix.branchIndex);
    x_.push_back(0.0); // ground
    std::copy(initial.phases.begin(), initial.phases.end(), x_.begin());
    for (auto& [node, phase] : results.phaseBefore) { phase = initial.past(node); }
    for (size_t k = 0; k < components.size(); ++k) { components.visit(k, SeedHistory{initial, x_, results}); }
    return true;
}
