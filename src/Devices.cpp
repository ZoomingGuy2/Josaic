// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "Devices.hpp"

#include "Constants.hpp"
#include "Errors.hpp"
#include "Input.hpp"
#include "Matrix.hpp"
#include "Misc.hpp"
#include "Noise.hpp"
#include "Parameters.hpp"
#include "PhaseOffset.hpp"
#include "ProgressBar.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <locale>
#include <sstream>
#include <string_view>
#include <unordered_map>
#include <tuple>

using namespace josaic::engine;

namespace {

// What stands after the name, if this word is that attribute, such as TEMP=4.2.
std::optional<std::string> attribute(const std::string& word, std::string_view name) {
    if (word.compare(0, name.size(), name) != 0) { return std::nullopt; }
    return word.substr(name.size());
}

class DeviceBuilder {
    Input&                   input_;
    Matrix&                  matrix_;
    const Models& models_;
    const double             h_;
    const tokens_t*          line_ = nullptr;
    const string_o*          scope_ = nullptr;
    size_t                   place_ = 0;                     // of the line in the netlist
    std::unordered_map<std::string, Function> plainSources_; // of netlists without parameters

    const std::string& word(size_t k) const { return line_->at(k); }
    std::string        text() const { return Misc::vector_to_string(*line_); }
    double             number(const std::string& expression) const { return parse_param(expression, input_.parameters, *scope_); }
    double             spread(const std::string& expression, int64_t kind, double own) {
        return matrix_.spread.spread_value(number(expression), kind, own);
    }
    void reads(std::optional<double>& target, const std::string& token, std::string_view name) const {
        if (const auto expression = attribute(token, name)) { target = number(*expression); }
    }

    Port port(size_t first) const {
        const auto& ends = matrix_.ends[place_];
        const auto  end  = [&](size_t k) { return ends[k - 1] < 0 ? int_o() : int_o(ends[k - 1]); };
        return {end(first), end(first + 1)};
    }

    std::string new_label() {
        if (!matrix_.lm.add(word(0)).second) { fail::duplicate_label(word(0)); }
        return word(0);
    }
    // The current enters the port at its positive node and leaves it at the negative one.
    void flows(const Port& port, int64_t current, double gain = 1) {
        if (port.positive == port.negative) { return; }
        if (port.positive) { matrix_.flows.push_back({*port.positive, gain, current}); }
        if (port.negative) { matrix_.flows.push_back({*port.negative, -gain, current}); }
    }

    static void entry(Stamp& stamp, int64_t column, double value) {
        stamp.values.push_back(value);
        stamp.columns.push_back(column);
    }
    static void difference(Stamp& stamp, const Port& port, double factor = 1) {
        if (port.positive == port.negative) { return; }
        if (port.positive) { entry(stamp, *port.positive, factor); }
        if (port.negative) { entry(stamp, *port.negative, -factor); }
    }
    static void end_row(Stamp& stamp) {
        int64_t before = 0;
        for (const auto width : stamp.widths) { before += width; }
        stamp.widths.push_back(static_cast<int64_t>(stamp.columns.size()) - before);
    }
    // Phase across the port, plus the diagonal entry times the current.
    void branch(Element& device, double diagonal) {
        flows(device.port, device.current);
        difference(device.stamp, device.port);
        entry(device.stamp, device.current, diagonal);
        end_row(device.stamp);
    }

    double noise_interval(double bandwidth) const { return Noise::determine_sampling_interval(bandwidth, h_, input_.noiseKinds.quantum); }
    WhiteNoise thermal_noise(double resistance, double temperature, double bandwidth, NoiseStream stream = NoiseStream::Thermal) const {
        const double interval = noise_interval(bandwidth);
        return {Noise::determine_spectral_amplitude(resistance, temperature), 0.0, interval,
                input_.noiseKinds.quantum ? Noise::quantum_stages(temperature, interval) : std::vector<NoiseStage>{}, stream};
    }

    void resistor() {
        auto&                 d = matrix_.components.add<Resistor>();
        std::optional<double> own, bandwidth;
        for (size_t k = 4; k < line_->size(); ++k) {
            reads(own, word(k), "SPREAD=");
            reads(d.temperature, word(k), "TEMP=");
            reads(bandwidth, word(k), "NEB=");
        }
        if (!d.temperature) { d.temperature = input_.globalTemp; }
        d.label   = new_label();
        d.value   = spread(word(3), Spread::RES, own.value_or(1.0));
        d.port    = port(1);
        d.current = matrix_.branchIndex++;
        branch(d, -((2.0 * h_) / 3.0) * (d.value / Constants::SIGMA));
        if (!d.temperature) { return; }
        d.noise = thermal_noise(d.value == 0 ? std::numeric_limits<double>::infinity() : d.value, *d.temperature, bandwidth.value_or(input_.neB));
    }

    void inductor() {
        auto&    d = matrix_.components.add<Inductor>();
        double   own = 1.0;
        bool     alphaGiven = false;
        tokens_t attributes(line_->begin() + 4, line_->end());
        // FCHECK, the flux quantum check of other programs, has no effect here.
        attributes.erase(std::remove(attributes.begin(), attributes.end(), "FCHECK"), attributes.end());
        for (const auto& [name, expression] : parameter_assignments(attributes, 0)) {
            if (name == "SPREAD") {
                own = number(expression);
            } else if (name == "ALPHA") {
                alphaGiven = true;
                d.alpha    = number(expression);
                if (!std::isfinite(d.alpha) || d.alpha < 0) { fail::component(word(0) + ": ALPHA must be finite and non-negative"); }
            } else {
                fail::component(word(0) + ": unknown inductor parameter " + name);
            }
        }
        d.label = new_label();
        d.value = spread(word(3), Spread::IND, own);
        if (alphaGiven && (!std::isfinite(d.value) || d.value <= 0)) { fail::component(word(0) + ": ALPHA requires finite positive L0"); }
        d.port    = port(1);
        d.current = matrix_.branchIndex++;
        branch(d, -d.value / Constants::SIGMA);
        d.self = d.stamp.values.size() - 1;
    }

    void capacitor() {
        auto&  d   = matrix_.components.add<Capacitor>();
        double own = 1.0;
        for (const auto& [name, expression] : parameter_assignments(*line_, 4)) {
            if (name == "IC") {
                d.initialVoltage = number(expression);
                if (!std::isfinite(*d.initialVoltage)) { fail::component(word(0) + ": capacitor IC must be finite"); }
            } else if (name == "SPREAD") {
                own = number(expression);
            }
        }
        if (d.initialVoltage && input_.transSim.startup) { fail::component(word(0) + ": capacitor IC requires .TRAN ... DST"); }
        d.label = new_label();
        d.value = spread(word(3), Spread::CAP, own);
        if (d.initialVoltage && (!std::isfinite(d.value) || d.value <= 0)) {
            fail::component(word(0) + ": capacitor IC requires finite positive capacitance");
        }
        d.port    = port(1);
        d.current = matrix_.branchIndex++;
        branch(d, -(4.0 / 9.0) * ((h_ * h_) / d.value) * (1 / Constants::SIGMA));
    }

    Function source() {
        std::string definition;
        for (size_t k = 3; k < line_->size(); ++k) { definition += (k > 3 ? " " : "") + word(k); }
        // Many cells have the same supplies. Without parameters, equal definitions mean the same.
        const bool plain = input_.parameters.empty();
        if (plain) { if (const auto known = plainSources_.find(definition); known != plainSources_.end()) { return known->second; } }
        auto function = parse_function(definition, input_, *scope_, text());
        if (plain && !function.stochastic()) { plainSources_.emplace(std::move(definition), function); }
        return function;
    }
    template <class T> void phase_or_voltage_source() {
        auto& d   = matrix_.components.add<T>();
        d.label   = new_label();
        d.port    = port(1);
        d.current = matrix_.branchIndex++;
        flows(d.port, d.current);
        difference(d.stamp, d.port);
        end_row(d.stamp);
        d.source = static_cast<int64_t>(matrix_.sourcegen.size());
        matrix_.sourcegen.push_back(source());
    }
    void current_source() {
        const auto index = static_cast<int64_t>(matrix_.sourcegen.size());
        matrix_.components.currentsources.push_back({new_label(), port(1), index});
        matrix_.sourcegen.push_back(source());
    }

    void transmission_line() {
        auto& d = matrix_.components.add<TransmissionLine>();
        d.label = new_label();
        for (size_t k = 5; k < line_->size(); ++k) {
            for (const auto& [name, target] : {std::pair("Z0=", &d.value), std::pair("TD=", &d.delay)}) {
                const auto expression = attribute(word(k), name);
                if (!expression) { continue; }
                if (expression->empty()) { fail::line(text()); }
                *target = number(*expression);
            }
        }
        const auto positive = [](double value) { return std::isfinite(value) && value > 0; };
        if (!positive(d.delay) || !positive(d.value)) { fail::line(text()); }
        d.exactSteps = d.delay / h_;
        d.steps      = static_cast<int64_t>(std::round(d.exactSteps));
        d.fractional = input_.accurateDelays && std::abs(d.exactSteps - static_cast<double>(d.steps)) > 1e-9;
        d.port       = port(1);
        d.port2      = port(3);
        d.current    = matrix_.branchIndex++;
        d.current2   = matrix_.branchIndex++;
        flows(d.port, d.current);
        flows(d.port2, d.current2);

        // For delay = alpha * h with 0 < alpha < 1, use the previous outgoing
        // wave and the current outgoing wave (alpha=1 is ordinary unit delay).
        // The simultaneous two-port map has denominator 1-(1-alpha)^2 > 0.
        const double entry1 = -(2.0 * h_ / 3.0) * (d.value / Constants::SIGMA);
        const double beta = 1.0 - d.exactSteps, denominator = 1.0 - beta * beta;
        const double own   = d.within_step() ? entry1 * ((1.0 + beta * beta) / denominator) : entry1;
        const double cross = d.within_step() ? entry1 * ((2.0 * beta) / denominator) : 0.0;
        for (const auto& [port, current, other] : {std::tuple(d.port, d.current, d.current2), std::tuple(d.port2, d.current2, d.current)}) {
            difference(d.stamp, port);
            entry(d.stamp, current, own);
            if (d.within_step()) { entry(d.stamp, other, cross); }
            end_row(d.stamp);
        }
        losses(d);
    }
    void losses(TransmissionLine& d) {
        std::optional<double> bandwidth;
        for (size_t k = 5; k < line_->size(); ++k) {
            reads(d.temperature, word(k), "TEMP=");
            reads(bandwidth, word(k), "NEB=");
            if (word(k).find('=') != std::string::npos) { continue; }
            if (const auto* model = models_.find<LineModel>(word(k), *scope_)) { d.lossModel = *model; }
        }
        if (d.lossModel && d.lossModel->lossless()) { d.lossModel.reset(); }
        if (!d.lossModel || d.delay < shortestLossyLine * h_) { return; }
        if (!d.temperature) { d.temperature = input_.globalTemp; }
        const bool noisy = d.temperature && *d.temperature > 0;
        d.loss = line_loss(*d.lossModel, d.delay, h_, noisy);
        if (!(d.loss->fit.error < 0.03)) {
            fail::line(text() + "\nThe losses of such a long line cannot be calculated well enough. Write it as two lines in series, each with half of the delay.");
        }
        d.fractional = false;
        d.steps      = d.loss->wave.steps;
        if (!noisy) { return; }
        for (auto& noise : d.noise) { noise = thermal_noise(d.value, *d.temperature, bandwidth.value_or(input_.neB)); }
    }

    // E and G may share their name with another device, as always.
    template <class T> T& controlled(std::string label) {
        auto& d   = matrix_.components.add<T>();
        d.label   = std::move(label);
        d.value   = number(word(5));
        d.port    = port(1);
        d.port2   = port(3);
        d.current = matrix_.branchIndex++;
        return d;
    }
    std::string shared_label() {
        matrix_.lm.add(word(0));
        return word(0);
    }
    // Rows without any entry are left out, so that the solver reports them.
    static void end_row_with_entries(Stamp& stamp, size_t before) {
        if (stamp.columns.size() > before) { end_row(stamp); }
    }
    void voltage_controlled_voltage() {
        auto& d = controlled<VCVS>(shared_label());
        flows(d.port, d.current);
        difference(d.stamp, d.port, -1);
        difference(d.stamp, d.port2, d.value);
        end_row_with_entries(d.stamp, 0);
    }
    void current_controlled_current() {
        auto& d = controlled<CCCS>(new_label());
        flows(d.port, d.current);
        flows(d.port2, d.current, 1 / d.value);
        difference(d.stamp, d.port2);
        end_row_with_entries(d.stamp, 0);
    }
    void voltage_controlled_current() {
        auto& d = controlled<VCCS>(shared_label());
        flows(d.port, d.current);
        difference(d.stamp, d.port2);
        entry(d.stamp, d.current, -(1.0 / Constants::SIGMA) * ((2.0 * h_) / (3 * d.value)));
        end_row(d.stamp);
    }
    void current_controlled_voltage() {
        auto& d    = controlled<CCVS>(new_label());
        d.current2 = matrix_.branchIndex++;
        flows(d.port, d.current2);
        flows(d.port2, d.current);
        difference(d.stamp, d.port);
        entry(d.stamp, d.current, -d.value * (1.0 / Constants::SIGMA) * ((2 * h_) / 3.0));
        end_row(d.stamp);
        const size_t before = d.stamp.columns.size();
        difference(d.stamp, d.port2);
        end_row_with_entries(d.stamp, before);
    }

    // Joins the words of an attribute such as ICNOISE=PNOISE(1 2 3), and moves k to the last one.
    std::string call(std::string expression, size_t& k) const {
        const auto depth = [&] {
            return std::count(expression.begin(), expression.end(), '(') - std::count(expression.begin(), expression.end(), ')');
        };
        while ((depth() > 0 || expression.find('(') == std::string::npos) && k + 1 < line_->size()) {
            expression += (expression.empty() ? "" : " ") + word(++k);
        }
        if (depth() != 0) { fail::component(""); }
        return expression;
    }
    void set_gate(JJ& d, const std::string& name, bool& given) const {
        if (given) { fail::component(word(0) + ": duplicate gate control"); }
        given = true;
        if (name == "0" || name == "GND") { return; }
        const auto found = matrix_.nm.find(name);
        if (!found) { fail::component(word(0) + ": unknown gate node " + name); }
        d.gate = found;
    }
    // Reads the attributes. What is left is the name of the model.
    std::string junction_attributes(JJ& d, double& area, std::optional<double>& critical) {
        size_t first = 3;
        bool   gateGiven = false, sized = false;
        // Models with a GWIDTH also allow Bname + - gate model. Decks for WRspice may have an unused phase node there.
        if (line_->size() > 4 && word(3).find('=') == std::string::npos) {
            const auto* model = models_.find<JunctionModel>(word(4), *scope_);
            if (model && model->gwidth) {
                if (matrix_.nm.contains(word(3))) { set_gate(d, word(3), gateGiven); }
                first = 4;
            }
        }
        std::optional<double> own, bandwidth;
        for (const auto& token : *line_) { reads(own, token, "SPREAD="); }
        std::string model;
        for (size_t k = first; k < line_->size(); ++k) {
            const auto& token = word(k);
            if (attribute(token, "SPREAD=")) { continue; }
            if (attribute(token, "TEMP=")) { reads(d.temperature, token, "TEMP="); }
            else if (attribute(token, "NEB=")) { reads(bandwidth, token, "NEB="); }
            else if (const auto size = attribute(token, "AREA=")) { area = spread(*size, Spread::JJ, own.value_or(1.0)); sized = true; }
            else if (const auto current = attribute(token, "IC=")) { critical = spread(*current, Spread::JJ, own.value_or(1.0)); sized = true; }
            else if (const auto gate = attribute(token, "GC=")) { set_gate(d, *gate, gateGiven); }
            else if (const auto noise = attribute(token, "ICNOISE=")) {
                d.icNoise = parse_function(call(*noise, k), input_, *scope_, text());
            }
            else { model = token; }
        }
        if (!sized) { area = matrix_.spread.spread_value(area, Spread::JJ, own.value_or(1.0)); }
        if (!d.temperature) { d.temperature = input_.globalTemp; }
        d.bandwidth = bandwidth.value_or(input_.neB);
        return model;
    }
    // Scales the model to the size of the junction.
    void set_model(JJ& d, const std::string& name, double area, const std::optional<double>& critical) const {
        if (name.empty()) { fail::with("Components", "No junction model is specified for junction " + d.label); }
        const auto* model = models_.find(name, *scope_);
        if (!model) { fail::missing_model(name + " of junction " + d.label); }
        const auto* kind = std::get_if<JunctionModel>(&model->kind);
        if (!kind) { fail::missing_model(name + " of junction " + d.label + " is a model of transmission lines (type PTL)"); }
        d.model = *kind;
        auto& m = d.model;
        m.validate(name);
        const auto usable = [&] { return std::isfinite(area) && area > 0; };
        if (!usable() || (critical && m.ic == 0)) {
            fail::component(d.label + ": AREA must be finite and positive; IC override requires a nonzero model IC");
        }
        if (critical) { area = *critical / m.ic; }
        if (!usable()) { fail::component(d.label + ": effective AREA must be finite and positive"); }
        m.ic = m.ic * area;
        if (m.tDep) {
            using namespace Constants;
            const double ratio = m.t / m.tc;
            d.delta = 1.76 * BOLTZMANN * m.tc * std::sqrt(std::cos((PI / 2) * ratio * ratio));
            const double thermal = m.t == 0 ? 1.0 : std::tanh(d.delta / (2 * BOLTZMANN * m.t));
            m.rn = ((PI * d.delta) / (2 * EV * m.ic)) * thermal;
        } else {
            m.rn = m.rn / area;
        }
        m.c = m.c * area;
        m.r0 = m.r0 / area;
        if (m.kf) { *m.kf /= area; }
        m.validate(name);
        d.lower  = m.vg - 0.5 * m.deltaV;
        d.upper  = m.vg + 0.5 * m.deltaV;
        d.gLarge = m.ic / (m.icFct * m.deltaV);
        if (m.conduction == Conduction::Constant) { m.r0 = m.rn; }
        if (m.conduction == Conduction::Smooth) {
            d.smooth = {m.vg, m.deltaV / 2, 1 / m.r0, 1 / m.rn, (1 - m.icFct) / 2 * m.vg / m.rn};
            d.lower  = d.smooth.begin();
            d.upper  = std::numeric_limits<double>::infinity();
        }
    }
    void set_tunnel(JJ& d) const;
    void junction_noise(JJ& d) const {
        if (!d.temperature) { return; }
        const auto& kinds = input_.noiseKinds;
        d.noise = thermal_noise(d.leak_resistance(), *d.temperature, d.bandwidth);
        if (!(*d.temperature > 0)) { return; }
        const double interval = noise_interval(d.bandwidth);
        d.shot = kinds.shot && (d.model.conduction != Conduction::Constant || d.tunnel);
        if (d.shot && kinds.quantum) {
            d.shotNoise = thermal_noise(d.leak_resistance(), *d.temperature, d.bandwidth, NoiseStream::Shot);
        }
        if (d.shot && d.tunnel && d.shotNoise) {
            const auto shape = tunnel_noise(d.fluctuations, interval * d.model.vg / (2 * Constants::SIGMA));
            d.noise->shape(shape->cosine);
            d.shotNoise->shape(shape->sine);
        } else if (d.shot && d.tunnel) {
            d.noiseCurve = noise_curve(d.fluctuations);
        }
        if (kinds.flicker && !d.icNoise && d.model.ic != 0) { d.icNoise = Function(flicker_noise(d.model.flicker() * (*d.temperature / 4.2), h_)); }
    }
    void junction() {
        auto&                 d    = matrix_.components.add<JJ>();
        double                area = 1.0;
        std::optional<double> critical;
        const std::string     model = junction_attributes(d, area, critical);
        d.step  = h_;
        d.label = new_label();
        set_model(d, model, area, critical);
        if (d.model.microscopic) { set_tunnel(d); }
        d.port     = port(1);
        d.variable = matrix_.branchIndex++;
        d.current  = matrix_.branchIndex++;
        flows(d.port, d.current);
        difference(d.stamp, d.port);
        entry(d.stamp, d.variable, -((2 * h_) / (3 * Constants::SIGMA)));
        end_row(d.stamp);
        d.conductance = 1 / d.model.r0;
        entry(d.stamp, d.variable, 1);
        entry(d.stamp, d.current, d.entry(d.conductance));
        end_row(d.stamp);
        junction_noise(d);
    }

  public:
    DeviceBuilder(Input& input, Matrix& matrix)
        : input_(input), matrix_(matrix), models_(input.netlist.models), h_(input.transSim.tstep) {}

    void create(const std::pair<tokens_t, string_o>& element, size_t place) {
        place_ = place;
        line_  = &element.first;
        scope_ = &element.second;
        switch (word(0).front()) {
            case 'R': return resistor();
            case 'L': return inductor();
            case 'C': return capacitor();
            case 'B': return junction();
            case 'V': return phase_or_voltage_source<VoltageSource>();
            case 'P': return phase_or_voltage_source<PhaseSource>();
            case 'I': return current_source();
            case 'T': return transmission_line();
            case 'G': return voltage_controlled_current();
            case 'F': return current_controlled_current();
            case 'E': return voltage_controlled_voltage();
            case 'H': return current_controlled_voltage();
            case 'K': matrix_.components.mutualinductances.push_back(element); return;
            default: fail::with("Components", "Unknown device type " + word(0) + "\nPlease refer to the syntax guide for a list of device types.");
        }
    }
};

// Replaces the resistances of the model by what the microscopic theory adds to the pair current.
void DeviceBuilder::set_tunnel(JJ& d) const {
    using namespace Constants;
    auto&      m = d.model;
    const auto refuse = [&](const std::string& why) { fail::component(d.label + ": " + why); };
    if (d.gate) { refuse("GC= does not work with LEVEL=3"); }
    if (d.icNoise) { refuse("ICNOISE= does not work with LEVEL=3"); }
    const double alpha = m.t == 0 ? std::numeric_limits<double>::infinity() : EV * m.vg / (2 * BOLTZMANN * m.t);
    const auto   fit = tunnel_fit(alpha, m.smoothing, m.tunnelTerms);
    if (!fit->passive) {
        refuse("with these T and SMF, a junction with NTERMS=" + std::to_string(m.tunnelTerms) + " would supply energy at some voltages. Use a larger NTERMS or SMF");
    }
    // Junctions of different size have the same table, up to rounding, so round it away.
    const auto   rounded = [](double x) { return static_cast<double>(static_cast<float>(x)); };
    const double gap     = SIGMA * 2 / m.vg; // hbar / (e Vg)
    const double normal  = rounded(m.vg / (m.rn * m.ic));
    d.tunnel = tunnel_table(fit, normal, h_ / gap);
    d.past.rest_at(*d.tunnel, 0.0);
    // R0 is all that flows below the gap: what the electrodes do not explain is a resistance beside them.
    const double barrier = normal * m.ic / m.vg, leak = std::max(0.0, 1 / m.r0 - barrier * fit->subgap);
    // What damps the plasma oscillation, and stands for the noise at rest.
    const double plasma = m.c > 0 ? gap * std::sqrt(m.ic / (SIGMA * m.c)) : 0;
    d.tunnelLeak = leak + barrier * (plasma > 0 && plasma < 0.9 ? smoothed_amplitudes(plasma, alpha, m.smoothing).quasiparticle.imag() / plasma : fit->leakage);
    d.fluctuations = {alpha, m.smoothing, rounded(1 / (fit->critical * normal)), rounded(leak / barrier), rounded(d.tunnelLeak / barrier), plasma < 0.9 ? rounded(plasma) : 0};
    m.rn = 1 / (leak + barrier);
    m.r0 = m.rn;
    m.conduction = Conduction::Constant;
}

// Product of numbers that may over- or underflow on the way.
double scaled_product(std::initializer_list<double> values) {
    double mantissa = 1.0;
    int    exponent = 0;
    for (const double value : values) {
        if (value == 0) { return 0.0; }
        int part = 0;
        mantissa *= std::frexp(value, &part);
        exponent += part;
    }
    return std::ldexp(mantissa, exponent);
}

} // namespace

namespace {
// Makes room for all devices, so that they never have to move.
void reserve(Matrix& matrix, const std::vector<std::pair<tokens_t, string_o>>& netlist) {
    std::array<size_t, 256> count{};
    for (const auto& element : netlist) { ++count[static_cast<unsigned char>(element.first.front().front())]; }
    auto& c = matrix.components;
    c.reserve(netlist.size());
    c.reserve_kind<Resistor>(count['R']);
    c.reserve_kind<Inductor>(count['L']);
    c.reserve_kind<Capacitor>(count['C']);
    c.reserve_kind<JJ>(count['B']);
    c.reserve_kind<VoltageSource>(count['V']);
    c.reserve_kind<PhaseSource>(count['P']);
    c.reserve_kind<TransmissionLine>(count['T']);
    c.currentsources.reserve(count['I']);
    matrix.sourcegen.reserve(count['V'] + count['P'] + count['I']);
    matrix.flows.reserve(4 * netlist.size());
}
} // namespace

void josaic::engine::create_devices(Input& iObj, Matrix& mObj) {
    const auto& netlist = iObj.netlist.expNetlist;
    reserve(mObj, netlist);
    ProgressBar   bar(!iObj.argMin, "Creating Matrix", netlist.size());
    DeviceBuilder builder(iObj, mObj);
    double        done = 0;
    for (size_t k = 0; k < netlist.size(); ++k) {
        bar.update(done++);
        builder.create(netlist[k], k);
    }
    bar.complete();
}

double Inductor::flux(double at) const {
    if (alpha == 0) { return value * at; }
    const double coefficient = value * alpha;
    if (!std::isfinite(coefficient) || coefficient == 0) { return value * at + scaled_product({value, alpha, at, at, at, 1.0 / 3.0}); }
    return at * (value + ((coefficient * at) * at) / 3.0);
}

double Inductor::differential_inductance(double at) const {
    if (alpha == 0) { return value; }
    const double coefficient = value * alpha;
    if (!std::isfinite(coefficient) || coefficient == 0) { return value + scaled_product({value, alpha, at, at}); }
    return value + (coefficient * at) * at;
}

bool Inductor::linearize(double at) {
    const double before = std::exchange(stamp.values[self], -(1.0 / Constants::SIGMA) * differential_inductance(at));
    return stamp.values[self] != before;
}

double JJ::entry(double g) const { return -1 / (g + (3.0 * model.c) / (2.0 * step)); }

double JJ::noise_current(double time) {
    const double thermal = noise->value(time);
    if (!shotNoise) { return thermal; }
    return thermal * std::cos(phase / 2) + shotNoise->value(time) * std::sin(phase / 2);
}

void JJ::follow_voltage(double v) {
    const double base = Noise::determine_spectral_amplitude(leak_resistance(), *temperature);
    noise->amplitude
        = base * std::sqrt(noiseCurve->at(v / model.vg) * Noise::excess(Constants::EV * v / (2 * Constants::BOLTZMANN * *temperature)));
}

bool JJ::update_value(double v) {
    const double size = std::fabs(v);
    double       resistance; // what its noise belongs to
    offset = 0.0;
    if (size < lower) {
        conductance = 1 / model.r0;
        resistance  = model.r0;
    } else if (model.conduction == Conduction::Smooth) {
        const auto line = smooth.at(v);
        conductance     = line.slope;
        offset          = line.offset;
        resistance      = 1 / (conductance + offset / v); // that of the current that flows, with or without shot noise
    } else if (size < upper) {
        conductance = gLarge;
        offset      = lower * ((1 / model.r0) - gLarge);
        // With shot noise, that of the current that flows. Otherwise the slope of the curve, as it always was.
        const double active = shot ? gLarge + offset / size : gLarge;
        resistance          = active == 0 ? std::numeric_limits<double>::infinity() : 1.0 / active;
        if (v < 0) { offset = -offset; }
    } else {
        conductance = 1 / model.rn;
        resistance  = model.rn;
    }
    if (temperature) {
        double amplitude = Noise::determine_spectral_amplitude(resistance, *temperature);
        if (shotNoise) { shotNoise->amplitude = amplitude; }
        else if (shot) { amplitude *= std::sqrt(Noise::excess(Constants::EV * v / (2 * Constants::BOLTZMANN * *temperature))); }
        noise->amplitude = amplitude;
    }
    const double before = std::exchange(stamp.values.back(), entry(conductance));
    return stamp.values.back() != before;
}

double JJ::supercurrent(double phase, double scale) const {
    const auto& harmonics = model.cpr;
    const double shifted  = phase - model.phiOff;
    double sine = 0.0;
    for (size_t k = 0; k < harmonics.size(); ++k) {
        const double part = std::sin(static_cast<double>(k + 1) * shifted);
        sine += harmonics[k] * (k == 0 ? detail::offset_sine(part, phase, model.phiOff) : part);
    }
    if (!model.tDep) { return scale * model.ic * sine; }

    double half = 0.0;
    for (size_t k = 0; k < harmonics.size(); ++k) { half += harmonics[k] * std::sin(static_cast<double>(k + 1) * shifted / 2.0); }
    const double term = model.d * (half * half);
    double radicand = 1.0 - term;
    const double beta = model.d * harmonics.front() * harmonics.front();
    if (harmonics.size() == 1 && std::isfinite(beta)) {
        // Equivalent form without loss of 1-sin^2 near the zero-T cusp.
        const double cosine = std::cos(shifted / 2.0);
        radicand = (1.0 - beta) + beta * cosine * cosine;
    }
    constexpr double tiny = 8 * std::numeric_limits<double>::epsilon();
    if (!std::isfinite(term) || radicand < -tiny * std::max(1.0, std::abs(term))) {
        fail::model(label + ": D and CPR give a negative square-root argument at this phase");
    }
    const double root = std::sqrt(std::max(0.0, radicand));
    double ratio = 0.0;
    if (model.t == 0) {
        if (root <= tiny) { fail::model(label + ": zero-temperature CPR is singular at this phase"); }
        ratio = 1.0 / root;
    } else {
        const double alpha = delta / (2.0 * Constants::BOLTZMANN * model.t);
        ratio = root == 0 ? alpha : std::tanh(alpha * root) / root; // alpha is the limit
    }
    return scale * (((Constants::PI * delta) / (2.0 * Constants::EV * model.rn)) * ratio * sine);
}
