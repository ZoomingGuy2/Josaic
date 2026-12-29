// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

// What to tell somebody whose settings make the noise of a run come out other than they expect.

#include "Components.hpp"
#include "Constants.hpp"
#include "Noise.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <iomanip>
#include <locale>
#include <sstream>

using namespace josaic::engine;

namespace {

std::string number(double x) {
    std::ostringstream text;
    text.imbue(std::locale::classic());
    if (std::fabs(x) >= 1000) { text << std::fixed << std::setprecision(0) << x; } else { text << std::setprecision(3) << x; }
    return text.str();
}
double plasma_frequency(const JJ& d) { return std::sqrt(std::fabs(d.model_.ic()) / (Constants::SIGMA * d.model_.c())); } // in radians per second
// How many radians a junction with this conductance oscillates before it calms down.
double quality(const JJ& d, double conductance) { return plasma_frequency(d) * d.model_.c() / conductance; }
constexpr double ringing = 3; // quality above which a junction counts as hardly damped

// How strongly the circuit around a junction damps it. An inductor in the way is no obstacle, but what lies behind two
// of them or behind the supply has little effect.
class Surroundings {
    struct Way { int64_t to; bool passes; double value; size_t device; }; // an inductor lets the current pass; anything else ends in a resistance
    std::vector<std::vector<Way>> ways;                                   // per node

    void add(const std::optional<int64_t>& a, const std::optional<int64_t>& b, bool passes, double value, size_t device) {
        for (const auto& [from, to] : {std::pair(a, b), std::pair(b, a)}) {
            if (!from) { continue; }
            if (ways.size() <= static_cast<size_t>(*from)) { ways.resize(*from + 1); }
            ways[*from].push_back({to.value_or(-1), passes, value, device});
        }
    }
    double from(int64_t node, size_t self, size_t before, double inductance, double omega, int depth) const {
        constexpr size_t supply = 16; // more devices than that at one node
        if (static_cast<size_t>(node) >= ways.size()) { return 0; }
        double sum = 0;
        for (const auto& w : ways[node]) {
            if (w.device == self || w.device == before) { continue; }
            if (!w.passes) { sum += std::real(1.0 / std::complex<double>(w.value, omega * inductance)); }
            else if (depth > 0 && w.to >= 0 && ways[w.to].size() <= supply) { sum += from(w.to, self, w.device, inductance + w.value, omega, depth - 1); }
        }
        return sum;
    }

  public:
    explicit Surroundings(const Components& c) {
        for (const auto k : c.inductorIndices) { const auto& d = std::get<Inductor>(c.devices[k]); add(d.indexInfo.posIndex_, d.indexInfo.negIndex_, true, d.netlistInfo.value_, k); }
        for (const auto k : c.resistorIndices) { const auto& d = std::get<Resistor>(c.devices[k]); add(d.indexInfo.posIndex_, d.indexInfo.negIndex_, false, d.netlistInfo.value_, k); }
        for (const auto k : c.junctionIndices) { // with a shunt that is part of the model; others only move along
            const auto& d = std::get<JJ>(c.devices[k]);
            if (d.model_.c() > 0 && quality(d, d.leak()) < ringing) { add(d.indexInfo.posIndex_, d.indexInfo.negIndex_, false, 1 / d.leak(), k); }
        }
        for (const auto k : c.txIndices) {
            const auto& d = std::get<TransmissionLine>(c.devices[k]);
            add(d.indexInfo.posIndex_, d.indexInfo.negIndex_, false, d.netlistInfo.value_, k);
            add(d.posIndex2_, d.negIndex2_, false, d.netlistInfo.value_, k);
        }
    }
    // Conductance across a junction, at a frequency
    double damping(const JJ& d, size_t index, double omega) const {
        double sum = d.leak();
        for (const auto& node : {d.indexInfo.posIndex_, d.indexInfo.negIndex_}) { if (node) { sum += from(*node, index, index, 0, omega, 2); } }
        return sum;
    }
};

// Share of the noise power that is left of frequency f, with one random number per interval and straight lines between.
double kept(double f, double interval) {
    const double x = Constants::PI * f * interval, s = x < 1e-6 ? 1 : std::sin(x) / x;
    return x < Constants::PI ? s * s * s * s : 0;
}
// The integration with a finite step damps an oscillation too, by this rate.
double numerical_damping(double omega, double step) { return omega * std::pow(omega * step, 3) / 4; }

// The largest of the numbers 1, 2, 2.5, 5, 10, ... times 10^k for which `good` holds, from `start` down.
template <class Test> double round_number_below(double start, double floor, Test good) {
    for (int decade = static_cast<int>(std::ceil(std::log10(start))); std::pow(10.0, decade) >= floor; --decade) {
        for (const double digit : {5.0, 2.5, 2.0, 1.0}) { const double x = digit * std::pow(10.0, decade); if (x <= start * (1 + 1e-9) && good(x)) { return x; } }
    }
    return 0;
}

} // namespace

std::string josaic::engine::Noise::advice(const Components& c, const Input& iObj) {
    std::string text;
    const auto say = [&](const std::string& what) { text += (text.empty() ? "" : "\n") + what; };

    // ---- temperatures
    size_t noisy = 0, hot = 0;
    double temperature = 0;
    std::string where;
    const auto look = [&](const std::optional<double>& T, const std::string& label) {
        if (!T || !(*T > 0)) { return; }
        ++noisy;
        if (*T < 1000) { return; }
        if (!hot++) { where = label; temperature = *T; }
    };
    for (const auto k : c.junctionIndices) { const auto& d = std::get<JJ>(c.devices[k]); look(d.temp_, d.netlistInfo.label_); }
    for (const auto k : c.resistorIndices) { const auto& d = std::get<Resistor>(c.devices[k]); look(d.temperature(), d.netlistInfo.label_); }
    for (const auto k : c.txIndices) { const auto& d = std::get<TransmissionLine>(c.devices[k]); if (d.loss_) { look(d.temp_, d.netlistInfo.label_); } }
    if (hot) { say("The noise of " + where + (hot > 1 ? " and " + std::to_string(hot - 1) + " more" : "") + " is that of a temperature of " + number(temperature) + " kelvin.\nA K after a number means a factor of 1000, so 4.2 kelvin are written as .temp 4.2 or TEMP=4.2."); }
    const auto& kinds = iObj.noiseKinds;
    if (!noisy) {
        if (kinds.quantum || kinds.shot || kinds.flicker) { say("There is no noise, because .option noise= only chooses its kind and nothing in this netlist has a temperature.\nAdd .temp 4.2 for the noise at 4.2 K."); }
        return text;
    }

    // ---- bandwidth and time step
    const double step = iObj.transSim.tstep();
    std::optional<Surroundings> around;
    struct Worst { size_t count = 0; const JJ* junction = nullptr; double share = 2, f = 0; } free, damped;
    double fastest = 0, slowestLoss = 1e300, highest = 0;
    size_t all = 0;
    for (const auto k : c.junctionIndices) {
        const auto& d = std::get<JJ>(c.devices[k]);
        if (!d.temp_ || !(*d.temp_ > 0) || !(d.model_.c() > 0) || d.model_.ic() == 0) { continue; }
        ++all;
        const double interval = determine_sampling_interval(*d.neb_, step, kinds.quantum);
        // The inductors of a circuit raise the frequency of a junction, typically by a factor of 1.6.
        const double omega = 1.6 * plasma_frequency(d);
        double conductance = d.leak();
        if (quality(d, conductance) > ringing) { if (!around) { around.emplace(c); } conductance = around->damping(d, k, omega); }
        const auto note = [&](Worst& w, double share, double frequency, double enough) {
            if (share >= enough) { return; }
            ++w.count;
            if (share < w.share) { w.share = share; w.junction = &d; w.f = frequency; }
        };
        // With little damping, all of the noise that matters is at the junction's own frequency, and it builds up over many periods.
        const double Q = quality(d, conductance);
        if (Q > ringing) {
            const double loss = conductance / (2 * d.model_.c()), f = omega / (2 * Constants::PI);
            note(free, kept(f, interval) / (1 + numerical_damping(omega, step) / loss), f, 0.93);
            fastest = std::max(fastest, omega);
            slowestLoss = std::min(slowestLoss, loss);
        } else {
            const double f = std::min(1.0, Q) * plasma_frequency(d) / (2 * Constants::PI);
            note(damped, kept(f, interval), f, 0.5);
            highest = std::max(highest, f);
        }
    }
    const auto percent = [](double share) { return share < 0.01 ? std::string("less than 1%") : "about " + number(std::round(100 * share)) + "%"; };
    const auto advise = [&](double interval, double better) {
        const double neb = 1 / (3 * interval);
        std::string s;
        if (neb > 1 / (3 * std::max(step, 1 / (3 * iObj.neB))) * (1 + 1e-6)) { s = ".neb " + (neb < 0.999e12 ? number(neb / 1e9) + "G" : number(neb / 1e12) + "T"); }
        if (better < step * (1 - 1e-6)) { s += (s.empty() ? "" : " and ") + std::string("a timestep of ") + number(better * 1e12) + " ps (first value of .tran)"; }
        return s;
    };
    const auto intervalFor = [&](double f, double enough) { // that of a round .neb
        for (double decade = 1e9; decade < 1e18; decade *= 10) { for (const double digit : {1.0, 2.0, 5.0}) { if (kept(f, 1 / (3 * digit * decade)) >= enough) { return 1 / (3 * digit * decade); } } }
        return 1e-18;
    };
    if (free.count) {
        const double interval = intervalFor(fastest / (2 * Constants::PI), 0.985);
        const double better = round_number_below(std::min(step, interval), 1e-18, [&](double h) { return numerical_damping(fastest, h) <= 0.03 * slowestLoss; });
        const std::string remedy = advise(interval, better);
        say("Noise comes out too weak in " + std::to_string(free.count) + " of " + std::to_string(all) + " junctions. They have little damping, so nearly all of their noise is at their own frequency.\n"
            + free.junction->netlistInfo.label_ + ", at about " + number(free.f / 1e9) + " GHz, gets " + percent(free.share) + " of its noise power with these settings."
            + (remedy.empty() ? "" : " Better: " + remedy + "."));
    } else if (damped.count) {
        const double interval = intervalFor(highest, 0.9), better = std::min(step, interval);
        const std::string remedy = advise(interval, round_number_below(better, 1e-18, [](double) { return true; }));
        say("The bandwidth of the noise is too small for " + std::to_string(damped.count) + " of " + std::to_string(all) + " junctions. " + damped.junction->netlistInfo.label_ + ", for example, responds up to about "
            + number(damped.f / 1e9) + " GHz, where " + percent(damped.share) + " of the noise power is left." + (remedy.empty() ? "" : "\nBetter: " + remedy + "."));
    }
    return text;
}
