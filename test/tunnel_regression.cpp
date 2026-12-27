// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

// The microscopic tunnel junction model (LEVEL=3): amplitudes against closed formulas, the exponentials against the
// amplitudes, currents at constant voltage against the theory, and the domain solver against the reference path.
#include <JoSIM/Input.hpp>
#include <JoSIM/Matrix.hpp>
#include <JoSIM/Simulation.hpp>
#include <JoSIM/Transient.hpp>
#include <JoSIM/Tunnel.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace JoSIM;

namespace {

// Not those of the program, so that a wrong one would show.
constexpr double boltzmann = 1.380649e-23, planck = 6.62607015e-34, charge = 1.602176634e-19, pi = 3.14159265358979323846;
constexpr double fluxQuantum = planck / (2 * charge), infinity = std::numeric_limits<double>::infinity();

void require(bool condition, const std::string& message) { if (!condition) { throw std::runtime_error(message); } }
std::string text(double x) { std::ostringstream s; s << x; return s.str(); }
void close(double value, double expected, double tolerance, const std::string& what) {
    require(std::abs(value - expected) <= tolerance, what + " is " + text(value) + " instead of " + text(expected) + ", tolerance " + text(tolerance));
}

struct Result { std::map<std::string, std::vector<double>> values; SimulationStatistics statistics; double step = 0; };
Result run(const std::string& deck, const std::function<void(SimulationOptions&)>& choose) {
    static const auto file = (std::filesystem::temp_directory_path() / ("josim-tunnel-" + std::to_string(std::random_device{}()) + ".cir")).string();
    { std::ofstream(file) << "* tunnel\n.option seed=5\n" << deck << "\n.end\n"; }
    Input input(AnalysisType::Phase, 0, true);
    input.parse_input(file);
    std::filesystem::remove(file);
    input.netlist.expand_maindesign(input.parameters);
    Transient::identify_simulation(input.controls, input.transSim, input.parameters);
    Matrix matrix;
    matrix.create_matrix(input);
    find_relevant_traces(input, matrix);
    SimulationOptions options;
    options.retainLineHistories = false;
    choose(options);
    Simulation simulation(input, matrix, options);
    Result r;
    r.statistics = simulation.statistics();
    r.step = input.transSim.tstep();
    for (const auto& t : matrix.relevantTraces) {
        int part = 0;
        for (const auto& k : {t.index1, t.index2, t.variableIndex}) { if (k) { r.values[*t.deviceLabel + " " + std::to_string(part++)] = simulation.results.xVector[*k].value(); } }
    }
    return r;
}
Result domains(const std::string& deck) { return run(deck, [](auto& o) { o.domains = true; }); }
Result reference(const std::string& deck) { return run(deck, [](auto& o) { o.referenceMode = true; }); }

// Complete elliptic integrals of modulus k, by the arithmetic-geometric mean
struct Elliptic { double K, E; };
Elliptic elliptic(double k) {
    double a = 1, b = std::sqrt(1 - k * k), c = k, sum = 0.5 * k * k, weight = 0.5;
    while (std::abs(c) > 1e-16) { const double m = (a + b) / 2; c = (a - b) / 2; b = std::sqrt(a * b); a = m; weight *= 2; sum += weight * c * c; }
    return {pi / (2 * a), pi / (2 * a) * (1 - sum)};
}

// At T = 0 Werthamer's amplitudes are elliptic integrals; at V = 0 the critical current is that of Ambegaokar and Baratoff.
void amplitudes() {
    for (const double x : {0.05, 0.3, 0.7, 0.95, 1.05, 1.4, 3.0}) {
        const auto a = bcs_amplitudes(x, infinity);
        const std::string at = " at T = 0, V = " + text(x) + " Vg";
        if (x < 1) {
            close(a.pair.real(), elliptic(x).K / 2, 1e-9, "Re jp" + at);
            close(a.pair.imag(), 0, 1e-9, "Im jp" + at);
            close(a.quasiparticle.imag(), 0, 1e-9, "Im jq" + at);
        } else {
            const auto q = elliptic(std::sqrt(1 - 1 / (x * x)));
            close(a.pair.real(), elliptic(1 / x).K / (2 * x), 1e-9, "Re jp" + at);
            close(std::abs(a.pair.imag()), q.K / (2 * x), 1e-9, "Im jp" + at);
            close(a.quasiparticle.imag(), x * q.E - q.K / (2 * x), 1e-9, "Im jq" + at);
        }
    }
    for (const double alpha : {1.0, 3.868, 10.0}) { close(bcs_amplitudes(1e-5, alpha).pair.real(), pi / 4 * std::tanh(alpha / 2), 1e-5, "Re jp(0) at alpha = " + text(alpha)); }
}

void fits() {
    struct Case { double alpha, smoothing; int terms; double allowed; };
    for (const Case& c : {Case{3.868, 0.008, 8, 3e-3}, Case{3.868, 0.008, 12, 1.5e-3}, Case{infinity, 0.008, 8, 6e-3}, Case{2.0, 0.02, 8, 5e-3}}) {
        const auto fit = tunnel_fit(c.alpha, c.smoothing, c.terms);
        double worst = 0;
        for (int k = 1; k <= 200; ++k) {
            const auto a = fit->at(0.01 * k), b = smoothed_amplitudes(0.01 * k, c.alpha, c.smoothing);
            worst = std::max({worst, std::abs(a.pair - b.pair), std::abs(a.quasiparticle - b.quasiparticle)});
        }
        const std::string what = text(c.terms) + " terms at alpha = " + text(c.alpha);
        std::cout << what << ": largest error " << worst << "\n";
        require(worst < c.allowed, what + " are off by " + text(worst));
        require(fit->passive, what + " are not passive");
        for (const auto& t : fit->complex) { require(t.pole.real() < 0, what + " grow"); }
        for (const auto& t : fit->real) { require(t.pole.real() < 0, what + " grow"); }
    }
}

// The mean current at constant voltage is the quasiparticle current and the leakage that R0 adds. At 80% of the gap
// both together make up R0.
void voltages() {
    constexpr double gap = 2.8e-3, rn = 16, r0 = 160;
    const double alpha = charge * gap / (2 * boltzmann * 4.2);
    const auto quasiparticle = [&](double v) { return gap / rn * smoothed_amplitudes(v / gap, alpha, 0.008).quasiparticle.imag(); };
    const double extra = 1 / r0 - quasiparticle(0.8 * gap) / (0.8 * gap);
    for (const bool leaky : {false, true}) {
        for (const int turns : {48, 108, 155, 200}) { // in 100 ps
            const double v = turns * fluxQuantum / 100e-12;
            std::ostringstream deck;
            deck.precision(17);
            deck << ".model m jj(level=3, vg=2.8m, icrit=0.1m, cap=0.07p, rn=16" << (leaky ? ", r0=160" : "") << ")\nB1 1 0 m\nV1 1 0 pwl(0 0 5p " << v
                 << ")\n.tran 0.025p 200p 0 0.025p\n.print i(b1)\n";
            for (const auto& result : {domains(deck.str()), reference(deck.str())}) {
                const auto& i = result.values.begin()->second;
                double mean = 0;
                for (size_t k = i.size() - 4000; k < i.size(); ++k) { mean += i[k] / 4000; }
                close(mean, quasiparticle(v) + (leaky ? extra * v : 0), 2.5e-7, "current at " + text(v * 1e3) + " mV" + (leaky ? " with R0" : ""));
                if (leaky && turns == 108) { close(v / mean, r0, 1.5, "V / I near 80% of the gap"); }
            }
        }
    }
}

// RTYPE=2: the current at constant voltage follows the formula. The supercurrent of the known phase is taken off.
void smooth_gap() {
    for (const double v : {1e-3, 2.5e-3, 2.72e-3, 2.8e-3, 2.88e-3, 3.4e-3}) {
        for (const int sign : {1, -1}) {
            std::ostringstream deck;
            deck.precision(17);
            deck << ".model m jj(rtype=2, vg=2.8m, delv=0.1m, icrit=0.1m, cap=0.07p, r0=160, rn=16)\nB1 1 0 m\nV1 1 0 pwl(0 0 5p " << sign * v
                 << ")\n.tran 0.025p 30p 0 0.025p\n.print i(b1)\n.print p(b1)\n";
            const double f = 1 / (1 + std::exp((2.8e-3 - v) / 0.05e-3)), expected = (1 - f) * v / 160 + f * (v / 16 - (1 - pi / 4) / 2 * 2.8e-3 / 16);
            for (const auto& result : {domains(deck.str()), reference(deck.str())}) {
                const auto &i = result.values.at("\"I(B1)\" 0"), &phase = result.values.at("\"P(B1)\" 0");
                for (size_t k = i.size() - 100; k < i.size(); ++k) { close(i[k] - 1e-4 * std::sin(phase[k]), sign * expected, 2e-7, "RTYPE=2 current at " + text(sign * v * 1e3) + " mV"); }
            }
        }
    }
}

const std::string models = R"(
.model ta jj(level=3, vg=2.8m, icrit=0.1m, cap=0.07p, r0=160, rn=16)
.model tb jj(level=3, vg=2.6m, icrit=0.05m, cap=0.04p, t=6, smf=0.02, kf=1e-4)
.model tc jj(level=3, vg=2.8m, icrit=0.1m, cap=0.05p, t=1.5, nterms=11)
.model ja jj(rtype=1, vg=2.8m, delv=0.1m, icrit=0.1m, cap=0.07p, r0=160, rn=16)
.model jc jj(rtype=0, icrit=0.1m, cap=0.05p, rn=8)
.model sa jj(rtype=2, vg=0.6m, delv=0.05m, icrit=0.1m, cap=0.07p, r0=160, rn=16)
)";
std::string chain(const std::string& model, int stages, int first, const std::string& extra = "") {
    std::ostringstream s;
    for (int k = first; k < first + stages; ++k) {
        s << "B" << k << " " << k << " 0 " << model << " area=" << (k % 3 ? 2.5 : 2.1) << "\nRS" << k << " " << k << " 0 4\nIB" << k << " 0 " << k << " pwl(0 0 5p 0.17m)\n" << extra;
        if (k + 1 < first + stages) { s << "L" << k << " " << k << " " << k + 1 << " 3p\n"; }
        s << ".print p(b" << k << ")\n.print v(b" << k << ")\n";
    }
    return s.str();
}
void solvers() {
    const std::string pulses = "IN 0 1 pwl(0 0 20p 0 23p 0.6m 26p 0 60p 0 63p 0.6m 66p 0)\n", times = ".tran 0.05p 120p 0 0.05p\n";
    const std::map<std::string, std::string> decks = {
        {"a chain", chain("ta", 13, 1)},
        {"three sets of exponentials", chain("ta", 5, 1) + "LA 5 6 3p\n" + chain("tb", 5, 6) + "LB 10 11 3p\n" + chain("tc", 6, 11)},
        {"a line", chain("ta", 6, 1) + "T1 6 0 7 0 Z0=5 TD=7p\n" + chain("ta", 6, 7)},
        {"among other junctions", chain("ta", 4, 1) + "LA 4 5 3p\n" + chain("ja", 4, 5) + "LB 8 9 3p\n" + chain("jc", 4, 9)},
        {"in parallel", chain("ta", 7, 1) + "BX 3 0 tc area=0.5\nBY 4 0 jc area=0.5\nBZ 0 5 ta area=0.5\n"},
        {"three in parallel", chain("ta", 7, 1) + "BX 3 0 tc area=0.5\nBY 3 0 tb area=0.5\nBZ 0 3 ta area=0.5\nBW 5 0 jc area=0.4\nBV 5 0 ja area=0.4\n"},
        {"beyond a smooth gap", chain("sa", 9, 1)},
        {"a smooth gap among others", chain("ta", 4, 1) + "LA 4 5 3p\n" + chain("sa", 4, 5) + ".temp 4.2\n.neb 1T\n.option noise=all\n"},
        {"with shot noise and a fast plasma oscillation", ".model low jj(level=3, vg=1.1m, icrit=0.1m, cap=0.05p, t=1.5, nterms=6)\n" + chain("low", 6, 1) + ".temp 4.2\n.neb 1T\n.option noise=shot\n"},
        {"in series", chain("ta", 5, 1) + "BX 3 30 tb\nBY 30 31 ta\nLX 31 0 4p\n"},
        {"with noise", chain("ta", 8, 1) + ".temp 4.2\n.neb 1T\n.option noise=all\n"},
        {"with thermal noise", chain("ta", 8, 1) + ".temp 4.2\n.neb 1T\n"},
        {"with shot noise alone", chain("ta", 5, 1) + "LA 5 6 3p\n" + chain("tb", 5, 6) + "LB 10 11 3p\n" + chain("ja", 3, 11) + ".temp 4.2\n.neb 1T\n.option noise=shot\n"}};
    for (const auto& [name, circuit] : decks) {
        const std::string deck = models + circuit + pulses + times;
        const auto a = domains(deck), b = reference(deck);
        // More than two junctions of a sort between the same nodes are left to the other solvers.
        require((a.statistics.domains > 0) != (name == "three in parallel"), name + ": " + a.statistics.domainsDeclined);
        require(a.step == b.step, name + ": different timesteps");
        double worst = 0, moved = 0;
        for (const auto& [key, x] : b.values) {
            const auto& y = a.values.at(key);
            double peak = 1e-4, difference = 0;
            for (size_t k = 0; k < x.size(); ++k) { peak = std::max(peak, std::abs(x[k])); difference = std::max(difference, std::abs(x[k] - y[k])); }
            worst = std::max(worst, difference / peak);
            moved = std::max(moved, peak);
        }
        std::cout << name << ": largest difference " << worst << " of the peak\n";
        require(worst < 1e-6, name + ": the solvers differ by " + text(worst));
        require(moved > 6, name + ": nothing switched");
    }
}

double coth(double x) { return 1 / std::tanh(x); }
double heat(double joule) { const double x = joule / (2 * boltzmann * 4.2); return std::abs(x) < 1e-9 ? 2 * boltzmann * 4.2 : joule * coth(x); } // energy * coth(energy / 2kT)

// The filters of the two noise currents against the conductances they stand for.
void noise_filters() {
    struct Case { double alpha, smoothing, pair, leak, interval; };
    for (const Case& c : {Case{3.868, 0.008, 0.76, 0.07, 0.21}, Case{3.868, 0.008, 0.76, 0.07, 1.06}, Case{3.868, 0.008, 0.76, 0, 0.1}, Case{3.868, 0.008, 0.76, 0.07, 4.2},
                          Case{2.5, 0.02, 1, 0.02, 0.21}, Case{infinity, 0.008, 0.9, 0.05, 0.21}}) {
        const auto noise = tunnel_noise({c.alpha, c.smoothing, c.pair, c.leak, 0.5, 0}, c.interval);
        double worst = 0;
        for (const int sign : {1, -1}) {
            for (double x = 0.004; x < pi / c.interval && x < 4; x *= 1.03) {
                if (std::abs(x - 1) < 0.03) { continue; }
                const auto a = smoothed_amplitudes(x, c.alpha, c.smoothing);
                const double expected = (c.leak + (a.quasiparticle.imag() + sign * c.pair * a.pair.imag()) / x) / 0.5;
                const std::complex<double> z = std::polar(1.0, -x * c.interval);
                std::complex<double> response = 1;
                for (const auto& q : sign > 0 ? noise->cosine : noise->sine) {
                    response *= (q.gain - q.zero * z - q.zero2 * z * z) / (1.0 - q.pole * z - q.pole2 * z * z);
                    require(std::abs(q.pole2) < 1 && std::abs(q.pole) < 1 - q.pole2, "an unstable noise filter");
                }
                worst = std::max(worst, std::abs(std::norm(response) / expected - 1));
            }
        }
        std::cout << "noise filter at alpha = " << c.alpha << ", interval " << c.interval << ": largest error " << worst << "\n";
        require(worst < 0.04, "a noise filter is off by " + text(worst));
    }
}

// Noise at a fixed voltage: thermal without one, shot noise 2eI far above the gap, and what is between them.
void noise_spectra() {
    constexpr double gap = 2.8e-3, rn = 16, step = 0.025e-12, bandwidth = 5e12;
    const double alpha = charge * gap / (2 * boltzmann * 4.2), pair = 1.6 / 2.8 / (pi / 4 * std::tanh(alpha / 2));
    const auto amplitudes = [&](double x) { return smoothed_amplitudes(std::max(x, 1e-6), alpha, 0.008); };
    const double extra = 1.0 / 160 - amplitudes(0.8).quasiparticle.imag() / 0.8 / rn;
    // Conductance at the photon energy or voltage u, in units of the gap; phase: cosine of the phase, or 0 for the mean
    const auto conductance = [&](double u, double phase) { const double x = std::max(std::abs(u), 1e-6); const auto a = amplitudes(x); return extra + (a.quasiparticle.imag() + phase * pair * a.pair.imag()) / x / rn; };
    // What the straight lines between the random numbers leave of a frequency
    const double interval = step * std::floor(1 / (3 * bandwidth) / step);
    const auto left = [&](double f) { const double z = pi * f * interval; return z == 0 ? 1 : std::pow(std::sin(z) / z, 4); };
    const auto theory = [&](double v, double f) {
        if (v == 0) { return 2 * heat(planck * f) * conductance(planck * f / (charge * gap), 1) * left(f); }
        double sum = 0;
        for (const int sign : {1, -1}) { const double u = charge * v + sign * planck * f; sum += heat(u) * conductance(u / (charge * gap), 0) * left(u / planck); }
        return sum;
    };
    const double plasma = std::sqrt(1e-4 * 4 * pi * charge / (planck * 0.07e-12)) * planck / (2 * pi * charge * gap);
    const auto measure = [&](double v, const std::string& kinds, const std::vector<double>& frequencies) {
        std::ostringstream deck;
        deck.precision(17);
        deck << ".model m jj(level=3, vg=2.8m, icrit=0.1m, cap=0.07p, rn=16, r0=160)\n";
        constexpr int copies = 24;
        for (int k = 1; k <= copies; ++k) { deck << "B" << k << " " << k << " 0 m\nV" << k << " " << k << " 0 pwl(0 0 1p " << v << ")\n.print i(v" << k << ")\n"; }
        deck << ".tran 0.025p 1000p 0 0.025p\n";
        const auto quiet = domains(deck.str());
        deck << ".temp 4.2\n.neb 5T\n.option noise=" << kinds << "\n";
        const auto noisy = domains(deck.str()), again = domains(deck.str());
        require(noisy.statistics.domains > 0, "shot noise is not covered: " + noisy.statistics.domainsDeclined);
        constexpr int window = 4000; // 100 ps
        std::vector<double> power(frequencies.size());
        int segments = 0;
        for (const auto& [name, x] : noisy.values) {
            const auto& base = quiet.values.at(name);
            require(x == again.values.at(name), "the same seed gives another noise");
            for (size_t start = window; start + window <= x.size(); start += window / 2, ++segments) {
                for (size_t q = 0; q < frequencies.size(); ++q) {
                    for (int near = -2; near <= 2; ++near) { // neighbouring frequencies, for better statistics
                        std::complex<double> sum = 0;
                        const double turn = 2 * pi * (frequencies[q] * step + near * 1.0 / window);
                        for (int j = 0; j < window; ++j) { sum += (x[start + j] - base[start + j]) * (1 - std::cos(2 * pi * j / window)) * std::polar(1.0, -turn * j); }
                        power[q] += std::norm(sum) / 5;
                    }
                }
            }
        }
        for (double& p : power) { p *= 2 * step / (1.5 * window * segments); }
        return power;
    };
    const std::vector<double> frequencies{1e11, 5e11, 9e11};
    for (const double v : {0.0, 1e-3, 2.6e-3, 3e-3, 4.5e-3}) {
        const auto both = measure(v, "quantum,shot", frequencies);
        for (size_t q = 0; q < frequencies.size(); ++q) {
            const std::string what = "noise at " + text(v * 1e3) + " mV and " + text(frequencies[q] * 1e-12) + " THz";
            std::cout << what << ": " << both[q] / theory(v, frequencies[q]) << " of " << theory(v, frequencies[q]) << " A^2/Hz\n";
            close(both[q] / theory(v, frequencies[q]), 1, 0.1, "quantum and shot " + what);
        }
        const double x = v / gap, expected = v == 0 ? 4 * boltzmann * 4.2 * conductance(plasma, 0) : 2 * heat(charge * v) * conductance(std::max(x, plasma), 0);
        close(measure(v, "shot", {1e11})[0] / expected, 1, 0.1, "shot noise alone at " + text(v * 1e3) + " mV");
        if (v > 4e-3) { close(expected / (2 * charge * conductance(x, 0) * v), 1, 1e-3, "2eI"); }
    }
}

void refusals() {
    const std::string rest = "B1 1 0 m\nI1 0 1 pwl(0 0 5p 0.05m)\n.tran 0.1p 10p\n.print p(b1)\n";
    const auto refused = [&](const std::string& deck) { try { (void)domains(deck); } catch (const std::exception&) { return true; } return false; };
    require(!refused(".model m jj(level=3, icrit=0.1m)\n" + rest), "LEVEL=3 alone is refused");
    require(!refused(".model m jj(level=1, icrit=0.1m)\n" + rest), "LEVEL=1 is refused");
    require(!refused(".model m jj(rtype=2, icrit=0.1m)\n" + rest), "RTYPE=2 is refused");
    for (const std::string bad : {"level=2", "rtype=3", "rtype=1.5", "rtype=2, delv=0.5m", "level=3, rtype=2", "level=3, rtype=0", "level=3, phi=0.5", "level=3, cpr={1,0.5}", "level=3, d=0.5", "level=3, smf=0.5", "level=3, smf=0", "level=3, nterms=4",
                                  "level=3, nterms=17", "level=3, nterms=8.5", "level=3, tc=4, t=4.2", "level=3, gwidth=1u"}) {
        require(refused(".model m jj(" + bad + ", icrit=0.1m)\n" + rest), bad + " is accepted");
    }
    // What only shows when the junction is made, with the reason in the message
    const auto reason = [](const std::string& deck) -> std::string { try { (void)domains(deck); } catch (const std::exception& error) { return error.what(); } return "accepted"; };
    const auto expect = [&](const std::string& model, const std::string& word, const std::string& why) {
        const std::string deck = ".model m jj(level=3, vg=2.8m, icrit=0.1m, cap=0.07p" + model + ")\nB1 1 0 m " + word + rest.substr(rest.find('\n')), said = reason(deck);
        require(said.find(why) != std::string::npos, model + word + ": " + said);
    };
    expect("", "gc=1", "GC= does not work with LEVEL=3");
    expect("", "icnoise=noise(1p 0 1p)", "ICNOISE= does not work with LEVEL=3");
    expect(", nterms=5, smf=0.0001", "", "would supply energy at some voltages");
}

} // namespace

int main(int argc, char** argv) {
    const std::map<std::string, std::vector<void (*)()>> parts = {{"theory", {amplitudes, fits, voltages, smooth_gap}}, {"noise", {noise_filters, noise_spectra}}, {"solvers", {solvers, refusals}}};
    int failures = 0;
    for (const auto& [name, functions] : parts) {
        if (argc > 1 && name != argv[1]) { continue; }
        for (const auto part : functions) { try { part(); } catch (const std::exception& error) { std::cout << "FAILED: " << error.what() << std::endl; ++failures; } }
    }
    return failures ? 1 : 0;
}
