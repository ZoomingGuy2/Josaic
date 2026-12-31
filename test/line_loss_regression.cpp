// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

// Transmission lines with losses: the conductivity of niobium and the fit against theory, pulses against a Fourier
// integral, noise in thermal equilibrium, and the solvers against each other.
#include "Input.hpp"
#include "LineLoss.hpp"
#include "Matrix.hpp"
#include "Simulation.hpp"
#include "Transient.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <functional>
#include <future>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace josaic::engine;

namespace {

using complex = std::complex<double>;
constexpr double pi = 3.14159265358979323846;

void require(bool condition, const std::string& message) { if (!condition) { throw std::runtime_error(message); } }
std::string text(double x) { std::ostringstream s; s.precision(8); s << x; return s.str(); }
void close(double value, double expected, double tolerance, const std::string& what) {
    require(std::abs(value - expected) <= tolerance, what + " is " + text(value) + " instead of " + text(expected) + ", tolerance " + text(tolerance));
}

struct Result { std::vector<std::vector<double>> values; SimulationStatistics statistics; double step = 0; };
Result run(const std::string& deck, const std::function<void(SimulationOptions&)>& choose, AnalysisType type = AnalysisType::Phase, bool accurate = false) {
    static const auto file = (std::filesystem::temp_directory_path() / ("josaic-lines-" + std::to_string(std::random_device{}()) + ".cir")).string();
    { std::ofstream(file) << "* lines\n.option seed=5\n" << deck << "\n.end\n"; }
    Input input(type, 0, true);
    input.accurateDelays = accurate;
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
    for (const auto& t : matrix.relevantTraces) { for_each_unknown(t.signal, [&](int64_t k) { r.values.push_back(simulation.results.xVector[k].value()); }); }
    return r;
}
Result domains(const std::string& deck, bool accurate = false) {
    auto r = run(deck, [](auto& o) { o.domains = true; }, AnalysisType::Phase, accurate);
    require(r.statistics.domainsDeclined.empty(), "The domain solver declines: " + r.statistics.domainsDeclined);
    return r;
}
Result reference(const std::string& deck) { return run(deck, [](auto& o) { o.referenceMode = true; }); }

const std::string niobium = ".model nb ptl(tand=1.2m, vg=2.8m, t=4.2, lambda=90n, thick=200n, height=200n)\n";

// Against integrals that an independent program (adaptive quadrature, other substitutions) has calculated.
void conductivity() {
    const double T = 2 * 1.380649e-23 * 4.2 / (1.602176634e-19 * 2.8e-3);
    struct Case { double photon, sigma1, sigma2; };
    const double gap = 677.036987783777e9; // Hz
    for (const Case& c : {Case{3e9, 0.67587539, 340.2228058}, Case{123.4e9, 0.13033882, 8.35581235}, Case{500e9, 0.02813087, 1.78554891}, Case{660e9, 0.02003316, 1.08524479},
                          Case{690e9, 0.04723285, 0.93438169}, Case{900e9, 0.37118893, 0.48596392}, Case{3e12, 0.91435841, 0.04026078}}) {
        const auto s = mattis_bardeen(2 * c.photon / gap, T);
        close(s.real() / c.sigma1, 1, 2e-5, "sigma1 at " + text(c.photon));
        close(-s.imag() / c.sigma2, 1, 2e-5, "sigma2 at " + text(c.photon));
    }
    const LinePropagation line{LineModel{}};
    close(line.gap() / 1e9, 677.04, 0.01, "The gap frequency");
    // Measured at 10 GHz and 4.2 K: 13 to 20 microohms (Garcia 2024)
    close(line.surface_resistance(1e10) * 1e6, 17.0, 0.05, "The surface resistance at 10 GHz");
    close(LineModel{}.kinetic_share(), 0.47954, 1e-4, "The kinetic share");
}

complex theory(const LinePropagation& line, double f, double delay) { return std::exp(complex(0, -2 * pi * f * delay) * line(f)); }

// The filter at the timestep: near the theory, never more than 1, exactly 1 at rest. And its noise.
void concurrent_fits() {
    // Different delays in the same pole bucket, and concurrent requests
    // for exactly the same fit, all on a cold model.
    LineModel model;
    model.lossTangent = 0.001234;
    const auto fit = [model](int i) { return line_loss(model, (100 + i % 2) * 1e-12, 0.05e-12, false); };
    std::vector<std::future<std::shared_ptr<const LineLoss>>> pending;
    for (int i = 0; i < 4; ++i) { pending.push_back(std::async(std::launch::async, fit, i)); }
    for (int i = 0; i < 4; ++i) {
        const auto result = pending[i].get();
        require(result && result == fit(i), "Concurrent fits returned different cache entries");
    }
    require(fit(0) != fit(1), "Different line lengths shared a filter");
}

void filters() {
    const double h = 0.05e-12;
    for (const double tand : {0.0, 1.2e-3, 1e-2}) {
        LineModel model;
        model.lossTangent = tand;
        const LinePropagation line(model);
        for (const double delay : {0.13, 0.4, 2.0, 10.0, 66.0, 264.0, 600.0}) {
            const auto loss = line_loss(model, delay * 1e-12, h, true);
            const std::string what = "line of " + text(delay) + " ps with tan delta " + text(tand);
            double most = 0, off = 0, noise = 0;
            for (int k = 0; k < 3000; ++k) {
                const double f = 1e7 * std::pow(1e6, k / 3000.0), phase = 2 * pi * f * h;
                const double gain = std::abs(loss->wave.response(phase));
                most = std::max(most, gain);
                if (f > 7e11) { continue; }
                off = std::max(off, std::abs(loss->wave.response(phase) - theory(line, f, delay * 1e-12)));
                noise = std::max(noise, std::abs(std::norm(loss->noise.response(phase)) + gain * gain - 1));
            }
            std::cout << what << ": " << loss->fit.poles.size() << " terms, off by " << off << ", noise by " << noise << "\n";
            require(most <= 1 + 1e-12, "The " + what + " amplifies: " + text(most));
            close(std::abs(loss->wave.response(0)), 1, 1e-12, "At rest the " + what);
            require(off < (delay < 300 ? 0.01 : 0.03), "The " + what + " is off by " + text(off));
            require(noise < 0.05, "The noise of the " + what + " is off by " + text(noise));
        }
    }
}

// A Gaussian pulse between matched ends. What arrives is a Fourier integral over the spectrum.
void pulses() {
    constexpr double h = 0.05, sigma = 0.8, start = 6;
    const LinePropagation line{LineModel{}};
    for (const double delay : {5.03, 66.0, 200.0}) {
        std::ostringstream deck;
        deck.precision(9);
        deck << niobium << "V1 s 0 pwl(";
        for (int k = 0; k <= 480; ++k) { const double t = 0.025 * k; deck << t << "p " << 2e-3 * std::exp(-0.5 * std::pow((t - start) / sigma, 2)) << " "; }
        deck << ")\nR1 s a 20\nT1 a 0 b 0 nb z0=20 td=" << delay << "p\nR2 b 0 20\n.tran " << h << "p " << delay + 40 << "p 0 " << h << "p\n.print p(b)\n";
        const auto r = domains(deck.str());
        const auto& phase = r.values.at(0);
        double worst = 0, peak = 0;
        for (size_t n = 4; n < phase.size(); n += 3) {
            const double volt = Constants::SIGMA * (1.5 * phase[n] - 2 * phase[n - 1] + 0.5 * phase[n - 2]) / (h * 1e-12), t = h * static_cast<double>(n) - start;
            double sum = 0;
            constexpr int parts = 1500; // up to 1.5 THz
            static std::map<double, std::vector<complex>> spectra;
            auto& spectrum = spectra[delay];
            if (spectrum.empty()) { for (int k = 0; k < parts; ++k) { const double f = 1e9 * (k + 0.5); spectrum.push_back(theory(line, f, delay * 1e-12) * std::exp(-2 * std::pow(pi * f * sigma * 1e-12, 2))); } }
            for (int k = 0; k < parts; ++k) { sum += (spectrum[k] * std::polar(1.0, 2 * pi * 1e-3 * (k + 0.5) * t)).real(); }
            const double expected = 1e-3 * sigma * std::sqrt(2 * pi) * 2 * sum * 1e-3;
            peak = std::max(peak, expected);
            worst = std::max(worst, std::abs(volt - expected));
        }
        std::cout << "Pulse after " << delay << " ps: peak " << peak * 1e3 << " mV, off by " << worst / peak << " of it\n";
        require(worst < 0.006 * peak, "A pulse after " + text(delay) + " ps is off by " + text(worst / peak) + " of its peak");
        // The flux of a pulse does not get lost: the phase ends where it would without losses.
        const double flux = 1e-3 * sigma * 1e-12 * std::sqrt(2 * pi) / Constants::SIGMA;
        close(phase.back() / flux, 1, 5e-3, "The flux after " + text(delay) + " ps");
    }
}

// At one temperature a line does not show in the noise at its ends, whatever its losses: it emits what it absorbs.
void equilibrium() {
    const auto variance = [](const std::string& model, const std::string& extra) {
        const auto r = domains(niobium + "R1 a 0 20\nT1 a 0 b 0 " + model + " z0=20 td=66p" + extra + "\nR2 b 0 20\n.temp 4.2\n.neb 500G\n.tran 0.1p 20n 0 0.1p\n.print p(a) p(b)\n");
        double sum = 0;
        size_t count = 0;
        for (const auto& phase : r.values) { for (size_t n = 2002; n < phase.size(); ++n) { const double v = 1.5 * phase[n] - 2 * phase[n - 1] + 0.5 * phase[n - 2]; sum += v * v; ++count; } }
        return sum / static_cast<double>(count);
    };
    const double without = variance("", ""), with = variance("nb", ""), cold = variance("nb", " temp=0");
    std::cout << "Noise at the ends against that of an ideal line: " << with / without << ", " << cold / without << " if the losses are at 0 K\n";
    close(with / without, 1, 0.02, "Noise power in equilibrium");
    require(cold < 0.93 * without, "A cold line absorbs no noise");
}

const std::string cell = R"(
.model jj jj(rtype=1, vg=2.6m, icrit=100u, cap=70f, r0=160, rn=16)
.subckt jgnd a SIZE=1
B1 a 0 jj area=SIZE
RS a s 6.86/SIZE
LS s 0 3.88p/SIZE
.ends
.subckt jtl in out
L1 in 1 2p
X1 1 jgnd SIZE=2
I1 0 1 pwl(0 0 5p 150u)
L2 1 out 2p
.ends
.subckt send in out
L1 in 1 2.5p
X1 1 jgnd SIZE=2
I1 0 1 pwl(0 0 5p 230u)
L2 1 2 3.3p
X2 2 jgnd SIZE=1.62
I2 0 2 pwl(0 0 5p 82u)
R1 2 out 1.36
.ends
.subckt receive in out
X1 in jgnd SIZE=1
L2 in 2 4.3p
I1 0 2 pwl(0 0 5p 155u)
L3 2 3 4.6p
X2 3 jgnd SIZE=1
L4 3 4 5p
X3 4 jgnd SIZE=1
L5 4 out 2.3p
.ends
I0 0 1 pwl(0 0 20p 0 23p 0.6m 26p 0 60p 0 63p 0.6m 66p 0)
X1 1 2 jtl
X2 2 3 send
T1 3 0 4 0 nb z0=5 td=12.34p
T2 4 0 5 0 nb z0=5 td=0.3p
T3 5 0 6 0 z0=5 td=3p
X3 6 7 receive
R7 7 0 2
R8 6 8 50
T4 8 0 9 7 nb z0=9 td=0.44p
R9 9 7 9
.print p(3) p(4) p(6) p(9) p(7) i(t1) i(t4)
)";

void same(const Result& a, const Result& b, double tolerance, const std::string& what) {
    require(a.step == b.step && a.values.size() == b.values.size(), what + ": other steps or columns");
    for (size_t k = 0; k < a.values.size(); ++k) {
        double peak = 0, worst = 0;
        require(a.values[k].size() == b.values[k].size(), what + ": another length");
        for (size_t n = 0; n < a.values[k].size(); ++n) { peak = std::max(peak, std::abs(a.values[k][n])); worst = std::max(worst, std::abs(a.values[k][n] - b.values[k][n])); }
        require(worst <= tolerance * peak, what + ": column " + std::to_string(k) + " differs by " + text(worst / peak));
    }
}

void solvers() {
    for (const std::string noise : {"", ".temp 4.2\n", ".temp 4.2\n.option noise=quantum\n"}) {
        const auto deck = niobium + cell + noise + ".tran 0.1p 150p 0 0.1p\n";
        const auto one = domains(deck);
        same(reference(deck), one, 1e-9, "Domain solver against reference path" + noise);
        same(one, domains(deck, true), noise.empty() ? 1e-1 : 1, "With and without -A"); // the ideal line in between is not rounded: 3 ps
        const auto several = run(deck, [](auto& o) { o.domains = true; o.stepThreads = 3; o.stepThreadsVary = true; });
        same(one, several, 0, "Three threads");
        same(one, run(deck, [](auto&) {}), 1e-9, "Domain solver against the previous one" + noise);
    }
    const auto deck = niobium + cell + ".tran 0.1p 150p 0 0.1p\n";
    const double turns = domains(deck).values[4].back() / (2 * pi);
    require(turns > 1.5 && turns < 2.5, "Two pulses do not arrive, but " + text(turns));
    // Without any losses the model changes nothing, not even the last digit.
    std::string ideal = cell + ".tran 0.1p 150p 0 0.1p\n";
    for (size_t at; (at = ideal.find(" nb ")) != std::string::npos;) { ideal.erase(at, 3); }
    auto none = deck;
    none.replace(none.find("tand=1.2m"), 9, "tand=0, kin=0");
    same(domains(ideal), domains(none), 0, "No losses");
    // Tiny losses change little.
    auto tiny = deck;
    tiny.replace(tiny.find("tand=1.2m"), 9, "tand=1n, kin=1n");
    same(domains(ideal, true), domains(tiny, true), 1e-2, "Tiny losses"); // lines between two steps are interpolated in different ways
}

void refusals() {
    const std::string rest = "V1 1 0 pwl(0 0 5p 1m)\nR1 1 2 5\nT1 2 0 3 0 m z0=5 td=10p\nR2 3 0 5\n.tran 0.1p 20p\n.print v(3)\n";
    const auto reason = [](const std::string& deck) -> std::string { try { (void)domains(deck); } catch (const std::exception& error) { return error.what(); } return "accepted"; };
    for (const std::string good : {"ptl", "ptl()", "PTL(tand = 1m, KIN=0.2)", "ptl(t=0)", "ptl(vg=2.8m t=4.2 lambda=90n thick=0.2u height=1u)"}) { require(reason(".model m " + good + "\n" + rest) == "accepted", good + " is refused: " + reason(".model m " + good + "\n" + rest)); }
    for (const std::string bad : {"tand=-1", "tand=1", "kin=1", "vg=0", "vg=2.8", "t=12", "t=-1", "lambda=0", "thick=0", "height=0", "tand", "tand=x"}) { require(reason(".model m ptl(" + bad + ")\n" + rest) != "accepted", bad + " is accepted"); }
    const auto said = reason(".model m ptl()\nB1 3 0 m\n" + rest);
    require(said.find("transmission lines") != std::string::npos, "A junction with this model: " + said);
    require(reason(".model m jj(icrit=0.1m)\n" + rest) == "accepted" && reason(rest) == "accepted", "Other words on a line are refused");
}

} // namespace

int main(int argc, char** argv) {
    const std::map<std::string, std::vector<void (*)()>> parts = {{"theory", {conductivity, concurrent_fits, filters, pulses}}, {"noise", {equilibrium}}, {"solvers", {solvers, refusals}}};
    int failures = 0;
    for (const auto& [name, functions] : parts) {
        if (argc > 1 && name != argv[1]) { continue; }
        for (const auto part : functions) { try { part(); } catch (const std::exception& error) { std::cout << "FAILED: " << error.what() << std::endl; ++failures; } }
    }
    return failures ? 1 : 0;
}
