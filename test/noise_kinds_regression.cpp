// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

// Thermal, quantum, shot and 1/f noise of whole runs against the formulas they are meant to follow, what .option noise=
// switches on, and the warnings about settings that make the noise come out wrong.
#include "Advice.hpp"
#include "Input.hpp"
#include "Matrix.hpp"
#include "Noise.hpp"
#include "Simulation.hpp"
#include "Transient.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using namespace josaic::engine;

namespace {

// Not those of the program, so that a wrong one would show.
constexpr double boltzmann = 1.380649e-23, planck = 6.62607015e-34, charge = 1.602176634e-19, pi = 3.14159265358979323846;

void require(bool condition, const std::string& message) { if (!condition) { throw std::runtime_error(message); } }
void near(double value, double expected, double tolerance, const std::string& what) {
    std::cout << what << ": " << value / expected << " of the expected " << expected << "\n";
    require(std::abs(value / expected - 1) < tolerance, what + ": " + std::to_string(value / expected) + " times what it should be");
}

std::string repeat(int count, const std::function<std::string(const std::string&)>& text) {
    std::string s;
    for (int n = 1; n <= count; ++n) { s += text(std::to_string(n)); }
    return s;
}

struct Loaded { Input input{AnalysisType::Phase, 0, true}; Matrix matrix; };
void load(const std::string& deck, Loaded& l) {
    static const auto file = (std::filesystem::temp_directory_path() / ("josaic-noise-kinds-" + std::to_string(std::random_device{}()) + ".cir")).string();
    { std::ofstream(file) << "* noise\n" << deck << ".end\n"; }
    l.input.parse_input(file);
    std::filesystem::remove(file);
    l.input.netlist.expand_maindesign(l.input.parameters);
    Transient::identify_simulation(l.input.controls, l.input.transSim, l.input.parameters);
    l.matrix.create_matrix(l.input);
}
// The recorded currents of a run, by device, from the time on from which they are printed
using Waves = std::map<std::string, std::vector<double>>;
Waves run(const std::string& deck) {
    Loaded l;
    load(deck, l);
    find_relevant_traces(l.input, l.matrix);
    SimulationOptions options;
    options.domains = true;
    options.retainLineHistories = false;
    Simulation simulation(l.input, l.matrix, options);
    Waves waves;
    const auto first = static_cast<std::ptrdiff_t>(std::llround(l.input.transSim.prstart() / l.input.transSim.tstep()));
    for (const auto& t : l.matrix.relevantTraces) {
        const auto& label = t.label; // "I(V1)", with the quotes
        const auto& x = simulation.results.xVector[static_cast<size_t>(std::get<Unknown>(t.signal).index)].value();
        waves[label.substr(label.find('(') + 1, label.find(')') - label.find('(') - 1)] = {x.begin() + first, x.end()};
    }
    return waves;
}

// The same but for rounding, which depends on how many devices go through a loop together
bool alike(const std::vector<double>& a, const std::vector<double>& b) {
    double most = 0, peak = 0;
    for (size_t i = 0; i < a.size() && i < b.size(); ++i) { most = std::max(most, std::abs(a[i] - b[i])); peak = std::max(peak, std::abs(b[i])); }
    return a.size() == b.size() && peak > 0 && most < 1e-12 * peak;
}
double mean(const Waves& waves) {
    double sum = 0, count = 0;
    for (const auto& [name, x] : waves) { for (const double v : x) { sum += v; ++count; } }
    return sum / count;
}
// Power per hertz at positive frequencies, averaged over all waves and four neighbouring frequencies from `bin` up. The
// frequency of a bin is bin / (window * step). Bins 0 and 1 also see the mean.
double density(const Waves& waves, double step, int bin, int window = 256) {
    std::vector<double> hann(window);
    double norm = 0, power = 0, segments = 0;
    for (int j = 0; j < window; ++j) { hann[j] = 0.5 - 0.5 * std::cos(2 * pi * j / window); norm += hann[j] * hann[j]; }
    for (int b = bin; b < bin + 4; ++b) {
        std::vector<std::complex<double>> turn(window);
        for (int j = 0; j < window; ++j) { turn[j] = std::polar(hann[j], -2 * pi * b * j / window); }
        for (const auto& [name, x] : waves) {
            for (size_t start = 0; start + window <= x.size(); start += window / 2) {
                double re = 0, im = 0;
                for (int j = 0; j < window; ++j) { re += x[start + j] * turn[j].real(); im += x[start + j] * turn[j].imag(); }
                power += re * re + im * im;
                ++segments;
            }
        }
    }
    return 2 * step * power / (norm * segments);
}

double fluctuations(double x) { return std::abs(x) < 1e-6 ? 1 : x / std::tanh(x); } // against the thermal ones alone
double resistor_noise(double ohms, double kelvin, double f) { return 4 * boltzmann * kelvin / ohms * fluctuations(planck * f / (2 * boltzmann * kelvin)); }
// Of a tunnel barrier: each frequency f of the current gets noise from both sides of the voltage.
double barrier_noise(double siemens, double kelvin, double volts, double f) {
    const double v = charge * volts / (2 * boltzmann * kelvin), x = planck * f / (2 * boltzmann * kelvin);
    return 4 * boltzmann * kelvin * siemens * 0.5 * (fluctuations(v + x) + fluctuations(v - x));
}

// ---- the filter that turns white numbers into quantum noise
void quantum_filter() {
    double worst = 0;
    const auto compare = [&](double coldness, std::initializer_list<double> frequencies) { // hbar / (k * T * interval); periods per number
        const double interval = 5e-14, kelvin = planck / (2 * pi * boltzmann * coldness * interval);
        auto stages = Noise::quantum_stages(kelvin, interval);
        const int length = static_cast<int>(200 + 25 * coldness);
        std::vector<double> response(length); // to a single number
        for (int n = 0; n < length; ++n) { double x = n == 0; for (auto& stage : stages) { x = stage(x); } response[n] = x; }
        for (const double f : frequencies) {
            std::complex<double> sum;
            for (int n = 0; n < length; ++n) { sum += response[n] * std::polar(1.0, -2 * pi * f * n); }
            worst = std::max(worst, std::abs(std::norm(sum) / fluctuations(coldness * std::sin(pi * f)) - 1));
        }
    };
    for (const double coldness : {0.01, 1.0, 5.0, 36.0, 63.0, 65.0, 500.0, 6000.0, 19000.0}) {
        compare(coldness, {1e-5, 1e-4, 1e-3, 0.01, 0.03, 0.1, 0.2, 0.3, 0.4, 0.5});
    }
    compare(1e5, {1e-3, 0.01, 0.1, 0.5}); // colder than the filter was made for: only far slower fluctuations are too strong
    std::cout << "quantum filter: largest error " << worst << "\n";
    require(worst < 6e-4, "The quantum noise filter differs from x*coth(x)");
    require(Noise::quantum_stages(0, 1e-13).empty(), "Quantum noise without a temperature");
    for (const double x : {0.0, 1e-9, 5e-5, 1.1e-4, 0.3, -0.3, 4.0, -700.0}) { require(std::abs(Noise::excess(x) / fluctuations(x) - 1) < 1e-8, "x*coth(x) is wrong"); }
}

// ---- noise current of resistors
void resistors() {
    const auto deck = [](const std::string& kelvin, const std::string& rest) {
        return repeat(8, [](const std::string& n) { return "V" + n + " a" + n + " 0 0\nR" + n + " a" + n + " 0 10\n.print I(V" + n + ")\n"; }) + ".tran 0.05p 5n 0 0.05p\n.temp " + kelvin + "\n" + rest;
    };
    const double step = 5e-14, bin = 1 / (256 * step);
    const auto thermal = run(deck("4.2", ".option seed=11\n.neb 5T\n"));
    for (const int b : {2, 6, 12, 18}) { // straight lines between numbers that are 1/(3*NEB) apart
        const double f = (b + 1.5) * bin, x = pi * f / 15e12;
        near(density(thermal, step, b), 4 * boltzmann * 4.2 / 10 * std::pow(std::sin(x) / x, 4), 0.04, "thermal noise at " + std::to_string(f / 1e12) + " THz");
    }
    for (const std::string kelvin : {"4.2", "0.3", "77"}) {
        const auto quantum = run(deck(kelvin, ".option seed=12 noise=quantum\n")); // with the bandwidth it chooses by itself
        for (const int b : {2, 6, 12, 18}) {
            const double f = (b + 1.5) * bin;
            near(density(quantum, step, b), resistor_noise(10, std::stod(kelvin), f), 0.04, "quantum noise of a resistor at " + kelvin + " K, " + std::to_string(f / 1e12) + " THz");
        }
    }
}

// ---- noise current of junctions with a constant voltage, below and above the gap
void barriers() {
    const double step = 5e-14, bin = 1 / (256 * step);
    const auto deck = [](const std::string& millivolts, const std::string& kinds, const std::string& type) { // almost no supercurrent: it would oscillate
        return ".model jj jj(rtype=" + type + ", vg=2.8m, delv=0.1m, cap=0, r0=160, rn=16, icrit=1e-12)\n"
             + repeat(8, [&](const std::string& n) { return "V" + n + " a" + n + " 0 " + millivolts + "m\nB" + n + " a" + n + " 0 jj\n.print I(V" + n + ")\n"; })
             + ".tran 0.05p 5n 0.1n 0.05p\n.temp 4.2\n.neb 5T\n.option seed=13 noise=" + kinds + "\n";
    };
    for (const std::string millivolts : {"0", "0.2", "1", "3.5", "-3.5"}) {
        const double volts = 1e-3 * std::stod(millivolts);
        const auto shot = run(deck(millivolts, "shot", "1")), both = run(deck(millivolts, "shot,quantum", "1"));
        const double current = std::abs(mean(shot)), siemens = volts == 0 ? 1.0 / 160 : current / std::abs(volts);
        require(std::abs(siemens * (std::abs(volts) > 2.8e-3 ? 16 : 160) - 1) < 0.02, "The junction does not have the conductance of its model");
        const std::string at = " at " + millivolts + " mV";
        near(density(shot, step, 2), volts == 0 ? 4 * boltzmann * 4.2 * siemens : 2 * charge * current / std::tanh(charge * std::abs(volts) / (2 * boltzmann * 4.2)), 0.04, "shot noise" + at);
        for (const int b : {2, 6, 12, 18}) {
            near(density(both, step, b), barrier_noise(siemens, 4.2, volts, (b + 1.5) * bin), 0.04, "quantum and shot noise" + at + ", " + std::to_string((b + 1.5) * bin / 1e12) + " THz");
        }
    }
    // The resistance of a junction without a gap belongs to a shunt or to a metal, which has no shot noise.
    require(run(deck("1", "shot", "0")) == run(deck("1", "thermal", "0")), "Shot noise in a junction of RTYPE=0");
}

// ---- 1/f noise of critical currents
void flicker() {
    const double step = 1e-10;
    const auto deck = [](const std::string& junction) { // at a phase of a quarter turn, the current is the critical one
        return ".model jj jj(rtype=0, cap=0, rn=16, icrit=0.1m, kf=1e-4)\n.model jd jj(rtype=0, cap=0, rn=16, icrit=0.05m)\n"
             + repeat(8, [&](const std::string& n) { return "P" + n + " a" + n + " 0 1.5707963267948966\nB" + n + " a" + n + " 0 " + junction + "\n.print I(B" + n + ")\n"; });
    };
    const std::string controls = ".tran 100p 13107.2n 100n 100p\n.neb 1g\n.option seed=14 noise=flicker\n";
    const auto steady = run(deck("jj area=2") + controls);
    for (const auto& [name, x] : steady) { for (const double v : x) { require(std::abs(v / 2e-4 - 1) < 1e-9, "Noise without a temperature"); } }
    const auto noisy = run(deck("jj area=2") + controls + ".temp 2.1\n");
    // KF is meant for 4.2 K and an area of 1, and falls with the area and with the temperature.
    const double power = 1e-4 * 2e-4 * 2e-4 / 2 / 2;
    for (const auto& [bin, window] : {std::pair(4, 4096), std::pair(4, 1024), std::pair(4, 256), std::pair(16, 256)}) {
        double inverse = 0;
        for (int b = bin; b < bin + 4; ++b) { inverse += window * step / b / 4; }
        near(density(noisy, step, bin, window), power * inverse, 0.1, "1/f noise at " + std::to_string((bin + 1.5) / (window * step) / 1e6) + " MHz");
    }
    // What the amplitude is made of
    const auto amplitude = [&](const std::string& junction, const std::string& kelvin) {
        Loaded l;
        load(deck(junction) + controls + ".temp " + kelvin + "\n", l);
        const auto& d = l.matrix.components.nth<JJ>(0);
        if (!d.icNoise) { return 0.0; }
        const auto strength = [](const ColoredNoise& noise) { return noise.processes.front().strength; };
        return std::pow(strength(std::get<ColoredNoise>(d.icNoise->waveform)) / strength(flicker_noise(1.0, d.step)), 2);
    };
    near(amplitude("jj", "4.2"), 1e-4, 1e-9, "KF");
    near(amplitude("jj area=4", "4.2"), 1e-4 / 4, 1e-9, "KF of a larger junction");
    near(amplitude("jj", "1"), 1e-4 / 4.2, 1e-9, "KF of a colder junction");
    near(amplitude("jd", "4.2"), 4e-12, 1e-9, "KF of 50 uA without a value of its own");
    near(amplitude("jd area=3", "4.2"), 4e-12 / 3, 1e-9, "KF of 150 uA without a value of its own");
    require(amplitude("jj temp=0", "4.2") == 0, "1/f noise at zero temperature");
}

// ---- what .option noise= switches on, and that it leaves everything else as it is
void kinds() {
    const std::string circuit = ".model jj jj(rtype=1, vg=2.8m, delv=0.1m, cap=0.07p, r0=160, rn=16, icrit=0.1m, kf=1e-4)\n"
        "V1 a 0 1m\nR1 a 0 5\nV2 b 0 PWL(0 0 2p 1.2m)\nB2 b 0 jj\nI3 0 c PWL(0 0 5p 0.13m)\nB3 c 0 jj\nR3 c 0 6\nV4 d 0 1m\nB4 d 0 jj temp=0\n"
        ".print I(V1)\n.print I(V2)\n.print I(B3)\n.print I(V4)\n.tran 0.05p 40p 0 0.05p\n";
    const auto with = [&](const std::string& option, bool cold = false) { return run(circuit + (cold ? "" : ".temp 4.2\n") + ".neb 5T\n.option seed=15" + option + "\n"); };
    const auto plain = with(""), quantum = with(" noise=quantum"), shot = with(" noise=shot"), drifting = with(" noise=flicker");
    require(with(" noise=thermal") == plain, "Thermal noise is what there is anyway");
    require(with(" noise=quantum,shot,flicker") == with(" noise=all") && with(" noise=quantum , 1/f\n.option noise = shot") == with(" noise=all"), "The spelling matters");
    for (const auto& other : {shot, drifting}) { require(alike(other.at("V1"), plain.at("V1")), "The thermal noise of a resistor changes with the noise of junctions"); }
    require(!alike(quantum.at("V1"), plain.at("V1")), "A resistor has no quantum noise");
    for (const auto& other : {quantum, shot, drifting, with(" noise=all")}) {
        for (const auto& name : {"V2", "B3"}) { require(!alike(other.at(name), plain.at(name)), std::string("Nothing changes in ") + name); }
        require(alike(other.at("V4"), plain.at("V4")), "Noise in a junction with TEMP=0");
    }
    require(with(" noise=all", true) == with("", true), "Noise without a temperature");
    const auto shorted = [&](const std::string& zero) { return run("I1 0 a 0.1m\nR1 a b 0" + zero + "\nR2 b 0 5\n.print I(R2)\n.tran 0.1p 20p\n.temp 4.2\n.option seed=16 noise=all\n"); };
    require(alike(shorted("").at("R2"), shorted(" TEMP=0").at("R2")), "A short has noise");
    const auto chosen = [](const std::vector<tokens_t>& controls) { Input input; input.controls = controls; Noise::determine_noise_kinds(input); return input.noiseKinds; };
    const auto listed = chosen({{"TEMP", "4.2"}, {"OPTION", "SEED=4", "NOISE", "=SHOT", ",", "1/F"}});
    require(listed.shot && listed.flicker && !listed.quantum, "A list with spaces is misread");
    for (const tokens_t& control : {tokens_t{"OPTION", "NOISE=PINK"}, {"OPTION", "NOISE="}, {"OPTION", "NOISE"}, {"OPTION", "NOISE=SHOT;QUANTUM"}}) {
        bool refused = false;
        try { (void)chosen({control}); } catch (const std::runtime_error&) { refused = true; }
        require(refused, "Accepted: " + control.back());
    }
    // How often there is a new random number
    const auto interval = [](double bandwidth, double step, bool whole) { return Noise::determine_sampling_interval(bandwidth, step, whole); };
    require(std::abs(interval(1e12, 1e-13, false) - 1e-12 / 3) < 1e-24 && std::abs(interval(1e12, 1e-13, true) - 3e-13) < 1e-24, "The interval is not the largest whole number of steps");
    require(interval(5e12, 1e-13, true) == 1e-13 && std::abs(interval(1e12, 1e-12 / 3, true) - 1e-12 / 3) < 1e-24 && std::abs(interval(1e12, 1e-12 / 30, true) - 1e-12 / 3) < 1e-24, "Rounding costs a step");
}

// ---- warnings
void warnings() {
    const std::string shunted = "I1 0 a PWL(0 0 5p 70u)\nB1 a 0 jj\nR1 a b 5\nL1 b 0 1p\n", bare = "I1 0 a PWL(0 0 5p 70u)\nB1 a 0 jj\nL1 a b 2p\nB2 b 0 jj area=2\nL2 b 0 4p\n";
    const auto say = [](const std::string& deck) {
        Loaded l;
        load(".model jj jj(rtype=1, vg=2.8m, delv=0.1m, cap=0.07p, r0=160, rn=16, icrit=0.1m)\n.print V(a)\n" + deck, l);
        return Advice::noise(l.matrix.components, l.input);
    };
    const auto expect = [&](const std::string& deck, const std::vector<std::string>& parts) {
        const auto text = say(deck);
        require(parts.empty() == text.empty(), "Unexpected advice: " + text + "\nfor\n" + deck);
        for (const auto& part : parts) { require(text.find(part) != std::string::npos, "Not in the advice: " + part + "\n" + text + "\nfor\n" + deck); }
    };
    const std::string coarse = ".tran 0.25p 20p\n", fine = ".tran 0.025p 20p\n";
    for (const auto& circuit : {shunted, bare}) { for (const auto& times : {coarse, fine}) { expect(circuit + times, {}); expect(circuit + times + ".temp 0\n", {}); } }
    expect(shunted + coarse + ".temp 4.2\n", {});
    expect(shunted + coarse + ".temp 4.2\n.option noise=all\n", {});
    expect(shunted + coarse + ".temp 4.2k\n", {"B1 and 1 more is that of a temperature of 4200 kelvin", ".temp 4.2 "});
    expect(shunted + coarse + ".option noise=quantum\n", {"nothing in this netlist has a temperature", ".temp 4.2 "});
    expect(shunted + coarse + ".temp 4.2\n.neb 20g\n", {"too small for 1 of 1 junctions", "Better: .neb "});
    expect(bare + coarse + ".temp 4.2\n", {"too weak in 2 of 2 junctions", ".neb ", " and a timestep of "});
    expect(bare + fine + ".temp 4.2\n.neb 5T\n", {});
    // With what it recommends, it has nothing more to say.
    const auto text = say(bare + coarse + ".temp 4.2\n");
    const auto after = [&](const std::string& words) { const auto at = text.find(words) + words.size(); return text.substr(at, text.find_first_of(" ", at) - at); };
    expect(bare + ".tran " + after("a timestep of ") + "p 20p\n.temp 4.2\n.neb " + after("Better: .neb ") + "\n", {});
}

} // namespace

int main(int argc, char** argv) {
    const std::map<std::string, std::vector<void (*)()>> parts = {{"formulas", {quantum_filter, resistors, barriers, flicker}}, {"settings", {kinds, warnings}}};
    int failures = 0;
    for (const auto& [name, functions] : parts) {
        if (argc > 1 && name != argv[1]) { continue; }
        for (const auto part : functions) { try { part(); } catch (const std::exception& error) { std::cout << "FAILED: " << error.what() << std::endl; ++failures; } }
    }
    return failures ? 1 : 0;
}
