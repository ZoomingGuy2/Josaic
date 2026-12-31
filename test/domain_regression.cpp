// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

// The domain solver against the reference path: small circuits that reach each of its parts, then random ones.
#include "../src/DomainTeam.hpp"
#include "../src/DomainKernels.hpp"

#include "Input.hpp"
#include "Matrix.hpp"
#include "Output.hpp"
#include "Simulation.hpp"
#include "Transient.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <random>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace josaic::engine;

namespace {

const std::string models = R"(
.model ja jj(rtype=1, vg=2.8m, delv=0.1m, icrit=0.1m, cap=0.07p, r0=160, rn=16)
.model jb jj(rtype=0, icrit=0.1m, cap=0.05p, rn=8)
.model jc jj(rtype=0, icrit=0.08m, cap=0, rn=6)
.model jd jj(rtype=0, icrit=0.1m, cap=0.03p, rn=10, phi=0.7)
.model je jj(rtype=1, vg=0.5m, delv=0.1m, icrit=0.1m, cap=0.07p, r0=160, rn=16)
.model jf jj(rtype=1, vg=0.3m, delv=0.05m, icrit=0.05m, cap=0.04p, r0=300, rn=20)
.model jg jj(rtype=0, icrit=0.11m, cap=0.05p, rn=8)
.model jh jj(rtype=1, vg=0.6m, delv=0.1m, icrit=0.1m, cap=0.07p, r0=160, rn=16)
.model ji jj(rtype=0, icrit=0.1m, cap=0.03p, rn=10, phi=0.9)
)";

// floor: a peak below this is taken as this. An error of 0.01 rad in one step of 0.05 ps is one of 0.1 mV.
struct Column { std::vector<double> values; double floor; };
constexpr double phaseFloor = 1e-2, voltageFloor = 1e-4, currentFloor = 1e-5;
struct Run {
    std::map<std::string, Column> columns;
    std::map<std::string, std::vector<std::vector<double>>> requests; // the same values by the name they were asked for
    std::vector<int64_t> steps; // that these values belong to; empty: all from the first on
    double step = 0;
    SimulationStatistics statistics;
    std::string output;
};

const std::filesystem::path scratch = std::filesystem::temp_directory_path() / ("josaic-domains-" + std::to_string(std::random_device{}()));

bool exactDelays = false; // as with -A
Run run(const std::string& deck, const std::function<void(SimulationOptions&)>& choose, bool write = false) {
    const auto file = scratch.string() + ".cir", written = scratch.string() + ".csv";
    { std::ofstream(file) << "* domains\n.option seed=123\n" << deck << "\n.end\n"; }
    Input input(AnalysisType::Phase, 0, true);
    input.accurateDelays = exactDelays;
    input.parse_input(file);
    input.netlist.expand_maindesign(input.parameters);
    Transient::identify_simulation(input.controls, input.transSim, input.parameters);
    Matrix matrix;
    matrix.create_matrix(input);
    find_relevant_traces(input, matrix);
    SimulationOptions options;
    options.retainLineHistories = false;
    choose(options);
    Simulation simulation(input, matrix, options);
    Run r;
    r.step = input.transSim.tstep();
    r.statistics = simulation.statistics();
    r.steps = simulation.results.storedSteps;
    if (write) {
        input.output_files.clear();
        input.output_files.emplace_back(written);
        Output output(input, matrix, simulation, true);
        std::stringstream text;
        { std::ifstream f(written); text << f.rdbuf(); } // closed again, or Windows would not remove it
        r.output = text.str();
        std::filesystem::remove(written);
        std::filesystem::remove(file);
        return r;
    }
    std::vector<char> wanted(static_cast<size_t>(matrix.branchIndex), 0), voltage(wanted);
    const auto want = [&](const RelevantTrace& t) { for (const auto& k : {t.index1, t.index2, t.variableIndex}) { if (k) { wanted[*k] = 1; } } };
    for (const auto& t : matrix.relevantTraces) { want(t); if (t.subtract) { want(*t.subtract); } }
    for (const auto k : matrix.components.junctionIndices) { voltage[std::get<JJ>(matrix.components.devices[k]).variableIndex_] = 1; }
    for (size_t k = 0; k < wanted.size(); ++k) {
        if (wanted[k]) { r.columns["x" + std::to_string(k)] = {simulation.results.xVector[k].value(), k < matrix.nm.size() ? phaseFloor : voltage[k] ? voltageFloor : currentFloor}; }
    }
    for (size_t k = 0; k < simulation.results.sourceCurrents.size(); ++k) {
        if (const auto& s = simulation.results.sourceCurrents[k]) { r.columns["source" + std::to_string(k)] = {*s, currentFloor}; }
    }
    for (const auto& t : matrix.relevantTraces) {
        auto& values = r.requests[*t.deviceLabel];
        if (!values.empty()) { continue; } // asked for twice
        for (const auto& k : {t.index1, t.index2, t.variableIndex}) { if (k) { values.push_back(simulation.results.xVector[*k].value()); } }
        if (t.sourceIndex) { values.push_back(simulation.results.sourceCurrents[*t.sourceIndex].value()); }
    }
    for (const auto& [k, phases] : simulation.results.phaseBefore) { r.columns["before" + std::to_string(k)] = {{phases[0], phases[1]}, phaseFloor}; }
    std::filesystem::remove(file);
    return r;
}
Run reference(const std::string& deck) { return run(deck, [](auto& o) { o.referenceMode = true; }); }
Run domains(const std::string& deck, double restTolerance = 1e-12) { return run(deck, [&](auto& o) { o.domains = true; o.restTolerance = o.tunnelRestTolerance = restTolerance; }); }

void require(bool condition, const std::string& message) { if (!condition) { throw std::runtime_error(message); } }

// Largest error of any recorded value as a share of its peak.
double difference(const Run& a, const Run& b, const std::string& name) {
    require(a.step == b.step, name + ": different steps");
    require(!a.columns.empty() && a.columns.size() == b.columns.size(), name + ": different columns");
    double worst = 0;
    for (const auto& [k, x] : a.columns) {
        const auto& y = b.columns.at(k).values;
        require(x.values.size() == y.size() && !y.empty(), name + ": different lengths");
        double peak = x.floor, error = 0;
        for (size_t i = 0; i < y.size(); ++i) {
            require(std::isfinite(y[i]), name + ": not finite");
            peak = std::max(peak, std::abs(x.values[i]));
            error = std::max(error, std::abs(x.values[i] - y[i]));
        }
        worst = std::max(worst, error / peak);
    }
    return worst;
}

// Requests for every node and every current of a deck, outside of its subcircuits.
std::string everything(const std::string& deck) {
    std::istringstream lines(deck);
    std::set<std::string> nodes;
    std::string line, requests;
    bool inside = false;
    while (std::getline(lines, line)) {
        std::istringstream words(line);
        std::string name, node;
        words >> name;
        if (name == ".subckt" || name == ".ends") { inside = name == ".subckt"; }
        if (inside || name.empty() || std::string("BCILPRTVX").find(name[0]) == std::string::npos) { continue; }
        if (name[0] == 'X') { words >> node; } else { requests += ".print I(" + name + ")\n"; }
        if (name[0] == 'B') { requests += ".print V(" + name + ")\n"; }
        for (int k = name[0] == 'T' ? 4 : 2; k-- && words >> node;) { nodes.insert(node); }
    }
    nodes.erase("0");
    for (const auto& n : nodes) { requests += ".print P(" + n + ")\n"; }
    return requests;
}

// What is recorded and how long a run takes must not change a single bit of the waveforms.
void require_same(const Run& a, const Run& b, const std::string& name) {
    require(a.step == b.step && !a.requests.empty(), name + ": different steps or nothing to compare");
    for (const auto& [request, x] : a.requests) {
        const auto found = b.requests.find(request);
        require(found != b.requests.end() && found->second.size() == x.size(), name + ": " + request + " is missing");
        for (size_t k = 0; k < x.size(); ++k) {
            const auto& y = found->second[k];
            for (size_t i = 0; i < y.size(); ++i) {
                const size_t step = b.steps.empty() ? i : static_cast<size_t>(b.steps[i]);
                if (step < x[k].size()) { require(x[k][step] == y[i], name + ": " + request + " changed at step " + std::to_string(step)); }
            }
        }
    }
}
Run check_passive(const std::string& name, const std::string& deck) {
    const Run plain = domains(deck), full = domains(deck + everything(deck));
    require_same(plain, full, name + " with everything recorded");
    static const std::regex times(R"((\.tran \S+ )([0-9.]+)p 0 ([0-9.]+)p)");
    std::smatch m;
    require(std::regex_search(deck, m, times), name + ": no times");
    const double stop = std::stod(m.str(2)), every = std::stod(m.str(3));
    const auto with = [&](double length, double start, double spacing) {
        const auto deckNow = m.prefix().str() + m.str(1) + std::to_string(length) + "p " + std::to_string(start) + "p " + std::to_string(spacing) + "p" + m.suffix().str();
        return run(deckNow, [](auto& o) { o.domains = true; o.outputSamplesOnly = true; o.tunnelRestTolerance = o.restTolerance; });
    };
    require_same(plain, with(0.45 * stop, 0, every), name + " with an earlier end");
    require_same(plain, with(1.3 * stop, 0, every), name + " with a later end");
    const Run few = with(stop, 0.4 * stop, 1.37);
    require(!few.steps.empty(), name + ": all steps were stored");
    require_same(plain, few, name + " with few steps recorded");
    return full;
}

// Runs a deck both ways, compares all its nodes and currents, and returns the statistics of the domain solver.
SimulationStatistics check(const std::string& name, const std::string& deck, double tolerance = 1e-9) {
    const Run expected = reference(models + deck + everything(deck)), actual = check_passive(name, models + deck);
    require(actual.statistics.domains > 0, name + ": domains not used: " + actual.statistics.domainsDeclined);
    const double worst = difference(expected, actual, name);
    std::cout << name << ": " << worst << " (domains " << actual.statistics.domains << ", groups " << actual.statistics.domainGroups
              << ", awake " << actual.statistics.awakeShare << ", steps beyond a gap " << actual.statistics.gapSteps << ")\n";
    require(worst <= tolerance, name + ": error too large");
    return actual.statistics;
}

// Runs a deck with and without rest: what is at rest must not be missed.
SimulationStatistics check_rest(const std::string& name, const std::string& deck, double tolerance = 1e-9) {
    const Run expected = domains(models + deck, 0), actual = domains(models + deck);
    require(expected.statistics.domains > 0 && expected.statistics.awakeShare == 1, name + ": domains not used, or at rest without being asked");
    require(actual.statistics.awakeShare < 1, name + ": nothing came to rest");
    const double worst = difference(expected, actual, name);
    std::cout << name << ": " << worst << " (separators " << actual.statistics.separators << ", awake " << actual.statistics.awakeShare << ")\n";
    require(worst <= tolerance, name + ": error too large");
    return actual.statistics;
}

std::string repeat(int count, const std::function<std::string(int)>& line) {
    std::string s;
    for (int k = 0; k < count; ++k) { s += line(k); }
    return s;
}

// ---- every kind of branch, and what may be in parallel or in series with it
// Several threads that share the steps must not change a single bit, however many of them are at work.
SimulationStatistics check_threads(const std::string& name, const std::string& deck, double restTolerance = 1e-12) {
    const auto with = [&](unsigned count) { return run(deck, [&](auto& o) { o.domains = true; o.restTolerance = restTolerance; o.stepThreads = count; o.stepThreadsVary = count > 1; }); };
    const Run one = with(1), several = with(4);
    const auto &a = one.statistics, &b = several.statistics;
    require(b.domains > 0, name + ": domains not used: " + b.domainsDeclined);
    require(a.workers == 1 && b.workers == 4 && b.sharedSteps > 0.5, name + ": the threads were not used");
    require(one.step == several.step && a.awakeShare == b.awakeShare && a.gapSteps == b.gapSteps && one.columns.size() == several.columns.size(), name + ": another run with several threads");
    for (const auto& [k, x] : one.columns) { require(x.values == several.columns.at(k).values, name + ": " + k + " differs with several threads"); }
    return b;
}
void branches() {
    check("shunted junctions", R"(
I1 0 1 PULSE(0 0.35m 2p 1p 1p 3p 12p)
L1 1 2 1p
B1 2 0 ja
R1 2 0 5
L2 2 3 2p
B2 3 0 jb
C2 3 0 0.05p
L3 3 4 2p
B3 4 0 ja AREA=1.4
R3 4 0 6
C3 4 0 0.02p
B4 0 4 jb
L4 4 5 3p
B5 5 0 jd
B6 0 5 jd AREA=0.8
R5 5 6 3
L6 6 0 1p
C6 5 7 0.1p
R7 7 0 10
V8 8 0 SIN(0 0.3m 100g)
R8 8 5 20
B9 5 9 jc
L9 9 0 2p
.tran 0.05p 40p 0 0.05p
.print P(2)
.print V(3)
.print I(B1)
.print I(B2)
.print I(B3)
.print I(B4)
.print I(B5)
.print I(B6)
.print I(B9)
.print I(R1)
.print I(C2)
.print I(C3)
.print I(R3)
.print I(R5)
.print I(R8)
.print I(C6)
.print I(L4)
.print I(L9)
.print I(V8)
.print V(B3)
.print P(B9)
.print P(4,5)
.print I(I1)
)");
    check("transmission lines", R"(
V1 1 0 PWL(0 0 2p 0 3p 0.5m 6p 0.5m 7p 0)
T1 1 0 2 0 Z0=5 TD=0.05p
R2 2 0 5
B2 2 0 ja
L2 2 3 2p
T3 3 0 4 5 Z0=8 TD=1.3p
R4 4 0 8
L5 5 0 1p
T6 4 0 6 0 Z0=8 TD=0.05p
C6 6 0 0.02p
R7 4 7 6
T7 7 0 8 0 Z0=6 TD=2.5p
V8 8 9 DC 0.1m
R9 9 0 6
.tran 0.05p 40p 0 0.05p DST
.print P(2)
.print V(4)
.print V(8)
.print I(T1)
.print I(T3)
.print I(T6)
.print I(T7)
.print I(R4)
.print I(V1)
.print I(V8)
.print I(B2)
)");
    // Coil 1 is coupled to more coils than are inverted together, so its current stays an unknown.
    check("coupled coils", R"(
I1 0 1 SIN(0 0.2m 60g 1p)
L1 1 2 3p
R1 2 0 4
)" + repeat(14, [](int k) {
        const std::string n = std::to_string(k + 10), next = std::to_string(k + 11);
        return "L" + n + " " + n + " " + next + " 2p\nB" + n + " " + next + " 0 ja\nR" + n + " " + next + " 0 5\nK" + n + " L1 L" + n + " 0." + std::to_string(k % 5 + 1) + "\n"
             + ".print P(" + next + ")\n.print I(L" + n + ")\n";
    }) + R"(
L30 10 0 1p
L31 30 0 2p
L32 30 0 2p
R30 30 0 3
K30 L30 L31 0.3
K31 L31 L32 -0.2
.tran 0.05p 40p 0 0.05p
.print I(L1)
.print I(L31)
.print I(L32)
.print V(1)
)");
    // Coils in a row, each coupled to the next: too many to be inverted together, so some are taken out.
    check("row of coupled coils", "I1 0 n0 SIN(0 0.2m 60g 1p)\n" + repeat(60, [](int k) {
        const std::string a = std::to_string(k), b = std::to_string(k + 1);
        return "L" + b + " n" + a + " n" + b + " 2p\nB" + b + " n" + b + " 0 jb\nR" + b + " n" + b + " 0 6\n" + (k ? "K" + b + " L" + a + " L" + b + " 0.2\n" : "") + (k % 7 ? "" : ".print I(L" + b + ")\n.print P(n" + b + ")\n");
    }) + ".tran 0.05p 40p 0 0.05p\n");
    check("shorts and coils in series", R"(
I1 0 1 PULSE(0 0.3m 2p 1p 1p 3p 12p)
L1 1 2 1p
L2 2 3 1.5p
L3 3 4 0.5p
B1 4 0 ja
R1 4 0 5
V5 4 5 DC 0
R6 5 6 0
L7 6 7 0
B7 7 0 jb
R7 7 0 4
I8 0 5 PWL(0 0 5p 0.05m)
V9 5 9 DC 0
L9 9 0 7p
L10 0 11 1p
L11 11 12 2p
L12 12 0 1p
K12 L11 L3 0.3
.tran 0.05p 40p 0 0.05p
.print I(V5)
.print I(R6)
.print I(L7)
.print I(V9)
.print I(L2)
.print I(L11)
.print P(2)
.print P(3)
.print V(6)
.print I(B7)
)");
    // Nodes and coils that the solver does without, so that it has to work out their values only because they are recorded.
    check("coils in a row, coupled among themselves", R"(
I1 0 1 SIN(0 0.3m 70g 1p)
B1 1 0 ja
R1 1 0 6
L1 1 2 2p
L2 2 3 3p
L3 3 4 1p
K1 L1 L2 0.3
K2 L2 L3 -0.2
K3 L1 L3 0.15
B2 4 0 jb
R2 4 0 5
L4 4 5 2p
L5 5 6 1.5p
L6 6 7 1p
K4 L4 L6 0.4
K5 L5 L6 -0.3
R7 7 0 3
L7 1 8 1p
L8 8 9 2p
K6 L7 L8 -0.35
C9 9 0 0.1p
.tran 0.05p 40p 0 0.05p
.print P(1)
)");
    check("hubs and open ends", R"(
I1 0 1 PULSE(0 0.35m 2p 1p 1p 3p 12p)
B1 1 0 ja
R1 1 0 5
L1 1 h 2p
L2 h 2 3p
L3 h 3 1p
L4 h 4 4p
B2 2 0 jb
R2 2 0 4
B3 3 0 jb
R3 3 0 6
L5 4 5 1p
L6 4 6 2p
L7 5 6 1p
R6 6 0 3
L8 h o1 1p
L9 o1 o2 2p
K1 L9 L2 0.3
K2 L8 L3 0.2
I5 0 5 PWL(0 0 4p 0.05m)
L10 7 0 2p
L11 7 8 1p
L12 8 0 3p
K3 L10 L1 0.25
K4 L11 L12 0.3
.tran 0.05p 40p 0 0.05p
.print P(1)
)");
    // The front end merges parallel capacitors, but not if one of them is recorded.
    check("parallel capacitors", R"(
I1 0 1 PULSE(0 0.35m 2p 1p 1p 3p 12p)
C1 1 0 0.0123p
C2 0 1 0.0311p
B1 1 0 jc
C3 1 0 0.0077p
R1 1 0 5
L1 1 2 2p
C4 1 2 0.0213p
C5 2 1 0.0171p
B2 2 0 ja
R2 2 0 6
C6 2 0 0.0091p
C7 2 0 0.0057p
.tran 0.05p 40p 0 0.05p
.print P(1)
.print V(2)
)");
    check("sources", R"(
V1 1 0 PWS(0 0 3p 0.2m 9p 0.05m)
R1 1 2 4
B1 2 0 ja
P2 3 0 PWL(0 0 5p 0 9p 3)
L2 3 2 8p
V3 2 4 EXP(0 0.2m 4p 2p 12p 3p)
B4 4 0 jb
R4 4 5 3
I4 0 5 SIN(0.01m 0.1m 80g 3p 0 3)
L5 5 6 2p
V6 6 7 DC 0.15m
R7 7 0 6
C7 7 0 0.1p
V8 8 0 PULSE(0 0.4m 2p 0.5p 0.5p 2p 7p)
C8 8 7 0.05p
I9 0 9 PWL(0 0.05m 20p 0.05m)
L9 9 10 2p
L10 10 2 2p
.tran 0.05p 40p 0 0.05p
.print P(2)
.print P(4)
.print V(7)
.print I(V1)
.print I(P2)
.print I(V3)
.print I(V6)
.print I(V8)
.print I(C8)
.print I(L9)
.print I(L5)
.print I(R4)
.print V(9)
.print V(R1)
)");
}

// ---- many equal cells, which are processed four at a time, and the equations between them
std::string junction_line(int apart, const std::string& source, const std::function<std::string(int)>& junction, const std::function<std::string(int)>& bias) {
    // apart: a delay line in place of every so-many-th inductor
    return "I0 0 0a " + source + "\nL0 0a 0 2p\n" + repeat(240, [&](int k) {
        const std::string a = std::to_string(k), b = std::to_string(k + 1);
        return (apart && k % apart == apart - 1 ? "T" + b + " " + a + "a 0 " + b + "a 0 Z0=4 TD=0.4p\n" : "L" + b + " " + a + "a " + b + "a 2p\n")
             + "B" + b + " " + b + "a 0 " + junction(k) + "\nR" + b + " " + b + "a 0 4\nI" + b + " 0 " + b + "a " + bias(k) + "\n"
             + (k != 0 && k != 25 && k != 47 && k != 113 && k != 160 ? "" : ".print P(" + b + "a)\n.print I(B" + b + ")\n.print I(R" + b + ")\n.print V(" + b + "a)\n");
    });
}
void source_packets() {
#ifdef JOSAIC_DOMAIN_ENGINE
    // The clock fast path must give exactly the same answers as a dense
    // product, including the switch in accumulation order after row six.
    alignas(32) double A[4 * 12 * 3], zeros[4 * 12]{}, direct[4 * 12], dense[4 * 12];
    const double signals[] = {0.3, 2.7, -0.13}, values[] = {-0.13, 0.3, 2.7};
    const int indices[] = {2, 0, 1};
    for (int k = 0; k < 4 * 12 * 3; ++k) { A[k] = (k % 17 - 8) / 13.0; }
    for (int rows = 1; rows <= 12; ++rows) {
        for (int n = 1; n <= 3; ++n) {
            josaic::engine::domains::mix_few(A, rows, signals, indices, n, direct);
            josaic::engine::domains::combine(A, rows, values, n, zeros, dense);
            require(std::equal(direct, direct + 4 * rows, dense), "Small clock mix changed rounding");
        }
    }
#endif
}
void repeated_plans() {
    // Change sources, numerical coefficients, which cells are identical,
    // and finally the topology. Reuse must always agree with a fresh search.
    const auto deck = [](int apart, int area, int oddArea, int bias) {
        return models + junction_line(apart, "PULSE(0 0.1m 1p 1p 1p 3p 8p)",
            [&](int k) { return "jb AREA=" + std::to_string(k % 2 ? oddArea : area); },
            [&](int k) { return "PWL(0 0 3p " + std::to_string(bias + k % 3) + "u)"; })
            + ".tran 0.05p 10p 0 0.05p\n";
    };
    SimulationWorkspace workspace;
    for (const auto& d : {deck(0, 2, 2, 30), deck(0, 2, 2, 60), deck(0, 3, 3, 60),
                          deck(0, 2, 3, 60), deck(5, 2, 3, 60), deck(0, 2, 2, 30)}) {
        const auto fresh = domains(d);
        const auto reused = run(d, [](auto& o) { o.domains = true; o.reuseDomainWeight = true; });
        require(fresh.statistics.domains > 0 && fresh.statistics.domainGroups == reused.statistics.domainGroups
                && fresh.statistics.separators == reused.statistics.separators, "Reused division differs from a fresh search");
        require(!fresh.requests.empty() && fresh.requests == reused.requests, "Reusing a partition weight changed the waveforms");
        const auto session = run(d, [&](auto& o) {
            o.domains = true;
            o.reuseDomainWeight = true;
            o.workspace = &workspace;
        });
        require(workspace.division && workspace.buffers, "Missing session plan or storage");
        require(session.statistics.domains == fresh.statistics.domains && session.requests == fresh.requests,
                "Reusing a session changed the waveforms");
    }
}
void stacks() {
    const auto even = [](int) { return "jb AREA=2"; };
    const auto bias = [](int k) { return "PWL(0 0 5p " + std::to_string(130 + k % 11) + "u)"; };
    // The pulse finds most of the line at rest.
    const std::string pulse = "PULSE(0 0.5m 60p 1p 1p 4p 40p)", end = ".tran 0.05p 150p 0 0.05p\n";
    const auto parts = check("connected cells", junction_line(0, pulse, even, bias) + end, 1e-8);
    require(parts.domains > 8 && parts.domainGroups < parts.domains, "The line was not cut into equal parts");
    require(parts.awakeShare < 0.8, "The line did not come to rest");
    const auto separate = check("cells between delay lines", junction_line(10, pulse, even, bias) + end, 1e-8);
    require(separate.domains > 20 && separate.domainGroups < separate.domains * 2 / 3, "Equal parts were not put together");
    require(separate.awakeShare < 0.99, "The parts between lines did not come to rest");
    // Cells that differ in a single value must not be mistaken for equal ones.
    check("almost equal cells", "IS 0 0a PULSE(0 0.5m 4p 1p 1p 4p 40p)\nRS 0a 0 4\n" + repeat(16, [](int k) {
        const std::string n = std::to_string(k), a = n + "a", b = n + "b", c = n + "c", d = n + "d", e = std::to_string(k + 1) + "a";
        const auto value = [&](int which, const std::string& usual, const std::string& other) { return k == which ? other : usual; };
        return "B1" + n + " " + a + " 0 jb\nR1" + n + " " + a + " 0 " + value(1, "4", "4.6") + "\nL1" + n + " " + a + " " + b + " " + value(2, "2p", "2.4p") + "\nB2" + n + " " + value(3, b + " 0 ", "0 " + b + " ") + value(4, "jb", "jg") + "\nR2" + n + " " + b + " 0 4\n"
             + "C2" + n + " " + b + " 0 " + value(5, "0.02p", "0.03p") + "\nL2" + n + " " + b + " " + c + " 2p\nK" + n + " L1" + n + " L2" + n + " " + value(6, "0.1", "0.25") + "\nB3" + n + " " + c + " 0 " + value(7, "jd", "ji") + "\nR3" + n + " " + c + " 0 5\n"
             + "R4" + n + " " + b + " " + d + " 3\nL4" + n + " " + d + " 0 " + value(8, "1p", "1.7p") + "\nI" + n + " 0 " + b + " PWL(0 0 5p 0.1m)\nT" + n + " " + c + " 0 " + e + " 0 Z0=" + value(9, "4", "5") + " TD=0.4p\n";
    }) + "RE 16a 0 4\n.print P(1a)\n.tran 0.05p 60p 0 0.05p\n");
    // Small currents that jump in one of the steps in which rest is looked for, each in another part of the line.
    check("jumps beside parts at rest", junction_line(0, "DC 0", even, [](int k) {
        const double at = 0.05 * 64 * (6 + k / 10);
        return k % 10 ? std::string("PWL(0 0 5p 0.1m)") : "PWL(0 0 5p 0.1m " + std::to_string(at - 0.03) + "p 0.1m " + std::to_string(at - 0.01) + "p 0.11m)";
    }) + end, 1e-8);
    // Several junctions beyond their gap at once, some of them in different parts.
    const auto driven = check("parts with junctions beyond their gap", junction_line(0, pulse, [](int k) { return k / 8 % 2 ? "jb AREA=2" : "je AREA=2"; }, [](int k) {
        return k > 90 && k < 170 ? "SIN(0.1m 0.4m " + std::to_string(20 + k % 3) + "g 5p)" : std::string("PWL(0 0 5p 0.1m)");
    }) + ".tran 0.05p 60p 0 0.05p\n", 1e-7);
    require(driven.gapSteps > 200, "The gap was not reached");
}

// ---- parts of the circuit that have come to rest
// Junctions between inductors, with several levels of separators. Small currents jump in single places.
std::string mesh(int side) {
    const auto place = [&](int x, int y) { return "n" + std::to_string(x + side * y); };
    std::ostringstream deck;
    for (int y = 0, k = 0; y < side; ++y) {
        for (int x = 0; x < side; ++x, ++k) {
            const auto n = place(x, y);
            deck << "B" << k << " " << n << " 0 jb AREA=3\nR" << k << " " << n << " 0 2\n";
            if (x) { deck << "L" << k << "x " << n << " " << place(x - 1, y) << " 9p\n"; }
            if (y) { deck << "L" << k << "y " << n << " " << place(x, y - 1) << " 9p\n"; }
            if (x % 7 != 3 || y % 7 != 3) { continue; }
            deck << "I" << k << " 0 " << n << " PWL(0 0";
            for (int j = 0; j < 4; ++j) { const double at = 3.2 * (3 + x / 7 + 4 * (y / 7) + 9 * j); deck << " " << at - 0.03 << "p " << (j % 2) * 20 << "u " << at - 0.01 << "p " << (1 - j % 2) * 20 << "u"; }
            deck << ")\n.print P(" << n << ")\n.print P(" << place(x + 2, y + 1) << ")\n.print V(" << place(x - 2, y + 3) << ")\n.print I(L" << k << "x)\n";
        }
    }
    return deck.str();
}
void rest() {
    // A source that jumps in any step around the one in which rest is looked for.
    for (int step = 189; step <= 195; ++step) {
        const double start = 0.05 * step - 0.01;
        std::ostringstream deck;
        deck << "L1 1 2 0.8p\nR1 2 0 5.8\nB1 1 3 ja\nL2 4 5 0.8p\nR2 5 0 5.8\n"
             << "I1 0 1 PWL(0 0 " << start << "p 0 " << start + 0.005 << "p -4u)\n"
             << "I2 6 0 PWL(0 0 " << start + 2 << "p 0 " << start + 2.005 << "p 0.1m)\nR3 6 0 3\nL3 6 7 3p\nB3 7 0 jb\n"
             << ".tran 0.05p 20p 0 0.05p\n.print P(1)\n.print P(3)\n.print P(4)\n.print V(6)\n.print I(L3)\n.print I(R1)\n";
        require(check("source in step " + std::to_string(step), deck.str()).awakeShare < 1, "Nothing came to rest");
    }
    // An open line that rings with a period of four steps looks still to someone who looks every 64 steps.
    check("ringing line", R"(
I1 0 1 PWL(0 0 1p 0 1.1p 0.1m 1.2p 0)
R1 1 0 20
T1 1 0 2 0 Z0=20 TD=0.5p
T2 2 0 3 0 Z0=60 TD=0.1p
R3 3 4 1000
B4 4 0 jb
L5 5 0 1p
R5 5 0 1
.tran 0.1p 60p 0 0.1p DST
.print V(2)
.print V(3)
.print I(T2)
.print P(4)
.print V(5)
)", 1e-8);
    // Most of a mesh is at rest. Every phase counts as 0.01 rad at least, so this allows errors of some 1e-11 rad, at any
    // time step.
    require(check("mesh", mesh(28) + ".tran 0.05p 60p 0 0.05p\n", 3e-9).separators > 60, "The mesh was not cut into parts");
    for (const std::string step : {"0.05p 150p", "0.02p 60p", "0.005p 30p"}) { check_rest("mesh, step and time " + step, mesh(28) + ".tran " + step + " 0 0.05p\n"); }
    // Long networks with small currents that jump, now here and now there, in steps in which rest is looked for.
    for (int seed = 1; seed <= 8; ++seed) {
        std::mt19937_64 random(seed);
        const auto integer = [&](int a, int b) { return a + static_cast<int>(random() % static_cast<uint64_t>(b - a + 1)); };
        const int count = integer(1000, 2400), jumps = 24;
        std::ostringstream deck;
        const auto jump = [&](const std::string& node, int check, int size) { deck << " 0 " << node << " PWL(0 0 " << 3.2 * check - 0.03 << "p 0 " << 3.2 * check - 0.01 << "p " << size << "u)\n"; };
        for (int k = 0; k < count; ++k) {
            const std::string n = "n" + std::to_string(k);
            deck << "B" << k << " " << n << " 0 " << (k % 3 ? "jb AREA=2" : "ja") << "\nR" << k << " " << n << " 0 3\n";
            if (k) { deck << "L" << k << " " << n << " n" << std::max(0, k - integer(1, 3)) << " " << integer(1, 3) << "p\n"; }
            if (k > 40 && integer(0, 20) == 0) { deck << "LX" << k << " " << n << " n" << k - integer(4, 40) << " 4p\n"; }
        }
        for (int k = 0; k < jumps; ++k) { deck << "I" << k; jump("n" + std::to_string(integer(0, count - 1)), 6 + 2 * k, integer(2, 40)); }
        if (seed % 2) { // one more enters where only inductors meet, too many to be put into one part
            for (int k = 0; k < 16; ++k) { deck << "LH" << k << " hub n" << integer(0, count - 1) << " 30p\n"; }
            deck << "IH";
            jump("hub", 30, 100);
        }
        for (int k = 0; k < 60; ++k) { deck << ".print P(n" << integer(0, count - 1) << ")\n"; }
        check_rest("network " + std::to_string(seed), deck.str() + ".tran 0.05p 200p 0 0.05p\n");
        if (seed <= 2) { check_threads("threads, network " + std::to_string(seed), models + deck.str() + ".tran 0.05p 200p 0 0.05p\n"); }
    }
    // Inductors alone have no operators of their own, only equations between parts, which here take several blocks.
    const std::string ladder = "B1 b 0 jb\nRB b 0 4\nIB 0 b PWL(0 0 2p 60u)\n" + repeat(150, [](int k) {
        const std::string a = std::to_string(k), b = std::to_string(k + 1);
        return "L" + a + " l" + a + " l" + b + " 1p\nLG" + a + " l" + a + " 0 40p\n" + (k % 30 == 7 ? "I" + a + " 0 l" + a + " PWL(0 0 " + std::to_string(47 + k / 15) + "p 0 " + std::to_string(47 + k / 15) + ".01p 50u)\n" : "")
             + (k % 10 ? "" : ".print P(l" + a + ")\n");
    }) + "LEND l150 0 5p\n.print P(b)\n.tran 0.05p 60p 0 0.05p\n";
    check("inductors alone", ladder);
    check_rest("inductors alone, at rest", ladder);
    check_threads("threads, inductors alone", models + ladder);
    // The same for a small circuit.
    check("star", "I0 0 hub PWL(0 0 63.98p 0 63.99p 0.4m)\n" + repeat(18, [](int k) {
        const std::string n = std::to_string(k + 1);
        return "LS" + n + " hub s" + n + " 9p\nLT" + n + " s" + n + " a" + n + " 4p\nBS" + n + " a" + n + " 0 jb\nRS" + n + " a" + n + " 0 4\n"
             + repeat(5, [&](int j) { const std::string a = "a" + n + (j ? "x" + std::to_string(j) : ""), b = "a" + n + "x" + std::to_string(j + 1); return "L" + b + " " + a + " " + b + " 3p\nB" + b + " " + b + " 0 jb\nR" + b + " " + b + " 0 4\n"; })
             + ".print P(a" + n + ")\n";
    }) + ".print V(hub)\n.tran 0.05p 90p 0 0.05p\n");
    // A wave that wakes one part after the other, and the same run without any rest.
    const std::string line = models + "V0 0a 0 PULSE(0 0.8m 20p 1p 1p 2p 60p)\nR0 0a 1a 2\n" + repeat(24, [](int k) {
        const std::string a = std::to_string(k + 1), b = std::to_string(k + 2);
        return "T" + a + " " + a + "a 0 " + b + "a 0 Z0=4 TD=" + (k % 2 ? "0.05p" : "1.2p") + "\nB" + a + " " + b + "a 0 jb\nR" + a + " " + b + "a 0 " + (k % 3 ? "40" : "9") + "\n.print P(" + b + "a)\n.print V(" + b + "a)\n";
    }) + ".tran 0.05p 150p 0 0.05p\n";
    const Run expected = reference(line), actual = domains(line), restless = domains(line, 0);
    require(actual.statistics.awakeShare < 0.9 && restless.statistics.awakeShare == 1, "Rest was not exercised");
    require(difference(expected, actual, "wave") < 1e-8 && difference(expected, restless, "wave without rest") < 1e-8, "Rest changes the result");
}

// ---- noise uses the same random numbers
void noise() {
    const std::string ladder = repeat(9, [](int k) {
        const std::string a = std::to_string(k), b = std::to_string(k + 1);
        return "L" + b + " " + a + "a " + b + "a 2p\nB" + b + " " + b + "a 0 " + (k % 3 ? "ja" : "jb") + "\nR" + b + " " + b + "a 0 5\nI" + b + " 0 " + b + "a DC 60u\n.print P(" + b + "a)\n.print I(B" + b + ")\n.print I(R" + b + ")\n";
    });
    const std::string deck = ".temp 4.2\n.neb 1t\nL0 0a 0 2p\n" + ladder + "V9 v 0 SIN(0 0.1m 50g)\nRV v 9a 12\n.print I(V9)\n";
    check("noise", deck + ".tran 0.05p 60p 0 0.05p\n");
    check("noise from the start", deck + ".tran 0.05p 60p 0 0.05p DST\n");
    check("noise with a new number in every step", ".neb 20t\n" + deck.substr(0, deck.find(".neb")) + deck.substr(deck.find('\n', deck.find(".neb"))) + ".tran 0.05p 60p 0 0.05p\n");
    // Shot and 1/f noise depend on the phase of the junction. It can be one of several equal ones, behind coils or between
    // two nodes, have an offset, a voltage that sources alone set, or a temperature of its own.
    const std::string places = ".temp 4.2\n.model jk jj(rtype=1, vg=2.8m, delv=0.1m, icrit=0.1m, cap=0.07p, r0=160, rn=16, phi=0.7, kf=1e-4)\n.model jl jj(rtype=0, icrit=0.05m, cap=0.03p, rn=9, kf=0.3)\n" + repeat(9, [](int k) {
        const std::string n = std::to_string(k);
        return "I" + n + " 0 a" + n + " PULSE(0 0.3m 2p 1p 1p 3p 14p)\nBA" + n + " a" + n + " 0 ja\nRA" + n + " a" + n + " 0 5\nLA" + n + " a" + n + " b" + n + " 2p\nBB" + n + " b" + n + " 0 jk AREA=0.9\nRB" + n + " b" + n
             + " 0 6\nLB" + n + " b" + n + " c" + n + " 1p\nBC" + n + " c" + n + " d" + n + " ja AREA=1.1\nLC" + n + " d" + n + " 0 3p\nBD" + n + " a" + n + " b" + n + " jk AREA=0.3\nBE" + n + " c" + n + " 0 jl\n";
    }) + R"(V1 v1 0 PWL(0 0 2p 1.9m)
B1 v1 0 jk
V2 0 v2 PWL(0 0 2p 2.8m)
B2 v2 0 ja
V3 v3 0 PWL(0 0 2p -4m)
B3 v3 0 jk TEMP=2
IE 0 e PWL(0 0 5p 0.2m)
B4 e 0 ja TEMP=0
B5 0 e jk TEMP=7
RE e 0 8
.print P(b0)
.print I(BC3)
.print I(BB7)
.print I(B1)
.print I(V3)
.print V(e)
)";
    for (const std::string kinds : {"quantum", "shot", "flicker", "quantum,shot", "all"}) { check("noise: " + kinds, places + ".option noise=" + kinds + "\n.neb 5t\n.tran 0.05p 40p 0 0.05p\n"); }
    for (const std::string kinds : {"shot,flicker", "all"}) { check("noise from the start: " + kinds, places + ".option noise=" + kinds + "\n.neb 1t\n.tran 0.05p 40p 0 0.05p DST\n"); }
}

// ---- junctions beyond their gap
void gaps() {
    const auto one = check("one junction through its gap", "B1 1 0 ja\nR1 1 0 40\nI1 0 1 PWL(0 0 5p 0 60p 0.4m)\n.tran 0.05p 60p 0 0.05p\n.print V(1)\n.print P(1)\n.print I(B1)\n");
    require(one.gapSteps > 100, "The gap was not reached");
    require(check("equal but for the gap", repeat(4, [](int k) {
        const std::string n = std::to_string(k + 1);
        return "B" + n + " " + n + " 0 " + (k % 2 ? "jh" : "je") + "\nR" + n + " " + n + " 0 40\nI" + n + " 0 " + n + " PWL(0 0 5p 0 60p 0.3m)\n";
    }) + ".print V(1)\n.tran 0.05p 60p 0 0.05p\n").gapSteps > 100, "The gap was not reached");
    const std::string deck = "I0 0 0a SIN(0 0.6m 40g)\nL0 0a 0 3p\n" + repeat(12, [](int k) {
        const std::string a = std::to_string(k), b = std::to_string(k + 1);
        return "L" + b + " " + a + "a " + b + "a 2p\nB" + b + " " + b + "a " + (k % 4 == 3 ? a + "a" : "0") + " " + (k % 3 ? "je" : "jf") + "\nR" + b + " " + b + "a 0 9\nI" + b + " 0 " + b + "a PWL(0 0 9p 0.12m)\n"
             + ".print P(" + b + "a)\n.print I(B" + b + ")\n.print V(B" + b + ")\n.print I(L" + b + ")\n";
    }) + ".tran 0.05p 60p 0 0.05p\n";
    require(check("many junctions through their gaps", deck, 1e-7).gapSteps > 100, "The gap was not reached");
    for (const std::string kinds : {"thermal", "quantum", "shot", "flicker", "all"}) {
        require(check("gaps with noise: " + kinds, ".temp 4.2\n.neb 1t\n.option noise=" + kinds + "\n" + deck, 1e-7).gapSteps > 100, "The gap was not reached");
    }
    // More of them than the correction takes: another solver has to step in, with the same result.
    const std::string crowd = models + repeat(230, [](int k) {
        const std::string a = std::to_string(k + 1);
        return "B" + a + " " + a + " 0 je\nI" + a + " 0 " + a + " PWL(0 0 5p 0.3m)\nR" + a + " " + a + " 0 " + std::to_string(10 + k % 7) + "\n" + (k % 50 ? "" : ".print V(" + a + ")\n");
    }) + ".tran 0.05p 15p 0 0.05p\n";
    const Run expected = reference(crowd), actual = domains(crowd);
    require(actual.statistics.domains == 0 && !actual.statistics.domainsDeclined.empty(), "A crowd beyond the gap should end the domain solver");
    require(difference(expected, actual, "crowd") < 1e-9, "Fallback differs");
}

// ---- time step
void steps() {
    const std::string fast = models + "I1 0 1 PWL(0 0 20p 0 21p 2m)\nR1 1 0 5\nB1 1 0 jb\nL1 1 2 1p\nB2 2 0 jb\nR2 2 0 5\n.print P(1)\n.print V(2)\n.tran 0.25p 60p 0 0.25p\n";
    const Run expected = reference(fast), actual = domains(fast);
    require(actual.step < 0.2e-12 && actual.statistics.domains > 0, "The step should have been reduced");
    require(difference(expected, actual, "reduced step") < 1e-8, "Differs after a reduced step");
    // A line must take at least one step. The step is halved until the shortest one does, and no further.
    const std::string brief = "I1 0 1 PULSE(0 0.1m 2p 1p 1p 3p 12p)\nR1 1 0 5\nT1 1 0 2 0 Z0=5 TD=0.9p\nR2 2 0 9\nT2 2 0 3 0 Z0=6 TD={0.2p*0.7}\nR3 3 0 4\nC3 3 0 0.1p\n.print P(1)\n.print V(3)\n.tran 0.4p 40p 0 0.4p\n";
    const Run coarse = reference(brief), same = domains(brief);
    require(std::abs(coarse.step - 0.2e-12) < 1e-20 && same.statistics.domains > 0, "The step does not fit the shortest line");
    require(difference(coarse, same, "short line") < 1e-9, "Differs with a short line");
    const Run tiny = domains(models + "I1 0 1 DC 0.05m\nR1 1 0 5\nB1 1 0 jb\n.print P(1)\n.tran 0.0005p 0.5p 0 0.0005p\n");
    require(tiny.statistics.domains == 0, "Steps below 1 fs belong to the other solvers");
}

// ---- the output is the same if only the steps it needs are kept
void team() {
#ifdef JOSAIC_DOMAIN_ENGINE
    // Nobody passes a meeting before all others have come. An error in one thread reaches the caller, and nobody waits
    // for that thread forever.
    constexpr int size = 4, meetings = 3;
    josaic::engine::domains::Team team(size);
    require(team.size() == size, "Too few threads");
    std::mt19937_64 random(1);
    const auto below = [&](int n) { return static_cast<int>(random() % static_cast<uint64_t>(n)); };
    int64_t written[size][meetings] = {};
    for (int64_t order = 1; order <= 20000; ++order) {
        if (order % 40 == 0) { team.use(1 + below(size)); }
        const int many = team.at_work(), broken = order % 9 ? -1 : below(many), when = below(meetings + 1);
        std::string error;
        try {
            team.together([&, order](int lane) {
                bool early = false;
                for (int t = 0; t < meetings; ++t) {
                    if (lane == broken && t == when) { throw std::runtime_error("broken"); }
                    written[lane][t] = order;
                    team.arrive(lane);
                    team.await_all(lane);
                    for (int k = 0; k < many; ++k) { early |= k != broken && written[k][t] != order; }
                }
                if (lane == broken) { throw std::runtime_error("broken"); }
                team.note(lane, early ? 1 : 2 << lane);
            }, meetings);
        } catch (const std::runtime_error& e) { error = e.what(); }
        require(error == (broken < 0 ? "" : "broken"), "An error was lost");
        require(broken >= 0 || team.notes() == (2 << many) - 2, "Threads did not wait for each other");
    }
#endif
}
void threads() {
    // Pulses that wake one part after the other, through lines that take one step, two or many. Some junctions cross their gap.
    const std::string chains = repeat(12, [](int c) {
        const std::string n = "c" + std::to_string(c) + "x";
        return "V" + n + " " + n + "0 0 PULSE(0 0.8m " + std::to_string(5 + 3 * c) + "p 1p 1p 2p 45p)\n" + repeat(20, [&](int k) {
            const std::string a = n + std::to_string(k), b = n + std::to_string(k + 1), delay[] = {"0.05p", "0.1p", "1.2p"};
            return "T" + b + " " + a + " 0 " + b + " 0 Z0=4 TD=" + delay[(k + c) % 3] + "\nB" + b + " " + b + " 0 " + (k % 5 ? "jb" : "jh") + "\nR" + b + " " + b + " 0 " + (k % 3 ? "40" : "9") + "\n"
                 + (k % 4 ? "" : ".print P(" + b + ")\n.print V(" + b + ")\n");
        });
    });
    const std::string deck = models + mesh(28) + chains, end = ".tran 0.05p 60p 0 0.05p\n";
    const auto quiet = check_threads("threads", deck + end);
    require(quiet.awakeShare < 0.9 && quiet.gapSteps > 100 && quiet.separators > 60, "The circuit for the threads does too little");
    // Two ticks of the noise per step, one in every second step, and one in 25 steps.
    for (const std::string kinds : {"thermal", "all"}) {
        for (const std::string bandwidth : {"20t", "5t", "0.4t"}) { check_threads("threads, " + kinds + " noise, " + bandwidth, deck + ".temp 4.2\n.option noise=" + kinds + "\n.neb " + bandwidth + "\n" + end); }
    }
    // Tunnel junctions, and next to them some with a smooth gap. Shot noise has a filter of its own there, whose states are in
    // blocks that two threads may have to share.
    const auto replaced = [](std::string text, const std::string& what, const std::string& with) { const auto at = text.find(what); require(at != std::string::npos, "No model " + what); return text.replace(at, text.find('\n', at) - at, with); };
    const std::string tunnel = replaced(replaced(models, ".model jb ", ".model jb jj(level=3, vg=2.8m, icrit=0.1m, cap=0.05p, rn=16, r0=160)"),
                                        ".model jh ", ".model jh jj(rtype=2, vg=0.6m, delv=0.05m, icrit=0.1m, cap=0.07p, r0=160, rn=16)") + mesh(28) + chains;
    check_threads("threads, tunnel junctions", tunnel + end, 1e-8);
    for (const std::string kinds : {"shot", "all"}) {
        for (const std::string bandwidth : {"20t", "5t", "0.4t"}) { check_threads("threads, tunnel junctions with " + kinds + " noise, " + bandwidth, tunnel + ".temp 4.2\n.option noise=" + kinds + "\n.neb " + bandwidth + "\n" + end); }
    }
    // Numbers that fade to almost nothing are cut off at the same place.
    check_threads("threads, fading", models + repeat(40, [](int k) {
        const std::string n = std::to_string(k);
        return "B" + n + " " + n + " 0 jb\nR" + n + " " + n + " 0 " + std::to_string(3 + k % 4) + "\nI" + n + " 0 " + n + " PWL(0 0 1p 20u 2p 0)\n.print P(" + n + ")\n";
    }) + ".tran 0.05p 900p 0 0.05p\n", 0);
    for (const std::string noise : {"", ".temp 4.2\n.neb 5t\n.option noise=all\n"}) {
        const std::string fast = models + "I1 0 1 PWL(0 0 20p 0 21p 2m)\nR1 1 0 5\nB1 1 0 jb\nL1 1 2 1p\nB2 2 0 jb\nR2 2 0 5\n.print P(1)\n.print V(2)\n.tran 0.25p 60p 0 0.25p\n" + noise;
        require(domains(fast).step < 0.2e-12, "The step should have been reduced");
        check_threads("threads, reduced step", fast);
    }
}
void output() {
    const std::string circuit = models + R"(
I1 0 1 PULSE(0 0.35m 2p 1p 1p 3p 12p)
L1 1 2 1p
B1 2 0 ja
R1 2 0 5
T1 2 0 3 0 Z0=5 TD=1p
R3 3 0 5
.print V(1)
.print V(B1)
.print V(R3)
.print P(2)
.print P(1,3)
.print I(L1)
.print I(B1)
.print I(I1)
.print I(T1)
)";
    // Parts that come to rest, or wake up, in steps that are not needed.
    const std::string line = models + junction_line(0, "PULSE(0 0.5m 30p 1p 1p 4p 40p)", [](int) { return "jb AREA=2"; }, [](int k) { return "PWL(0 0 5p " + std::to_string(130 + k % 11) + "u)"; });
    for (const std::string window : {"0 0.4p", "7.3p 0.33p", "12p 3.2p", "0 3.2p 0.4p", "20p 0.05p"}) {
        const auto with = [&](bool fewer) { return run(line + ".tran 0.05p 70p " + window, [&](auto& o) { o.domains = true; o.outputSamplesOnly = fewer; }, true); };
        const Run all = with(false), some = with(true);
        require(all.statistics.awakeShare < 1 && !all.output.empty() && all.output == some.output, "Output of a line at rest differs for " + window);
    }
    for (const std::string window : {"0 0.05p", "0 0.4p", "7.3p 0.33p", "0.05p 5p", "29.9p 0.05p", "3p 1p 0.9p", "0 2p 5p", "12p 0.05p 0.3p"}) {
        for (const int solver : {0, 1, 2}) {
            for (const std::string start : {"", " DST"}) {
                const auto with = [&](bool fewer) {
                    return run(circuit + ".tran 0.05p 30p " + window + start, [&](auto& o) { o.domains = solver == 0; o.referenceMode = solver == 2; o.outputSamplesOnly = fewer; }, true).output; };
                const auto all = with(false);
                require(!all.empty() && all == with(true), "Output differs for " + window + start);
            }
        }
    }
}

// ---- random circuits
class Generator {
    std::mt19937_64 random;
    double uniform(double a, double b) { return a + (b - a) * std::generate_canonical<double, 53>(random); }
    int integer(int a, int b) { return a + static_cast<int>(random() % static_cast<uint64_t>(b - a + 1)); }
    bool chance(double p) { return uniform(0, 1) < p; }

  public:
    explicit Generator(uint64_t seed) : random(seed) {}
    std::string deck() {
        std::ostringstream s;
        s.precision(6);
        const bool large = chance(0.2); // with several levels of separators
        const int nodes = large ? integer(60, 200) : integer(4, 24);
        const bool cells = chance(0.5), calm = chance(0.5); // calm: nothing happens after a while
        const std::vector<std::string> kinds = {"ja", "jb", "jc", "jd", "je", "jf"};
        const auto node = [&] { return "n" + std::to_string(integer(1, nodes)); };
        const auto other = [&](const std::string& a) { std::string b; do { b = chance(0.4) ? "0" : node(); } while (a == b); return b; };
        std::vector<std::string> made;
        const auto name = [&](char c) { made.push_back(c + std::to_string(made.size() + 1)); return made.back(); };
        // Every node has a junction or a capacitor and a resistor, so that nothing floats and everything is damped.
        for (int k = 1; k <= nodes; ++k) {
            const auto n = "n" + std::to_string(k);
            if (chance(0.8)) { s << name('B') << " " << n << " 0 " << kinds[integer(0, chance(0.5) ? 1 : 5)] << " AREA=" << uniform(0.5, 2) << "\n"; }
            else { s << name('C') << " " << n << " 0 " << uniform(0.02, 0.2) << "p\n"; }
            s << name('R') << " " << n << " 0 " << uniform(2, calm ? 5 : 9) << "\n";
            if (k > 1) { s << name('L') << " " << n << " n" << integer(1, k - 1) << " " << uniform(0.5, 6) << "p\n"; }
        }
        std::vector<std::string> coils;
        for (int k = integer(0, nodes); k--;) {
            const auto a = node(), b = other(a);
            const int choice = integer(0, 5);
            switch (choice == 4 && calm && chance(0.8) ? 1 : choice) { // reflections in delay lines fade slowly
                case 0: s << name('L') << " " << a << " " << b << " " << uniform(0.5, 9) << "p\n"; coils.push_back(made.back()); break;
                case 1: s << name('R') << " " << a << " " << b << " " << uniform(1, 50) << "\n"; break;
                case 2: s << name('C') << " " << a << " " << b << " " << uniform(0.005, 0.1) << "p\n"; break;
                case 3: s << name('B') << " " << a << " " << b << " " << kinds[integer(0, 5)] << "\n"; break;
                case 4: s << name('T') << " " << a << " 0 " << (b == "0" ? a : b) << " 0 Z0=" << uniform(3, 40) << " TD=" << integer(1, 50) * 0.05 << "p\n"; break;
                default: s << "V" << k << "x x" << k << " " << b << " " << (calm ? "PULSE" : "SIN") << "(0 " << uniform(0.05, 0.4) << "m " << (calm ? "2p 1p 1p 2p 1n)" : std::to_string(integer(10, 90)) + "g)") << "\n" << name('R') << " x" << k << " " << a << " " << uniform(3, 20) << "\n";
            }
        }
        for (int k = integer(1, 4) + (large ? nodes / 12 : 0); k--;) {
            std::string at = node();
            if (chance(0.4)) { // through a coil
                const auto from = "z" + std::to_string(k);
                s << name('L') << " " << from << " " << at << " " << uniform(2, 9) << "p\n";
                coils.push_back(made.back());
                at = from;
            }
            // Some jump in one of the steps in which rest is looked for.
            const bool jump = calm && chance(0.5);
            const double start = jump ? 3.2 * integer(1, 14) - 0.03 : uniform(0, 12), rise = jump ? 0.02 : 1, high = uniform(0.02, 0.4);
            s << name('I') << " 0 " << at;
            if (calm) { s << " PWL(0 0 " << start << "p 0 " << start + rise << "p " << high << "m " << start + 4 << "p " << high << "m " << start + 5 << "p " << (chance(0.5) ? 0 : 0.03) << "m)\n"; }
            else { s << " PULSE(0 " << high << "m " << start << "p 1p 1p " << uniform(1, 5) << "p " << uniform(8, 30) << "p)\n"; }
        }
        for (size_t k = 1; k < coils.size(); ++k) { s << "K" << k << " " << coils[k - 1] << " " << coils[k] << " " << uniform(-0.4, 0.4) << "\n"; }
        if (cells) { // equal parts
            s << ".subckt cell a b\nL1 a c 2p\nB1 c 0 jb AREA=1.3\nR1 c 0 5\nL2 c b 2p\n.ends\n";
            for (int k = integer(3, 9); k--;) { const auto a = node(); s << "X" << k << " cell " << a << " " << (chance(0.3) ? "y" + std::to_string(k) : other(a)) << "\n.print P(c.X" << k << ")\n"; }
        }
        if (chance(calm ? 0.1 : 0.4)) { s << ".temp 4.2\n.neb 1t\n"; }
        for (int k = 0; k < (large ? 40 : 8); ++k) { const auto& d = made[random() % made.size()]; s << ".print " << (d[0] == 'I' ? 'I' : "IVP"[integer(0, 2)]) << "(" << d << ")\n"; }
        s << ".print P(" << node() << ")\n.tran 0.05p " << 0.05 * (calm ? integer(1000, 2000) : integer(200, 700)) << "p 0 0.05p" << (chance(0.5) ? " DST" : "") << "\n";
        return s.str();
    }
};

void random_circuits() {
    std::vector<double> errors, coarse;
    int64_t beyond = 0;
    double awake = 0, awakeCoarse = 0;
    size_t separators = 0;
    for (uint64_t seed = 1; seed <= 120; ++seed) {
        const auto circuit = models + Generator(seed).deck(), deck = circuit + everything(circuit);
        const Run expected = reference(deck);
        const auto name = "random circuit " + std::to_string(seed);
        // Rounding is amplified while junctions switch, but in these damped circuits not by much.
        const auto check = [&](double restTolerance, double allowed) {
            const Run actual = domains(deck, restTolerance);
            require(actual.statistics.domains > 0, name + ": domains not used: " + actual.statistics.domainsDeclined);
            const double worst = difference(expected, actual, name);
            if (!(worst < allowed)) { std::ostringstream s; s << name << ": error " << worst << " with a rest tolerance of " << restTolerance << "\n" << deck; throw std::runtime_error(s.str()); }
            separators = std::max(separators, actual.statistics.separators);
            return std::pair(worst, actual.statistics);
        };
        const auto [worst, statistics] = check(1e-12, 1e-7);
        if (seed % 3 == 0) { check_passive(name, circuit); }
        if (seed % 4 == 0) { check_threads(name, deck); }
        errors.push_back(worst);
        beyond += statistics.gapSteps > 0;
        awake += statistics.awakeShare;
        // The same with parts of the circuit that come to rest much earlier.
        const auto [most, early] = check(1e-9, 1e-5);
        if (early.awakeShare < 1) { coarse.push_back(most); awakeCoarse += early.awakeShare; }
    }
    std::sort(errors.begin(), errors.end());
    std::sort(coarse.begin(), coarse.end());
    require(coarse.size() > 20, "Too few circuits came to rest");
    std::cout << "random circuits: median error " << errors[errors.size() / 2] << ", largest " << errors.back() << ", " << beyond << " beyond a gap, awake " << awake / static_cast<double>(errors.size()) << ", up to " << separators << " separators\n";
    std::cout << "with a large rest tolerance: " << coarse.size() << " come to rest, awake " << awakeCoarse / static_cast<double>(coarse.size()) << ", median error " << coarse[coarse.size() / 2] << ", largest " << coarse.back() << "\n";
    require(errors[errors.size() / 2] < 1e-10, "Typical error too large");
}

// Delays between two steps, and lines shorter than one.
void exact_delays() {
    exactDelays = true;
    struct Reset { ~Reset() { exactDelays = false; } } reset;
    const std::string ramp = "I1 0 1 pwl(0 0 5p 60u 12p 60u 13p 0.4m 15p 60u)\nB1 1 0 ja\nL1 1 2 1p\n", bias = "I1 0 1 dc 60u\nB1 1 0 ja\nL1 1 2 1p\n";
    const std::string end = "L2 3 4 2p\nB2 4 0 jb\nR2 4 0 6\n.print P(3)\n.print V(1)\n.tran 0.1p 40p 0 0.1p\n";
    const auto line = [](const std::string& delay) { return "T1 2 0 3 0 Z0=6 TD=" + delay + "p\n"; };
    for (const std::string delay : {"0.05", "0.063", "0.0999", "0.1", "0.101", "0.15", "0.2", "0.237", "1.234", "39.95"}) {
        check("exact delay of " + delay, ramp + line(delay) + end);
        // Biased from the first sample on, at rest or not: a line must not lose any of the flux of its current.
        for (const std::string settled : {"", " DST"}) {
            const std::string deck = models + bias + line(delay) + end.substr(0, end.size() - 1) + settled + "\n";
            const Run expected = reference(deck + everything(deck)), actual = domains(deck + everything(deck)), blocks = run(deck + everything(deck), [](auto& o) { o.domains = false; });
            require(actual.statistics.domains > 0, "biased line: domains not used");
            require(difference(expected, actual, "biased line") < 1e-9 && difference(expected, blocks, "biased line, blocks") < 1e-9, "A biased line of " + delay + " ps differs between solvers");
        }
    }
    // A short line is an inductance of Z0 * TD for a constant current.
    for (const bool useDomains : {true, false}) {
        const Run settled = run(models + "I1 0 1 dc 50u\nR1 1 0 5\nT1 1 0 2 0 Z0=8 TD=0.07p\nL1 2 0 3p\n.print P(1)\n.print P(2)\n.tran 0.1p 60p 0 0.1p\n", [&](auto& o) { o.domains = useDomains; });
        const auto last = [&](const char* name) { return settled.requests.at(name)[0].back(); };
        const double ratio = (last("\"P(1)\"") - last("\"P(2)\"")) / last("\"P(2)\"");
        require(std::abs(ratio - 0.56 / 3) < 1e-6, "The flux of a short line is wrong: " + std::to_string(ratio));
    }
    // Chains whose segments share nodes, some of the same delay and some in parallel.
    const std::string chain = repeat(24, [](int k) {
        const std::string a = "c" + std::to_string(k), b = "c" + std::to_string(k + 1), delay[] = {"0.064", "0.064", "0.081", "0.17", "0.33", "0.064"};
        return "T" + b + " " + a + " 0 " + b + " 0 Z0=" + std::to_string(4 + k % 3) + " TD=" + delay[k % 6] + "p\n" + (k % 4 ? "" : "B" + b + " " + b + " 0 jb\nR" + b + " " + b + " 0 8\n")
             + (k % 7 ? "" : "Tp" + b + " " + a + " 0 " + b + " 0 Z0=9 TD=0.064p\nCp" + b + " " + b + " 0 0.02p\n");
    });
    const std::string pulse = "V1 s 0 PULSE(0 0.8m 5p 1p 1p 2p 25p)\nRs s c0 4\n.print P(c6)\n.print V(c20)\n";
    check("chain of short lines", pulse + chain + ".tran 0.1p 50p 0 0.1p\n", 1e-8);
    // Both ends off ground, turned round, shorted, between sources, and with an inductance in the ground.
    check("short lines off ground", "I1 0 1 pwl(0 0 5p 80u 12p 80u 13p 0.4m 15p 80u)\nB1 1 0 jb\nR1 1 0 8\nT1 1 5 2 6 Z0=5 TD=0.07p\nL5 5 0 1p\nR5 5 0 9\nL6 6 0 2p\nB2 2 6 jb\nR2 2 6 7\n"
          "T2 2 0 0 3 Z0=5 TD=0.055p\nR3 3 0 4\nT3 3 0 7 7 Z0=5 TD=0.08p\nL7 7 0 1p\nT4 1 2 3 0 Z0=11 TD=0.09p\n.print P(2)\n.print V(3)\n.tran 0.1p 40p 0 0.1p\n");
    check("short lines at sources", "V1 1 0 pwl(0 0 5p 0.3m 6p 0)\nT1 1 0 2 0 Z0=5 TD=0.07p\nB2 2 0 jb\nR2 2 0 7\nV2 3 2 sin(0 0.1m 50g)\nT2 3 0 4 0 Z0=5 TD=0.07p\nT3 3 0 4 0 Z0=5 TD=0.16p\nR4 4 0 3\nT4 1 0 5 0 Z0=7 TD=0.06p\nP5 5 0 pwl(0 0 9p 1)\n.print P(2)\n.print V(4)\n.tran 0.1p 40p 0 0.1p\n");
    const std::string noisy = pulse + chain + ".temp 4.2\n.neb 1t\n";
    for (const std::string kinds : {"thermal", "quantum,shot"}) { check("chain with " + kinds + " noise", noisy + ".option noise=" + kinds + "\n.tran 0.1p 50p 0 0.1p\n", 1e-7); }
    // Rest, with waves that wake a part up again, and several threads.
    const std::string fading = repeat(3, [&](int c) { return "V" + std::to_string(c) + " s" + std::to_string(c) + " 0 PULSE(0 0.8m " + std::to_string(5 + 60 * c) + "p 1p 1p 2p 400p)\nRs" + std::to_string(c) + " s" + std::to_string(c) + " x" + std::to_string(c) + "y0 3\n"
        + repeat(14, [&](int k) { const std::string n = "x" + std::to_string(c) + "y", a = n + std::to_string(k), b = n + std::to_string(k + 1), delay[] = {"0.07", "0.15", "0.777", "0.06"};
            return "T" + b + " " + a + " 0 " + b + " 0 Z0=4 TD=" + delay[k % 4] + "p\nB" + b + " " + b + " 0 jb\nR" + b + " " + b + " 0 5\n"; }); });
    const std::string long_run = fading + ".print P(x0y3)\n.print V(x1y9)\n.print P(x2y14)\n.tran 0.1p 300p 0 0.1p\n";
    check_rest("exact delays at rest", long_run);
    check_threads("exact delays, threads", models + long_run);
    check_threads("chain with noise, threads", models + noisy + ".option noise=all\n.tran 0.1p 50p 0 0.1p\n");
    const std::string plain = models, tunnel = ".model jb jj(level=3, vg=2.8m, icrit=0.1m, cap=0.05p, rn=16, r0=160)";
    std::string changed = plain;
    const auto at = changed.find(".model jb ");
    changed.replace(at, changed.find('\n', at) - at, tunnel);
    const std::string microscopic = changed + pulse + chain + ".tran 0.1p 50p 0 0.1p\n";
    const Run mosaic = domains(microscopic);
    require(mosaic.statistics.domains > 0, "exact delays with tunnel junctions: domains not used");
    require(difference(reference(microscopic), mosaic, "exact delays with tunnel junctions") < 1e-7, "exact delays with tunnel junctions: error too large");
}

} // namespace

int main() {
    try {
        const auto probe = run(models + "B1 1 0 ja\nI1 0 1 pwl(0 0 1p 50u)\n.tran 0.05p 5p\n.print v(1)", [](auto& o) { o.domains = true; });
        const auto& why = probe.statistics.domainsDeclined;
        if (why.find("needs a CPU") == 0 || why.find("not available") == 0) { std::cout << "Skipped: the domain solver " << why << "\n"; return 77; }
    } catch (const std::exception& error) {
        std::cerr << error.what() << "\n";
        return 1;
    }
    int failures = 0;
    for (const auto part : {branches, stacks, source_packets, repeated_plans, rest, noise, gaps, steps, team, threads, output, random_circuits, exact_delays}) {
        try { part(); } catch (const std::exception& error) { std::cout << "FAILED: " << error.what() << std::endl; ++failures; }
    }
    return failures ? 1 : 0;
}
