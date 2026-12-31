// SPDX-License-Identifier: MIT
// Uses the library as an application does: with its one header. The same file is built against the installed library.
//   interface_regression                               tests the interface
//   interface_regression NETLIST OUTPUT [OPTION ...]   simulates like the program, for regression_interface.py
#include <josaic/josaic.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <random>
#include <string>
#include <thread>
#include <vector>

namespace {
namespace fs = std::filesystem;

void check(bool good, const std::string& what) {
    if (!good) { throw std::runtime_error(what); }
}

template <class Problem> void must_throw(const std::function<void()>& operation, const std::string& text) {
    try {
        operation();
    } catch (const Problem& error) {
        check(std::string(error.what()).find(text) != std::string::npos, "Wrong message: " + std::string(error.what()));
        return;
    } catch (const std::exception& error) { throw std::runtime_error("Wrong type of error for " + text + ": " + error.what()); }
    throw std::runtime_error("Expected an error: " + text);
}

const std::string divider = R"(* Two resistors
.param v=1m rest={v/4}
V1 in 0 pwl(0 0 5p v)
R1 in out 1
R2 out 0 {rest*4k}
.tran 0.25p 50p
.print v(out) i(R1)
)";

// A junction that is driven past its critical current, with thermal noise.
const std::string junction = R"(* Junction
.model jj jj(rtype=1, vg=2.8m, cap=0.07p, r0=160, rn=16, icrit=0.1m)
.param ib=130u
B1 a 0 jj area=1
RB1 a 0 6
IB 0 a pwl(0 0 5p ib)
.temp 4.2
.tran 0.05p 300p 0 0.5p
.print devp B1
.print devv B1
)";

void results() {
    auto       circuit = josaic::Circuit::from_text(divider);
    const auto first   = circuit.run();
    check(first.time().size() == 200 && first.traces().size() == 2, "Unexpected number of samples or traces");
    const auto& out = first["V(OUT)"];
    check(out.quantity() == josaic::Quantity::Voltage && out.size() == first.time().size(), "Wrong trace");
    check(std::abs(out.values().back() - 0.5e-3) < 1e-12, "Wrong voltage");
    check(&first["v(out)"] == &out && first.find("V(NOWHERE)") == nullptr, "Wrong look-up of names");
    check(first["I(R1)"].quantity() == josaic::Quantity::Current, "Wrong quantity");
    must_throw<josaic::Error>([&] { first["V(NOWHERE)"]; }, "The netlist asks for: V(OUT), I(R1)");
    check(first.info().steps == 200 && std::abs(first.info().timestep - 0.25e-12) < 1e-20, "Wrong facts about the run");
    double sum = 0;
    for (const double v : out) { sum += v; }
    check(sum > 0, "Traces cannot be iterated");

    // Another value, also where the parameter is part of an expression. R2 has 2 ohm now.
    circuit.set_parameter("V", 2e-3);
    check(std::abs(circuit.run()["V(OUT)"].values().back() - 4e-3 / 3) < 1e-12, "The parameter had no effect");
    check(std::abs(out.values().back() - 0.5e-3) < 1e-12, "A later run changed an earlier result");
    const auto copy = circuit;
    circuit.set_parameter("v", 1e-3);
    check(circuit.run()["V(OUT)"].values() == out.values(), "The old value gives another result");
    check(std::abs(copy.run()["V(OUT)"].values().back() - 4e-3 / 3) < 1e-12, "Copies of a circuit are not independent");
    must_throw<josaic::NetlistError>([&] { circuit.set_parameter("w", 1); }, "no .param w");
    must_throw<josaic::NetlistError>([&] { circuit.set_parameter("v", std::nan("")); }, "finite");

    // A trace outlives its result.
    const auto kept = circuit.run()["V(OUT)"];
    check(kept.values() == out.values(), "A trace lost its values");

    // Without .print there is every node.
    auto all = divider.substr(0, divider.find(".print"));
    check(josaic::Circuit::from_text(all).run().find("P(OUT)") != nullptr, "Nodes are missing");
    josaic::Options voltage;
    voltage.analysis = josaic::Analysis::Voltage;
    check(josaic::Circuit::from_text(all).run(voltage).find("V(OUT)") != nullptr, "Nodes are missing");
}

void trials() {
    auto circuit = josaic::Circuit::from_text(divider);
    circuit.set_parameter("v", 2e-3);
    const auto baseline = circuit.run();
    const auto changed = circuit.run_with({{"V", 3e-3}});
    check(std::abs(changed["V(OUT)"].values().back() - 2.25e-3) < 1e-12, "Dependent parameter was stale");
    const auto both = circuit.run_with({{"v", 1e-3}, {"rest", 0.25e-3}, {"V", 4e-3}});
    check(std::abs(both["V(OUT)"].values().back() - 2e-3) < 1e-12, "Multiple overrides or precedence failed");
    must_throw<josaic::NetlistError>([&] { circuit.run_with({{"v", 1e-3}, {"missing", 0}}); }, "no .param missing");
    must_throw<josaic::NetlistError>([&] { circuit.run_with({{"v", std::nan("")}}); }, "finite");
    check(circuit.run_with({})["V(OUT)"].values() == baseline["V(OUT)"].values(), "Trial changed the circuit");

    const auto nested = josaic::Circuit::from_text(R"(* Parameter passed to a child
.param load=1
.subckt cell a b params: resistance=1
R1 a b {resistance}
.ends
V1 in 0 pwl(0 0 5p 1m)
X1 in out cell resistance={load}
R2 out 0 1
.tran 0.25p 50p
.print v(out)
)");
    for (double load : {3., 1., 4.}) {
        const auto result = nested.run_with({{"load", load}});
        check(std::abs(result["V(OUT)"].values().back() - 1e-3 / (1 + load)) < 1e-12, "Stale instance parameter");
    }
}

void populations() {
    using namespace josaic;
    auto circuit = Circuit::from_text(divider);
    must_throw<NetlistError>([&] { PopulationEvaluator e(circuit, {}, 1); }, "parameter");
    must_throw<NetlistError>([&] { PopulationEvaluator e(circuit, {"v"}, 0); }, "worker");
    must_throw<NetlistError>([&] { PopulationEvaluator e(circuit, {"rest", "REST"}, 1); }, "Duplicate");
    must_throw<NetlistError>([&] { PopulationEvaluator e(circuit, {"missing"}, 1); }, "no .param");
    must_throw<NetlistError>([&] { PopulationEvaluator e(circuit, {"v"}, 1, {"bad"}); }, "probe");

    PopulationEvaluator pool(circuit, {"v", "REST"}, 4, {"v(out)", "V(OUT)"});
    const auto score = [](const Trial& trial) {
        const auto result = trial.run();
        check(result.traces().size() == 1, "Unrequested population output");
        return trial.row + result["V(OUT)"].values().back();
    };
    must_throw<NetlistError>([&] { pool.evaluate({1}, score); }, "row");
    must_throw<NetlistError>([&] { pool.evaluate({1, 2}, score, {}, {0, 1}); }, "seed");
    must_throw<NetlistError>([&] { pool.evaluate({1, 2}, {}); }, "objective");
    check(pool.evaluate({}, score).empty(), "Empty population");
    must_throw<NetlistError>([&] { pool.evaluate(nullptr, 2, score); }, "Missing");
    const double raw[] = {1e-3, 0.25e-3};
    check(pool.evaluate(raw, 2, score)[0].score == circuit.run_with({{"rest", 0.25e-3}})["V(OUT)"].values().back(), "Contiguous buffer");
    const std::vector<double> x{1e-3, 0.25e-3, 2e-3, 0.5e-3, 3e-3, 0.75e-3};
    const auto fail = [&](const Trial& trial) {
        if (trial.row == 1) { throw Error("bad objective"); }
        return score(trial);
    };
    must_throw<Error>([&] { pool.evaluate(x, fail); }, "bad objective");
    must_throw<Error>([&] {
        pool.evaluate(x, [&](const Trial&) { pool.evaluate(x, score); return 1.; });
    }, "active population");
    const auto bad = pool.evaluate({1e-3, 0.25e-3, 1e-3, std::nan(""), 2e-3, 0.5e-3},
        [](const Trial& trial) { return trial.row == 2 ? std::nan("") : 0.; });
    check(bad[0].valid() && !bad[1].valid() && !bad[2].valid() && std::isnan(bad[1].score), "Bad rows must stay local");
    for (int generation = 0; generation < 10; ++generation) {
        const auto evaluations = pool.evaluate(x, score, {}, {1, 2, 3});
        check(evaluations.size() == 3, "Missing scores");
        for (std::size_t i = 0; i < evaluations.size(); ++i) {
            const auto expected = circuit.run_with({{"V", x[2 * i]}, {"rest", x[2 * i + 1]}});
            check(evaluations[i].valid() && evaluations[i].seed == i + 1
                  && evaluations[i].score == i + expected["V(OUT)"].values().back(), "Incorrect population row");
        }
    }

    // Bind two independent snapshots and change a default on the original circuit.
    PopulationEvaluator single(circuit, {"v"}, 1);
    const auto last = [](const Result& r) { return r["V(OUT)"].values().back(); };
    const auto before = circuit.run_with({{"v", 2e-3}});
    circuit.set_parameter("rest", 50e-6);
    const auto after = circuit.run_with({{"v", 2e-3}});
    check(single.evaluate({2e-3}, [&](const Trial& trial) { return last(trial.run()); })[0].score == last(before) && last(after) != last(before),
          "A population shares mutable defaults with the original");
    check(circuit.run().traces().size() == 2, "A probe selection modified the original");

    // An invalid simulation must not kill its worker or leak values into the next candidate.
    const auto inductor = Circuit::from_text(".param l=2p\nL1 a 0 {l} ALPHA=0\nI1 0 a DC 1u\n.tran 0.1p 5p\n.print P(a)\n");
    PopulationEvaluator reject(inductor, {"l"}, 1);
    const auto tests = reject.evaluate({-1e-12, 2e-12}, [](const Trial& trial) { trial.run(); return 1.; });
    check(!tests[0].valid() && !tests[0].error.empty() && tests[1].valid(), "A bad inductance affected a later row");
    // The objective can also handle a failed run itself and go on with the session.
    const auto handled = reject.evaluate({-1e-12, 2e-12}, [](const Trial& trial) {
        try { trial.run(); } catch (const Error&) { trial.session.run({2e-12}, trial.options); return 2.; }
        return 1.;
    });
    check(handled[0].valid() && handled[0].score == 2 && handled[1].score == 1, "A handled failure invalidated its row");
    const auto open = Circuit::from_text(".param r=1\nR1 a b r\n.tran 1p 10p\n");
    const auto failed = PopulationEvaluator(open, {"r"}, 1).evaluate({1}, [](const Trial& trial) { trial.run(); return 1.; });
    check(!failed[0].valid() && failed[0].error.find("singular") != std::string::npos, "A SimulationError left the batch");
}

void margin_sessions() {
    using namespace josaic;
    const auto circuit = Circuit::from_text(R"(* Current, phase and voltage in one run
.param v=1m r=2
V1 in 0 pwl(0 0 5p v)
R1 in out 1
R2 out 0 {r}
.tran 0.25p 20p
.print V(out) P(out) I(R2)
)");
    SimulationSession scan(circuit, {"v", "r"}, {"p(out)", "I(R2)", "V(out)"});
    must_throw<NetlistError>([&] { scan.run({1}); }, "one value");
    must_throw<NetlistError>([&] { scan.run(nullptr, 2); }, "one value");
    must_throw<NetlistError>([&] { scan.run({1, std::nan("")}); }, "finite");
    const auto first = scan.run({1e-3, 2});
    check(first["I(R2)"].quantity() == Quantity::Current && first["P(out)"].quantity() == Quantity::Phase
          && first["V(out)"].quantity() == Quantity::Voltage, "Session probe quantities");
    const auto saved = first["P(out)"].values();
    auto moved = std::move(scan);
    Options options;
    options.seed = 42;
    for (auto mode : {Analysis::Phase, Analysis::Voltage, Analysis::Phase}) {
        options.analysis = mode;
        for (auto solver : {Solver::Fast, Solver::Blocks, Solver::Reference}) {
            options.solver = solver;
            // Changed source, changed coefficients, equal branches, and back.
            for (double r : {2., 4., 1., 3., 2.}) {
                const double point[]{r * 1e-3, r};
                const auto a = moved.run(point, 2, options);
                const auto b = circuit.run_with({{"v", point[0]}, {"r", r}}, options);
                check(a.time() == b.time() && a.traces().size() == 3, "Session lost traces or times");
                for (const auto& trace : b.traces()) {
                    check(a[trace.name()].values() == trace.values(), "Stale solver state in " + trace.name());
                }
            }
        }
    }
    check(first["P(out)"].values() == saved, "A session overwrote a retained trace");

    // A zero-ohm link changes the reduced network. Rebuild and recover.
    SimulationSession topology(circuit, {"r"});
    for (double r : {2., 0., 2.}) {
        const auto result = topology.run({r});
        const auto normal = circuit.run_with({{"r", r}});
        for (const auto& trace : normal.traces()) {
            check(trace.values() == result[trace.name()].values(), "Changed connectivity reused stale state");
        }
    }
}

void noisy_population() {
    const auto circuit = josaic::Circuit::from_text(junction);
    josaic::PopulationEvaluator pool(circuit, {"IB"}, 3, {"P(B1)"});
    josaic::Options options;
    options.seed = 123;
    const std::vector<double> values{120e-6, 130e-6, 120e-6, 140e-6, 130e-6, 130e-6};
    const std::vector<std::uint64_t> seeds{0, 1, 2, 100, 200, 1};
    for (int round = 0; round < 2; ++round) {
        std::vector<std::vector<double>> waves(values.size());
        const auto scores = pool.evaluate(values, [&](const josaic::Trial& trial) {
            waves[trial.row] = trial.run()["P(B1)"].values();
            return waves[trial.row].back();
        }, options, seeds);
        for (std::size_t i = 0; i < values.size(); ++i) {
            auto row = options;
            row.seed = seeds[i];
            const auto result = circuit.run_with({{"ib", values[i]}}, row);
            check(scores[i].valid() && scores[i].seed == seeds[i] && waves[i] == result["P(B1)"].values(),
                  "Population noise depends on scheduling");
        }
    }
}

// The margin search of docs/API.md, where every run depends on the one before. A worker's session must
// give the same as a session of its own, whichever candidates it had before.
void margin_population() {
    const auto circuit = josaic::Circuit::from_text(junction);
    const auto works = [](const josaic::Result& run) {
        const double pulses = run["P(B1)"].values().back() / 6.283185307179586;
        return pulses >= 70 && pulses <= 120;
    };
    // The smaller of the lower and the upper margin of ib, from 0 to 0.5. Larger is better.
    const auto margin = [&](const josaic::Trial& trial) {
        if (!works(trial.run())) { return 0.0; }
        double smallest = 0.5;
        for (double sign : {-1.0, 1.0}) {
            double good = 0, bad = 0.5;
            for (int step = 0; step < 6; ++step) {
                const double middle = (good + bad) / 2;
                auto point = trial.values;
                point[0] *= 1 + sign * middle;
                (works(trial.session.run(point, trial.options)) ? good : bad) = middle;
            }
            smallest = std::min(smallest, good);
        }
        return smallest;
    };
    const std::vector<double> positions{100e-6, 120e-6, 130e-6, 140e-6, 145e-6, 150e-6, 200e-6, 140e-6};
    std::vector<double> expected;
    josaic::Options options;
    options.seed = 42;
    for (std::size_t row = 0; row < positions.size(); ++row) {
        josaic::SimulationSession session(circuit, {"ib"}, {"P(B1)"});
        const std::vector<double> values{positions[row]};
        expected.push_back(margin(josaic::Trial{row, values, session, options}));
    }
    check(expected[0] == 0 && *std::max_element(expected.begin(), expected.end()) > 0.05, "The margins test nothing");
    for (unsigned workers : {1u, 4u}) {
        josaic::PopulationEvaluator pool(circuit, {"ib"}, workers, {"P(B1)"});
        const auto scores = pool.evaluate(positions, margin, options);
        for (std::size_t i = 0; i < scores.size(); ++i) {
            check(scores[i].valid() && scores[i].score == expected[i] && scores[i].seed == 42, "Margins differ from a session loop");
        }
    }

    // Without a seed, all runs of a candidate still share one, which is reported. That of the netlist counts.
    const auto noisy = [&](const josaic::Circuit& from) {
        josaic::PopulationEvaluator pool(from, {"ib"}, 2);
        return pool.evaluate({130e-6, 130e-6, 130e-6}, [&](const josaic::Trial& trial) {
            const auto a = trial.run(), b = trial.run();
            check(a.info().seed == *trial.options.seed && a["P(B1)"].values() == b["P(B1)"].values(), "Runs of a candidate differ");
            return a["P(B1)"].values().back();
        });
    };
    const auto free = noisy(circuit);
    check(free[0].seed != free[1].seed && free[1].seed != free[2].seed, "Candidates share a random seed");
    options.seed = free[2].seed;
    check(circuit.run_with({{"ib", 130e-6}}, options)["P(B1)"].values().back() == free[2].score, "The seed does not repeat a candidate");
    for (const auto& one : noisy(josaic::Circuit::from_text(junction + ".option seed=7\n"))) { check(one.seed == 7, "The seed of the netlist is not used"); }
}

void errors() {
    using josaic::Circuit;
    must_throw<josaic::NetlistError>([] { Circuit::from_file("there-is-no-such-file.cir"); }, "there-is-no-such-file.cir");
    must_throw<josaic::NetlistError>([] { Circuit::from_text(""); }, "");
    must_throw<josaic::NetlistError>([] { Circuit::from_text("R1 a 0 {x}\n.tran 1p 10p\n").run(); }, "");
    must_throw<josaic::NetlistError>([] { Circuit::from_text("R1 a 0 1\n").run(); }, "");
    must_throw<josaic::NetlistError>([] { Circuit::from_text("R1 a 0 1\n.tran 1p 10p\n.print devv R2\n").run(); }, "R2");
    must_throw<josaic::SimulationError>([] { Circuit::from_text("R1 a b 1\n.tran 1p 10p\n").run(); }, "singular");
    josaic::Options none;
    none.threads = 0;
    must_throw<josaic::NetlistError>([&] { Circuit::from_text(divider).run(none); }, "thread");
    results(); // and nothing is left of the errors
}

void messages(const fs::path& scratch) {
    // Nothing goes to the terminal, and the warnings are part of the result.
    std::ofstream log(scratch / "log.txt");
    auto*         out = std::cout.rdbuf(log.rdbuf());
    auto*         err = std::cerr.rdbuf(log.rdbuf());
    try {
        auto text = divider;
        text.replace(text.find("R1 in out 1"), 11, "R1 in out 1 bogus=3");
        const auto result = josaic::Circuit::from_text(text).run();
        check(result.warnings().size() == 1 && result.warnings()[0].find("no effect") != std::string::npos, "The warning is missing");
        check(josaic::Circuit::from_text(divider).run().warnings().empty(), "An unexpected warning");
    } catch (...) {
        std::cout.rdbuf(out);
        std::cerr.rdbuf(err);
        throw;
    }
    std::cout.rdbuf(out);
    std::cerr.rdbuf(err);
    log.close();
    check(fs::file_size(scratch / "log.txt") == 0, "The library printed something");
}

void random_numbers() {
    const auto      circuit = josaic::Circuit::from_text(junction);
    josaic::Options options;
    options.seed      = 7;
    const auto seven  = circuit.run(options);
    const auto phases = seven["P(B1)"].values();
    check(seven.info().seed == 7 && seven.info().notFast.empty(), "Wrong seed or solver: " + seven.info().notFast);
    check(circuit.run(options)["P(B1)"].values() == phases, "A seed does not give the same noise again");
    options.seed = 8;
    check(circuit.run(options)["P(B1)"].values() != phases, "Another seed gives the same noise");
    const auto free = circuit.run();
    options.seed    = free.info().seed;
    check(circuit.run(options)["P(B1)"].values() == free["P(B1)"].values(), "The seed of a run does not repeat it");
    check(josaic::Circuit::from_text(junction + ".option seed=7\n").run()["P(B1)"].values() == phases, "The seed of the netlist is not used");
    options.seed    = 7;
    options.threads = 3;
    check(circuit.run(options)["P(B1)"].values() == phases, "Threads change the result");
}

void many_at_once() {
    // Different seeds, values and solvers at the same time, each compared with a run on its own.
    const auto circuit = josaic::Circuit::from_text(junction);
    const auto independent = josaic::Circuit::from_text(junction);
    const auto one = [&](int k, bool trial) {
        const double bias = 100e-6 + 5e-6 * k;
        josaic::Options options;
        options.seed   = static_cast<std::uint64_t>(k / 3);
        options.solver = k % 3 == 0 ? josaic::Solver::Fast : k % 3 == 1 ? josaic::Solver::Blocks : josaic::Solver::Reference;
        // Race the first call as well. Compare with a separate circuit and the original setter.
        if (trial) {
            const auto result = k % 2 ? circuit.run(options) : circuit.run_with({{"ib", bias}}, options);
            return result["V(B1)"].values();
        }
        auto varied = independent;
        if (k % 2 == 0) { varied.set_parameter("ib", bias); }
        const auto result = varied.run(options);
        return result["V(B1)"].values();
    };
    constexpr int                    runs = 24;
    std::vector<std::vector<double>> alone(runs), together(runs);
    for (int k = 0; k < runs; ++k) { alone[k] = one(k, false); }
    std::vector<std::thread> threads;
    for (int t = 0; t < 4; ++t) {
        threads.emplace_back([&, t] {
            for (int k = t; k < runs; k += 4) {
                try { together[k] = one(k, true); } catch (const std::exception&) {}
            }
        });
    }
    for (auto& thread : threads) { thread.join(); }
    for (int k = 0; k < runs; ++k) { check(alone[k] == together[k], "Simulations at the same time disturb each other: " + std::to_string(k)); }
}

void smaller_timestep() {
    // Pulses of this junction need a smaller step than 2 ps, so the run starts again.
    auto text = junction;
    text.replace(text.find("0.05p 300p 0 0.5p"), 17, "2p 300p");
    josaic::Options options;
    options.seed      = 3;
    auto circuit = josaic::Circuit::from_text(text);
    const auto result = circuit.run_with({{"ib", 140e-6}}, options);
    circuit.set_parameter("ib", 140e-6);
    check(result["P(B1)"].values() == circuit.run(options)["P(B1)"].values(), "Retry lost an override");
    josaic::PopulationEvaluator pool(circuit, {"ib"}, 2, {"p(B1)"});
    const auto scores = pool.evaluate({140e-6, 140e-6}, [&](const josaic::Trial& trial) {
        const auto candidate = trial.run();
        check(candidate.traces().size() == 1 && candidate["P(B1)"].values() == result["P(B1)"].values(), "Retry lost population settings");
        return 0.;
    }, options);
    check(scores[0].valid() && scores[1].valid(), "Retry rejected a candidate");
    check(result.info().timestep < 1.5e-12, "The timestep was not reduced");
    check(result["P(B1)"].size() == result.time().size(), "Times and values do not match");
}

std::string content(const fs::path& file) {
    std::ifstream in(file, std::ios::binary);
    check(bool(in), "Missing file " + file.string());
    std::string text{std::istreambuf_iterator<char>(in), {}};
    text.erase(std::remove(text.begin(), text.end(), '\r'), text.end()); // line ends of Windows
    return text;
}

void files(const fs::path& scratch) {
    // An included file, one that the netlist asks for, and the netlist itself, which is not to be overwritten.
    std::ofstream(scratch / "part.inc") << "R2 out 0 1\n";
    const std::string text = "V1 in 0 pwl(0 0 1p 1m)\nR1 in out 1\n.include part.inc\n.tran 1p 10p\n.print v(in)\n.file asked.csv\n.print v(out)\n";
    std::ofstream(scratch / "main.cir") << text;
    const auto from_text = josaic::Circuit::from_text(text, scratch).run();
    const auto result    = josaic::Circuit::from_file(scratch / "main.cir").run();
    check(from_text["V(OUT)"].values() == result["V(OUT)"].values(), "A file and its text give different results");
    check(!fs::exists(scratch / "asked.csv"), "A run wrote a file");
    result.write_requested_files();
    check(content(scratch / "asked.csv").rfind("time,\"V(OUT)\"\n", 0) == 0, "Wrong file of the netlist");
    result.write(scratch / "all.csv");
    check(content(scratch / "all.csv").rfind("time,\"V(IN)\",\"V(OUT)\"\n", 0) == 0, "Wrong CSV file");
    result.write(scratch / "all.dat");
    result.write(scratch / "all.raw");
    check(content(scratch / "all.raw").find("No. Variables: 3") != std::string::npos, "Wrong RAW file");
    must_throw<josaic::Error>([&] { result.write(scratch / "main.cir"); }, "output type");
    must_throw<josaic::Error>([&] { result.write(scratch / "missing" / "a.csv"); }, "a.csv");
    fs::copy_file(scratch / "main.cir", scratch / "main.csv");
    const auto careful = josaic::Circuit::from_file(scratch / "main.csv").run();
    must_throw<josaic::Error>([&] { careful.write(scratch / "main.csv"); }, "main.csv");
    check(content(scratch / "main.csv") == text, "A result replaced its netlist");
}

void curves() {
    auto text = junction + ".iv jj 200u unused.csv step=50u tstop=150p\n";
    text.erase(text.find(".temp 4.2"), 10);
    const auto found = josaic::Circuit::from_text(text).iv_curves();
    check(found.size() == 1 && found[0].model == "JJ" && found[0].voltage.size() == 16, "Wrong curve");
    check(found[0].current.size() == 16 && std::abs(found[0].current[3] - 200e-6) < 1e-12 && found[0].voltage[3] > 1e-4, "Wrong points");
    check(!fs::exists("unused.csv"), "A curve was written");
    check(josaic::Circuit::from_text(divider).iv_curves().empty(), "A curve that nobody asked for");
}

int simulate(int argc, char** argv) {
    josaic::Options options;
    for (int k = 3; k < argc; ++k) {
        const std::string option = argv[k];
        if (option == "-A") { options.exactDelays = true; }
        else if (option == "-b") { options.solver = josaic::Solver::Blocks; }
        else if (option == "-r") { options.solver = josaic::Solver::Reference; }
        else if (option == "-a") { options.analysis = std::string(argv[++k]) == "0" ? josaic::Analysis::Voltage : josaic::Analysis::Phase; }
        else if (option == "-j") { options.threads = static_cast<unsigned>(std::atoi(argv[++k])); }
        else { std::cerr << "Unknown option " << option << "\n"; return 2; }
    }
    josaic::Circuit::from_file(argv[1]).run(options).write(argv[2]);
    return 0;
}
} // namespace

int main(int argc, char** argv) {
    const auto scratch = fs::temp_directory_path() / ("josaic interface " + std::to_string(std::random_device{}()));
    int        status  = 0;
    try {
        if (argc > 2) { return simulate(argc, argv); }
        fs::create_directory(scratch);
        check(!josaic::version().empty(), "No version");
        results();
        trials();
        populations();
        margin_sessions();
        noisy_population();
        margin_population();
        errors();
        messages(scratch);
        random_numbers();
        many_at_once();
        smaller_timestep();
        files(scratch);
        curves();
        std::cout << "The library interface of Josaic " << josaic::version() << " works.\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << "\n";
        status = 1;
    }
    std::error_code ignored;
    fs::remove_all(scratch, ignored);
    return status;
}
