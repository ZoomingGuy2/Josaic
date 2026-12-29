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
    const auto one     = [&](int k) {
        auto varied = circuit;
        varied.set_parameter("ib", 100e-6 + 5e-6 * k);
        josaic::Options options;
        options.seed   = static_cast<std::uint64_t>(k / 3);
        options.solver = k % 3 == 0 ? josaic::Solver::Fast : k % 3 == 1 ? josaic::Solver::Blocks : josaic::Solver::Reference;
        // Half of them share one circuit.
        return (k % 2 ? circuit : varied).run(options)["V(B1)"].values();
    };
    constexpr int                    runs = 24;
    std::vector<std::vector<double>> alone(runs), together(runs);
    for (int k = 0; k < runs; ++k) { alone[k] = one(k); }
    std::vector<std::thread> threads;
    for (int t = 0; t < 4; ++t) {
        threads.emplace_back([&, t] {
            for (int k = t; k < runs; k += 4) {
                try { together[k] = one(k); } catch (const std::exception&) {}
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
    const auto result = josaic::Circuit::from_text(text).run(options);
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
