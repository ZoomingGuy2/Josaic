// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "ProgressBar.hpp"
#include "Constants.hpp"
#include "IV.hpp"
#include "Input.hpp"
#include "Function.hpp"
#include "Matrix.hpp"
#include "Model.hpp"
#include "Output.hpp"
#include "Rng.hpp"
#include "Simulation.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <streambuf>
#include <string>

namespace {
josaic::engine::Input input() {
    josaic::engine::Input result(josaic::engine::AnalysisType::Voltage, 0, true);
    result.transSim.tstep(1e-12);
    result.transSim.tstop(5e-12);
    result.transSim.startup(false);
    return result;
}

void must_throw(const std::function<void()>& operation, const std::string& diagnostic) {
    try {
        operation();
    } catch (const std::runtime_error& error) {
        if (std::string(error.what()).find(diagnostic) != std::string::npos) { return; }
        throw std::runtime_error("Wrong diagnostic: " + std::string(error.what()));
    }
    throw std::runtime_error("Expected a recoverable error: " + diagnostic);
}

void valid_simulation() {
    auto run = input();
    run.netlist.expNetlist = {{{"V1", "N", "0", "DC", "1"}, std::nullopt},
                             {{"R1", "N", "0", "1K"}, std::nullopt}};
    josaic::engine::Matrix matrix;
    matrix.create_matrix(run);
    josaic::engine::Simulation simulation(run, matrix);
    const auto& resistor = matrix.components.nth<josaic::engine::Resistor>(0);
    const double current = simulation.results.xVector.at(resistor.current).value().back();
    if (!std::isfinite(current) || std::abs(current - 1e-3) > 1e-15) {
        throw std::runtime_error("A simulation failed after recovering from an error");
    }
}

void incremental_matrix_values() {
    auto run = input();
    run.netlist.expNetlist = {{{"V1", "N", "0", "DC", "1"}, std::nullopt},
                             {{"L1", "N", "M", "1N", "ALPHA=1E4"}, std::nullopt},
                             {{"R1", "M", "0", "1K"}, std::nullopt}};
    josaic::engine::Matrix matrix;
    matrix.create_matrix(run);
    const auto pattern = matrix.ci;
    const auto rows = matrix.rp;
    const auto index = matrix.components.of<josaic::engine::Inductor>().at(0);
    auto& inductor = matrix.components.get<josaic::engine::Inductor>(index);
    for (double current : {0.0, .01, -.02, .1, 0.0}) {
        inductor.linearize(current);
        const auto local = inductor.self;
        matrix.update_coefficient(index, local, inductor.stamp.values[local]);
        const auto patched = matrix.nz;
        matrix.create_device_values();
        if (matrix.nz != patched || matrix.ci != pattern || matrix.rp != rows) {
            throw std::runtime_error("Incremental numeric stamp differs from full assembly");
        }
    }
    must_throw([&] { matrix.update_coefficient(index, 0, std::numeric_limits<double>::infinity()); },
               "Non-finite coefficient");
    bool rejected = false;
    try { matrix.update_coefficient(index, inductor.stamp.values.size(), 0); }
    catch (const std::out_of_range&) { rejected = true; }
    if (!rejected) { throw std::runtime_error("Coefficient update crossed device boundary"); }
    // Matrix copies/moves must retain numeric offsets, including after rebuild.
    auto copy = matrix;
    copy.update_coefficient(index, inductor.self, -123.0);
    if (matrix.nz == copy.nz) { throw std::runtime_error("Copied matrix aliases numeric storage"); }
}

void output_flush_failure() {
    // Accept every character, then fail only when the writer flushes it.
    struct FailedBuffer : std::streambuf {
        std::streamsize xsputn(const char*, std::streamsize count) override { return count; }
        int_type overflow(int_type value) override { return traits_type::not_eof(value); }
        int sync() override { return -1; }
    } buffer;
    josaic::engine::Output output;
    output.traces = {{"time", 'T', -1, {0.0}}, {"V(N)", 'V', -1, {1.0}}};
    auto* original = std::cout.rdbuf(&buffer);
    try {
        must_throw([&] { output.format_cout(); }, "Failed to write or close output: standard output");
    } catch (...) {
        std::cout.rdbuf(original);
        std::cout.clear();
        throw;
    }
    std::cout.rdbuf(original);
    std::cout.clear();
}

void nonfinite_derived_output() {
    for (const bool phase : {false, true}) {
        auto run = input();
        const std::string source = phase ? "P" : "V", amplitude = phase ? "1E308" : "1E304";
        run.netlist.expNetlist = {{{source + "1", "NP", "0", "DC", amplitude}, std::nullopt},
                                 {{source + "2", "NN", "0", "DC", "-" + amplitude}, std::nullopt},
                                 {{"R1", "NP", "0", "1K"}, std::nullopt},
                                 {{"R2", "NN", "0", "1K"}, std::nullopt}};
        josaic::engine::Matrix matrix;
        matrix.create_matrix(run);
        josaic::engine::Simulation simulation(run, matrix);
        run.controls = {{"PRINT", source + "(NP,NN)"}};
        josaic::engine::find_relevant_traces(run, matrix);
        josaic::engine::Output output;
        must_throw([&] { output.write_output(run, matrix, simulation); }, "Non-finite output sample");
    }
}

void progress_worker_lifetime() {
    for (bool explicit_stop : {false, true}) {
        josaic::engine::ProgressBar bar(true, "Test", 1);
        bar.update(1);
        if (explicit_stop) {
            bar.complete();
            bar.complete();
        }
        // Destruction must stop/join every worker in both cases.
    }
}

void missing_model() {
    auto run = input();
    run.controls = {{"IV", "MISSING", "100U", "unused-iv-output.csv"}};
    must_throw([&] { josaic::engine::IV iv(run); }, "requested model was not found");
}

void singular_matrix() {
    auto run = input();
    // A resistor with neither terminal grounded has an undetermined common mode.
    run.netlist.expNetlist = {{{"R1", "A", "B", "1K"}, std::nullopt}};
    josaic::engine::Matrix matrix;
    matrix.create_matrix(run);
    must_throw([&] { josaic::engine::Simulation simulation(run, matrix); }, "Matrix is singular");
}

void invalid_matrix() {
    auto run = input();
    josaic::engine::Matrix matrix;
    must_throw([&] { josaic::engine::Simulation simulation(run, matrix); }, "Invalid sparse matrix");
    matrix.rp = {0, 2};
    matrix.ci = {0};
    matrix.nz = {1};
    matrix.branchIndex = 1;
    must_throw([&] { josaic::engine::Simulation simulation(run, matrix); }, "Invalid sparse matrix");
    for (const double value : {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
        auto valid = input();
        valid.netlist.expNetlist = {{{"V1", "N", "0", "DC", "1"}, std::nullopt},
                                   {{"R1", "N", "0", "1K"}, std::nullopt}};
        josaic::engine::Matrix damaged;
        damaged.create_matrix(valid);
        damaged.nz.front() = value;
        must_throw([&] { josaic::engine::Simulation simulation(valid, damaged); }, "Invalid sparse matrix");
    }
}

void result_storage_limit() {
    auto run = input();
    run.transSim.tstep(1);
    run.transSim.tstop(8e18);
    run.netlist.expNetlist = {{{"V1", "N", "0", "DC", "1"}, std::nullopt},
                             {{"R1", "N", "0", "1K"}, std::nullopt}};
    josaic::engine::Matrix matrix;
    matrix.create_matrix(run);
    // N fits int64 but exceeds any supported vector<double>::max_size().
    // This fails before allocation; it does not induce real memory pressure.
    must_throw([&] { josaic::engine::Simulation simulation(run, matrix); }, "Cannot allocate transient result storage");
}

void cli_values() {
    const char* argv[] = {"josaic", "--minimal=1", "--analysis=0", "--verbose=2", "example.cir"};
    auto options = josaic::engine::CliOptions::parse(5, argv);
    if (!options.minimal || options.analysis_type != josaic::engine::AnalysisType::Voltage || options.verbose != 2
        || options.cir_file_name.value_or("") != "example.cir") {
        throw std::runtime_error("CLI long-option values were lost");
    }
}

void invalid_transient() {
    for (double step : {0.0, -1.0, std::numeric_limits<double>::infinity(),
                        std::numeric_limits<double>::quiet_NaN()}) {
        auto run = input();
        run.transSim.tstep(step);
        must_throw([&] { volatile auto count = run.transSim.simsize(); (void)count; }, "Invalid transient analysis");
    }
    for (double stop : {0.0, -1.0, std::numeric_limits<double>::infinity(),
                        std::numeric_limits<double>::quiet_NaN(), 1e200}) {
        auto run = input();
        run.transSim.tstop(stop);
        must_throw([&] { volatile auto count = run.transSim.simsize(); (void)count; }, "Invalid transient analysis");
    }
    auto run = input();
    run.transSim.prstart(4.9e-12);
    must_throw([&] { run.transSim.validate_output(); }, "Print start is after the last simulation sample");
    run.transSim.prstart(0.0);
    run.transSim.prstep(0.0);
    must_throw([&] { run.transSim.validate_output(); }, "Print step");
    run.netlist.expNetlist = {{{"R1", "N", "0", "1K"}, std::nullopt}};
    run.transSim.tstep(0.0);
    josaic::engine::Matrix matrix;
    must_throw([&] { matrix.create_matrix(run); }, "Invalid transient analysis");
}

void capacitor_ic_requires_dst() {
    auto run = input();
    run.transSim.startup(true);
    run.netlist.expNetlist = {{{"R1", "N", "0", "10"}, std::nullopt},
                             {{"C1", "N", "0", "1P", "IC=1M"}, std::nullopt}};
    must_throw([&] { josaic::engine::Matrix matrix; matrix.create_matrix(run); }, "capacitor IC requires .TRAN ... DST");
}

void invalid_models() {
    const auto rejects = [](josaic::engine::Model model, const std::string& diagnostic, const josaic::engine::tokens_t& attributes = {}) {
        auto run = input();
        model.modelName("JM");
        run.netlist.models_new.emplace_back(model, std::nullopt);
        josaic::engine::tokens_t junction{"B1", "N", "0", "JM"};
        junction.insert(junction.end(), attributes.begin(), attributes.end());
        run.netlist.expNetlist = {{{"V1", "N", "0", "DC", "0"}, std::nullopt}, {junction, std::nullopt}};
        must_throw([&] { josaic::engine::Matrix matrix; matrix.create_matrix(run); }, diagnostic);
    };
    josaic::engine::Model model;
    model.rtype(3); rejects(model, "RTYPE");
    model = {}; model.d(2); rejects(model, "D must");
    model = {}; model.c(-1e-12); rejects(model, "CAP");
    model = {}; model.rn(std::numeric_limits<double>::infinity()); rejects(model, "RN");
    model = {}; model.cpr({std::numeric_limits<double>::quiet_NaN()}); rejects(model, "CPR");
    model = {}; rejects(model, "AREA", {"AREA=0"});
    model = {}; model.ic(0); rejects(model, "IC override", {"IC=1U"});
    model = {}; model.ic(1e308); rejects(model, "IC must be finite", {"AREA=1E308"});
}

void beta_c_models() {
    const auto parse = [](const std::string& fields) {
        josaic::engine::vector_pair_t<josaic::engine::Model, josaic::engine::string_o> models;
        josaic::engine::Model::parse_model({{".MODEL", "JM", "JJ(" + fields + ")"}, std::nullopt}, models, {});
        return models.front().first;
    };
    const auto check_resistance = [](const josaic::engine::Model& model, double expected) {
        if (!std::isfinite(model.rn()) || std::abs(model.rn() / expected - 1) > 1e-12) {
            throw std::runtime_error("BETA_C produced the wrong resistance");
        }
    };
    const double expected = std::sqrt(josaic::engine::Constants::SIGMA / (1e-6 * 1e-13));
    check_resistance(parse("RTYPE=0 IC=1U CAP=0.1P BETA_C=1"), expected);
    check_resistance(parse("beta_c = 1, c = 0.1P, icrit = 1U, rtype = 0"), expected);
    check_resistance(parse("RTYPE=0 BETA_C=1"),
                     std::sqrt(josaic::engine::Constants::SIGMA / (1e-3 * 2.5e-12)));
    // A finite result must survive intermediate products outside double range.
    check_resistance(parse("RTYPE=0 BETA_C=1E300 IC=1E150 CAP=1E150"),
                     std::sqrt(josaic::engine::Constants::SIGMA));
    check_resistance(parse("RTYPE=0 BETA_C=1E-300 IC=1E-150 CAP=1E-150"),
                     std::sqrt(josaic::engine::Constants::SIGMA));

    josaic::engine::param_map params;
    josaic::engine::create_parameter({".PARAM", "BETA=2", "CRIT=1U", "CAPVAL=0.1P"}, params, "CELL");
    josaic::engine::parse_parameters(params);
    josaic::engine::vector_pair_t<josaic::engine::Model, josaic::engine::string_o> models;
    josaic::engine::Model::parse_model({{".MODEL", "JM", "JJ(RTYPE=0 IC=CRIT CAP=CAPVAL BETA_C={BETA/2})"}, "CELL"},
                             models, params);
    check_resistance(models.front().first, expected);

    const auto rejects = [&](const std::string& fields, const std::string& diagnostic) {
        must_throw([&] { parse(fields); }, diagnostic);
    };
    rejects("BETA_C=1", "BETA_C requires RTYPE=0");
    rejects("BETA_C=1 RTYPE=1", "BETA_C requires RTYPE=0");
    rejects("RN=10 BETA_C=1 RTYPE=0", "BETA_C and RN");
    rejects("RTYPE=0 BETA_C=1 RN=10", "BETA_C and RN");
    for (const auto& field : {"T=4.2", "TC=9.1", "D=0"}) {
        rejects("RTYPE=0 BETA_C=1 " + std::string(field), "temperature-dependent");
        rejects(std::string(field) + " BETA_C=1 RTYPE=0", "temperature-dependent");
    }
    for (const auto& value : {"0", "-1"}) {
        rejects("RTYPE=0 BETA_C=" + std::string(value), "BETA_C must be finite and positive");
        rejects("RTYPE=0 BETA_C=1 IC=" + std::string(value), "BETA_C requires finite positive IC");
        rejects("RTYPE=0 BETA_C=1 C=" + std::string(value), "BETA_C requires finite positive CAP");
    }
    rejects("RTYPE=0 BETA_C=1 BETA_C=2", "Duplicate BETA_C");
    rejects("RTYPE=0 BETA_C=1E308 IC=1E-300 CAP=1E-300", "unrepresentable RN");
    rejects("RTYPE=0 BETA_C=1E-300 IC=1E308 CAP=1E308", "unrepresentable RN");
    rejects("RTYPE=0 BETA_C={EXP(1000)}", "EXP");
    // Without BETA_C, existing signed/zero-Ic and zero-C models remain valid.
    check_resistance(parse("RTYPE=0 IC=0 CAP=0 RN=12"), 12);
    check_resistance(parse("RTYPE=0 IC=-1U CAP=0 RN=12"), 12);
}

void unrequested_source_history() {
    auto run = input();
    run.netlist.expNetlist = {{{"I1", "0", "N", "NOISE(1P", "0", "1P)"}, std::nullopt},
                             {{"R1", "N", "0", "10"}, std::nullopt}};
    josaic::engine::Matrix matrix;
    matrix.create_matrix(run);
    josaic::engine::Simulation simulation(run, matrix);
    if (!simulation.results.sourceCurrents.empty()) {
        throw std::runtime_error("Unrequested source histories were retained");
    }
}

void nonlinear_inductor_models() {
    const auto check = [](const std::string& value, const std::string& alpha, double current,
                          double flux, double differential) {
        auto run = input();
        run.netlist.expNetlist = {{{"L1", "N", "0", value, "ALPHA=" + alpha}, std::nullopt}};
        josaic::engine::Matrix matrix;
        matrix.create_matrix(run);
        const auto& device = std::get<josaic::engine::Inductor>(matrix.components.devices.front());
        const double actualFlux = device.flux(current), actualDifferential = device.differential_inductance(current);
        if (!std::isfinite(actualFlux) || !std::isfinite(actualDifferential)
            || std::abs(actualFlux / flux - 1) > 1e-13
            || std::abs(actualDifferential / differential - 1) > 1e-13) {
            throw std::runtime_error("Nonlinear inductor flux law or derivative is incorrect");
        }
        if (device.flux(0) != 0 || device.differential_inductance(0) != device.value) {
            throw std::runtime_error("Nonlinear inductor has an incorrect zero-current limit");
        }
    };
    check("100P", "1E8", 1e-4, 4e-14 / 3, 2e-10);
    check("100P", "1E8", -1e-4, -4e-14 / 3, 2e-10);
    check("1E200", "1E200", 1e-100, 4e100 / 3, 2e200);
    check("1E-200", "1E-200", 1e100, 4e-100 / 3, 2e-200);
}

// A program that uses the library may have its own way to write numbers. The output follows it, and has the digits that
// the faster way for the usual format writes.
void output_in_another_number_format() {
    struct Point : std::numpunct<char> { char do_decimal_point() const override { return ';'; } };
    struct Restore {
        std::locale global, shown = std::cout.getloc();
        std::streambuf* buffer = std::cout.rdbuf();
        ~Restore() { std::locale::global(global); std::cout.rdbuf(buffer); std::cout.imbue(shown); }
    };
    auto run = input();
    run.argMin = false;
    run.netlist.expNetlist = {{{"V1", "N", "0", "DC", "2"}, std::nullopt}, {{"R1", "N", "0", "3"}, std::nullopt}};
    josaic::engine::Matrix matrix;
    matrix.create_matrix(run);
    run.controls = {{"PRINT", "V(N)"}, {"PRINT", "I(R1)"}};
    josaic::engine::find_relevant_traces(run, matrix);
    const std::locale usual = std::locale::classic(), other(usual, new Point);
    for (const std::string name : {"library-output.csv", "library-output.dat", "library-output.raw", ""}) {
        std::string texts[2];
        for (const int changed : {0, 1}) {
            run.cli_output_file.reset();
            run.argMin = true;
            josaic::engine::Simulation simulation(run, matrix);
            run.argMin = false;
            if (!name.empty()) { run.cli_output_file.emplace(name); }
            std::ostringstream shown;
            {
                const Restore restore;
                std::locale::global(changed ? other : usual);
                std::cout.imbue(changed ? other : usual);
                std::cout.rdbuf(shown.rdbuf());
                josaic::engine::Output output(run, matrix, simulation);
            }
            std::istringstream printed(shown.str());
            std::ifstream file(name);
            std::istream& lines = name.empty() ? static_cast<std::istream&>(printed) : file;
            // How often the progress bar is drawn depends on the time that has passed.
            for (std::string line; std::getline(lines, line);) {
                if (line.rfind("Date:", 0) != 0 && line.find("% Formatting Output") == std::string::npos) { texts[changed] += line + "\n"; }
            }
        }
        std::remove(name.c_str());
        const auto written = std::count(texts[1].begin(), texts[1].end(), ';');
        std::replace(texts[1].begin(), texts[1].end(), ';', '.');
        const bool found = texts[0].find("6.666667e-01") != std::string::npos || texts[0].find("0.666667") != std::string::npos;
        if (written < 5 || !found || texts[0] != texts[1]) {
            throw std::runtime_error("Output in another number format has other digits: " + (name.empty() ? "terminal" : name));
        }
    }
}

void default_phase_history_for_postprocessing() {
    auto run = input();
    run.argAnal = josaic::engine::AnalysisType::Phase;
    run.transSim.startup(true);
    run.netlist.expNetlist = {{{"V1", "N", "0", "DC", "1"}, std::nullopt},
                             {{"R1", "N", "0", "10"}, std::nullopt}};
    josaic::engine::Matrix matrix;
    matrix.create_matrix(run);
    josaic::engine::Simulation simulation(run, matrix);
    run.controls = {{"PRINT", "V(N)"}};
    josaic::engine::find_relevant_traces(run, matrix);
    josaic::engine::Output output(run, matrix, simulation);
    for (double voltage : output.traces.at(1).data_) {
        if (std::abs(voltage - 1.0) > 1e-10) {
            throw std::runtime_error("Default results lost the phase history required for postprocessing");
        }
    }
}

void scoped_and_legacy_expansion() {
    for (bool scoped : {false, true}) {
        auto run = input();
        run.netlist.argMin = true;
        run.netlist.maindesign = {{"X1", "CELL", "N", "0"}, {"I1", "0", "N", "DC", "1"}};
        auto& cell = run.netlist.subcircuits["CELL"];
        cell.io = {"IN", "RET"};
        cell.lines = {{{"R1", "IN", "RET", "RES"}, "CELL"}};
        josaic::engine::create_parameter({".PARAM", scoped ? "RES=5" : "RES=12"}, run.parameters, "CELL");
        if (scoped) {
            josaic::engine::create_parameter({".PARAM", "RES=6"}, run.parameters);
            run.netlist.maindesign[0].push_back("RES={RES*2}");
            run.netlist.expand_maindesign(run.parameters);
            josaic::engine::update_parameters(run.parameters);
        }
        else {
            josaic::engine::parse_parameters(run.parameters);
            run.netlist.expand_subcircuits();
            run.netlist.expand_maindesign();
        }
        josaic::engine::Matrix matrix;
        matrix.create_matrix(run);
        if (std::abs(matrix.components.nth<josaic::engine::Resistor>(0).value - 12) > 1e-11) {
            throw std::runtime_error("Library expansion lost local parameters");
        }
    }
    auto run = input();
    run.netlist.argMin = true;
    run.netlist.maindesign = {{"X1", "CELL", "N", "0"}, {"I1", "0", "N", "DC", "1"}};
    auto& cell = run.netlist.subcircuits["CELL"];
    cell.io = {"IN", "RET"};
    cell.lines = {{{"R1", "IN", "RET", "RES"}, "CELL"}};
    josaic::engine::create_parameter({".PARAM", "RES=UNKNOWN"}, run.parameters, "CELL");
    must_throw([&] { run.netlist.expand_maindesign(run.parameters); }, "RES |X1");
}
void function_deep_copy() {
    auto run = input();
    run.transSim.tstop(100e-12);
    josaic::engine::Function original;
    original.parse_function("PNOISE(1 1 0 1p 100p 8)", run, std::nullopt);
    josaic::engine::Function copied(original);
    josaic::engine::Function assigned;
    assigned = original;
    for (double time : {2e-12, 6e-12}) {
        josaic::engine::Rng::start_run(123);
        const double first = copied.value(time);
        josaic::engine::Rng::start_run(123);
        const double second = assigned.value(time);
        if (std::abs(first - second) > 1e-12 * (1 + std::abs(first))) {
            throw std::runtime_error("Function copy does not preserve independent PNOISE state");
        }
    }
    josaic::engine::Function direct;
    direct.ampValues({1.0, 2.0});
    if (direct.ampValues().size() != 2 || direct.ampValues().at(1) != 2.0) {
        throw std::runtime_error("Function amplitude setter changed semantics");
    }
}

void release_output_history() {
    auto run = input();
    run.argAnal = josaic::engine::AnalysisType::Phase;
    run.netlist.expNetlist = {{{"V1", "N", "0", "DC", "1"}, std::nullopt},
                             {{"R1", "N", "0", "10"}, std::nullopt}};
    josaic::engine::Matrix matrix;
    matrix.create_matrix(run);
    josaic::engine::Simulation simulation(run, matrix);
    run.controls = {{"PRINT", "V(N)"}};
    josaic::engine::find_relevant_traces(run, matrix);
    josaic::engine::Output output;
    output.write_output(run, matrix, simulation);
    if (output.traces.size() != 2 || output.traces.at(1).data_.empty()) {
        throw std::runtime_error("Released output history lost its trace");
    }
    if (simulation.results.xVector.at(matrix.nm.at("N"))) {
        throw std::runtime_error("Consumed output history was retained");
    }
}

} // namespace

int main(int argc, char** argv) {
    try {
        josaic::engine::Rng::start_run(123);
        const std::string selected = argc > 1 ? argv[1] : "all";
        if (selected == "all" || selected == "model" || selected == "beta") { beta_c_models(); }
        if (selected == "all" || selected == "nonlinear") { nonlinear_inductor_models(); }
        incremental_matrix_values();
        if (selected == "all" || selected == "output") { output_in_another_number_format(); }
        // Repeated failures exercise solver cleanup; sanitizers check allocations.
        for (int i = 0; i < 8; ++i) {
            if (selected == "all" || selected == "missing") { missing_model(); }
            if (selected == "all" || selected == "singular") { singular_matrix(); }
            if (selected == "all" || selected == "invalid") { invalid_matrix(); }
            if (selected == "all" || selected == "storage") { result_storage_limit(); }
            if (selected == "all" || selected == "cli") { cli_values(); }
            if (selected == "all" || selected == "output") { output_flush_failure(); }
            if (selected == "all" || selected == "output") { nonfinite_derived_output(); }
            if (selected == "all" || selected == "output") { release_output_history(); }
            if (selected == "all" || selected == "noise") { function_deep_copy(); }
            if (selected == "all" || selected == "progress") { progress_worker_lifetime(); }
            if (selected == "all" || selected == "transient") { invalid_transient(); }
            if (selected == "all" || selected == "transient") { capacitor_ic_requires_dst(); }
            if (selected == "all" || selected == "model") { invalid_models(); }
            if (selected == "all" || selected == "source") { unrequested_source_history(); }
            if (selected == "all" || selected == "parameters") { scoped_and_legacy_expansion(); }
            if (selected == "all" || selected == "phase") { default_phase_history_for_postprocessing(); }
            valid_simulation();
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
