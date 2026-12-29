// SPDX-License-Identifier: MIT
// The library interface, include/josaic/josaic.hpp, on top of the engine.
#include <josaic/josaic.hpp>

#include "Errors.hpp"
#include "FileNames.hpp"
#include "IV.hpp"
#include "Input.hpp"
#include "Matrix.hpp"
#include "Misc.hpp"
#include "Output.hpp"
#include "RelevantTrace.hpp"
#include "Rng.hpp"
#include "Simulation.hpp"
#include "Transient.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <new>
#include <unordered_map>
#include <utility>

namespace josaic {

namespace {

std::string upper(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    return text;
}

// Errors of the engine have types of the standard library. Those of memory stay what they are.
template <class Problem, class Work> auto reporting(Work&& work) {
    try {
        return work();
    } catch (const Error&) { throw; } catch (const std::bad_alloc&) { throw; } catch (const std::out_of_range& error) {
        throw Problem(std::string("Out of range error. This is a bug in Josaic: ") + error.what());
    } catch (const std::exception& error) { throw Problem(error.what()); }
}

// Names as they are in the output files, without the quotation marks.
std::string plain(std::string name) {
    name.erase(std::remove(name.begin(), name.end(), '"'), name.end());
    return name;
}

std::string canonical(const std::string& name) {
    auto text = upper(plain(name));
    std::replace(text.begin(), text.end(), '.', '|');
    return text;
}

void start_random_numbers(const std::optional<std::uint64_t>& seed) {
    if (seed) { engine::Rng::start_run(*seed); } else { engine::Rng::start_run_auto(); }
}

} // namespace

// ---------------------------------------------------------------------------------------------------------------------

struct Result::Data {
    std::shared_ptr<const engine::Output>   output;
    std::vector<Trace>                      traces;
    std::unordered_map<std::string, size_t> index;
    RunInfo                                 info;
    std::vector<std::string>                warnings;
    engine::Input                           files; // only the names of the files that were read and are to be written
};

Result::Result(std::shared_ptr<const Data> data) : data_(std::move(data)) {}

const std::vector<double>& Result::time() const noexcept { return data_->output->traces.front().data_; }

const std::vector<Trace>& Result::traces() const noexcept { return data_->traces; }

const Trace* Result::find(const std::string& name) const {
    const auto found = data_->index.find(canonical(name));
    return found == data_->index.end() ? nullptr : &data_->traces[found->second];
}

const Trace& Result::operator[](const std::string& name) const {
    if (const auto* trace = find(name)) { return *trace; }
    std::string message = "There is no output " + name + ". The netlist asks for:";
    for (size_t k = 0; k < data_->traces.size() && k < 20; ++k) { message += (k ? ", " : " ") + data_->traces[k].name(); }
    if (data_->traces.size() > 20) { message += " and " + std::to_string(data_->traces.size() - 20) + " more"; }
    throw Error(message);
}

const RunInfo& Result::info() const noexcept { return data_->info; }

const std::vector<std::string>& Result::warnings() const noexcept { return data_->warnings; }

void Result::write(const std::filesystem::path& file) const {
    reporting<Error>([&] {
        engine::OutputFile target(engine::FileNames::text(file));
        data_->files.ensure_safe_output(target.name());
        data_->output->write_file(target, true);
    });
}

void Result::write_requested_files() const {
    reporting<Error>([&] {
        for (const auto& target : data_->files.output_files) { data_->files.ensure_safe_output(target.name()); }
        for (size_t k = 0; k < data_->files.output_files.size(); ++k) {
            data_->output->write_file(data_->files.output_files[k], true, static_cast<int64_t>(k));
        }
    });
}

// ---------------------------------------------------------------------------------------------------------------------

struct Circuit::Data {
    engine::Input            netlist{engine::AnalysisType::Phase, 0, true};
    std::vector<std::string> warnings;

    // With every parameter evaluated and every subcircuit in its place.
    engine::Input expanded() const {
        auto input = netlist;
        input.netlist.expand_maindesign(input.parameters);
        return input;
    }
};

Circuit::Circuit(std::unique_ptr<Data> data) : data_(std::move(data)) {}
Circuit::Circuit(const Circuit& other) : data_(std::make_unique<Data>(*other.data_)) {}
Circuit::Circuit(Circuit&& other) noexcept = default;
Circuit& Circuit::operator=(const Circuit& other) {
    if (this != &other) { data_ = std::make_unique<Data>(*other.data_); }
    return *this;
}
Circuit& Circuit::operator=(Circuit&& other) noexcept = default;
Circuit::~Circuit() = default;

Circuit Circuit::from_file(const std::filesystem::path& netlist) {
    return reporting<NetlistError>([&] {
        auto                     data = std::make_unique<Data>();
        engine::WarningCollector collector(data->warnings);
        data->netlist.parse_input(engine::FileNames::text(netlist));
        return Circuit(std::move(data));
    });
}

Circuit Circuit::from_text(const std::string& netlist, const std::filesystem::path& directory) {
    return reporting<NetlistError>([&] {
        auto                     data = std::make_unique<Data>();
        engine::WarningCollector collector(data->warnings);
        const auto               base = directory.empty() ? std::filesystem::current_path() : std::filesystem::absolute(directory);
        data->netlist.fileParentPath  = engine::FileNames::text(base);
        data->netlist.parse_text(netlist);
        return Circuit(std::move(data));
    });
}

void Circuit::set_parameter(const std::string& name, double value) {
    auto&      parameters = data_->netlist.parameters;
    const auto found      = parameters.find(engine::ParameterName(upper(name), std::nullopt));
    if (found == parameters.end()) { throw NetlistError("The main netlist has no .param " + name); }
    if (!std::isfinite(value)) { throw NetlistError("The value of .param " + name + " has to be finite"); }
    found->second.set_expression(engine::Misc::precise_to_string(value));
    found->second.set_value(value);
}

Result Circuit::run(const Options& options) const {
    auto                     result = std::make_shared<Result::Data>();
    engine::WarningCollector collector(result->warnings);
    result->warnings = data_->warnings;

    if (options.threads == 0) { throw NetlistError("A run needs at least one thread"); }
    engine::Input  input;
    engine::Matrix matrix;
    reporting<NetlistError>([&] {
        input                = data_->expanded();
        input.argAnal        = options.analysis == Analysis::Phase ? engine::AnalysisType::Phase : engine::AnalysisType::Voltage;
        input.accurateDelays = options.exactDelays;
        // All random numbers of this run follow from the seed, also if it starts again with a smaller timestep.
        start_random_numbers(options.seed ? options.seed : input.run_seed());
        engine::Transient::identify_simulation(input.controls, input.transSim, input.parameters);
        input.netlist.release_layout();
        matrix.create_matrix(input);
        engine::find_relevant_traces(input, matrix);
    });
    result->info.seed          = engine::Rng::base_seed();
    result->files.inputFiles   = input.inputFiles;
    result->files.output_files = input.output_files;

    auto output = std::make_shared<engine::Output>();
    reporting<SimulationError>([&] {
        auto settings = engine::SimulationOptions::standard(options.threads, options.solver == Solver::Blocks, options.solver == Solver::Reference);
        // A smaller timestep needs the expanded netlist again. That is rare, and it is large.
        settings.reloadRetryData = [this](engine::Input& retried) {
            auto again                     = data_->expanded();
            retried.netlist.expNetlist     = std::move(again.netlist.expNetlist);
            retried.netlist.models_new     = std::move(again.netlist.models_new);
            retried.netlist.nodeAliases    = std::move(again.netlist.nodeAliases);
        };
        input.netlist.release_retry_data();
        engine::Simulation simulation(input, matrix, settings);
        result->info.timestep = input.transSim.tstep();
        result->info.steps    = simulation.results.simulatedSteps;
        result->info.notFast  = simulation.statistics().domainsDeclined;
        simulation.release_runtime_storage();
        matrix.release_simulation_storage();
        input.netlist.release_retry_data();
        output->write_output(input, matrix, simulation, true);
    });
    result->output = output;
    for (size_t k = 1; k < output->traces.size(); ++k) {
        const auto& trace    = output->traces[k];
        const auto  quantity = trace.type_ == 'V' ? Quantity::Voltage : trace.type_ == 'P' ? Quantity::Phase : Quantity::Current;
        result->index.emplace(canonical(trace.name_), result->traces.size());
        result->traces.push_back(Trace(plain(trace.name_), quantity, std::shared_ptr<const std::vector<double>>(output, &trace.data_)));
    }
    return Result(std::move(result));
}

std::vector<IvCurve> Circuit::iv_curves() const {
    return reporting<NetlistError>([&] {
        std::vector<std::string> ignored; // a run shows the same ones
        engine::WarningCollector collector(ignored);
        const auto               input = data_->expanded();
        std::vector<IvCurve>     curves;
        start_random_numbers(input.run_seed());
        for (const auto& line : input.controls) {
            if (line.front() != "IV") { continue; }
            const auto curve = engine::IV().calculate(line, input);
            curves.push_back({curve.model, {}, {}});
            for (const auto& [voltage, current] : curve.points) {
                curves.back().voltage.push_back(voltage);
                curves.back().current.push_back(current);
            }
        }
        return curves;
    });
}

std::string version() { return VERSION; }

} // namespace josaic
