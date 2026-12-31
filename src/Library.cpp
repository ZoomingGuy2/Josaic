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
#include "SampleStream.hpp"
#include "Transient.hpp"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <condition_variable>
#include <exception>
#include <mutex>
#include <new>
#include <thread>
#include <unordered_map>
#include <unordered_set>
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
    // Only the parsed definitions are shared. Parameter values, expanded lines, models and
    // aliases belong to one run. Check the instance graph once, when first expanded.
    struct Layout {
        engine::Netlist source;
        std::once_flag  checked;
    };
    std::shared_ptr<Layout>  layout = std::make_shared<Layout>();
    engine::Input            netlist{engine::AnalysisType::Phase, 0, true};
    std::vector<std::string> warnings;

    void detach_layout() {
        layout->source = std::exchange(netlist.netlist, engine::Netlist{});
    }

    static engine::Parameter& parameter(engine::param_map& parameters, const std::string& name, double value) {
        const auto found = parameters.find(engine::ParameterName(upper(name), std::nullopt));
        if (found == parameters.end()) { throw NetlistError("The main netlist has no .param " + name); }
        if (!std::isfinite(value)) { throw NetlistError("The value of .param " + name + " has to be finite"); }
        return found->second;
    }

    engine::Input expanded(const std::vector<ParameterValue>& overrides) const {
        std::call_once(layout->checked, [&] { layout->source.expand_subcircuits(); });
        auto input = netlist;
        // Bind numbers before evaluating any dependent expressions. No text conversion or reparsing.
        for (const auto& [name, value] : overrides) { parameter(input.parameters, name, value).set_value(value); }
        input.netlist.expand_from(layout->source, input.parameters);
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
        data->detach_layout();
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
        data->detach_layout();
        return Circuit(std::move(data));
    });
}

void Circuit::set_parameter(const std::string& name, double value) {
    auto& parameter = Data::parameter(data_->netlist.parameters, name, value);
    parameter.set_expression(engine::Misc::precise_to_string(value));
    parameter.set_value(value);
}

struct SimulationSession::Data {
    Circuit circuit;
    engine::SimulationWorkspace workspace;
    bool screening = false;
    void bind(const double* values, std::size_t count);
    // Stable because expansion takes place on a copy of this parameter map.
    std::vector<engine::Parameter*> slots;

    Data(const Circuit& source, const std::vector<std::string>& parameters,
         const std::vector<std::string>& probes) : circuit(source) {
        auto& input = circuit.data_->netlist;
        std::unordered_set<std::string> names;
        slots.reserve(parameters.size());
        for (const auto& name : parameters) {
            if (!names.insert(upper(name)).second) { throw NetlistError("Duplicate parameter " + name); }
            slots.push_back(&Circuit::Data::parameter(input.parameters, name, 0));
        }
        if (!probes.empty()) {
            // Replace the output controls before expansion. This also applies to timestep retries.
            auto& controls = input.controls;
            controls.erase(std::remove_if(controls.begin(), controls.end(), [](const auto& line) {
                const auto& op = line.front();
                return op == "PRINT" || op == "PLOT" || op == "SAVE" || op == "FILE";
            }), controls.end());
            input.output_files.clear();
            // Several checks may refer to the same trace in different clock slots.
            std::unordered_set<std::string> selected;
            for (const auto& probe : probes) {
                const auto name = canonical(probe);
                if (name.size() < 4 || name[1] != '(' || name.back() != ')' ||
                    (name[0] != 'V' && name[0] != 'P' && name[0] != 'I')) {
                    throw NetlistError("Expected V(...), P(...) or I(...) for probe " + probe);
                }
                if (selected.insert(name).second) { controls.push_back({"PRINT", name}); }
            }
        }
    }
};

SimulationSession::SimulationSession(const Circuit& circuit, const std::vector<std::string>& parameters,
                                     const std::vector<std::string>& probes)
    : data_(reporting<NetlistError>([&] { return std::make_unique<Data>(circuit, parameters, probes); })) {}
SimulationSession::~SimulationSession() = default;
SimulationSession::SimulationSession(SimulationSession&&) noexcept = default;
SimulationSession& SimulationSession::operator=(SimulationSession&&) noexcept = default;

void SimulationSession::Data::bind(const double* values, std::size_t count) {
    if (screening) { throw Error("Cannot reuse a session inside a sample test"); }
    if (count != slots.size() || (count && !values)) { throw NetlistError("Expected one value per session parameter"); }
    for (std::size_t k = 0; k < count; ++k) {
        if (!std::isfinite(values[k])) { throw NetlistError("Non-finite parameter in column " + std::to_string(k)); }
        slots[k]->set_value(values[k]);
    }
}

Result SimulationSession::run(const double* values, std::size_t count, const Options& options) {
    data_->bind(values, count);
    return data_->circuit.simulate({}, options, this).value();
}

struct Circuit::Screen {
    engine::SampleStream stream;
    Screening decision;
    std::exception_ptr failure;

    explicit Screen(const SampleTest& test) {
        stream.accept = [this, &test](double time, const auto& names, const auto& values, bool first, bool last) {
            if (first) { decision.samples = 0; }
            ++decision.samples;
            decision.time = time;
            try {
                decision.passed = test(Sample{time, names, values, first, last});
            } catch (...) {
                failure = std::current_exception();
                return false;
            }
            decision.stoppedEarly = !decision.passed && !last && stream.live();
            return decision.passed;
        };
    }

    void replay(const Result& result) {
        std::vector<std::string> names;
        for (const auto& trace : result.traces()) { names.push_back(trace.name()); }
        std::vector<double> row(names.size());
        for (std::size_t i = 0; i < result.time().size(); ++i) {
            for (std::size_t j = 0; j < row.size(); ++j) { row[j] = result.traces()[j][i]; }
            if (!stream.accept(result.time()[i], names, row, !i, i + 1 == result.time().size())) { break; }
        }
    }
};

Screening SimulationSession::screen(const double* values, std::size_t count, const SampleTest& test, const Options& options) {
    if (!test) { throw NetlistError("Screening needs a sample test"); }
    data_->bind(values, count);
    Circuit::Screen screen(test);
    struct Guard {
        bool& active;
        ~Guard() { active = false; }
    } guard{data_->screening};
    data_->screening = true;
    const auto full = data_->circuit.simulate({}, options, this, &screen);
    if (full) { screen.replay(*full); }
    if (screen.failure) { std::rethrow_exception(screen.failure); }
    return screen.decision;
}

Result Circuit::run(const Options& options) const { return run_with({}, options); }

Result Circuit::run_with(const std::vector<ParameterValue>& overrides, const Options& options) const {
    return simulate(overrides, options, nullptr).value();
}

std::optional<Result> Circuit::simulate(const std::vector<ParameterValue>& overrides, const Options& options,
                                        SimulationSession* session, Screen* screen) const {
    auto* workspace = session ? &session->data_->workspace : nullptr;
    auto                     result = std::make_shared<Result::Data>();
    engine::WarningCollector collector(result->warnings);
    result->warnings = data_->warnings;

    if (options.threads == 0) { throw NetlistError("A run needs at least one thread"); }
    engine::Input  input;
    engine::Matrix matrix;
    const auto exchangeStorage = [&] {
        if (!workspace) { return; }
        matrix.ci.swap(workspace->ci);
        matrix.rp.swap(workspace->rp);
        matrix.nz.swap(workspace->nz);
    };
    exchangeStorage();
    reporting<NetlistError>([&] {
        input                = data_->expanded(overrides);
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
        settings.reuseDomainWeight = true;
        settings.workspace = workspace;
        if (screen) {
            screen->decision.seed = result->info.seed;
            settings.stream = &screen->stream;
        }
        // A smaller timestep needs the expanded netlist again. That is rare, and it is large.
        settings.reloadRetryData = [this, &overrides](engine::Input& retried) {
            auto again                     = data_->expanded(overrides);
            retried.netlist.expNetlist     = std::move(again.netlist.expNetlist);
            retried.netlist.models_new     = std::move(again.netlist.models_new);
            retried.netlist.nodeAliases    = std::move(again.netlist.nodeAliases);
        };
        input.netlist.release_retry_data();
        std::optional<engine::Simulation> attempt;
        try {
            attempt.emplace(input, matrix, settings);
        } catch (const engine::SampleStream::Rejected&) {
            exchangeStorage();
            return;
        }
        auto& simulation = *attempt;
        result->info.timestep = input.transSim.tstep();
        result->info.steps    = simulation.results.simulatedSteps;
        result->info.notFast  = simulation.statistics().domainsDeclined;
        simulation.release_runtime_storage();
        exchangeStorage();
        matrix.release_simulation_storage();
        input.netlist.release_retry_data();
        if (!screen || !screen->stream.live()) { output->write_output(input, matrix, simulation, true); }
    });
    if (screen && screen->stream.live()) { return std::nullopt; }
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
        auto input = data_->expanded({});
        input.netlist.models = data_->layout->source.models;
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

// ---------------------------------------------------------------------------------------------------------------------

struct PopulationEvaluator::Data {
    static void score(SimulationSession& trial, std::size_t row, const double* values, std::size_t width,
                      const Options& options, const Objective& objective, Evaluation& out) {
        std::optional<Result> result;
        try {
            result.emplace(trial.run(values, width, options));
        } catch (const Error& e) {
            out.error = e.what();
            return;
        }
        out.seed = result->info().seed;
        // Errors from user code are batch errors, even if they derive from Error.
        const double value = objective(row, *result);
        if (std::isfinite(value)) { out.score = value; }
        else { out.error = "The objective returned a non-finite score"; }
    }

    struct Batch {
        const double* coordinates;
        const Objective& objective;
        const Options& options;
        const std::vector<std::uint64_t>& seeds;
        std::vector<Evaluation> results;
        std::atomic<std::size_t> next{0};
        std::exception_ptr failure;
    };

    const std::size_t width;
    std::vector<SimulationSession> trials;
    std::vector<std::thread> threads;
    std::mutex mutex;
    std::condition_variable start, done;
    Batch* active = nullptr;
    std::size_t generation = 0, pending = 0;
    bool stopping = false;

    Data(const Circuit& circuit, const std::vector<std::string>& names, unsigned workers,
         const std::vector<std::string>& probes) : width(names.size()) {
        trials.reserve(workers);
        for (unsigned i = 0; i < workers; ++i) { trials.emplace_back(circuit, names, probes); }
        threads.reserve(workers - 1);
        try {
            for (unsigned i = 1; i < workers; ++i) { threads.emplace_back([this, i] { worker(trials[i]); }); }
        } catch (...) {
            stop();
            throw;
        }
    }
    ~Data() { stop(); }

    void stop() {
        {
            std::lock_guard<std::mutex> lock(mutex);
            stopping = true;
        }
        start.notify_all();
        for (auto& thread : threads) { thread.join(); }
    }

    void work(SimulationSession& trial, Batch& batch) {
        try {
            auto options = batch.options;
            for (;;) {
                const auto row = batch.next.fetch_add(1, std::memory_order_relaxed);
                if (row >= batch.results.size()) { break; }
                if (!batch.seeds.empty()) { options.seed = batch.seeds[row]; }
                score(trial, row, batch.coordinates + row * width, width, options, batch.objective, batch.results[row]);
            }
        } catch (...) {
            // Finish in-flight callbacks before returning the exception to the caller.
            batch.next.store(batch.results.size(), std::memory_order_relaxed);
            std::lock_guard<std::mutex> lock(mutex);
            if (!batch.failure) { batch.failure = std::current_exception(); }
        }
    }

    void worker(SimulationSession& trial) {
        std::size_t seen = 0;
        std::unique_lock<std::mutex> lock(mutex);
        for (;;) {
            start.wait(lock, [&] { return stopping || seen != generation; });
            if (stopping) { return; }
            seen = generation;
            auto& batch = *active;
            lock.unlock();
            work(trial, batch);
            lock.lock();
            if (--pending == 0) { done.notify_one(); }
        }
    }

    void dispatch(Batch& batch) {
        std::unique_lock<std::mutex> lock(mutex);
        if (active) { throw Error("This evaluator already has an active population"); }
        active = &batch;
        if (batch.results.size() > 1 && !threads.empty()) {
            pending = threads.size();
            ++generation;
            start.notify_all();
        }
        lock.unlock();
        work(trials.front(), batch);
        lock.lock();
        done.wait(lock, [&] { return pending == 0; });
        active = nullptr;
        if (batch.failure) { std::rethrow_exception(batch.failure); }
    }
};

PopulationEvaluator::PopulationEvaluator(const Circuit& circuit, const std::vector<std::string>& parameters,
                                         unsigned workers, const std::vector<std::string>& probes) {
    data_ = reporting<NetlistError>([&] {
        if (workers == 0) { throw NetlistError("A population needs at least one worker"); }
        if (parameters.empty()) { throw NetlistError("A population needs at least one parameter"); }
        return std::make_unique<Data>(circuit, parameters, workers, probes);
    });
}

PopulationEvaluator::~PopulationEvaluator() = default;

std::vector<Evaluation> PopulationEvaluator::evaluate(const double* coordinates, std::size_t valueCount,
                                                       const Objective& objective, const Options& options,
                                                       const std::vector<std::uint64_t>& seeds) {
    const auto width = data_->width;
    if (valueCount && !coordinates) { throw NetlistError("Missing population coordinates"); }
    if (valueCount % width) { throw NetlistError("Incomplete row of population coordinates"); }
    const auto rows = valueCount / width;
    if (!seeds.empty() && seeds.size() != rows) { throw NetlistError("Expected one seed per candidate"); }
    if (options.threads == 0) { throw NetlistError("A run needs at least one thread"); }
    if (!objective) { throw NetlistError("A population needs an objective"); }
    Data::Batch batch{coordinates, objective, options, seeds, std::vector<Evaluation>(rows), {0}, {}};
    if (rows) { data_->dispatch(batch); }
    return std::move(batch.results);
}

std::string version() { return VERSION; }

} // namespace josaic
