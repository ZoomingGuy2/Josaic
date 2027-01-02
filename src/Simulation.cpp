// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "Simulation.hpp"

#include "Constants.hpp"
#include "Errors.hpp"
#include "OutputSamples.hpp"
#include "Rng.hpp"

#include <algorithm>
#include <cmath>
#include <new>
#include <stdexcept>

using namespace josaic::engine;

namespace {

void validate_matrix(const Matrix& matrix) {
    const auto n = matrix.branchIndex;
    if (n <= 0 || matrix.rp.size() != static_cast<size_t>(n) + 1 || matrix.ci.empty() || matrix.ci.size() != matrix.nz.size()
        || matrix.rp.back() != static_cast<int64_t>(matrix.nz.size())) {
        fail::matrix("Inconsistent dimensions or empty circuit.");
    }
    if (!std::all_of(matrix.nz.begin(), matrix.nz.end(), [](double value) { return std::isfinite(value); })) {
        fail::matrix("Invalid column index or non-finite coefficient.");
    }
}

} // namespace

SimulationOptions SimulationOptions::standard(unsigned threads, Engine engine) {
    SimulationOptions options;
    options.maxWorkers                    = threads;
    options.parallelBlocks                = threads > 1;
    options.stepThreads                   = threads;
    options.retainLineHistories           = false;
    options.referenceMode                 = engine == Engine::Reference;
    options.releaseComponentsAfterPrepare = true;
    options.domains                       = engine != Engine::Blocks;
    options.outputSamplesOnly             = true;
    return options;
}

Simulation::Simulation(Input& iObj, Matrix& mObj, SimulationOptions options) : options_(std::move(options)) {
    // Every solver may ask for a smaller timestep, or leave the circuit to the next one.
    std::vector<Outcome (Simulation::*)(Matrix&)> solvers;
    if (options_.domains && !options_.referenceMode) { solvers.push_back(&Simulation::run_domains); }
    if (!options_.referenceMode) { solvers.push_back(&Simulation::run_blocks); }
    solvers.push_back(&Simulation::run_scalar);
    size_t first = 0;
    for (;;) {
        validate_matrix(mObj);
        setup(iObj, mObj);
        size_t solver  = first;
        auto   outcome = (this->*solvers[solver])(mObj);
        while (outcome == Outcome::NotUsed) { outcome = (this->*solvers[++solver])(mObj); }
        if (outcome == Outcome::Complete) { break; }
        if (outcome == Outcome::Abandoned) { ++first; }
        if (outcome == Outcome::StepTooLarge) { iObj.transSim.tstep = iObj.transSim.tstep / 2; }
        rebuild(iObj, mObj);
    }
    set_times();
}

void Simulation::rebuild(Input& iObj, Matrix& mObj) {
    if (options_.reloadRetryData) { options_.reloadRetryData(iObj); }
    // Use the same random numbers from the start, however many attempts came before.
    Rng::rewind();
    const bool quiet = std::exchange(iObj.argMin, true);
    mObj.start_over();
    mObj.create_matrix(iObj);
    find_relevant_traces(iObj, mObj);
    iObj.argMin = quiet;
}

void Simulation::release_runtime_storage() {
    driven_ = DrivenInductors{};
    for (auto* values : {&x_, &b_, &next_}) { std::vector<double>().swap(*values); }
    std::vector<CompactJunction>().swap(compactJunctions_);
    std::vector<CompactResistor>().swap(compactResistors_);
}

void Simulation::setup(Input& iObj, Matrix& mObj) {
    simSize_  = iObj.transSim.simsize();
    stepSize_ = iObj.transSim.tstep;
    startup_  = iObj.transSim.startup;
    minOut_   = iObj.argMin;
    results   = Results{};
    select_outputs(mObj);
    results.simulatedSteps = simSize_;
    if (options_.outputSamplesOnly && !mObj.relevantTraces.empty()) {
        results.storedSteps = detail::output_steps(iObj.transSim, simSize_, mObj.relevantTraces);
    }
    reserve_outputs();
}

void Simulation::select_outputs(const Matrix& mObj) {
    const auto unknowns = static_cast<size_t>(mObj.branchIndex);
    const auto before   = [&](int64_t node) { results.phaseBefore.emplace(node, std::array<double, 2>{}); };
    results.xVector.resize(unknowns);
    requested_.clear();
    if (mObj.relevantTraces.empty()) { // store everything
        for (auto& history : results.xVector) { history.emplace(); }
        for (size_t node = 0; node < mObj.nm.size(); ++node) { before(static_cast<int64_t>(node)); }
    } else {
        for (const auto index : mObj.relevantIndices) { results.xVector.at(static_cast<size_t>(index)).emplace(); }
        for_each_signal(mObj.relevantTraces, [&](const Signal& signal) {
            if (const auto* s = std::get_if<SourceCurrent>(&signal)) {
                results.sourceCurrents.resize(mObj.sourcegen.size());
                results.sourceCurrents.at(static_cast<size_t>(s->source)).emplace();
            } else if (std::holds_alternative<VoltageAcross>(signal)) {
                for_each_unknown(signal, before);
            }
        });
        // Lines keep the histories that they need themselves, except in the scalar solver.
        if (!options_.retainLineHistories && !mObj.components.of<TransmissionLine>().empty()) {
            requested_.assign(unknowns, 0);
            for_each_signal(mObj.relevantTraces, [&](const Signal& signal) {
                for_each_unknown(signal, [&](int64_t index) { requested_.at(static_cast<size_t>(index)) = 1; });
            });
        }
    }
    retainedIndices_.clear();
    for (size_t k = 0; k < unknowns; ++k) {
        if (results.xVector[k]) { retainedIndices_.push_back(k); }
    }
}

std::vector<int64_t> Simulation::requested_columns() const {
    std::vector<int64_t> columns;
    for (const auto k : retainedIndices_) {
        if (requested_.empty() || requested_[k]) { columns.push_back(static_cast<int64_t>(k)); }
    }
    return columns;
}
void Simulation::drop_unrequested() {
    for (const auto k : retainedIndices_) {
        if (!requested_.empty() && !requested_[k]) { results.xVector[k].reset(); }
    }
}

// Asks for all the memory of the results at once, so that a run that can never fit fails here and not at its end.
void Simulation::reserve_outputs() {
    const auto samples = results.storedSteps.empty() ? static_cast<size_t>(simSize_) : results.storedSteps.size();
    try {
        results.timeAxis.reserve(samples);
        for (const auto k : requested_columns()) { results.xVector[k]->reserve(samples); }
        for (auto& history : results.sourceCurrents) {
            if (history) { history->reserve(samples); }
        }
    } catch (const std::bad_alloc&) {
        fail::storage(std::to_string(simSize_));
    } catch (const std::length_error&) {
        fail::storage(std::to_string(simSize_));
    }
}

void Simulation::set_times() {
    const auto& stored = results.storedSteps;
    const auto  count  = stored.empty() ? static_cast<size_t>(simSize_) : stored.size();
    for (size_t k = 0; k < count; ++k) {
        results.timeAxis.push_back(static_cast<double>(stored.empty() ? static_cast<int64_t>(k) : stored[k]) * stepSize_);
    }
}

int64_t Simulation::startup_steps() const {
    if (!startup_) { return 0; }
    // Integer conversion must happen after the bounds check. Extremely small
    // valid timesteps would otherwise overflow the intermediate int64_t.
    const double proposed = 2 * std::pow(10, (std::abs(std::log10(stepSize_)) - 12) * 2 + 1);
    const auto   startup  = proposed >= 1000 ? int64_t{1000} : static_cast<int64_t>(proposed);
    if (!std::isfinite(static_cast<double>(startup) * stepSize_)) { fail::transient("Startup interval exceeds the supported range"); }
    return startup;
}
