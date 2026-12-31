// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "Matrix.hpp"

#include "Advice.hpp"
#include "Errors.hpp"
#include "Misc.hpp"
#include "Noise.hpp"
#include "Parameters.hpp"
#include "Rng.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

using namespace josaic::engine;

namespace {

// Every line must take at least one step.
void fit_step_to_lines(Input& iObj) {
    double step = iObj.transSim.tstep;
    for (const auto& [tokens, subcircuit] : iObj.netlist.expNetlist) {
        if (tokens.front().front() != 'T') { continue; }
        double delay = 0;
        for (size_t k = 5; k < tokens.size(); ++k) {
            if (tokens[k].size() < 4 || tokens[k].compare(0, 3, "TD=") != 0) { continue; }
            // Anything wrong with the line is reported when it is created.
            try { delay = parse_param(tokens[k].substr(3), iObj.parameters, subcircuit); } catch (const std::exception&) { delay = 0; }
        }
        while (std::isfinite(delay) && delay > 0 && std::round(delay / step) < 1) { step /= 2; }
    }
    if (step == iObj.transSim.tstep) { return; }
    iObj.transSim.tstep = step;
    (void)iObj.transSim.simsize();
}

} // namespace

void josaic::engine::merge_parallel_capacitors(Input& iObj) {
    // Expanded labels use '|', but requests may use '.' as the subcircuit
    // separator. Normalize them as find_relevant_traces does.
    std::vector<std::string> requests;
    for (const auto& line : iObj.controls) {
        for (auto token : line) {
            std::replace(token.begin(), token.end(), '.', '|');
            requests.push_back(std::move(token));
        }
    }
    const auto requested = [&](const std::string& label) {
        return std::any_of(requests.begin(), requests.end(), [&](const std::string& request) { return request.find(label) != std::string::npos; });
    };
    struct Group { double sum = 0; std::vector<size_t> members; };
    std::map<std::pair<std::string, std::string>, Group> groups;
    auto& netlist = iObj.netlist.expNetlist;
    for (size_t k = 0; k < netlist.size(); ++k) {
        const auto& [tokens, scope] = netlist[k];
        if (tokens.front().front() != 'C' || tokens.size() != 4) { continue; }
        const double value = parse_param(tokens[3], iObj.parameters, scope);
        if (!std::isfinite(value) || value <= 0.0) { continue; }
        const auto name = [](const std::string& node) { return node == "GND" ? "0" : node; };
        auto& group = groups[std::minmax<std::string>(name(tokens[1]), name(tokens[2]))];
        group.sum += value;
        group.members.push_back(k);
    }
    for (auto& [nodes, group] : groups) {
        const auto& members = group.members;
        if (members.size() < 2 || !std::isfinite(group.sum)
            || std::any_of(members.begin(), members.end(), [&](size_t k) { return requested(netlist[k].first[0]); })) { continue; }
        netlist[members[0]].first[3] = Misc::precise_to_string(group.sum);
        for (size_t k = 1; k < members.size(); ++k) { netlist[members[k]].first.clear(); }
    }
    netlist.erase(std::remove_if(netlist.begin(), netlist.end(), [](const auto& element) { return element.first.empty(); }), netlist.end());
}

void Matrix::start_over() {
    Matrix fresh;
    fresh.warnedAboutNoise_ = warnedAboutNoise_;
    fresh.warnedAboutWords_ = warnedAboutWords_;
    *this = std::move(fresh);
}

void Matrix::number_nodes(Input& iObj) {
    nm.reserve(iObj.netlist.expNetlist.size() * 2);
    for (auto& element : iObj.netlist.expNetlist) {
        auto& tokens = element.first;
        expand_inline_parameters(tokens, element.second, iObj.parameters);
        const char  type   = tokens.at(0).at(0);
        if (type == 'K') { continue; }
        const size_t nodes = std::string("EFGHT").find(type) == std::string::npos ? 2 : 4;
        if (tokens.size() < 4) { fail::component(Misc::vector_to_string(tokens)); }
        for (size_t k = 1; k <= nodes; ++k) {
            if (k == 3 && tokens.size() < 6) { fail::component(Misc::vector_to_string(tokens)); }
            if (tokens[k] != "GND" && tokens[k] != "0") { nm.try_emplace(tokens[k], static_cast<int64_t>(nm.size())); }
        }
    }
    nc.resize(nm.size());
    branchIndex = static_cast<int64_t>(nm.size()); // the currents follow the nodes
}

void Matrix::create_matrix(Input& iObj) {
    Rng::rewind();
    (void)iObj.transSim.simsize();
    spread.get_spreads(iObj);
    Noise::determine_noise_kinds(iObj);
    Noise::determine_global_temperature(iObj);
    Noise::determine_noise_effective_bandwidth(iObj);
    lm.reserve(iObj.netlist.expNetlist.size());
    number_nodes(iObj);
    fit_step_to_lines(iObj);
    if (spread.deterministic_capacitance()) { merge_parallel_capacitors(iObj); }
    create_devices(iObj, *this);
    Advice::give(Advice::rounded_lines(components, iObj));
    Advice::give(Advice::short_lossy_lines(components, iObj));
    if (!warnedAboutWords_) { warnedAboutWords_ = Advice::give(Advice::unused_words(iObj)); }
    if (!warnedAboutNoise_) { warnedAboutNoise_ = Advice::give(Advice::noise(components, iObj)); }
    couple_inductors(iObj, components);
    create_csr();
}

void Matrix::create_csr() {
    nz.clear();
    ci.clear();
    rp.assign(1, 0);
    for (const auto& node : nc) {
        for (const auto& [factor, current] : node) {
            nz.push_back(factor);
            ci.push_back(current);
        }
        rp.push_back(static_cast<int64_t>(ci.size()));
    }
    for (const auto& device : components.devices) {
        const auto& stamp = std::visit([](const auto& d) -> const Stamp& { return d.stamp; }, device);
        ci.insert(ci.end(), stamp.columns.begin(), stamp.columns.end());
        for (const auto width : stamp.widths) { rp.push_back(rp.back() + width); }
    }
    create_device_values();
}

void Matrix::create_device_values() {
    nz.resize(static_cast<size_t>(rp[nc.size()]));
    deviceOffsets_.clear();
    for (const auto& device : components.devices) {
        const auto& stamp = std::visit([](const auto& d) -> const Stamp& { return d.stamp; }, device);
        deviceOffsets_.push_back(nz.size());
        nz.insert(nz.end(), stamp.values.begin(), stamp.values.end());
    }
}

void Matrix::update_coefficient(size_t device, size_t localIndex, double value) {
    if (!std::isfinite(value)) { fail::matrix("Non-finite coefficient."); }
    const auto begin = deviceOffsets_.at(device);
    const auto end   = device + 1 < deviceOffsets_.size() ? deviceOffsets_[device + 1] : nz.size();
    if (localIndex >= end - begin) { throw std::out_of_range("Invalid device coefficient index"); }
    nz.at(begin + localIndex) = value;
}

void Matrix::release_devices() {
    components = Components{};
    decltype(nc)().swap(nc);
    decltype(nm)().swap(nm);
    decltype(lm)().swap(lm);
}

void Matrix::release_simulation_storage() {
    release_devices();
    decltype(sourcegen)().swap(sourcegen);
    decltype(nz)().swap(nz);
    decltype(ci)().swap(ci);
    decltype(rp)().swap(rp);
}
