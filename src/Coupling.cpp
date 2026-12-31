// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "Constants.hpp"
#include "Devices.hpp"
#include "Errors.hpp"
#include "Input.hpp"
#include "Misc.hpp"
#include "Parameters.hpp"
#include "ProgressBar.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <locale>
#include <map>
#include <sstream>
#include <string_view>
#include <unordered_map>
#include <unordered_set>

using namespace josaic::engine;

namespace {

// The inductors that are coupled to the first one, directly or through others.
std::vector<int64_t> coupled_group(const Components& components, int64_t first, std::unordered_set<int64_t>& visited) {
    std::vector<int64_t> group{first};
    for (size_t k = 0; k < group.size(); ++k) {
        for (const auto& mutual : components.get<Inductor>(group[k]).mutual) {
            if (visited.insert(mutual.first).second) { group.push_back(mutual.first); }
        }
    }
    std::sort(group.begin(), group.end());
    return group;
}

// Whether coupling factors between these inductors leave any energy positive. Factorizes the sparse
// normalized matrix, without squaring or multiplying inductances that may be tiny.
bool positive_definite(const Components& components, const std::vector<int64_t>& group) {
    std::unordered_map<int64_t, size_t> position;
    for (size_t k = 0; k < group.size(); ++k) { position[group[k]] = k; }
    std::vector<std::map<size_t, double>> upper(group.size());
    const auto usable = [](double inductance) { return std::isfinite(inductance) && inductance > 0; };
    for (size_t i = 0; i < group.size(); ++i) {
        const auto& d = components.get<Inductor>(group[i]);
        if (!usable(d.value)) { return false; }
        upper[i][i] = 1.0;
        for (const auto& [index, mutual] : d.mutual) {
            const auto   j     = position.at(index);
            const double other = components.get<Inductor>(index).value;
            if (i == j || !usable(other) || !std::isfinite(mutual)) { return false; }
            if (j > i) { upper[i][j] += mutual / (std::sqrt(d.value) * std::sqrt(other)); }
        }
    }
    for (size_t k = 0; k < upper.size(); ++k) {
        const double pivot = upper[k].at(k);
        if (!std::isfinite(pivot) || pivot <= 64 * std::numeric_limits<double>::epsilon() * static_cast<double>(group.size())) { return false; }
        for (auto i = upper[k].upper_bound(k); i != upper[k].end(); ++i) {
            for (auto j = i; j != upper[k].end(); ++j) { upper[i->first][j->first] -= (i->second / pivot) * j->second; }
        }
    }
    return true;
}

// The flux of a nonlinear inductor follows from its current only if the coupling is weak enough.
void check_nonlinear_coupling(const Components& components) {
    std::unordered_set<int64_t> visited;
    for (const auto start : components.of<Inductor>()) {
        if (!visited.insert(start).second || components.get<Inductor>(start).mutual.empty()) { continue; }
        const auto group = coupled_group(components, start, visited);
        if (std::any_of(group.begin(), group.end(), [&](int64_t index) { return components.get<Inductor>(index).alpha > 0; })
            && !positive_definite(components, group)) {
            fail::component(components.get<Inductor>(start).label + ": nonlinear coupling requires a finite positive-definite base inductance matrix without self-coupling");
        }
    }
}

} // namespace

void josaic::engine::couple_inductors(const Input& iObj, Components& components) {
    if (components.mutualinductances.empty()) { return; }
    std::unordered_map<std::string_view, int64_t> inductors;
    bool nonlinear = false;
    for (const auto index : components.of<Inductor>()) {
        const auto& inductor = components.get<Inductor>(index);
        inductors.emplace(inductor.label, index);
        nonlinear = nonlinear || inductor.alpha > 0;
    }
    ProgressBar bar(!iObj.argMin, "Adding Mutual Inductances", components.mutualinductances.size());
    double      done = 0;
    for (const auto& [line, scope] : components.mutualinductances) {
        bar.update(done++);
        if (line.size() < 4) { fail::coupling(Misc::vector_to_string(line)); }
        const auto first = inductors.find(line[1]), second = inductors.find(line[2]);
        if (first == inductors.end()) { fail::missing_inductor(line[1]); }
        if (second == inductors.end()) { fail::missing_inductor(line[2]); }
        const double factor = parse_param(line[3], iObj.parameters, scope);
        // A larger factor would let the inductors supply energy.
        if (!(std::abs(factor) <= 1 + 1e-9)) {
            std::ostringstream text;
            text.imbue(std::locale::classic());
            text << factor;
            fail::coupling(Misc::vector_to_string(line) + "\nThe coupling factor must lie between -1 and 1. Here it is " + text.str() + ".");
        }
        auto &       one = components.get<Inductor>(first->second), &two = components.get<Inductor>(second->second);
        const double mutual = factor * (nonlinear ? std::sqrt(one.value) * std::sqrt(two.value) : std::sqrt(one.value * two.value));
        if (mutual == 0) { continue; }
        const auto couple = [mutual](Inductor& d, const Inductor& other, int64_t index) {
            d.stamp.values.push_back(-mutual / Constants::SIGMA);
            d.stamp.columns.push_back(other.current);
            ++d.stamp.widths.back();
            d.mutual.emplace_back(index, mutual);
        };
        couple(one, two, second->second);
        couple(two, one, first->second);
    }
    bar.complete();
    if (nonlinear) { check_nonlinear_coupling(components); }
}

