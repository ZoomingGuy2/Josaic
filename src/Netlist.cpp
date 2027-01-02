// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "Netlist.hpp"

#include "Errors.hpp"
#include "Misc.hpp"

#include <algorithm>
#include <iostream>

namespace josaic::engine {
namespace {

using Subcircuits = std::unordered_map<std::string, Subcircuit>;
using Overrides   = std::unordered_map<std::string, std::string>;

bool ground(const std::string& node) { return node == "0" || node == "GND"; }

struct Instance {
    std::string                                      label, type;
    tokens_t                                         io;
    std::vector<std::pair<std::string, std::string>> assignments;
};
Instance read_instance(const tokens_t& line, const Subcircuits& subcircuits) {
    const auto end = parameter_start(line, 1);
    Instance   instance{line.front(), {}, {}, parameter_assignments(line, end)};
    // Both documented instance conventions put the type at one end of the IO.
    size_t type = end;
    if (end > 1 && subcircuits.count(line[1]) != 0) { type = 1; }
    else if (end > 1 && subcircuits.count(line[end - 1]) != 0) { type = end - 1; }
    if (type == end) {
        fail::with("Input", "The subcircuit in the following line was not found:\n" + Misc::vector_to_string(line)
                                + "\nPlease ensure all subcircuits exist and are correctly named.");
    }
    instance.type = line[type];
    for (size_t i = 1; i < end; ++i) {
        if (i != type) { instance.io.push_back(line[i]); }
    }
    if (instance.io.size() != subcircuits.at(instance.type).io.size()) { fail::subcircuit_mismatch(instance.label); }
    return instance;
}

// "R1=5" on an instance replaces the value of the device R1 in it.
void replace_value(tokens_t& line, const std::string& value) {
    const auto replace = [&](const std::string& key, std::string& word) {
        const bool found = word.find(key) != std::string::npos;
        if (found) { word = key + value; }
        return found;
    };
    switch (line.front().front()) {
        case 'R':
        case 'C':
        case 'L':
        case 'K': line.at(3) = value; break;
        case 'E':
        case 'F':
        case 'H':
        case 'G': line.at(5) = value; break;
        case 'T':
            for (auto& word : line) { replace("TD=", word); }
            break;
        case 'B':
            for (auto& word : line) { replace("AREA=", word) || replace("IC=", word); }
            break;
        default: break;
    }
}

void refuse_recursion(std::unordered_map<std::string, std::unordered_set<std::string>> dependencies) {
    while (!dependencies.empty()) {
        tokens_t ready, open;
        for (const auto& [name, needed] : dependencies) { (needed.empty() ? ready : open).push_back(name); }
        if (ready.empty()) { fail::with("Netlist", "Recursive subcircuit dependency detected.\nUnresolved subcircuits: " + Misc::vector_to_string(open)); }
        for (const auto& name : ready) { dependencies.erase(name); }
        for (auto& [name, needed] : dependencies) {
            for (const auto& done : ready) { needed.erase(done); }
        }
    }
}

// Writes the main netlist and, in place of every instance, the lines of its subcircuit.
class Expander {
    const Netlist& source_;
    Netlist&       result_;
    param_map&     parameters_;
    // By subcircuit
    std::unordered_map<std::string, std::vector<std::pair<std::string, Parameter>>> defaults_;
    std::unordered_map<std::string, std::vector<const tokens_t*>>                   modelLines_;
    std::unordered_map<const tokens_t*, Model>                                      plainModels_; // of netlists without parameters

    struct Frame {
        const std::vector<tokens_t>& lines;
        const tokens_t&              pins;
        tokens_t                     io;   // the nodes behind the pins
        std::string                  path; // the innermost instance first
        string_o                     scope;
        size_t                       next = 0, first = 0; // the line in turn, and the first one that it wrote
        Overrides                    overrides;           // of values of devices, by their full label
    };
    static std::string bind(const std::string& node, const Frame& frame) {
        const auto pin = std::find(frame.pins.begin(), frame.pins.end(), node);
        if (pin != frame.pins.end()) { return frame.io.at(static_cast<size_t>(pin - frame.pins.begin())); }
        return frame.path.empty() || ground(node) ? node : node + "|" + frame.path;
    }
    void write_device(tokens_t line, const Frame& frame) {
        const char type  = line.front().front();
        size_t     nodes = std::string("EFGHT").find(type) != std::string::npos ? 4 : 2;
        if (type == 'B' && line.size() > 4) {
            const auto* model = result_.models.find<JunctionModel>(line[4], frame.scope);
            if (model && model->gwidth) { nodes = 3; }
        }
        if (!frame.path.empty()) { line.front() += "|" + frame.path; }
        if (line.size() <= nodes) { fail::component(Misc::vector_to_string(line)); }
        for (size_t n = 1; n <= nodes; ++n) { line[n] = bind(line[n], frame); }
        for (auto& word : line) {
            if (word.rfind("GC=", 0) == 0) { word = "GC=" + bind(word.substr(3), frame); }
        }
        result_.expNetlist.emplace_back(std::move(line), frame.scope);
    }
    // The parameters of an instance: the defaults of its subcircuit, and what its line gives.
    void set_parameters(const Instance& instance, const Frame& outer, Frame& inner) {
        std::vector<ParameterName> names;
        std::unordered_set<std::string> declared;
        if (const auto found = defaults_.find(instance.type); found != defaults_.end()) {
            for (const auto& [name, parameter] : found->second) {
                names.emplace_back(name, inner.scope);
                declared.insert(name);
                parameters_[names.back()] = {parameter.expression, std::nullopt};
            }
        }
        for (const auto& [name, expression] : instance.assignments) {
            // Overrides are evaluated in the caller, before local shadowing. The bound value is fixed; reparsing must not
            // capture a child variable with the same name as the caller expression.
            const double value = parse_param(expression, parameters_, outer.scope);
            const auto   text  = Misc::precise_to_string(value);
            parameters_[ParameterName(name, inner.scope)] = {text, value};
            if (declared.count(name) == 0) { inner.overrides[name + "|" + inner.path] = text; }
        }
        parse_parameters(parameters_, names);
    }
    // Without parameters a line means the same in every instance, so it is read only once.
    void add_model(const tokens_t& line, const string_o& scope) {
        if (!parameters_.empty()) { result_.models.add(parse_model(line, scope, parameters_)); return; }
        auto known = plainModels_.find(&line);
        if (known == plainModels_.end()) { known = plainModels_.emplace(&line, parse_model(line, scope, parameters_)).first; }
        result_.models.add({known->second.name, scope, known->second.kind});
    }
    Frame open_instance(const tokens_t& line, const Frame& outer) {
        auto        instance   = read_instance(line, source_.subcircuits);
        const auto& definition = source_.subcircuits.at(instance.type);
        for (auto& node : instance.io) { node = bind(node, outer); }
        const auto path = instance.label + (outer.path.empty() ? "" : "|" + outer.path);
        Frame      inner{definition.lines, definition.io, std::move(instance.io), path, "|" + path, 0, result_.expNetlist.size(), {}};
        set_parameters(instance, outer, inner);
        for (const auto* model : modelLines_[instance.type]) { add_model(*model, inner.scope); }
        for (size_t pin = 0; pin < definition.io.size(); ++pin) { result_.nodeAliases[definition.io[pin] + "|" + path] = inner.io[pin]; }
        return inner;
    }
    // The values that an outer instance gives win over those of an inner one, so they come last.
    void close_instance(const Frame& frame) {
        if (frame.overrides.empty()) { return; }
        for (size_t i = frame.first; i < result_.expNetlist.size(); ++i) {
            auto&      line  = result_.expNetlist[i].first;
            const auto value = frame.overrides.find(line.front());
            if (value != frame.overrides.end()) { replace_value(line, value->second); }
        }
    }

  public:
    Expander(const Netlist& source, Netlist& result, param_map& parameters) : source_(source), result_(result), parameters_(parameters) {
        std::vector<ParameterName> globals;
        for (const auto& [name, parameter] : parameters) {
            if (!name.scope) { globals.push_back(name); }
            else { defaults_[*name.scope].emplace_back(name.name, parameter); }
        }
        parse_parameters(parameters, globals);
        for (const auto& [key, line] : source.modelLines) {
            if (key.second) { modelLines_[*key.second].push_back(&line); }
            else { result.models.add(parse_model(line, std::nullopt, parameters)); }
        }
    }
    void expand() {
        const tokens_t     none;
        std::vector<Frame> stack;
        stack.push_back({source_.maindesign, none, {}, {}, std::nullopt, 0, 0, {}});
        while (!stack.empty()) {
            auto& frame = stack.back();
            if (frame.next == frame.lines.size()) {
                close_instance(frame);
                stack.pop_back();
                continue;
            }
            const auto& line = frame.lines[frame.next++];
            if (line.front().front() != 'X') { write_device(line, frame); }
            else { stack.push_back(open_instance(line, frame)); }
        }
    }
};

void count(NodeCounts& counts, const std::string& node) {
    if (!ground(node)) { ++counts[node]; }
}

void print_counts(const NodeCounts& counts) {
    bool clean = true;
    for (const auto& [node, uses] : counts) {
        if (uses == 2) { continue; }
        clean = false;
        std::cout << "  - Node '" << node << "' looks "
                  << (uses < 2 ? "either undefined or unused." : "overused (" + std::to_string(uses) + ").") << "\n";
    }
    if (clean) { std::cout << "  Everything looks fine! (Checked " << counts.size() << " nodes.)\n"; }
}

} // namespace

void Netlist::check_subcircuits() {
    std::unordered_map<std::string, std::unordered_set<std::string>> dependencies;
    subcircuitNodes_.clear();
    for (const auto& [name, definition] : subcircuits) {
        auto&      needed  = dependencies[name];
        const bool counted = sanityCheck && sanityCheckSubckts.count(name) != 0;
        NodeCounts nodes;
        for (const auto& pin : definition.io) { count(nodes, pin); }
        for (const auto& line : definition.lines) {
            tokens_t used;
            if (line.front().front() == 'X') {
                auto instance = read_instance(line, subcircuits);
                needed.insert(instance.type);
                used = std::move(instance.io);
            } else if (counted) {
                used.assign(line.begin() + 1, line.begin() + static_cast<std::ptrdiff_t>(std::min<size_t>(3, line.size())));
            }
            if (!counted) { continue; }
            for (const auto& node : used) { count(nodes, node); }
        }
        if (counted) { subcircuitNodes_[name] = std::move(nodes); }
    }
    refuse_recursion(std::move(dependencies));
}

void Netlist::expand_maindesign(param_map& parameters) {
    check_subcircuits();
    expand_from(*this, parameters);
    subcircuits.clear();
}

void Netlist::expand_from(const Netlist& source, param_map& parameters) {
    expNetlist.clear();
    nodeAliases.clear();
    models = Models();
    mainNodes_.clear();
    maindesignLines = source.maindesign.size();
    subcktTotal     = source.subcircuits.size();
    if (sanityCheck) {
        for (const auto& line : source.maindesign) {
            if (line.front().front() != 'X') { continue; }
            for (const auto& node : read_instance(line, source.subcircuits).io) { count(mainNodes_, node); }
        }
    }
    Expander(source, *this, parameters).expand();
}

void Netlist::take_expansion(Netlist&& other) {
    expNetlist  = std::move(other.expNetlist);
    models      = std::move(other.models);
    nodeAliases = std::move(other.nodeAliases);
}

void Netlist::release_layout() {
    std::vector<tokens_t>().swap(maindesign);
    std::unordered_map<std::string, Subcircuit>().swap(subcircuits);
    modelLines.clear();
}

void Netlist::release_retry_data() {
    std::vector<std::pair<tokens_t, string_o>>().swap(expNetlist);
    models = Models();
    std::unordered_map<std::string, std::string>().swap(nodeAliases);
}

void Netlist::sanity_check() {
    if (!sanityCheck) { return; }
    // Besides the instances, the devices of the main netlist
    for (const auto& [tokens, scope] : expNetlist) {
        const auto& label = tokens.front();
        if (std::string("RLCBVPTI").find(label.front()) == std::string::npos || label.find('|') != std::string::npos) { continue; }
        const size_t nodes = label.front() == 'T' ? 4 : 2;
        for (size_t k = 1; k <= nodes; ++k) { count(mainNodes_, tokens[k]); }
    }
    std::cout << "\nSanity check results:\nmain design:\n";
    print_counts(mainNodes_);
    for (const auto& name : sanityCheckSubckts) {
        const auto found = subcircuitNodes_.find(name);
        if (found == subcircuitNodes_.end()) { std::cout << "Subcircuit '" << name << "' does not exist. Skip.\n"; continue; }
        std::cout << "'" << name << "':\n";
        print_counts(found->second);
    }
    std::cout << std::endl;
}

} // namespace josaic::engine
