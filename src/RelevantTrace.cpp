// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "RelevantTrace.hpp"

#include "Errors.hpp"
#include "Misc.hpp"

#include "Input.hpp"
#include "Matrix.hpp"

#include <algorithm>
#include <string>
#include <unordered_map>

namespace josaic::engine {
namespace {

// The operands of V(...), P(...) or I(...): one, or two of which the second is subtracted.
tokens_t trace_operands(const std::string& s) {
    const auto operands = Misc::tokenize(s, " ,\t");
    const auto comma    = s.find(',');
    const bool halves   = comma == std::string::npos
                       || (s.find(',', comma + 1) == std::string::npos && !Misc::tokenize(s.substr(0, comma)).empty()
                           && !Misc::tokenize(s.substr(comma + 1)).empty());
    if (operands.empty() || operands.size() > 2 || !halves) { fail::output_request(s); }
    return operands;
}

class Requests {
    const Input& input_;
    Matrix&      matrix_;
    int64_t      file_ = -1;

    void add(Quantity quantity, const std::string& operands, Signal signal, std::optional<Signal> subtract = std::nullopt) {
        const std::string label = std::string("\"") + static_cast<char>(quantity) + "(" + operands + ")\"";
        matrix_.relevantTraces.push_back({label, quantity, file_, std::move(signal), std::move(subtract)});
    }
    template <class Use> bool with_device(const std::string& label, Use&& use) const {
        const auto& devices = matrix_.components;
        size_t      k       = 0;
        while (k < devices.size() && !devices.visit(k, [&](const auto& d) { return d.label == label; })) { ++k; }
        if (k == devices.size()) { return false; }
        devices.visit(k, use);
        return true;
    }
    const CurrentSource* current_source(const std::string& label) const {
        const auto& sources = matrix_.components.currentsources;
        const auto  found   = std::find_if(sources.begin(), sources.end(), [&](const auto& s) { return s.label == label; });
        return found == sources.end() ? nullptr : &*found;
    }
    int_o node(std::string name) const {
        const auto alias = input_.netlist.nodeAliases.find(name);
        if (alias != input_.netlist.nodeAliases.end()) { name = alias->second; }
        if (name == "0" || name == "GND") { return std::nullopt; }
        const auto found = matrix_.nm.find(name);
        if (!found) { fail::trace(name); }
        return found;
    }
    static Signal across(Quantity quantity, int_o positive, int_o negative) {
        if (quantity == Quantity::Voltage) { return VoltageAcross{positive, negative}; }
        return PhaseAcross{positive, negative};
    }
    // Of a device, or of a node if no device has this name.
    Signal across(Quantity quantity, const std::string& name) const {
        if (!matrix_.lm.contains(name)) { return across(quantity, node(name), std::nullopt); }
        if (const auto* source = current_source(name)) {
            return across(quantity, source->port.positive, source->port.negative);
        }
        Signal signal;
        with_device(name, match{[&](const JJ& d) {
                                    if (quantity == Quantity::Voltage) { signal = Unknown{d.variable}; }
                                    else { signal = across(quantity, d.port.positive, d.port.negative); }
                                },
                                [&](const auto& d) { signal = across(quantity, d.port.positive, d.port.negative); }});
        return signal;
    }
    Signal current(const std::string& name) const {
        if (name.front() == 'I') {
            const auto* source = current_source(name);
            if (!source) { fail::trace(name); }
            return SourceCurrent{source->source};
        }
        Unknown branch{};
        if (!with_device(name, [&](const auto& d) { branch.index = d.current; })) {
            fail::with("Controls", "Request for current of " + name + " is invalid.\nCannot find device or cannot store current of a node.");
        }
        return branch;
    }
    void request(Quantity quantity, const std::string& text) {
        const auto operands = trace_operands(text);
        const auto signal   = [&](const std::string& name) { return quantity == Quantity::Current ? current(name) : across(quantity, name); };
        if (operands.size() == 1) { return add(quantity, operands[0], signal(operands[0])); }
        const bool nodes = quantity != Quantity::Current && !matrix_.lm.contains(operands[0]) && !matrix_.lm.contains(operands[1]);
        if (nodes) { return add(quantity, operands[0] + "," + operands[1], across(quantity, node(operands[0]), node(operands[1]))); }
        const Signal first = signal(operands[0]);
        add(quantity, text, first, signal(operands[1]));
    }
    static Quantity quantity_of(char letter, const std::string& word) {
        switch (letter) {
            case 'I':
            case 'C': return Quantity::Current;
            case 'V': return Quantity::Voltage;
            case 'P': return Quantity::Phase;
            default: fail::plot(word);
        }
    }
    // V(N), P(B1), I(L1), C(L1), L1#BRANCH, @B1[C]
    bool closed_request(const std::string& word, const std::string& line) {
        const auto unusable = [&] { fail::output_request(word + " in line:\n" + line); };
        const auto size     = word.size();
        switch (word.back()) {
            case ')':
                if (size < 4 || word[1] != '(') { fail::output_request(word); }
                request(quantity_of(word.front(), word), word.substr(2, size - 3));
                return true;
            case 'H':
                if (word.find("#BRANCH") == std::string::npos) { unusable(); }
                request(Quantity::Current, word.substr(0, word.find("#BRANCH")));
                return true;
            case ']':
                if (size < 4 || word.front() != '@') { unusable(); }
                request(word[size - 2] == 'I' ? quantity_of(' ', word) : quantity_of(word[size - 2], word), word.substr(1, size - 4));
                return true;
            default: return false;
        }
    }
    // NODEV 1 0, DEVI L1, PHASE B1: a word for the quantity, and all other words of the line are operands.
    void open_request(const std::string& word, const tokens_t& operands, const std::string& line) {
        static const std::unordered_map<std::string, std::pair<Quantity, size_t>> commands
            = {{"DEVV", {Quantity::Voltage, 2}}, {"NODEV", {Quantity::Voltage, 2}}, {"DEVI", {Quantity::Current, 1}},
               {"PHASE", {Quantity::Phase, 1}},  {"NODEP", {Quantity::Phase, 2}},   {"DEVP", {Quantity::Phase, 2}}};
        const auto command = commands.find(word);
        if (command == commands.end()) { fail::plot(word); }
        if (operands.empty()) { fail::output_request(word); }
        if (operands.size() > command->second.second) { fail::output_request(line); }
        request(command->second.first, operands.size() == 1 ? operands[0] : operands[0] + " " + operands[1]);
    }

  public:
    Requests(const Input& input, Matrix& matrix) : input_(input), matrix_(matrix) {}
    void next_file() { ++file_; }
    void read(tokens_t line) {
        const auto original = Misc::vector_to_string(line);
        const bool save     = line.front() == "SAVE";
        if (line.size() > 1 && line[1] == "TRAN") { line.erase(line.begin() + 1); }
        for (auto& word : line) { std::replace(word.begin(), word.end(), '.', '|'); }
        const auto cleaned = Misc::vector_to_string(line);
        if (line.size() < 2 && !save) { fail::output_request(cleaned); }
        for (size_t k = 1; k < line.size(); ++k) {
            if (line[k].empty()) { fail::output_request(""); }
            if (closed_request(line[k], original)) { continue; }
            return open_request(line[k], tokens_t(line.begin() + static_cast<std::ptrdiff_t>(k) + 1, line.end()), cleaned);
        }
    }
    void all_nodes() {
        const auto quantity = input_.argAnal == AnalysisType::Voltage ? Quantity::Voltage : Quantity::Phase;
        // In the order of a hash table that grew this way, which is that of JoSIM's columns
        std::unordered_map<std::string, int64_t> nodes;
        nodes.reserve(matrix_.nodesExpected);
        for (const auto name : matrix_.nm.all()) { nodes.emplace(name, static_cast<int64_t>(nodes.size())); }
        for (const auto& [name, index] : nodes) {
            const std::string label = std::string(1, static_cast<char>(quantity)) + "(" + name + ")";
            matrix_.relevantTraces.push_back({label, quantity, -1, across(quantity, index, std::nullopt), std::nullopt});
        }
    }
};
} // namespace

void find_relevant_traces(const Input& iObj, Matrix& mObj) {
    Requests requests(iObj, mObj);
    for (const auto& line : iObj.controls) {
        const auto& control = line.front();
        if (control == "PRINT" || control == "PLOT" || control == "SAVE") { requests.read(line); }
        else if (control == "FILE") { requests.next_file(); }
    }
    if (mObj.relevantTraces.empty()) { requests.all_nodes(); }
    auto&      indices = mObj.relevantIndices;
    const auto keep    = [&](int64_t index) { indices.push_back(index); };
    for_each_signal(mObj.relevantTraces, [&](const Signal& signal) { for_each_unknown(signal, keep); });
    // Lines read their past from the histories.
    for (const auto k : mObj.components.of<TransmissionLine>()) {
        const auto& line = mObj.components.get<TransmissionLine>(k);
        for (const auto& node : {line.port.positive, line.port.negative, line.port2.positive, line.port2.negative}) {
            if (node) { keep(*node); }
        }
        keep(line.current);
        keep(line.current2);
    }
    std::sort(indices.begin(), indices.end());
    indices.erase(std::unique(indices.begin(), indices.end()), indices.end());
}

} // namespace josaic::engine
