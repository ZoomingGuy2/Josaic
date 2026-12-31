// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_PARAMETERS_HPP
#define JOSAIC_PARAMETERS_HPP

#include "TypeDefines.hpp"

#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace josaic::engine {

// Parameters of the main netlist have no scope, those of a subcircuit its name, and those of an instance '|' and its path.
struct ParameterName {
    std::string name;
    string_o    scope;
    ParameterName(std::string n, string_o s) : name(std::move(n)), scope(std::move(s)) {}
    bool operator==(const ParameterName& other) const { return name == other.name && scope == other.scope; }
};
struct ParameterHash {
    size_t operator()(const ParameterName& p) const { return std::hash<std::string>()(p.name) ^ (std::hash<string_o>()(p.scope) << 1); }
};

struct Parameter {
    std::string expression;
    double_o    value; // once it is known
};
using param_map = std::unordered_map<ParameterName, Parameter, ParameterHash>;

// First header/instance token belonging to PARAMS: or NAME=EXPRESSION.
size_t parameter_start(const tokens_t& tokens, size_t first);

std::vector<std::pair<std::string, std::string>> parameter_assignments(const tokens_t& tokens, size_t first);

// Where a name is looked up next: in the instance around this one, and last in the main netlist.
string_o parent_parameter_scope(const string_o& scope);

// Reads a .param line.
void create_parameter(const tokens_t& line, param_map& parameters, const string_o& scope = std::nullopt);

double   parse_param(const std::string& expression, const param_map& parameters, const string_o& scope = std::nullopt);
// Nothing if it needs a parameter whose value is not known.
double_o try_parse_param(const std::string& expression, const param_map& parameters, const string_o& scope = std::nullopt);

// Calculates the parameters that have no value, all or some of them.
void parse_parameters(param_map& parameters);
void parse_parameters(param_map& parameters, const std::vector<ParameterName>& names);
void update_parameters(param_map& parameters);

// Replaces every {expression} in the words of a line by its value. It may have spaces.
void expand_inline_parameters(tokens_t& line, const string_o& scope, const param_map& parameters);

} // namespace josaic::engine

#endif // JOSAIC_PARAMETERS_HPP
