// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "Parameters.hpp"

#include "Constants.hpp"
#include "Errors.hpp"
#include "Misc.hpp"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <map>

namespace josaic::engine {
namespace {

constexpr auto npos = std::string::npos;

bool blank(char c) { return std::isspace(static_cast<unsigned char>(c)) != 0; }
bool digit(char c) { return std::isdigit(static_cast<unsigned char>(c)) != 0; }
bool gap(char c) { return blank(c) || c == ','; }
bool name_character(char c) { return std::isalnum(static_cast<unsigned char>(c)) != 0 || c == '_' || c == '|' || c == '.'; }

// The bracket that closes this one, or a zero.
char closing(char open) {
    switch (open) {
        case '(': return ')';
        case '[': return ']';
        case '{': return '}';
        default: return '\0';
    }
}
bool closes(char c) { return c == ')' || c == ']' || c == '}'; }

// Reads NAME=EXPRESSION one after the other. An expression ends where the next one begins.
struct AssignmentReader {
    const std::string& text;
    size_t             at = 0;

    template <class Kind> size_t skip(size_t from, Kind&& kind) const {
        while (from < text.size() && kind(text[from])) { ++from; }
        return from;
    }
    // Whether "NAME =" follows the blanks here.
    bool next_begins(size_t from) const {
        const auto name = skip(from, gap), end = skip(name, name_character), equals = skip(end, gap);
        return end > name && equals < text.size() && text[equals] == '=';
    }
    std::string name() {
        const auto begin = at, end = skip(at, name_character);
        at = skip(end, gap);
        if (end == begin || at == text.size() || text[at++] != '=') { fail::declaration(text); }
        return text.substr(begin, end - begin);
    }
    std::string expression() {
        const auto  begin = at;
        std::string open; // the closing brackets that are still to come
        for (; at < text.size(); ++at) {
            const char c = text[at];
            if (closing(c)) { open += closing(c); }
            else if (closes(c)) {
                if (open.empty() || open.back() != c) { fail::declaration(text); }
                open.pop_back();
            } else if (open.empty() && gap(c) && next_begins(at)) { break; }
        }
        auto value = text.substr(begin, at - begin);
        while (!value.empty() && gap(value.back())) { value.pop_back(); }
        if (!open.empty() || value.find_first_not_of(" \t,") == npos) { fail::declaration(text); }
        return value;
    }
};

using UnaryFunction = double (*)(double);
UnaryFunction find_function(const std::string& name) {
    static const std::map<std::string, UnaryFunction> functions = {
        {"COS", std::cos},     {"SIN", std::sin},     {"TAN", std::tan},     {"ACOS", std::acos},   {"ASIN", std::asin}, {"ATAN", std::atan},
        {"COSH", std::cosh},   {"SINH", std::sinh},   {"TANH", std::tanh},   {"ACOSH", std::acosh}, {"ASINH", std::asinh},
        {"ATANH", std::atanh}, {"EXP", std::exp},     {"LOG", std::log},     {"LOG10", std::log10}, {"SQRT", std::sqrt}, {"CBRT", std::cbrt}};
    const auto found = functions.find(name);
    return found == functions.end() ? nullptr : found->second;
}
double_o find_constant(const std::string& name) {
    static const std::map<std::string, double> constants = {
        {"PI", Constants::PI}, {"PHI_ZERO", Constants::PHI_ZERO}, {"BOLTZMANN", Constants::BOLTZMANN}, {"EV", Constants::EV}, {"HBAR", Constants::HBAR},
        {"C", Constants::C},   {"MU0", Constants::MU0},           {"EPS0", Constants::EPS0},           {"SIGMA", Constants::SIGMA}};
    const auto found = constants.find(name);
    return found == constants.end() ? double_o() : found->second;
}

const Parameter* find_parameter(const std::string& name, const param_map& parameters, string_o scope) {
    const auto upper = Misc::upper(name);
    for (;;) {
        auto found = parameters.find(ParameterName(name, scope));
        if (found == parameters.end() && upper != name) { found = parameters.find(ParameterName(upper, scope)); }
        if (found != parameters.end()) { return &found->second; }
        if (!scope) { return nullptr; }
        scope = parent_parameter_scope(scope);
    }
}

// sum: product {(+|-) product}, product: power {(*|/) power}, power: sign power | atom [^ power]
class Expression {
    const std::string& shown_; // in messages
    const param_map&   parameters_;
    const string_o&    scope_;
    std::string        text_;
    size_t             at_        = 0;
    bool               unknown_   = false; // a parameter without a value: the rest is not read
    bool               undefined_ = false; // some result was not finite

    char next() const { return at_ < text_.size() ? text_[at_] : '\0'; }
    bool take(char c) {
        if (next() != c) { return false; }
        ++at_;
        return true;
    }
    double checked(double value) {
        undefined_ = undefined_ || !std::isfinite(value);
        return value;
    }
    double stop() {
        unknown_ = true;
        at_      = text_.size();
        return 0;
    }
    double value_of(const Parameter& parameter) {
        if (!parameter.value) { return stop(); }
        if (!std::isfinite(*parameter.value)) { fail::expression(shown_); }
        return *parameter.value;
    }
    size_t word_end(size_t from) const { return std::min(text_.find_first_of("+-*/^()[]{}", from), text_.size()); }

    double number() {
        const char* begin = text_.c_str() + at_;
        char*       end   = nullptr;
        errno             = 0;
        (void)std::strtod(begin, &end);
        if (end == begin || errno == ERANGE) { fail::number(text_.substr(at_)); }
        // The sign of an exponent belongs to the number. Only later operators delimit its suffix.
        const auto last  = word_end(at_ + static_cast<size_t>(end - begin));
        const auto value = Misc::number(text_.substr(at_, last - at_));
        if (!value || !std::isfinite(*value)) { fail::expression(shown_); }
        at_ = last;
        return *value;
    }
    double group() {
        const char   close = closing(text_[at_++]);
        const double value = sum();
        if (unknown_ || take(close)) { return value; }
        if (next() == '\0' || closes(next())) { fail::parenthesis(shown_); }
        fail::expression(shown_);
    }
    double atom() {
        const char c = next();
        if (digit(c) || (c == '.' && at_ + 1 < text_.size() && digit(text_[at_ + 1]))) { return number(); }
        if (closing(c)) { return group(); }
        const auto end  = word_end(at_);
        const auto name = text_.substr(at_, end - at_);
        if (name.empty()) { fail::expression(shown_); }
        at_ = end;
        if (const auto* parameter = find_parameter(name, parameters_, scope_)) { return value_of(*parameter); }
        const auto upper = Misc::upper(name);
        if (const auto function = find_function(upper)) {
            if (!closing(next())) { fail::expression(shown_); }
            const double argument = group();
            return unknown_ ? 0 : checked(function(argument));
        }
        if (const auto constant = find_constant(upper)) { return *constant; }
        return stop();
    }
    double power() {
        if (take('-')) { return -power(); }
        if (take('+')) { return power(); }
        const double base = atom();
        return !unknown_ && take('^') ? checked(std::pow(base, power())) : base;
    }
    double product() {
        double value = power();
        for (;;) {
            if (take('*')) { value = checked(value * power()); }
            else if (take('/')) { value = checked(value / power()); }
            else { return value; }
        }
    }
    double sum() {
        double value = product();
        for (;;) {
            if (take('+')) { value = checked(value + product()); }
            else if (take('-')) { value = checked(value - product()); }
            else { return value; }
        }
    }

  public:
    Expression(const std::string& shown, const param_map& parameters, const string_o& scope)
        : shown_(shown), parameters_(parameters), scope_(scope), text_(shown) {
        text_.erase(std::remove_if(text_.begin(), text_.end(), blank), text_.end());
        if (text_.empty()) { fail::expression(shown_); }
    }
    double_o value() {
        // A whole name counts first, also with characters that are operators.
        const auto*  whole = find_parameter(text_, parameters_, scope_);
        const double value = whole ? value_of(*whole) : sum();
        if (unknown_) { return std::nullopt; }
        if (whole) { return value; }
        if (closes(next())) { fail::parenthesis(shown_); }
        if (next() != '\0' || undefined_) { fail::expression(shown_); }
        return value;
    }
};

} // namespace

size_t parameter_start(const tokens_t& tokens, size_t first) {
    for (size_t i = first; i < tokens.size(); ++i) {
        if (tokens[i] == "PARAMS:" || tokens[i].find('=') != npos || (i + 1 < tokens.size() && tokens[i + 1].front() == '=')) { return i; }
    }
    return tokens.size();
}

std::vector<std::pair<std::string, std::string>> parameter_assignments(const tokens_t& tokens, size_t first) {
    std::vector<std::pair<std::string, std::string>> result;
    if (first >= tokens.size()) { return result; }
    const auto       text = Misc::vector_to_string(tokens_t(tokens.begin() + static_cast<std::ptrdiff_t>(first), tokens.end()));
    AssignmentReader reader{text, text.rfind("PARAMS:", 0) == 0 ? size_t{7} : size_t{0}};
    while ((reader.at = reader.skip(reader.at, gap)) < text.size()) {
        auto name = reader.name();
        if (std::any_of(result.begin(), result.end(), [&](const auto& known) { return known.first == name; })) { fail::declaration(text); }
        result.emplace_back(std::move(name), reader.expression());
    }
    if (result.empty()) { fail::declaration(text); }
    return result;
}

string_o parent_parameter_scope(const string_o& scope) {
    if (!scope || scope->empty() || scope->front() != '|') { return std::nullopt; }
    const auto separator = scope->find('|', 1);
    return separator == npos ? string_o() : scope->substr(separator);
}

void create_parameter(const tokens_t& line, param_map& parameters, const string_o& scope) {
    if (line.size() < 2) { fail::declaration(Misc::vector_to_string(line)); }
    for (const auto& [name, expression] : parameter_assignments(line, 1)) {
        const ParameterName full(name, scope);
        if (parameters.count(full) != 0) { warn::with("Parsing", "Expression duplication: " + Misc::vector_to_string(line) + "\nReplacing."); }
        parameters[full] = {expression, std::nullopt};
    }
}

double_o try_parse_param(const std::string& expression, const param_map& parameters, const string_o& scope) {
    // Most values are plain numbers, perhaps with a suffix.
    if (!expression.empty() && (digit(expression[0]) || std::string(".+-").find(expression[0]) != npos)) {
        if (const auto number = Misc::number(expression); number && std::isfinite(*number)) { return number; }
    }
    return Expression(expression, parameters, scope).value();
}

double parse_param(const std::string& expression, const param_map& parameters, const string_o& scope) {
    const auto value = try_parse_param(expression, parameters, scope);
    if (!value) { fail::unknown_variables(expression); }
    return *value;
}

void parse_parameters(param_map& parameters) {
    std::vector<ParameterName> names;
    for (const auto& parameter : parameters) { names.push_back(parameter.first); }
    parse_parameters(parameters, names);
}

void parse_parameters(param_map& parameters, const std::vector<ParameterName>& names) {
    std::vector<ParameterName> pending;
    for (const auto& name : names) {
        if (!parameters.at(name).value) { pending.push_back(name); }
    }
    while (!pending.empty()) {
        const auto before = pending.size();
        pending.erase(std::remove_if(pending.begin(), pending.end(), [&](const ParameterName& name) {
            auto& parameter = parameters.at(name);
            parameter.value = try_parse_param(parameter.expression, parameters, name.scope);
            return parameter.value.has_value();
        }), pending.end());
        if (pending.size() == before) {
            std::string unknown;
            for (const auto& name : pending) { unknown += name.name + " " + name.scope.value_or("") + "\n"; }
            fail::unknown_variables(unknown);
        }
    }
}

void update_parameters(param_map& parameters) {
    for (auto& parameter : parameters) { parameter.second.value.reset(); }
    parse_parameters(parameters);
}

void expand_inline_parameters(tokens_t& line, const string_o& scope, const param_map& parameters) {
    for (size_t i = 0; i < line.size(); ++i) {
        const auto count = [&](char c) { return std::count(line[i].begin(), line[i].end(), c); };
        bool braces = false; // most words have none, and a loop over a short one is faster than a search
        for (const char c : line[i]) { braces |= c == '{' || c == '}'; }
        if (!braces) { continue; }
        while (count('{') > count('}') && i + 1 < line.size()) {
            line[i] += line[i + 1];
            line.erase(line.begin() + static_cast<std::ptrdiff_t>(i) + 1);
        }
        if (count('{') != count('}')) { fail::declaration(Misc::vector_to_string(line)); }
        for (size_t open = 0; (open = line[i].find('{', open)) != npos;) {
            size_t end   = open;
            int    depth = 0;
            do { depth += (line[i][end] == '{') - (line[i][end] == '}'); } while (++end < line[i].size() && depth > 0);
            const auto value = try_parse_param(line[i].substr(open + 1, end - open - 2), parameters, scope);
            if (!value) { fail::unknown_variables(Misc::vector_to_string(line)); }
            const auto text = Misc::precise_to_string(*value);
            line[i].replace(open, end - open, text);
            open += text.size();
        }
    }
}

} // namespace josaic::engine
