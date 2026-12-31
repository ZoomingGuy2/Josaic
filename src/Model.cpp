// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "Model.hpp"

#include "Errors.hpp"
#include "Misc.hpp"
#include "Tunnel.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <set>

namespace josaic::engine {
namespace {

bool blank(char c) { return std::isspace(static_cast<unsigned char>(c)) != 0; }

std::string without_spaces_around_equals(const std::string& text) {
    std::string out;
    for (size_t i = 0; i < text.size(); ++i) {
        if (text[i] == '=') {
            while (!out.empty() && blank(out.back())) { out.pop_back(); }
            while (i + 1 < text.size() && blank(text[i + 1])) { ++i; }
            out += '=';
        } else {
            out += text[i];
        }
    }
    return out;
}

// Splits at blanks and commas outside of parentheses and braces.
std::vector<std::string> split_items(const std::string& text) {
    std::vector<std::string> items(1);
    int                      parentheses = 0, braces = 0;
    for (const char c : text) {
        parentheses += (c == '(') - (c == ')');
        braces += (c == '{') - (c == '}');
        if (parentheses < 0 || braces < 0) { fail::model_parenthesis(text); }
        if (parentheses != 0 || braces != 0 || (!blank(c) && c != ',')) { items.back() += c; }
        else if (!items.back().empty()) { items.emplace_back(); }
    }
    if (parentheses != 0 || braces != 0) { fail::model_parenthesis(text); }
    if (items.back().empty()) { items.pop_back(); }
    return items;
}

struct Item { std::string key, value; };
Item read_item(const std::string& text) {
    const auto equals = text.find('=');
    if (equals == std::string::npos || equals == 0 || equals + 1 == text.size()) { fail::model(text); }
    return {Misc::upper(text.substr(0, equals)), text.substr(equals + 1)};
}

// What stands between the parentheses after the type, which are optional.
std::vector<std::string> model_items(const std::string& text, size_t typeLength) {
    const auto open = text.find('('), close = text.rfind(')');
    const bool opened = open != std::string::npos, closed = close != std::string::npos;
    if (!opened && !closed) { return split_items(without_spaces_around_equals(text.substr(typeLength))); }
    if (!opened || !closed || close < open) { fail::model_parenthesis(text); }
    if (!Misc::trim(text.substr(close + 1)).empty()) { fail::model(text); }
    return split_items(without_spaces_around_equals(text.substr(open + 1, close - open - 1)));
}

void warn_unknown(const tokens_t& line, const std::string& key) {
    warn::model_parameter(Misc::vector_to_string(tokens_t{Misc::vector_to_string(line), "\nThe parameter: ", key}));
}

LineModel parse_line_model(const std::vector<std::string>& items, const tokens_t& line, const string_o& scope, const param_map& parameters) {
    struct Range { double LineModel::* target; double least, most; const char* text; };
    static const Range                        gap{&LineModel::gapVoltage, 0.1e-3, 20e-3, "between 0.1 mV and 20 mV"};
    static const std::map<std::string, Range> ranges = {
        {"TAND", {&LineModel::lossTangent, 0, 0.1, "between 0 and 0.1"}},
        {"VG", gap},
        {"VGAP", gap},
        {"T", {&LineModel::temperature, 0, 100, "a temperature in kelvin below the critical one"}},
        {"LAMBDA", {&LineModel::penetration, 5e-9, 5e-6, "between 5 nm and 5 um"}},
        {"THICK", {&LineModel::thickness, 5e-9, 1e-4, "between 5 nm and 100 um"}},
        {"HEIGHT", {&LineModel::height, 1e-9, 1e-2, "between 1 nm and 1 cm"}},
        {"KIN", {&LineModel::kinetic, 0, 0.999, "between 0 and 0.999"}}};
    LineModel  m;
    const auto wrong = [&](const std::string& what) { fail::model(line[1] + ": " + what); };
    for (const auto& item : items) {
        const auto equals = item.find('=');
        if (equals == std::string::npos || equals == 0 || equals + 1 == item.size()) { wrong(item); }
        const auto [key, text] = read_item(item);
        const double value = parse_param(text, parameters, scope);
        const auto   range = ranges.find(key);
        if (range == ranges.end()) { warn_unknown(line, key); continue; }
        const auto& [target, least, most, allowed] = range->second;
        if (std::isnan(value) || value < least || value > most) { wrong(key + " must be " + allowed); }
        m.*target = value;
    }
    // Above about Tc = e VG / 3.2 k there is no gap of this size.
    if (Constants::BOLTZMANN * m.temperature * 3.2 > Constants::EV * m.gapVoltage) { wrong("T is too high for a superconductor with this VG"); }
    return m;
}

struct JunctionReader {
    const tokens_t&       line;
    const string_o&       scope;
    const param_map&      parameters;
    JunctionModel         model;
    std::optional<double> betaC;
    std::set<std::string> given;

    bool was_given(const char* key) const { return given.count(key) != 0; }
    void require(bool valid, const std::string& what) const {
        if (!valid) { fail::model(line[1] + ": " + what); }
    }

    // {a,b,c} or a,b,c
    void read_harmonics(std::string text) {
        if (text.front() == '{' && text.back() == '}') { text = text.substr(1, text.size() - 2); }
        model.cpr.clear();
        for (const auto& word : Misc::tokenize(text, ",")) { model.cpr.push_back(parse_param(Misc::trim(word), parameters, scope)); }
    }
    // False if the key is not one of these.
    bool read_plain(const std::string& key, double value) {
        static const std::map<std::string, double JunctionModel::*> targets = {
            {"VG", &JunctionModel::vg}, {"VGAP", &JunctionModel::vg}, {"IC", &JunctionModel::ic}, {"ICRIT", &JunctionModel::ic},
            {"RN", &JunctionModel::rn}, {"R0", &JunctionModel::r0}, {"CAP", &JunctionModel::c}, {"C", &JunctionModel::c},
            {"T", &JunctionModel::t}, {"TC", &JunctionModel::tc}, {"D", &JunctionModel::d}, {"DELV", &JunctionModel::deltaV},
            {"ICFACT", &JunctionModel::icFct}, {"ICFCT", &JunctionModel::icFct}, {"PHI", &JunctionModel::phiOff},
            {"SMF", &JunctionModel::smoothing}};
        const auto target = targets.find(key);
        if (target == targets.end()) { return false; }
        model.*target->second = value;
        return true;
    }
    void read(const Item& item) {
        const auto& [key, text] = item;
        given.insert(key);
        if (key == "CPR") { return read_harmonics(text); }
        const double value = parse_param(text, parameters, scope);
        const auto   allow = [](bool valid, const char* what) { if (!valid) { fail::model(what); } };
        if (read_plain(key, value)) { return; }
        if (key == "RTYPE") {
            allow(value == 0.0 || value == 1.0 || value == 2.0, "RTYPE must be 0, 1 or 2");
            model.conduction = static_cast<Conduction>(static_cast<int>(value));
        } else if (key == "BETA_C") {
            allow(!betaC, "Duplicate BETA_C");
            betaC = value;
        } else if (key == "GWIDTH") {
            allow(std::isfinite(value) && value > 0.0, "GWIDTH must be finite and positive");
            model.gwidth = value;
        } else if (key == "KF") {
            allow(std::isfinite(value) && value >= 0.0, "KF must be finite and non-negative");
            model.kf = value;
        } else if (key == "LEVEL") {
            allow(value == 1.0 || value == 3.0, "LEVEL must be 1 (resistively shunted junction) or 3 (microscopic tunnel junction)");
            model.microscopic = value == 3.0;
        } else if (key == "NTERMS") {
            allow(value == std::floor(value) && std::fabs(value) <= 1000, "NTERMS must be a whole number");
            model.tunnelTerms = static_cast<int>(value);
        } else {
            warn_unknown(line, key);
        }
    }

    void derive_resistance(double damping) {
        const auto positive = [](double x) { return std::isfinite(x) && x > 0; };
        require(model.conduction == Conduction::Constant, "BETA_C requires RTYPE=0");
        require(!was_given("RN"), "BETA_C and RN cannot both be specified");
        require(!model.tDep, "BETA_C is not supported with temperature-dependent model parameters T, TC or D");
        require(positive(damping), "BETA_C must be finite and positive");
        require(positive(model.ic), "BETA_C requires finite positive IC");
        require(positive(model.c), "BETA_C requires finite positive CAP");
        // Compute sqrt(beta_c*SIGMA/(Ic*C)) without overflowing intermediate products.
        model.rn = std::exp(0.5 * (std::log(damping) + std::log(Constants::SIGMA) - std::log(model.ic) - std::log(model.c)));
        require(positive(model.rn), "BETA_C produces an unrepresentable RN");
    }
    void complete_microscopic() {
        for (const char* key : {"CPR", "D", "PHI", "BETA_C", "GWIDTH"}) { require(!was_given(key), std::string(key) + " has no meaning with LEVEL=3"); }
        require(!was_given("RTYPE") || model.conduction == Conduction::Stepped,
                "RTYPE=0 and RTYPE=2 have no meaning with LEVEL=3, which follows the gap from the theory");
        // T is the temperature of the electrodes here, not a switch to another current-phase relation.
        model.tDep = false;
        require(!was_given("TC") || model.t < model.tc, "T must be below TC");
        if (was_given("TC") && !was_given("VG") && !was_given("VGAP")) { // twice the gap of the temperature-dependent model
            const double ratio = model.t / model.tc;
            model.vg = 2 * 1.76 * Constants::BOLTZMANN * model.tc * std::sqrt(std::cos(Constants::PI / 2 * ratio * ratio)) / Constants::EV;
        }
        if (!was_given("R0")) { model.r0 = 1e30; } // no leakage besides that of the electrodes
        if (was_given("RN") || model.ic == 0) { return; }
        // The resistance that goes with the critical current
        const double relative = was_given("ICFCT") || was_given("ICFACT") || model.t == 0
            ? model.icFct : Constants::PI / 4 * std::tanh(Constants::EV * model.vg / (4 * Constants::BOLTZMANN * model.t));
        model.rn = relative * model.vg / model.ic;
    }
    JunctionModel finish() {
        model.tDep = was_given("T") || was_given("TC") || was_given("D");
        if (betaC) { derive_resistance(*betaC); }
        if (model.microscopic) { complete_microscopic(); }
        else { require(!was_given("SMF") && !was_given("NTERMS"), "SMF and NTERMS need LEVEL=3"); }
        model.validate(line[1]);
        return model;
    }
};

} // namespace

Model parse_model(const tokens_t& line, const string_o& scope, const param_map& parameters) {
    if (line.size() < 3) { fail::model(Misc::vector_to_string(line)); }
    const auto text = Misc::trim(Misc::vector_to_string(tokens_t(line.begin() + 2, line.end())));
    const auto type = Misc::upper(text.substr(0, 3));
    if (type == "PTL") { return {line[1], scope, parse_line_model(model_items(text, 3), line, scope, parameters)}; }
    if (type.compare(0, 2, "JJ") != 0) { fail::with("Model", "Unknown model type specified.\nModel line: " + Misc::vector_to_string(line)); }
    JunctionReader reader{line, scope, parameters, {}, {}, {}};
    for (const auto& item : model_items(text, 2)) { reader.read(read_item(item)); }
    return {line[1], scope, reader.finish()};
}

// Without a value of its own a junction has what Nb/AlOx/Nb junctions show, 2e-12/Hz for 1 um^2, at 100 uA per um^2.
double JunctionModel::flicker() const { return kf.value_or(2e-12 * (100e-6 / std::fabs(ic))); }

void JunctionModel::validate(const std::string& name) const {
    const auto require = [&](bool valid, const char* what) {
        if (!valid) { fail::model(name + ": " + what); }
    };
    const auto finite   = [](double x) { return std::isfinite(x); };
    const auto positive = [](double x) { return std::isfinite(x) && x > 0; };
    require(positive(rn), "RN must be finite and positive");
    require(positive(r0), "R0 must be finite and positive");
    require(finite(c) && c >= 0, "CAP must be finite and non-negative");
    require(finite(ic), "IC must be finite");
    require(finite(vg), "VG must be finite");
    require(finite(phiOff), "PHI must be finite");
    require(positive(deltaV), "DELV must be finite and positive");
    require(conduction != Conduction::Smooth || deltaV <= 0.1000001 * vg, "RTYPE=2 requires a DELV of at most a tenth of VG");
    require(positive(icFct), "ICFCT must be finite and positive");
    require(finite(t) && t >= 0, "T must be finite and non-negative");
    require(positive(tc), "TC must be finite and positive");
    require(!tDep || t < tc, "T must be below TC for the temperature-dependent model");
    require(!tDep || ic > 0, "IC must be positive for the temperature-dependent model");
    require(d >= 0 && d <= 1, "D must be in [0, 1]");
    require(positive(gate_width()), "GWIDTH must be finite and positive");
    require(std::all_of(cpr.begin(), cpr.end(), finite), "CPR coefficients must be finite");
    if (!microscopic) { return; }
    require(ic > 0, "LEVEL=3 needs a positive IC");
    require(vg > 0, "LEVEL=3 needs a positive VG");
    require(smoothing >= 1e-4 && smoothing <= 0.1, "SMF must be between 0.0001 and 0.1");
    require(tunnelTerms >= tunnelTermsLeast && tunnelTerms <= tunnelTermsMost, "NTERMS must be between 5 and 16");
}

void Models::add(Model model) {
    index_[model.name].try_emplace(model.scope, models_.size());
    models_.push_back(std::move(model));
}

const Model* Models::find(const std::string& name, string_o scope) const {
    const auto entry = index_.find(name);
    if (entry == index_.end()) { return nullptr; }
    for (;;) {
        const auto scoped = entry->second.find(scope);
        if (scoped != entry->second.end()) { return &models_[scoped->second]; }
        if (!scope) { return nullptr; }
        scope = parent_parameter_scope(scope);
    }
}

} // namespace josaic::engine
