// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "JoSIM/Model.hpp"

#include "JoSIM/Constants.hpp"
#include "JoSIM/Errors.hpp"
#include "JoSIM/Misc.hpp"
#include "JoSIM/Tunnel.hpp"
#include "JoSIM/TypeDefines.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <regex>
#include <set>

using namespace JoSIM;

static inline std::string trim_copy(std::string s) {
    auto is_ws = [](unsigned char c) { return std::isspace(c); };
    while (!s.empty() && is_ws((unsigned char) s.front())) { s.erase(s.begin()); }
    while (!s.empty() && is_ws((unsigned char) s.back())) { s.pop_back(); }
    return s;
}

static std::vector<std::string> split_top_level_kv_items(const std::string& s) {
    // Split by whitespace or commas, but ONLY at depth=0 (not inside (...) or {...})
    std::vector<std::string> out;
    std::string              cur;
    int                      paren = 0;
    int                      brace = 0;

    auto                     flush = [&]() {
        auto t = trim_copy(cur);
        if (!t.empty()) { out.push_back(t); }
        cur.clear();
    };

    for (size_t i = 0; i < s.size(); ++i) {
        const char c = s[i];

        if (c == '(') {
            paren++;
            cur.push_back(c);
            continue;
        }
        if (c == ')') {
            if (paren == 0) { Errors::model_errors(ModelErrors::PARAM_PARENTHESIS, s); }
            --paren;
            cur.push_back(c);
            continue;
        }
        if (c == '{') {
            brace++;
            cur.push_back(c);
            continue;
        }
        if (c == '}') {
            if (brace == 0) { Errors::model_errors(ModelErrors::PARAM_PARENTHESIS, s); }
            --brace;
            cur.push_back(c);
            continue;
        }

        const bool top = (paren == 0 && brace == 0);

        if (top && (std::isspace((unsigned char) c) || c == ',')) {
            flush();
            continue;
        }

        cur.push_back(c);
    }
    if (paren != 0 || brace != 0) { Errors::model_errors(ModelErrors::PARAM_PARENTHESIS, s); }
    flush();
    return out;
}

static bool starts_with_ci(const std::string& s, const std::string& pfx) {
    if (s.size() < pfx.size()) { return false; }
    for (size_t i = 0; i < pfx.size(); ++i) {
        if (std::toupper((unsigned char) s[i]) != std::toupper((unsigned char) pfx[i])) { return false; }
    }
    return true;
}

// .model name ptl(...): the losses of transmission lines
static LineModel parse_line_model(const std::vector<std::string>& items, const std::pair<tokens_t, string_o>& s, const param_map& p) {
    LineModel m;
    const auto wrong = [&](const std::string& what) { Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, s.first.at(1) + ": " + what); };
    for (const auto& item : items) {
        const auto eq = item.find('=');
        if (eq == std::string::npos || eq == 0 || eq + 1 == item.size()) { wrong(item); }
        std::string key = trim_copy(item.substr(0, eq));
        std::transform(key.begin(), key.end(), key.begin(), [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
        const double value = parse_param(trim_copy(item.substr(eq + 1)), p, s.second);
        const auto within = [&](double least, double most, const char* range) { if (!(value >= least && value <= most)) { wrong(key + " must be " + range); } return value; };
        if (key == "TAND") { m.lossTangent = within(0, 0.1, "between 0 and 0.1"); }
        else if (key == "VG" || key == "VGAP") { m.gapVoltage = within(0.1e-3, 20e-3, "between 0.1 mV and 20 mV"); }
        else if (key == "T") { m.temperature = within(0, 100, "a temperature in kelvin below the critical one"); }
        else if (key == "LAMBDA") { m.penetration = within(5e-9, 5e-6, "between 5 nm and 5 um"); }
        else if (key == "THICK") { m.thickness = within(5e-9, 1e-4, "between 5 nm and 100 um"); }
        else if (key == "HEIGHT") { m.height = within(1e-9, 1e-2, "between 1 nm and 1 cm"); }
        else if (key == "KIN") { m.kinetic = within(0, 0.999, "between 0 and 0.999"); }
        else { Errors::model_errors(ModelErrors::PARAM_TYPE_ERROR, Misc::vector_to_string(tokens_t{Misc::vector_to_string(s.first), "\nThe parameter: ", key})); }
    }
    // Above about Tc = e VG / 3.2 k there is no gap of this size.
    if (Constants::BOLTZMANN * m.temperature * 3.2 > Constants::EV * m.gapVoltage) { wrong("T is too high for a superconductor with this VG"); }
    return m;
}

void JoSIM::Model::parse_model(const std::pair<tokens_t, string_o>& s,
                               vector_pair_t<Model, string_o>&      models,
                               const param_map&                     p) {
    if (s.first.size() < 3) {
        Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, Misc::vector_to_string(s.first));
    }

    Model temp;
    temp.modelName(s.first.at(1));

    // Join everything from token[2:] back into one string (preserves any spaces inside lists/functions)
    std::string spec;
    {
        tokens_t tail(s.first.begin() + 2, s.first.end());
        spec = Misc::vector_to_string(tail);
        spec = trim_copy(spec);
    }

    const bool line = starts_with_ci(spec, "PTL"); // a transmission line
    // Must be JJ...
    if (!line && !starts_with_ci(spec, "JJ")) {
        Errors::model_errors(ModelErrors::UNKNOWN_MODEL_TYPE, Misc::vector_to_string(s.first));
    }

    const auto  lp = spec.find('(');
    const auto  rp = spec.rfind(')');
    std::string inside;
    if (lp != std::string::npos && rp != std::string::npos && rp > lp) {
        inside = spec.substr(lp + 1, rp - lp - 1);
        if (!trim_copy(spec.substr(rp + 1)).empty()) { Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, spec); }
    } else if (lp == std::string::npos && rp == std::string::npos) {
        inside = spec.substr(line ? 3 : 2);
    } else {
        Errors::model_errors(ModelErrors::PARAM_PARENTHESIS, spec);
    }
    {
        std::string compact;
        compact.reserve(inside.size());
        for (size_t i=0;i<inside.size();++i) {
            if (inside[i]=='=') {
                while (!compact.empty() && std::isspace(static_cast<unsigned char>(compact.back()))) {
                    compact.pop_back();
                }
                compact.push_back('=');
                while (i+1<inside.size() && std::isspace(static_cast<unsigned char>(inside[i+1]))) { ++i; }
            } else {
                compact.push_back(inside[i]);
            }
        }
        inside.swap(compact);
    }

    // Split into KEY=VALUE items at top-level only
    const auto items = split_top_level_kv_items(inside);
    std::optional<double> betaC;
    bool rnSpecified = false;
    std::set<std::string> given;

    if (line) {
        temp.line(parse_line_model(items, s, p));
        models.emplace_back(std::make_pair(temp, s.second));
        return;
    }

    for (const auto& kv : items) {
        const auto eq = kv.find('=');
        if (eq == std::string::npos) { Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, kv); }

        std::string key = trim_copy(kv.substr(0, eq));
        std::string val = trim_copy(kv.substr(eq + 1));
        if (key.empty() || val.empty()) { Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, kv); }

        // Normalize key to uppercase (consistent with your style)
        std::transform(key.begin(), key.end(), key.begin(), [](unsigned char c) { return (char) std::toupper(c); });

        given.insert(key);

        if (key == "CPR") {
            // Expect {a,b,c} or a,b,c
            if (!val.empty() && val.front() == '{' && val.back() == '}') { val = val.substr(1, val.size() - 2); }
            std::vector<double> v;
            tokens_t            tvals = Misc::tokenize(val, ",");
            for (auto& tok : tvals) {
                const double x = parse_param(trim_copy(tok), p, s.second);
                if (std::isnan(x)) { Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, "CPR=" + val); }
                v.emplace_back(x);
            }
            temp.cpr(v);
            continue;
        }

        // Numeric params
        const double value = parse_param(val, p, s.second);
        if (std::isnan(value)) { Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, key + "=" + val); }

        if (key == "VG" || key == "VGAP") {
            temp.vg(value);
        } else if (key == "IC" || key == "ICRIT") {
            temp.ic(value);
        } else if (key == "RTYPE") {
            if (value != 0.0 && value != 1.0 && value != 2.0) {
                Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, "RTYPE must be 0, 1 or 2");
            }
            temp.rtype(static_cast<int64_t>(value));
        } else if (key == "RN") {
            temp.rn(value);
            rnSpecified = true;
        } else if (key == "BETA_C") {
            if (betaC) { Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, "Duplicate BETA_C"); }
            betaC = value;
        } else if (key == "R0") {
            temp.r0(value);
        } else if (key == "CAP" || key == "C") {
            temp.c(value);
        } else if (key == "T") {
            temp.t(value);
            temp.tDep(true);
        } else if (key == "TC") {
            temp.tc(value);
            temp.tDep(true);
        } else if (key == "DELV") {
            temp.deltaV(value);
        } else if (key == "GWIDTH") {
            if (!std::isfinite(value) || value <= 0.0) {
                Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, "GWIDTH must be finite and positive");
            }
            temp.gwidth(value);
        } else if (key == "D") {
            temp.d(value);
            temp.tDep(true);
        } else if (key == "ICFACT" || key == "ICFCT") {
            temp.icFct(value);
        } else if (key == "PHI") {
            temp.phiOff(value);
        } else if (key == "KF") {
            if (!std::isfinite(value) || value < 0.0) {
                Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, "KF must be finite and non-negative");
            }
            temp.kf(value);
        } else if (key == "LEVEL") {
            if (value != 1.0 && value != 3.0) {
                Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, "LEVEL must be 1 (resistively shunted junction) or 3 (microscopic tunnel junction)");
            }
            temp.level(static_cast<int>(value));
        } else if (key == "SMF") {
            temp.smoothing(value);
        } else if (key == "NTERMS") {
            if (value != std::floor(value) || std::fabs(value) > 1000) { Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, "NTERMS must be a whole number"); }
            temp.tunnelTerms(static_cast<int>(value));
        } else {
            Errors::model_errors(
                    ModelErrors::PARAM_TYPE_ERROR,
                    Misc::vector_to_string(tokens_t{Misc::vector_to_string(s.first), "\nThe parameter: ", key}));
        }
    }

    if (betaC) {
        const auto require = [&](bool valid, const char* diagnostic) {
            if (!valid) { Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, temp.modelName() + ": " + diagnostic); }
        };
        require(temp.rtype() == 0, "BETA_C requires RTYPE=0");
        require(!rnSpecified, "BETA_C and RN cannot both be specified");
        require(!temp.tDep(), "BETA_C is not supported with temperature-dependent model parameters T, TC or D");
        require(std::isfinite(*betaC) && *betaC > 0, "BETA_C must be finite and positive");
        require(std::isfinite(temp.ic()) && temp.ic() > 0, "BETA_C requires finite positive IC");
        require(std::isfinite(temp.c()) && temp.c() > 0, "BETA_C requires finite positive CAP");
        // Compute sqrt(beta_c*SIGMA/(Ic*C)) without overflowing intermediate products.
        const double resistance = std::exp(0.5 * (std::log(*betaC) + std::log(Constants::SIGMA)
                                                 - std::log(temp.ic()) - std::log(temp.c())));
        require(std::isfinite(resistance) && resistance > 0, "BETA_C produces an unrepresentable RN");
        temp.rn(resistance);
    }

    const auto was_given = [&](const char* key) { return given.count(key) != 0; };
    if (temp.microscopic()) {
        for (const char* key : {"CPR", "D", "PHI", "BETA_C", "GWIDTH"}) {
            if (was_given(key)) { Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, temp.modelName() + ": " + key + " has no meaning with LEVEL=3"); }
        }
        if (was_given("RTYPE") && temp.rtype() != 1) {
            Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, temp.modelName() + ": RTYPE=0 and RTYPE=2 have no meaning with LEVEL=3, which follows the gap from the theory");
        }
        // T is the temperature of the electrodes here, not a switch to another current-phase relation.
        temp.tDep(false);
        if (was_given("TC")) {
            if (!(temp.t() < temp.tc())) { Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, temp.modelName() + ": T must be below TC"); }
            if (!was_given("VG") && !was_given("VGAP")) { // twice the gap of the temperature-dependent model, see JJ::set_model()
                const double ratio = temp.t() / temp.tc();
                temp.vg(2 * 1.76 * Constants::BOLTZMANN * temp.tc() * std::sqrt(std::cos(Constants::PI / 2 * ratio * ratio)) / Constants::EV);
            }
        }
        if (!was_given("R0")) { temp.r0(1e30); } // no leakage besides that of the electrodes
        if (!rnSpecified) { // the resistance that goes with the critical current
            const double relative = was_given("ICFCT") || was_given("ICFACT") || temp.t() == 0 ? temp.icFct()
                : Constants::PI / 4 * std::tanh(Constants::EV * temp.vg() / (4 * Constants::BOLTZMANN * temp.t()));
            if (temp.ic() != 0) { temp.rn(relative * temp.vg() / temp.ic()); }
        }
    } else if (was_given("SMF") || was_given("NTERMS")) {
        Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, temp.modelName() + ": SMF and NTERMS need LEVEL=3");
    }

    temp.validate();
    models.emplace_back(std::make_pair(temp, s.second));
}

void Model::validate() const {
    const auto require = [&](bool valid, const char* diagnostic) {
        if (!valid) { Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION, modelName_ + ": " + diagnostic); }
    };
    require(rtype_ >= 0 && rtype_ <= 2, "RTYPE must be 0, 1 or 2");
    require(std::isfinite(rn_) && rn_ > 0, "RN must be finite and positive");
    require(std::isfinite(r0_) && r0_ > 0, "R0 must be finite and positive");
    require(std::isfinite(c_) && c_ >= 0, "CAP must be finite and non-negative");
    require(std::isfinite(ic_), "IC must be finite");
    require(std::isfinite(vg_), "VG must be finite");
    require(std::isfinite(phiOff_), "PHI must be finite");
    require(std::isfinite(deltaV_) && deltaV_ > 0, "DELV must be finite and positive");
    require(rtype_ != 2 || deltaV_ <= 0.1000001 * vg_, "RTYPE=2 requires a DELV of at most a tenth of VG");
    require(std::isfinite(icFct_) && icFct_ > 0, "ICFCT must be finite and positive");
    require(std::isfinite(t_) && t_ >= 0, "T must be finite and non-negative");
    require(std::isfinite(tc_) && tc_ > 0, "TC must be finite and positive");
    require(!tDep_ || t_ < tc_, "T must be below TC for the temperature-dependent model");
    require(!tDep_ || ic_ > 0, "IC must be positive for the temperature-dependent model");
    require(std::isfinite(d_) && d_ >= 0 && d_ <= 1, "D must be in [0, 1]");
    require(std::isfinite(gwidth_) && gwidth_ > 0, "GWIDTH must be finite and positive");
    require(std::all_of(cpr_.begin(), cpr_.end(), [](double x) { return std::isfinite(x); }),
            "CPR coefficients must be finite");
    if (!microscopic()) { return; }
    require(ic_ > 0, "LEVEL=3 needs a positive IC");
    require(vg_ > 0, "LEVEL=3 needs a positive VG");
    require(smoothing_ >= 1e-4 && smoothing_ <= 0.1, "SMF must be between 0.0001 and 0.1");
    require(tunnelTerms_ >= tunnelTermsLeast && tunnelTerms_ <= tunnelTermsMost, "NTERMS must be between 5 and 16");
}

const Model* Model::find_model(const std::string& name, const vector_pair_t<Model, string_o>& models, string_o scope) {
    for (;;) {
        for (const auto& model : models) {
            if (model.first.modelName_ == name && model.second == scope) { return &model.first; }
        }
        if (!scope) { return nullptr; }
        scope = parent_parameter_scope(scope);
    }
}

void detail::ModelIndex::append() {
    while (indexed_<models_.size()) {
        const auto& [model,scope]=models_[indexed_];
        index_[model.modelName()].try_emplace(scope,indexed_);
        ++indexed_;
    }
}

const Model* detail::ModelIndex::find(const std::string& name,string_o scope) const {
    const auto entry=index_.find(name);
    if (entry==index_.end()) { return nullptr; }
    for (;;) {
        const auto scoped=entry->second.find(scope);
        if (scoped!=entry->second.end()) { return &models_[scoped->second].first; }
        if (!scope) { return nullptr; }
        scope=parent_parameter_scope(scope);
    }
}
