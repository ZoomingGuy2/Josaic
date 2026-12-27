// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "JoSIM/JJ.hpp"

#include "JoSIM/Constants.hpp"
#include "JoSIM/Errors.hpp"
#include "JoSIM/Misc.hpp"
#include "JoSIM/Noise.hpp"
#include "JoSIM/PhaseOffset.hpp"

#include <cmath>
#include <limits>

using namespace JoSIM;

namespace {

// Collects a function-valued parameter that may be split across tokens,
// e.g. ICNOISE=PNOISE(1, 1, 0, 1E-4, 2, 64)
// might arrive as multiple whitespace-split tokens.
//
// On success:
//   - outExpr gets the RHS expression (e.g. "PNOISE(1, 1, ...)")
//   - idx is advanced to the last token consumed
static bool collect_kv_function_expr(const tokens_t&    tokens,
                                     size_t&            idx,
                                     const std::string& keyEq, // e.g. "ICNOISE="
                                     std::string&       outExpr) {
    if (idx >= tokens.size()) { return false; }
    const std::string& t0 = tokens[idx];
    if (t0.rfind(keyEq, 0) != 0) { return false; }

    outExpr = t0.substr(keyEq.size());

    // If the RHS begins in the *next* token (rare but possible): "ICNOISE=" "PNOISE(...)"
    if (outExpr.empty() && idx + 1 < tokens.size()) {
        ++idx;
        outExpr = tokens[idx];
    }

    // Count parentheses to know when we’re complete.
    auto update_depth = [](const std::string& s, int& depth) {
        for (char c : s) {
            if (c == '(') {
                ++depth;
            } else if (c == ')') {
                --depth;
            }
        }
    };

    int depth = 0;
    update_depth(outExpr, depth);

    // If we haven't even seen an opening paren yet, keep appending until we do.
    // (Allows cases like ICNOISE=PNOISE to still work if someone writes weird spacing.)
    while (depth <= 0 && outExpr.find('(') == std::string::npos && idx + 1 < tokens.size()) {
        ++idx;
        outExpr += " " + tokens[idx];
        update_depth(tokens[idx], depth);
    }

    // Now, if we’re inside parens, keep consuming tokens until balanced.
    while (depth > 0 && idx + 1 < tokens.size()) {
        ++idx;
        outExpr += " " + tokens[idx];
        update_depth(tokens[idx], depth);
    }

    // Balanced means depth == 0 (and we’ve seen at least one ')')
    if (depth != 0) { return false; }

    return true;
}

} // namespace


/*
  Blabel V+ V- jjmodel area=value

  V - (hbar/2e)(3/2h)phi = (hbar/2e)(-(2/h)phin-1 + (1/2h)phin-2)
  V - (2Rh/(3RC + 2h))Io =
    -(2Rh/(3RC + 2h))*( Ic*sin(phi0) - (2C/h)Vn-1 + (C/2h)Vn-2 )
  phi0 = (4/3)phin-1 - (1/3)phin-2 + (2e/hbar)(2h/3)v0
  v0   = (5/2)Vn-1 - 2Vn-2 + (1/2)Vn-3

  [ 0  0                0                 1 ] [ V+ ]   [    0 ]
  | 0  0                0                -1 | | V- | = |    0 |
  | 1 -1 -(hbar/2e)(3/2h)                 0 | |phi |   | RHS1 |
  [ 1 -1                0 -(2Rh/(3RC + 2h)) ] [ Io ]   [ RHS2 ]

  RHS1 = (hbar/2e)(-(2/h)phin-1 + (1/2h)phin-2)
  RHS2 = -(2Rh/(3RC + 2h))*( Ic*sin(phi0) - (2C/h)Vn-1 + (C/2h)Vn-2 )

  (PHASE)
  phi - (2e/hbar)(2h/3)V = (4/3)phin-1 - (1/3)phin-2

  [ 0  0                0                 1 ] [ phi+ ]   [    0 ]
  | 0  0                0                -1 | | phi- | = |    0 |
  | 1 -1 -(2e/hbar)(2h/3)                 0 | |  V   |   | RHS1 |
  [ 1 -1                0 -(2Rh/(3RC + 2h)) ] [  Io  ]   [ RHS2 ]

  RHS1 = (4/3)phin-1 - (1/3)phin-2
*/

JJ::JJ(const std::pair<tokens_t, string_o>& s,
       const NodeConfig&                    ncon,
       const nodemap&                       nm,
       std::unordered_set<std::string>&     lm,
       nodeconnections&                     nc,
       Input&                               iObj,
       Spread&                              spread,
       int64_t&                             bi) : JJ(s,ncon,nm,lm,nc,iObj,spread,bi,nullptr) {}

JJ::JJ(const std::pair<tokens_t,string_o>& s,const NodeConfig& ncon,const nodemap& nm,
       std::unordered_set<std::string>& lm,nodeconnections& nc,Input& iObj,Spread& spread,
       int64_t& bi,const detail::ModelIndex* models) {
    double   spr = 1.0;
    tokens_t t;
    bool gateGiven = false;
    auto set_gate = [&](const std::string& node) {
        if (gateGiven) {
            Errors::invalid_component_errors(ComponentErrors::INVALID_COMPONENT_DECLARATION,
                                             s.first.front() + ": duplicate gate control");
        }
        gateGiven = true;
        if (node == "0" || node == "GND") { return; }
        auto found = nm.find(node);
        if (found == nm.end()) {
            Errors::invalid_component_errors(ComponentErrors::INVALID_COMPONENT_DECLARATION,
                                             s.first.front() + ": unknown gate node " + node);
        }
        gateIndex_ = found->second;
    };
    size_t firstAttribute = 3;
    const auto find_model=[&](const std::string& name) {
        return models ? models->find(name,s.second) : Model::find_model(name,iObj.netlist.models_new,s.second);
    };
    // The experimental branch also accepted B+ B- gate model ordering.
    if (s.first.size() > 4 && s.first.at(3).find('=') == std::string::npos) {
        const auto* model = find_model(s.first.at(4));
        if (model && model->gateWidthSpecified()) {
            // WRspice decks may contain an unused phase-node field here.
            if (nm.count(s.first.at(3)) != 0) { set_gate(s.first.at(3)); }
            firstAttribute = 4;
        }
    }
    // The spread applies to AREA= and IC= on both sides of it, and to the default area if neither is given.
    for (const auto& word : s.first) {
        if (word.rfind("SPREAD=", 0) == 0) { spr = parse_param(word.substr(7), iObj.parameters, s.second); }
    }
    bool sized = false;
    for (size_t i = firstAttribute; i < s.first.size(); ++i) {
        auto& ti = s.first.at(i);
        if (ti.rfind("SPREAD=", 0) == 0) {
            continue;
        } else if (ti.rfind("TEMP=", 0) == 0) {
            temp_ = parse_param(ti.substr(5), iObj.parameters, s.second);
        } else if (ti.rfind("NEB=", 0) == 0) {
            neb_ = parse_param(ti.substr(4), iObj.parameters, s.second);
        } else if (ti.rfind("AREA=", 0) == 0) {
            area_ = spread.spread_value(parse_param(ti.substr(5), iObj.parameters, s.second), Spread::JJ, spr);
            sized = true;
        } else if (ti.rfind("GC=", 0) == 0) {
            set_gate(ti.substr(3));
        } else if (ti.rfind("IC=", 0) == 0) {
            Ic_ = spread.spread_value(parse_param(ti.substr(3), iObj.parameters, s.second), Spread::JJ, spr);
            sized = true;
        } else if (ti.rfind("ICNOISE=", 0) == 0) {
            std::string expr;
            size_t      j = i;
            if (!collect_kv_function_expr(s.first, j, "ICNOISE=", expr)) {
                Errors::invalid_component_errors(ComponentErrors::INVALID_COMPONENT_DECLARATION);
            } else {
                Function f;
                f.parse_function(expr, iObj, s.second, Misc::vector_to_string(s.first));
                icNoise = f; // std::optional<Function> icNoise; (in JJ.hpp)
                i       = j; // skip consumed tokens
            }

        } else {
            t.emplace_back(ti);
        }
    }
    if (!sized) { area_ = spread.spread_value(area_, Spread::JJ, spr); }
    if (!temp_ && iObj.globalTemp) { temp_ = iObj.globalTemp; }
    if (!neb_) { neb_ = iObj.neB; }
    // Set component timestep
    h_     = iObj.transSim.tstep();
    at_    = iObj.argAnal;
    // Set state to 0 (subgap)
    state_ = 0;
    // Check if the label has already been defined
    if (lm.count(s.first.at(0)) != 0) {
        Errors::invalid_component_errors(ComponentErrors::DUPLICATE_LABEL, s.first.at(0));
    }
    // Set the label
    netlistInfo.label_ = s.first.at(0);
    // Add the label to the known labels list
    lm.emplace(s.first.at(0));
    // Set the model for this JJ instance
    set_model(t,t.empty() ? nullptr : find_model(t.back()));
    if (model_.microscopic()) { set_tunnel(); }
    // Set the phase constant
    if (at_ == AnalysisType::Voltage) {
        // Use the same Josephson scale as the phase-history RHS.
        phaseConst_ = (3 * Constants::SIGMA) / (2 * h_);
    } else if (at_ == AnalysisType::Phase) {
        phaseConst_ = (2 * h_) / (3 * Constants::SIGMA);
    }
    // Set the node configuration type
    indexInfo.nodeConfig_   = ncon;
    // Set variable index and increment it
    variableIndex_          = bi++;
    // Set current index and increment it
    indexInfo.currentIndex_ = bi++;
    // Set te node indices, using token 2 and 3
    set_node_indices(tokens_t(s.first.begin() + 1, s.first.begin() + 3), nm, nc);
    // Set the non zero, column index and row pointer vectors
    set_matrix_info();
    if (temp_) {
        const double interval = Noise::determine_sampling_interval(*neb_, iObj.transSim.tstep(), iObj.noiseKinds.quantum);
        const auto&  kinds    = iObj.noiseKinds;
        spAmp_ = Noise::determine_spectral_amplitude(leak_resistance(), temp_.value());
        thermalNoise = Function::resistance_noise(*spAmp_, interval, kinds.quantum ? temp_ : std::nullopt);
        if (*temp_ > 0) {
            // With RTYPE=0 the resistance is that of a shunt or of a normal metal, not of a tunnel barrier.
            shot_ = kinds.shot && (model_.rtype() != 0 || tunnel_);
            if (shot_ && kinds.quantum) { shotNoise = Function::resistance_noise(*spAmp_, interval, temp_, NoiseStream::Shot); }
            if (shot_ && tunnel_) {
                if (shotNoise) {
                    const auto shape = tunnel_noise(fluctuations_, interval * model_.vg() / (2 * Constants::SIGMA));
                    thermalNoise->shape_noise(shape->cosine);
                    shotNoise->shape_noise(shape->sine);
                } else { noiseCurve_ = noise_curve(fluctuations_); }
            }
            if (kinds.flicker && !icNoise && model_.ic() != 0) { icNoise = Function::flicker_noise(model_.kf() * (*temp_ / 4.2), iObj.transSim.tstep()); }
        }
    }
}

// Noise current of the junction's own resistance, for the voltage last given to update_value() and the phase phi0_.
//
// Electrons that tunnel at a voltage V turn quantum noise of the frequency f into noise of the frequencies f +- eV/h.
// That is shot noise. It takes two independent currents with the quantum noise of the conductance I/V:
//     i(t) = i1(t) * cos(phi/2) + i2(t) * sin(phi/2).
// At a constant voltage, phi/2 grows by eV/hbar per second, and the spectrum of i is that of a tunnel junction,
//     e * [I(V + hf/e) * coth((eV + hf)/2kT) + I(V - hf/e) * coth((eV - hf)/2kT)] with I(V) = G * V,
// which is 2eI * coth(eV/2kT) at low frequencies and (2hf*G) * coth(hf/2kT) without a voltage.
double JJ::noise_current(double time) {
    const double noise = thermalNoise->value(time);
    if (!shotNoise) { return noise; }
    return noise * std::cos(phi0_ / 2) + shotNoise->value(time) * std::sin(phi0_ / 2);
}

void JJ::follow_voltage(double v) {
    const double base = Noise::determine_spectral_amplitude(leak_resistance(), *temp_);
    spAmp_ = base * std::sqrt(noiseCurve_->at(v / model_.vg()) * Noise::excess(Constants::EV * v / (2 * Constants::BOLTZMANN * *temp_)));
    thermalNoise->ampValuesRef().at(0) = *spAmp_;
}

double JJ::subgap_impedance() {
    // Set subgap impedance (1/R0) + (3C/2h)
    return ((1 / model_.r0()) + ((3.0 * model_.c()) / (2.0 * h_)));
}

double JJ::transient_impedance() {
    // Set transitional impedance (GL) + (3C/2h)
    return (gLarge_ + ((3.0 * model_.c()) / (2.0 * h_)));
}

double JJ::normal_impedance() {
    // Set normal impedance (1/RN) + (3C/2h)
    return ((1 / model_.rn()) + ((3.0 * model_.c()) / (2.0 * h_)));
}

void JJ::set_matrix_info() {
    switch (indexInfo.nodeConfig_) {
        case NodeConfig::POSGND:
            matrixInfo.nonZeros_.emplace_back(1);
            matrixInfo.columnIndex_.emplace_back(indexInfo.posIndex_.value());
            matrixInfo.rowPointer_.emplace_back(2);
            break;
        case NodeConfig::GNDNEG:
            matrixInfo.nonZeros_.emplace_back(-1);
            matrixInfo.columnIndex_.emplace_back(indexInfo.negIndex_.value());
            matrixInfo.rowPointer_.emplace_back(2);
            break;
        case NodeConfig::POSNEG:
            if (indexInfo.posIndex_.value() != indexInfo.negIndex_.value()) {
                matrixInfo.nonZeros_.emplace_back(1);
                matrixInfo.nonZeros_.emplace_back(-1);
                matrixInfo.columnIndex_.emplace_back(indexInfo.posIndex_.value());
                matrixInfo.columnIndex_.emplace_back(indexInfo.negIndex_.value());
                matrixInfo.rowPointer_.emplace_back(3);
            } else {
                matrixInfo.rowPointer_.emplace_back(1);
            }
            break;
        case NodeConfig::GND: matrixInfo.rowPointer_.emplace_back(1); break;
    }
    matrixInfo.nonZeros_.emplace_back(-phaseConst_);
    hDepPos_ = matrixInfo.nonZeros_.size() - 1;
    matrixInfo.columnIndex_.emplace_back(variableIndex_);
    if (at_ == AnalysisType::Voltage) {
        matrixInfo.nonZeros_.insert(
                matrixInfo.nonZeros_.end(), matrixInfo.nonZeros_.begin(), matrixInfo.nonZeros_.end());
        matrixInfo.nonZeros_.back() = -1 / subgap_impedance();
        matrixInfo.columnIndex_.insert(
                matrixInfo.columnIndex_.end(), matrixInfo.columnIndex_.begin(), matrixInfo.columnIndex_.end());
        matrixInfo.columnIndex_.back() = indexInfo.currentIndex_.value();
        matrixInfo.rowPointer_.emplace_back(matrixInfo.rowPointer_.back());
    } else if (at_ == AnalysisType::Phase) {
        matrixInfo.nonZeros_.emplace_back(1);
        matrixInfo.columnIndex_.emplace_back(variableIndex_);
        matrixInfo.nonZeros_.emplace_back(-1 / subgap_impedance());
        matrixInfo.columnIndex_.emplace_back(indexInfo.currentIndex_.value());
        matrixInfo.rowPointer_.emplace_back(2);
    }
}

void JJ::set_model(const tokens_t& t, const vector_pair_t<Model, string_o>& models, const string_o& subc) {
    set_model(t,t.empty() ? nullptr : Model::find_model(t.back(),models,subc));
}

void JJ::set_model(const tokens_t& t,const Model* model) {
    if (t.empty()) { Errors::invalid_component_errors(ComponentErrors::MISSING_JJMODEL, netlistInfo.label_); }
    if (!model) { Errors::invalid_component_errors(ComponentErrors::MODEL_NOT_DEFINED, t.back() + " of junction " + netlistInfo.label_); }
    if (model->line()) { Errors::invalid_component_errors(ComponentErrors::MODEL_NOT_DEFINED, t.back() + " of junction " + netlistInfo.label_ + " is a model of transmission lines (type PTL)"); }
    model_ = *model;
    model_.validate();
    if (!std::isfinite(area_) || area_ <= 0 || (Ic_ && model_.ic() == 0)) {
        Errors::invalid_component_errors(ComponentErrors::INVALID_COMPONENT_DECLARATION,
            netlistInfo.label_ + ": AREA must be finite and positive; IC override requires a nonzero model IC");
    }
    // Change the area if ic was defined
    if (Ic_) { area_ = Ic_.value() / model_.ic(); }
    if (!std::isfinite(area_) || area_ <= 0) {
        Errors::invalid_component_errors(ComponentErrors::INVALID_COMPONENT_DECLARATION,
                                        netlistInfo.label_ + ": effective AREA must be finite and positive");
    }
    // Set the model critical current for this JJ instance
    model_.ic(model_.ic() * area_);
    if (model_.tDep()) {
        // Set the Del0 parameter
        del0_ = 1.76 * Constants::BOLTZMANN * model_.tc();
        // Set the del parameter
        del_  = del0_ * sqrt(cos((Constants::PI / 2) * (model_.t() / model_.tc()) * (model_.t() / model_.tc())));
        // Set the temperature dependent normal resistance
        const double thermal = model_.t() == 0 ? 1.0 : tanh(del_ / (2 * Constants::BOLTZMANN * model_.t()));
        model_.rn(((Constants::PI * del_) / (2 * Constants::EV * model_.ic())) * thermal);
    } else {
        // Set the model normal resistance for this JJ instance
        model_.rn(model_.rn() / area_);
    }
    // Set the model capacitance for this JJ instance
    model_.c(model_.c() * area_);
    // Set the model subgap resistance for this JJ instance
    model_.r0(model_.r0() / area_);
    // Many independent fluctuators average out
    if (model_.kfSpecified()) { model_.kf(model_.kf() / area_); }
    model_.validate();
    // Set the lower boundary for the transition region
    lowerB_ = model_.vg() - 0.5 * model_.deltaV();
    // Set the upper boundary for the transition region
    upperB_ = model_.vg() + 0.5 * model_.deltaV();
    // Set the transitional conductance value
    gLarge_ = model_.ic() / (model_.icFct() * model_.deltaV());
    if (model_.rtype() == 0) { model_.r0(model_.rn()); }
    if (model_.rtype() == 2) {
        smooth_ = {model_.vg(), model_.deltaV() / 2, 1 / model_.r0(), 1 / model_.rn(), (1 - model_.icFct()) / 2 * model_.vg() / model_.rn()};
        lowerB_ = smooth_.begin();
        upperB_ = std::numeric_limits<double>::infinity();
    }
}

// The tunnel current is that of the normal barrier, as a conductance in the matrix, and a rest that follows from the past.
void JJ::set_tunnel() {
    const auto refuse = [&](const std::string& why) { Errors::invalid_component_errors(ComponentErrors::INVALID_COMPONENT_DECLARATION, netlistInfo.label_ + ": " + why); };
    if (gateIndex_) { refuse("GC= does not work with LEVEL=3"); }
    if (icNoise) { refuse("ICNOISE= does not work with LEVEL=3"); }
    const double alpha = model_.t() == 0 ? std::numeric_limits<double>::infinity() : Constants::EV * model_.vg() / (2 * Constants::BOLTZMANN * model_.t());
    const auto fit = tunnel_fit(alpha, model_.smoothing(), model_.tunnelTerms());
    if (!fit->passive) { refuse("with these T and SMF, a junction with NTERMS=" + std::to_string(model_.tunnelTerms()) + " would supply energy at some voltages. Use a larger NTERMS or SMF"); }
    const double gap = Constants::SIGMA * 2 / model_.vg(); // hbar / (e Vg)
    // Junctions that differ by their area only share a table, so the ratio must not depend on it, not even in the last digit.
    const double normal = static_cast<double>(static_cast<float>(model_.vg() / (model_.rn() * model_.ic())));
    tunnel_ = tunnel_table(fit, normal, h_ / gap);
    past_.rest_at(*tunnel_, 0.0);
    // R0 is the subgap resistance of the whole junction, which a measured I(V) curve shows. The electrodes account for a
    // part of that leakage, so only the rest is added. The same reading as that of the TJM of WRspice.
    const double barrier = normal * model_.ic() / model_.vg(), leak = std::max(0.0, 1 / model_.r0() - barrier * fit->subgap);
    const double plasma = model_.c() > 0 ? gap * std::sqrt(model_.ic() / (Constants::SIGMA * model_.c())) : 0;
    leak_ = leak + barrier * (plasma > 0 && plasma < 0.9 ? smoothed_amplitudes(plasma, alpha, model_.smoothing()).quasiparticle.imag() / plasma : fit->leakage);
    // Rounded for the same reason as above: junctions of any area share their filters.
    const auto rounded = [](double x) { return static_cast<double>(static_cast<float>(x)); };
    fluctuations_ = {alpha, model_.smoothing(), rounded(1 / (fit->critical * normal)), rounded(leak / barrier), rounded(leak_ / barrier), plasma < 0.9 ? rounded(plasma) : 0};
    model_.rn(1 / (leak + barrier));
    model_.r0(model_.rn());
    model_.rtype(0);
}

// Update the value based on the matrix entry based on voltage value
bool JJ::update_value(const double& v) {
    // Shorthand for the model
    const Model& m = model_;
    const auto update_noise = [&](double resistance) {
        if (temp_) {
            spAmp_ = Noise::determine_spectral_amplitude(resistance, *temp_);
            if (shotNoise) { shotNoise->ampValuesRef().at(0) = *spAmp_; }
            else if (shot_) { *spAmp_ *= std::sqrt(Noise::excess(Constants::EV * v / (2 * Constants::BOLTZMANN * *temp_))); }
            thermalNoise.value().ampValuesRef().at(0) = *spAmp_;
        }
    };
    // If the absolute value of the voltage is less than lower bounds
    if (fabs(v) < lowerB_) {
        // Set temperature resistance
        update_noise(model_.r0());
        // Set the transition current to 0
        it_ = 0.0;
        // If the non zero vector does not end with the subgap conductance
        if (matrixInfo.nonZeros_.back() != -1 / subgap_impedance()) {
            // Make it end with the subgap conductance
            matrixInfo.nonZeros_.back() = -1 / subgap_impedance();
            // Set state to 0 (Subgap)
            state_                      = 0;
            // Return that a value has been updated
            return true;
        } else {
            // Return that nothing has changed
            return false;
        }
    } else if (m.rtype() == 2) {
        // The tangent of the curve at the predicted voltage stands for the curve during this step.
        line_ = smooth_.at(v);
        it_ = line_.offset;
        update_noise(1 / (line_.slope + it_ / v)); // that of the current that flows, with or without shot noise
        const double entry = -1 / (line_.slope + 3.0 * m.c() / (2.0 * h_));
        const bool changed = matrixInfo.nonZeros_.back() != entry;
        matrixInfo.nonZeros_.back() = entry;
        state_ = 1;
        return changed;
        // If the absolute value of the voltage is less than the upperbounds
    } else if (fabs(v) < upperB_) {
        // Shot noise belongs to the current that flows. Without it, local equilibrium for the slope is assumed.
        const double active = shot_ ? gLarge_ + lowerB_ * ((1 / m.r0()) - gLarge_) / fabs(v) : gLarge_;
        update_noise(active == 0 ? std::numeric_limits<double>::infinity() : 1.0 / active);
        // Set the transition current
        it_ = lowerB_ * ((1 / m.r0()) - gLarge_);
        // If the voltage is negative, current must be negative
        if (v < 0) { it_ = -it_; }
        // If the back of the non zero vector is not the transition conductance
        if (matrixInfo.nonZeros_.back() != -1 / transient_impedance()) {
            // Set it to the transition conductance
            matrixInfo.nonZeros_.back() = -1 / transient_impedance();
            // Set state to 1 (Transition)
            state_                      = 1;
            // Return that a value has changed
            return true;
        } else {
            // Return that nothing has changed
            return false;
        }
        // If neither of the above then it must be in normal operating region
    } else {
        // Set temperature resistance
        update_noise(model_.rn());
        // Reset the transition current, transition has passed.
        it_ = 0.0;
        // If the back of the non zero vector is not the normal conductance
        if (matrixInfo.nonZeros_.back() != -1 / normal_impedance()) {
            // Set it to the normal conductance
            matrixInfo.nonZeros_.back() = -1 / normal_impedance();
            // Set state to 2 (Normal)
            state_                      = 2;
            // Return that a value has changed
            return true;
        } else {
            // Return that nothing has changed
            return false;
        }
    }
    // This should never happen, only here to appease the return type
    return false;
}

double JJ::supercurrent(double phase, double scale) const {
    const auto& model = model_;
    const auto& harmonics = model.cpr_view();
    const auto sine_of = [&](int multiple) {
        const double sine = std::sin(multiple * (phase - model.phiOff()));
        return multiple == 1 ? detail::offset_sine(sine, phase, model.phiOff()) : sine;
    };
    if (!model.tDep()) {
        double s = 0.0;
        for (int harm = 0; harm < (int) harmonics.size(); ++harm) {
            s += harmonics.at(harm) * sine_of(harm + 1);
        }
        return scale * model.ic() * s;
    }
    double sin2_half_phi = 0.0;
    for (int harm = 0; harm < (int) harmonics.size(); ++harm) {
        sin2_half_phi += harmonics.at(harm)
                         * std::sin((harm + 1) * (phase - model_.phiOff()) / 2.0);
    }
    sin2_half_phi  = sin2_half_phi * sin2_half_phi;

    double sin_phi = 0.0;
    for (int harm = 0; harm < (int) harmonics.size(); ++harm) {
        sin_phi += harmonics.at(harm) * sine_of(harm + 1);
    }

    const double term = model.d() * sin2_half_phi;
    double radicand = 1.0 - term;
    if (harmonics.size() == 1) {
        const double beta = model.d() * harmonics.front() * harmonics.front();
        if (std::isfinite(beta)) {
            const double cosine = std::cos((phase - model.phiOff()) / 2.0);
            // Equivalent form without loss of 1-sin^2 near the zero-T cusp.
            radicand = (1.0 - beta) + beta * cosine * cosine;
        }
    }
    if (!std::isfinite(term)
        || radicand < -8 * std::numeric_limits<double>::epsilon() * std::max(1.0, std::abs(term))) {
        Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION,
            netlistInfo.label_ + ": D and CPR give a negative square-root argument at this phase");
    }
    const double sqrt_part = std::sqrt(std::max(0.0, radicand));
    double ratio;
    if (model.t() == 0) {
        if (sqrt_part <= 8 * std::numeric_limits<double>::epsilon()) {
            Errors::model_errors(ModelErrors::BAD_MODEL_DEFINITION,
                netlistInfo.label_ + ": zero-temperature CPR is singular at this phase");
        }
        ratio = 1.0 / sqrt_part;
    } else {
        const double alpha = del_ / (2.0 * Constants::BOLTZMANN * model.t());
        // tanh(alpha*q)/q -> alpha as q -> 0. Avoid 0*infinity at D=1.
        ratio = sqrt_part == 0 ? alpha : std::tanh(alpha * sqrt_part) / sqrt_part;
    }
    const double pref = ((Constants::PI * del_) / (2.0 * Constants::EV * model_.rn())) * ratio;
    return scale * (pref * sin_phi);
}

double JJ::conductance() const {
    if (model_.rtype() == 0 || state_ == 2) { return 1.0 / model_.rn(); }
    if (model_.rtype() == 2 && state_ == 1) { return line_.slope; }
    return state_ == 1 ? gLarge_ : 1.0 / model_.r0();
}
