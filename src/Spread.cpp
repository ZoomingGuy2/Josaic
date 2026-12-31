// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "Spread.hpp"

#include "Constants.hpp"
#include "Errors.hpp"
#include "Misc.hpp"
#include "Parameters.hpp"
#include "Rng.hpp"
#include <cmath>

using namespace josaic::engine;

void Spread::get_spreads(Input& iObj) {
    gspread_ = lspread_ = rspread_ = cspread_ = bspread_ = 1.0;
    for (const auto& control : iObj.controls) {
        if (control.front() != "SPREAD") { continue; }
        for (size_t k = 1; k < control.size(); ++k) {
            const auto& word   = control[k];
            const auto  equals = word.find('=');
            double*     spread = &gspread_;
            if (equals != std::string::npos) {
                switch (word.front()) {
                    case 'R': spread = &rspread_; break;
                    case 'L': spread = &lspread_; break;
                    case 'C': spread = &cspread_; break;
                    case 'B': spread = &bspread_; break;
                    default: spread = nullptr;
                }
                if (!spread || equals + 1 == word.size()) {
                    fail::with("Controls", "Invalid spread: " + Misc::vector_to_string(control) + "\nGive one value for everything, or R=, L=, C= and B= for resistors, inductors, capacitors and junctions, without spaces around the equals sign: .spread 0.1 B=0.05");
                }
            }
            *spread = parse_param(equals == std::string::npos ? word : word.substr(equals + 1), iObj.parameters);
        }
    }
}

double Spread::spread_value(double value, int64_t type, double spread) const {
    if (spread == 1.0) {
        switch (type) {
            case GLB: spread = gspread_; break;
            case RES: spread = rspread_; break;
            case CAP: spread = cspread_; break;
            case IND: spread = lspread_; break;
            case JJ: spread = bspread_; break;
        }
    }
    if (spread == 1.0 && gspread_ != 1.0) { spread = gspread_; }
    if (spread == 1.0 && gspread_ == 1.0) {
        return value;
    } else {
        const double sigma = (std::abs(value) * spread) / 3.0; // (max-min)/6
        return Rng::normal_spread(value, sigma);
    }
    return value;
}
