// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "Transient.hpp"

#include "Errors.hpp"
#include "Misc.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace josaic::engine {

int64_t Transient::simsize() const {
    if (!std::isfinite(tstep) || tstep <= 0.0 || !std::isfinite(tstop) || tstop <= 0.0) {
        fail::transient("Step and stop time must be finite and positive");
    }
    const double points = tstop / tstep;
    if (!std::isfinite(points) || points < 1.0 || points >= static_cast<double>(std::numeric_limits<int64_t>::max())) {
        fail::transient("Simulation point count is outside the supported range");
    }
    return static_cast<int64_t>(points);
}

void Transient::validate_output() const {
    const auto points = simsize();
    if (!std::isfinite(prstep) || prstep <= 0.0 || !std::isfinite(prstart) || prstart < 0.0 || !std::isfinite(prfirwindow) || prfirwindow < 0.0) {
        fail::transient("Print step must be finite and positive; start and FIR window finite and non-negative");
    }
    if (prstart > static_cast<double>(points - 1) * tstep) { fail::transient("Print start is after the last simulation sample"); }
}

void read_transient(const std::vector<tokens_t>& controls, Transient& t, const param_map& parameters) {
    bool found = false;
    for (auto line : controls) {
        if (line.front().find("TRAN") == std::string::npos) { continue; }
        found = true;
        // UIC is retained as a legacy SPICE token; DST controls the startup.
        while (line.size() > 1 && (line.back() == "DST" || line.back() == "UIC")) {
            if (line.back() == "DST") { t.startup = false; }
            line.pop_back();
        }
        if (line.size() < 3 || line.size() > 6) {
            fail::transient("Expected TSTEP TSTOP [PRSTART [PRSTEP [FIRWINDOW]]]: " + Misc::vector_to_string(line));
        }
        const auto value = [&](size_t k, double usual) { return k < line.size() ? parse_param(line[k], parameters) : usual; };
        t.tstep       = value(1, 0);
        t.tstop       = value(2, 0);
        t.prstart     = value(3, 0);
        t.prstep      = value(4, t.tstep);
        t.prfirwindow = std::min(value(5, 0), t.tstop);
        if (t.prstep > 0.0) { t.tstep = std::min(t.tstep, t.prstep); }
        t.validate_output();
    }
    if (!found) { fail::with("Controls", "No simulation type specified. Nothing will be simulated."); }
}

} // namespace josaic::engine
