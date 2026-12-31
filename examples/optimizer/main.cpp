// SPDX-License-Identifier: MIT
#include <josaic/josaic.hpp>
#include "Timing.hpp"

#include <iostream>
#include <string>
#include <vector>

int main() {
    const auto circuit = josaic::Circuit::from_text(R"(* Shunted junction
.model jj jj(rtype=1, vg=2.8m, cap=0.07p, r0=160, rn=16, icrit=0.1m)
.param bias=130u shunt=6
B1 a 0 jj area=1
RB1 a 0 {shunt}
IB 0 a pwl(0 0 5p bias)
.tran 0.05p 20p
.end
)");

    // In an optimizer these settings would come from the user.
    struct Check { std::string probe; optimizer::PulseRule rule; };
    const std::vector<Check> checks{
        // Probe      Slot (s)      Target, skew (s)   Threshold  Level    Minimum slew
        {"P(B1)",  {0, 10e-12, {7.5e-12},         3.14159,    6.0,     1e12}},
        {"V(B1)",  {0, 10e-12, {7.5e-12, 1.5e-12}, 0.5e-3,     0.8e-3,  1e8}},
        {"I(RB1)", {0, 10e-12, {7.5e-12, 1.5e-12}, 80e-6,      120e-6,  1e7}},
    };
    std::vector<std::string> probes;
    std::vector<optimizer::PulseDetector> detectors;
    for (const auto& check : checks) {
        detectors.emplace_back(check.rule);
        probes.push_back(check.probe);
    }
    // Each particle thread owns a separate session. It can choose the next
    // margin point after seeing this one's result.
    josaic::SimulationSession session(circuit, {"bias", "shunt"}, probes);
    josaic::Options options;
    options.seed = 42;

    const auto test = [&](const josaic::Sample& row) {
        if (row.first) {
            if (row.names != probes) { throw std::runtime_error("Unexpected output order"); }
            for (auto& detector : detectors) { detector.reset(); }
        }
        for (std::size_t i = 0; i < detectors.size(); ++i) {
            auto& detector = detectors[i];
            if (!detector.observe(row.time, row.values[i])) { return false; }
            if (row.last && !detector.result().passed) { return false; }
        }
        return true;
    };
    for (double bias : {90e-6, 120e-6, 130e-6, 160e-6}) {
        const double point[] = {bias, 6.0};
        const auto decision = session.screen(point, 2, test, options);
        std::cout << bias << " A  " << (decision.passed ? "pass" : "fail")
                  << " at " << decision.time * 1e12 << " ps\n";
    }
}
