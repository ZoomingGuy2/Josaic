// SPDX-License-Identifier: MIT
#include "../examples/optimizer/Timing.hpp"
#include <iostream>

namespace {
void check(bool ok, const char* error) {
    if (!ok) { throw std::runtime_error(error); }
}

template<class F> void rejects(F f) {
    try { f(); }
    catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("Expected an invalid timing configuration");
}
} // namespace

int main() try {
    using namespace optimizer;
    PulseRule pulse{0, 30e-12, {15e-12}, 1, 2, 0};
    pulse.validate();
    for (double at : {9.99e-12, 10e-12, 15e-12, 20e-12, 20.01e-12}) {
        const auto m = measure(pulse, {0, at, 30e-12}, {0, 1, 2});
        check(m.passed == (at >= 10e-12 && at <= 20e-12), "Default +/-5 ps limits");
        check(m.skew == at - 15e-12, "Signed arrival error");
    }
    pulse.arrival = {2e-12, 1e-12};
    const std::vector<double> times{0, 12e-12, 30e-12}, values{0, 1, 2};
    check(measure(pulse, times, values, 10e-12).passed, "Clock-relative arrival");
    check(!measure(pulse, times, values, 8e-12).passed, "Excess clock-relative skew");
    pulse.arrival = {0, 0};
    check(measure(pulse, times, values, 12e-12).passed, "Coincident edges");
    check(!measure(pulse, times, values, 12.01e-12).passed, "Zero allowed skew");
    check(!measure(pulse, times, values, std::nan("")).passed, "Missing clock");
    pulse.arrival = {2e-12, 1e-12};
    pulse.threshold = 1.5;
    check(!measure(pulse, times, values, 10e-12).passed, "Rescore with a new threshold");
    const std::vector<double> t{0, 1, 3, 4, 5};
    PulseRule rule{0, 5, {2, 0.5}, 1, 2, 1};
    rule.validate();
    const auto good = measure(rule, t, {0, 0, 2, 2, 0});
    check(good.passed && good.time == 2 && good.slew == 1 && good.peak == 2, "Interpolated rising edge");
    check(!measure(rule, t, {0, 0, 0, 0, 0}).passed, "Missing edge");
    check(!measure(rule, t, {0, 2, 2, 2, 2}).passed, "Early edge");
    check(!measure(rule, t, {0, 0, 0, 2, 2}).passed, "Late edge");
    const auto extra = measure(rule, t, {0, 0, 2, 0, 2});
    check(!extra.passed && extra.crossings == 2, "Extra edge");
    check(!measure(rule, t, {0, 0.5, 1.5, 2, 2}).passed, "Slow edge");
    rule.maxSlew = 1.5;
    check(!measure(rule, t, {0, -1, 3, 3, 3}).passed, "Fast edge");
    rule.end = 2.5;
    check(!measure(rule, t, {0, 0, 2, 2, 2}).passed, "Peak after slot");
    rule = {0, 3, {2.5, 0.5}, -1, -2, 1, Edge::Falling};
    rule.validate();
    const auto fall = measure(rule, t, {0, 0, -2, -2, 0});
    check(fall.passed && fall.peak == -2 && fall.slew == 1, "Falling edge");
    rule = {0, 1, {0.5, 0.5}, 1, 1, 0};
    check(measure(rule, t, {0, 1, 1, 2, 0}).passed, "Edge at slot end");
    rule = {1, 5, {3, 2}, 1, 1, 0};
    check(!measure(rule, t, {0, 1, 1, 2, 0}).crossings, "Threshold plateau counted twice");
    rejects([&] { measure(rule, t, {0, 1}); });
    rule.end = 6;
    rejects([&] { measure(rule, t, {0, 0, 2, 2, 0}); });
    rule.level = 0;
    rejects([&] { rule.validate(); });
    rule.level = 2;
    rule.arrival.maxSkew = -1;
    rejects([&] { rule.validate(); });
    rule.arrival.maxSkew = 0;
    rule.minSlew = -1;
    rejects([&] { rule.validate(); });
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
