// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "Noise.hpp"

#include "Constants.hpp"
#include "Errors.hpp"
#include "Misc.hpp"
#include "Parameters.hpp"

#include <algorithm>
#include <array>
#include <cmath>

using namespace josaic::engine;

// .option noise=quantum,shot,flicker
void josaic::engine::Noise::determine_noise_kinds(Input& iObj) {
    NoiseKinds kinds;
    for (const auto& line : iObj.controls) {
        if (line.front() != "OPTION") { continue; }
        for (size_t k = 1; k < line.size(); ++k) {
            std::string list;
            if (line[k].rfind("NOISE=", 0) == 0) { list = line[k].substr(6); }
            else if (line[k] == "NOISE") { if (k + 1 < line.size()) { list = line[++k]; } }
            else { continue; }
            // A list may have spaces around its commas.
            while (k + 1 < line.size() && (list.empty() || list == "=" || list.back() == ',' || line[k + 1].front() == ',')) { list += line[++k]; }
            if (!list.empty() && list.front() == '=') { list.erase(0, 1); }
            const auto names = Misc::tokenize(list, ",");
            if (names.empty()) { Errors::function_errors(FunctionErrors::INVALID_NOISE_PARAMETERS, "OPTION NOISE needs a kind of noise"); }
            for (const auto& name : names) {
                const bool all = name == "ALL";
                if (all || name == "QUANTUM") { kinds.quantum = true; }
                if (all || name == "SHOT") { kinds.shot = true; }
                if (all || name == "FLICKER" || name == "1/F") { kinds.flicker = true; }
                if (!all && name != "THERMAL" && name != "QUANTUM" && name != "SHOT" && name != "FLICKER" && name != "1/F") {
                    Errors::function_errors(FunctionErrors::INVALID_NOISE_PARAMETERS,
                                            "unknown kind of noise " + name + " in OPTION NOISE; there are THERMAL, QUANTUM, SHOT, FLICKER and ALL");
                }
            }
        }
    }
    iObj.noiseKinds = kinds;
}

void josaic::engine::Noise::determine_global_temperature(Input& iObj) {
    for (auto& i : iObj.controls) {
        if (i.front() == "TEMP") {
            iObj.globalTemp = parse_param(i.back(), iObj.parameters);
            if (!std::isfinite(*iObj.globalTemp) || *iObj.globalTemp < 0) {
                Errors::function_errors(FunctionErrors::INVALID_NOISE_PARAMETERS, "TEMP must be finite and non-negative");
            }
        }
    }
}

void josaic::engine::Noise::determine_noise_effective_bandwidth(Input& iObj) {
    // Quantum noise grows with frequency, so it needs more room than thermal noise unless the netlist says otherwise.
    if (iObj.noiseKinds.quantum && iObj.neB == Input().neB) { iObj.neB = 5e12; }
    for (auto& i : iObj.controls) {
        if (i.front() == "NEB") {
            iObj.neB = parse_param(i.back(), iObj.parameters);
            if (!std::isfinite(iObj.neB) || iObj.neB <= 0) {
                Errors::function_errors(FunctionErrors::INVALID_NOISE_PARAMETERS, "NEB must be finite and positive");
            }
        }
    }
}

double josaic::engine::Noise::determine_sampling_interval(const double& bandwidth, const double& simulation_step, bool wholeSteps) {
    if (!std::isfinite(bandwidth) || bandwidth <= 0 || !std::isfinite(simulation_step) || simulation_step <= 0) {
        Errors::function_errors(FunctionErrors::INVALID_NOISE_PARAMETERS,
                                "NEB and simulation timestep must be finite and positive");
    }
    // The integral of one-sided ASD^2*sinc(f*dt)^4 is ASD^2/(3*dt).
    // Retain the documented simulation-step floor.
    double interval = std::max(simulation_step, (1.0 / 3.0) / bandwidth);
    // The solver looks at the noise once per step. That folds fast fluctuations back to slow ones, except those around
    // multiples of 1/interval, where there are none. White noise is so weak at these frequencies that it does not
    // matter; quantum noise is not, so there all frequencies that fold back to zero have to be such multiples.
    if (wholeSteps) { interval = simulation_step * std::floor(interval / simulation_step * (1 + 1e-9)); }
    if (!std::isfinite(interval)) {
        Errors::function_errors(FunctionErrors::INVALID_NOISE_PARAMETERS, "NEB update interval is not representable");
    }
    return interval;
}

double josaic::engine::Noise::determine_spectral_amplitude(const double& R, const double& T) {
    if (!std::isfinite(T) || T < 0 || std::isnan(R) || (T > 0 && R <= 0)) {
        Errors::function_errors(FunctionErrors::INVALID_NOISE_PARAMETERS,
                                "Thermal noise requires non-negative finite TEMP and positive resistance when TEMP>0");
    }
    if (T == 0) { return 0; }
    // Equivalent to sqrt(4*kB*T/R), without overflowing intermediate power.
    return 2 * std::sqrt(Constants::BOLTZMANN) * std::sqrt(T) / std::sqrt(R);
}

// The quantum noise of a resistance is x*coth(x) times its thermal noise, x = h*f/(2*k*T). As a product,
//     x*coth(x) = (1 + (2x/pi)^2) / (1 + (x/pi)^2) * (1 + (2x/3pi)^2) / (1 + (x/2pi)^2) * ...
// and each fraction is what one first-order filter does. Far fewer of them do as well with other numbers in place of
// the multiples of pi/2; the ones below keep the product within 0.04% up to x = `reach`.
// Between the random numbers, sin(pi*f*interval)/(pi*interval) takes the place of the frequency f.
std::vector<NoiseStage> josaic::engine::Noise::quantum_stages(double T, double interval) {
    struct Fit { double reach; std::vector<std::array<double, 2>> corners; }; // where each fraction starts to rise, and where it stops
    static const Fit fits[] = {
        {64, {{1.57812, 3.27951}, {5.55553, 9.26441}, {15.7144, 27.3339}, {50.4916, 115.425}}},
        {20000, {{1.57505, 3.23036}, {5.29352, 8.4091}, {13.4749, 21.7966}, {35.4884, 58.0583}, {95.3367, 157.027},
                 {259.277, 428.959}, {710.803, 1179.27}, {1959.08, 3263.41}, {5475.42, 9372.67}, {17039.8, 38494.3}}}};
    if (!(T > 0) || !(interval > 0)) { return {}; }
    double highest = Constants::HBAR / (Constants::BOLTZMANN * T * interval), scale = 1; // x at the highest frequency
    const Fit& fit = highest <= fits[0].reach ? fits[0] : fits[1];
    // Even colder than that, only the slowest fluctuations still depend on the temperature.
    if (highest > fit.reach) { scale = std::sqrt(highest / fit.reach); highest = fit.reach; }
    std::vector<NoiseStage> stages;
    for (const auto& [rise, stop] : fit.corners) {
        // |1 - b/z|^2 / (1 - b)^2 = 1 + (highest/corner)^2 * sin(pi*f*interval)^2
        const auto memory = [&](double corner) { const double r = std::hypot(1.0, highest / corner); return (r - 1) / (r + 1); };
        const double zero = memory(rise), pole = memory(stop), gain = scale * (1 - pole) / (1 - zero);
        stages.push_back({gain, gain * zero, pole});
        scale = 1;
    }
    return stages;
}

double josaic::engine::Noise::excess(double x) { return std::fabs(x) < 1e-4 ? 1 + x * x / 3 : x / std::tanh(x); }
