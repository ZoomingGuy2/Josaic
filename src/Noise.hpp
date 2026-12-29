// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_NOISE_HPP
#define JOSAIC_NOISE_HPP

#include "Input.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace josaic::engine {

class Components;

// One stage of a filter that gives white noise another spectrum, of first order or, with zero2 and pole2, of second.
struct NoiseStage {
    double gain, zero, pole, state = 0.0;
    double zero2 = 0.0, pole2 = 0.0, state2 = 0.0;
    double operator()(double x) {
        const double y = gain * x + state;
        state = pole * y - zero * x + state2;
        state2 = pole2 * y - zero2 * x;
        return y;
    }
    bool alike(const NoiseStage& o) const { return gain == o.gain && zero == o.zero && pole == o.pole && zero2 == o.zero2 && pole2 == o.pole2; }
    bool second_order() const { return zero2 != 0 || pole2 != 0; }
};

constexpr size_t shapedAtOnce = 16; // sources whose second-order stages the domain solver calculates together

class Noise {
  public:
    static void   determine_noise_kinds(Input& iObj);
    static void   determine_global_temperature(Input& iObj);
    static void   determine_noise_effective_bandwidth(Input& iObj);
    // wholeSteps: shorten the interval to a whole number of simulation steps, as quantum noise needs it.
    static double determine_sampling_interval(const double& bandwidth, const double& simulation_step, bool wholeSteps = false);
    static double determine_spectral_amplitude(const double& R, const double& T);
    // Stages that turn white numbers, one per interval, into numbers with the spectrum of a resistance at temperature T:
    // x*coth(x) times the white one, with x = h*f/(2*k*T). Slow fluctuations stay as they are.
    static std::vector<NoiseStage> quantum_stages(double T, double interval);
    // x*coth(x). Shot noise exceeds the thermal noise of the same conductance by this factor, with x = e*V/(2*k*T).
    static double excess(double x);
    // What to tell the user about settings that make the noise come out wrong; empty if there is nothing to say.
    static std::string advice(const Components& components, const Input& iObj);
};
} // namespace josaic::engine

#endif // JOSAIC_NOISE_HPP
