// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_NOISE_HPP
#define JOSIM_NOISE_HPP

#include "JoSIM/Input.hpp"

#include <string>
#include <vector>

namespace JoSIM {

class Components;

// One first-order stage of the filter that turns white noise into quantum noise.
struct NoiseStage {
    double gain, zero, pole, state = 0.0;
    double operator()(double x) {
        const double y = gain * x + state;
        state = pole * y - zero * x;
        return y;
    }
};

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
} // namespace JoSIM

#endif // JOSIM_NOISE_HPP
