// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_RNG_HPP
#define JOSAIC_RNG_HPP

#include <cstddef>
#include <cstdint>
#include <optional>
#include <random>
#include <utility>

namespace josaic::engine {

// Shot noise and 1/f noise draw from sequences of their own, so that switching them on leaves the thermal noise of a
// seed as it is.
enum class NoiseStream : unsigned char { Thermal, Shot, Flicker };

class Rng {
  public:
    static void             start_run_auto();
    static void             start_run(uint64_t seed);
    static void             rewind();
    static uint64_t         base_seed();

    // Separate deterministic streams
    static std::mt19937_64& noise(NoiseStream stream = NoiseStream::Thermal);
    static std::mt19937_64& spread();

    // Deterministic N(0,1) from the noise stream (Box–Muller).
    static double           normal01_noise(NoiseStream stream = NoiseStream::Thermal);
    // The next `count` numbers of the same sequence, several at a time where the
    // CPU allows it. They then differ from single ones by rounding only.
    static void             normals_noise(double* values, size_t count, NoiseStream stream = NoiseStream::Thermal);

    // For a caller that draws the numbers of normals_noise() itself and ahead of time: the one left over from the last
    // call, if any, and the two numbers that come from two raw ones where normals_noise() treats them singly.
    static std::optional<double>     take_spare(NoiseStream stream);
    static std::pair<double, double> normal_pair(uint64_t first, uint64_t second);

    // Deterministic N(mean, sigma) from the spread stream.
    static double           normal_spread(double mean, double sigma);

  private:
    struct BMState {
        bool   hasSpare = false;
        double spare    = 0.0;
    };

    static BMState&               noise_state_(NoiseStream stream);
    static double                 normal01_(std::mt19937_64& eng, BMState& st);

    // Every thread has its own numbers, so that several simulations can run at the same time. A simulation draws all of
    // its numbers on the thread that called it, or, for a copy of these generators, itself.
    struct State {
        bool            seeded = false;
        uint64_t        seed   = 0;
        std::mt19937_64 noise[3];
        std::mt19937_64 spread;
        BMState         spare[3];
    };
    static State& state_();
};

} // namespace josaic::engine

#endif // JOSAIC_RNG_HPP
