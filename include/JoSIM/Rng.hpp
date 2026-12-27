// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_RNG_HPP
#define JOSIM_RNG_HPP

#include <cstddef>
#include <cstdint>
#include <optional>
#include <random>
#include <utility>

namespace JoSIM {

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

    static inline bool            seeded_ = false;
    static inline uint64_t        seed_   = 0;
    static inline std::mt19937_64 noise_[3];
    static inline std::mt19937_64 spread_{std::mt19937_64::default_seed};
};

} // namespace JoSIM

#endif // JOSIM_RNG_HPP
