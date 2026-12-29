// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "Rng.hpp"

#include "Constants.hpp"
#include "VectorMath.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>

namespace josaic::engine {

static uint64_t mix_seed_(uint64_t x) {
    // Simple splitmix64-style mixing
    x += 0x9e3779b97f4a7c15ULL;
    x  = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x  = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

Rng::State& Rng::state_() {
    static thread_local State state;
    return state;
}

void Rng::start_run(uint64_t seed) {
    auto& state  = state_();
    state.seed   = seed;
    state.seeded = true;

    // Derive independent stream seeds from base seed.
    const auto start = [&](std::mt19937_64& engine, uint64_t name, uint32_t tag) {
        const uint64_t mixed = mix_seed_(seed ^ name);
        std::seed_seq  sequence{uint32_t(mixed), uint32_t(mixed >> 32), tag};
        engine.seed(sequence);
    };
    start(noise(NoiseStream::Thermal), 0x4E4F495345ULL, 0x4E4F4953u);     // "NOISE"
    start(noise(NoiseStream::Shot), 0x53484F54ULL, 0x53484F54u);          // "SHOT"
    start(noise(NoiseStream::Flicker), 0x464C49434B4552ULL, 0x464C494Bu); // "FLICKER"
    start(state.spread, 0x535052454144ULL, 0x53505244u);                       // "SPREAD"
    for (const auto stream : {NoiseStream::Thermal, NoiseStream::Shot, NoiseStream::Flicker}) { noise_state_(stream) = BMState{}; }
}

void Rng::start_run_auto() {
    std::random_device rd;
    uint64_t           s  = (uint64_t(rd()) << 32) ^ uint64_t(rd());
    s                    ^= uint64_t(std::chrono::high_resolution_clock::now().time_since_epoch().count());
    start_run(s);
}

void Rng::rewind() {
    if (!state_().seeded) { start_run_auto(); }
    start_run(state_().seed); // re-seed both engines from the same base seed
}

uint64_t Rng::base_seed() {
    if (!state_().seeded) { start_run_auto(); }
    return state_().seed;
}

std::mt19937_64& Rng::noise(NoiseStream stream) {
    if (!state_().seeded) { start_run_auto(); }
    return state_().noise[static_cast<size_t>(stream)];
}

std::mt19937_64& Rng::spread() {
    if (!state_().seeded) { start_run_auto(); }
    return state_().spread;
}

// 64 random bits as a number in [0, 1): divided by 2^64 and rounded to nearest, but always below one. The libraries of
// GCC and Clang do the same in std::generate_canonical, but Microsoft's drops the last bits, and with them the same seed
// would give other noise there.
static double unit(uint64_t bits) {
    return std::min(static_cast<double>(bits) / 18446744073709551616.0, 1.0 - std::numeric_limits<double>::epsilon() / 2);
}

std::optional<double> Rng::take_spare(NoiseStream stream) {
    auto& state = noise_state_(stream);
    if (!state.hasSpare) { return std::nullopt; }
    state.hasSpare = false;
    return state.spare;
}

std::pair<double, double> Rng::normal_pair(uint64_t first, uint64_t second) {
    double u1 = unit(first);
    double u2 = unit(second);

    // avoid log(0)
    if (u1 <= 0.0) { u1 = std::numeric_limits<double>::min(); }

    const double r  = std::sqrt(-2.0 * std::log(u1));
    const double t  = 2.0 * Constants::PI * u2;

    return {r * std::cos(t), r * std::sin(t)};
}

double Rng::normal01_(std::mt19937_64& eng, BMState& st) {
    if (st.hasSpare) {
        st.hasSpare = false;
        return st.spare;
    }

    const uint64_t first  = eng();
    const uint64_t second = eng();
    const auto [z0, z1]   = normal_pair(first, second);
    st.spare              = z1;
    st.hasSpare           = true;
    return z0;
}

Rng::BMState& Rng::noise_state_(NoiseStream stream) {
    return state_().spare[static_cast<size_t>(stream)];
}

double Rng::normal01_noise(NoiseStream stream) {
    return normal01_(noise(stream), noise_state_(stream));
}

// Raw numbers from the generator, for processors with AVX2. All of the generator is compiled into this function: as the
// library compiles it, older versions of GCC jump on a random bit, and the processor guesses wrong every other time.
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
__attribute__((target("avx2"), flatten))
#endif
static void draw(std::mt19937_64& engine, uint64_t* raw, size_t count) {
    for (size_t k = 0; k < count; ++k) { raw[k] = engine(); }
}

void Rng::normals_noise(double* values, size_t count, NoiseStream stream) {
    auto& engine = noise(stream);
    auto& state  = noise_state_(stream);
    if (!detail::normal_pairs_available()) {
        for (size_t k = 0; k < count; ++k) { values[k] = normal01_(engine, state); }
        return;
    }
    if (count && state.hasSpare) {
        *values++      = state.spare;
        state.hasSpare = false;
        --count;
    }
    // Short blocks fit into the first-level cache, but they are long enough for
    // the scalar stores to have left the store buffer when they are loaded.
    alignas(32) uint64_t raw[128];
    while (count >= 8) {
        const size_t n = std::min<size_t>(count / 8 * 8, 128);
        draw(engine, raw, n);
        detail::normal_pairs(raw, values, n);
        values += n;
        count  -= n;
    }
    for (size_t k = 0; k < count; ++k) { values[k] = normal01_(engine, state); }
}

double Rng::normal_spread(double mean, double sigma) {
    if (sigma == 0.0) { return mean; }

    BMState st; // local is fine; spreads are drawn rarely
    return mean + sigma * normal01_(spread(), st);
}

} // namespace josaic::engine
