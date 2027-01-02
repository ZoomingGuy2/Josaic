// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_DOMAIN_NOISE_HPP
#define JOSAIC_DOMAIN_NOISE_HPP

// The random numbers of the coming ticks of the noise clock, prepared ahead of time, by several threads if there are any.
//
// They are the numbers that Rng::normals_noise() gives, bit for bit. The generator itself can only be run by one thread
// at a time, but it is the smaller part of the work, and it does not have to wait for the circuit. While the steps
// between two ticks are calculated, one lane draws the raw numbers for the tick after the next, a little in every step,
// and all lanes together turn those for the next tick into noise. The generators of Rng stay where they are.

#include "DomainKernels.hpp"
#include "DomainNetwork.hpp"

#ifdef JOSAIC_DOMAIN_ENGINE
#include "Rng.hpp"
#include "VectorMath.hpp"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <random>
#include <vector>

namespace josaic::engine::domains {

// Continues the sequence of a std::mt19937_64, several numbers at a time.
class Twister {
    static constexpr int n = 312, m = 156;
    alignas(64) uint64_t x[n + 4] = {}, out[n] = {}; // the state, and the numbers that follow from it
    int at = n;
    static constexpr uint64_t up = 0xFFFFFFFF80000000ull, low = 0x7FFFFFFFull, matrix = 0xB5026F5AA96619E9ull;
    static constexpr uint64_t mask29 = 0x5555555555555555ull, mask17 = 0x71D67FFFEDA60000ull, mask37 = 0xFFF7EEE000000000ull;
    // The number that the generator returns for a word of its state, and the way back.
    JOSAIC_KERNEL void temper() {
        for (int k = 0; k < n; ++k) {
            uint64_t z = x[k];
            z ^= (z >> 29) & mask29;
            z ^= (z << 17) & mask17;
            z ^= (z << 37) & mask37;
            out[k] = z ^ (z >> 43);
        }
    }
    static uint64_t word_of(uint64_t number) {
        uint64_t z = number ^ (number >> 43);
        z ^= (z << 37) & mask37;
        uint64_t y = z;
        for (int k = 0; k < 3; ++k) { y = z ^ ((y << 17) & mask17); } // 17 more bits are right each time
        z = y;
        for (int k = 0; k < 2; ++k) { y = z ^ ((y >> 29) & mask29); }
        return y;
    }
    JOSAIC_KERNEL void refill() {
        for (int k = 0; k < m; ++k) { const uint64_t y = (x[k] & up) | (x[k + 1] & low); x[k] = x[k + m] ^ (y >> 1) ^ ((0 - (y & 1)) & matrix); }
        for (int k = m; k < n - 1; ++k) { const uint64_t y = (x[k] & up) | (x[k + 1] & low); x[k] = x[k - m] ^ (y >> 1) ^ ((0 - (y & 1)) & matrix); }
        const uint64_t y = (x[n - 1] & up) | (x[0] & low);
        x[n - 1] = x[m - 1] ^ (y >> 1) ^ ((0 - (y & 1)) & matrix);
        temper();
        at = 0;
    }

  public:
    // The state of a standard generator cannot be read directly, but its next numbers determine it.
    void follow(std::mt19937_64 engine) {
        for (int k = 0; k < n; ++k) { out[k] = engine(); x[k] = word_of(out[k]); }
        at = 0;
    }
    void draw(uint64_t* raw, size_t count) {
        while (count) {
            if (at == n) { refill(); }
            const size_t take = std::min(count, static_cast<size_t>(n - at));
            std::memcpy(raw, out + at, take * sizeof(uint64_t));
            at += static_cast<int>(take);
            raw += take;
            count -= take;
        }
    }
};

class NoiseAhead {
    // What one random sequence contributes to one tick, or to several that fall into the same step. The first and the
    // last few numbers may not come from the vector instructions, exactly as in Rng::normals_noise().
    struct Numbers {
        Buffer raw;                               // 64-bit integers
        size_t front = 0, blocks = 0, total = 0;  // numbers left over from the tick before; in blocks of eight; altogether
        double single[8] = {};                    // the first one, if left over, then the last ones
        std::vector<double> last, before;         // the new `to` of the lines, and their new `from` after more than one tick
    };
    struct Batch { int64_t step = 0; size_t ticks = 0; double begin = 0, end = 0; Numbers of[2]; };
    struct Sequence { NoiseLines* lines = nullptr; Twister twister; bool hasSpare = false; double spare = 0; };
    Sequence sequences[2];
    Batch batches[2];
    int coming = 0;                               // the batch that is due first
    double h = 0, delay = 0, interval = 0, scale = 1, begin = 0, end = 0; // begin, end: the clock after both batches
    int64_t since = 0, planned = 0;               // first step after the last tick; first step that is not planned yet
    const bool packed = detail::normal_pairs_available();

    // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast): the buffer holds bits before it holds numbers
    uint64_t* raw(Numbers& x) const { return reinterpret_cast<uint64_t*>(x.raw.get()); }

    void plan(Batch& b) {
        const auto time = [&](int64_t step) { return static_cast<double>(step) * h; };
        int64_t at = std::max(planned, static_cast<int64_t>(end / h) - 2);
        while (time(at) < end || time(at) < delay) { ++at; }
        b.step = at;
        b.ticks = 0;
        while (time(at) >= end) { begin = end; end = begin + interval; ++b.ticks; }
        b.begin = begin;
        b.end = end;
        planned = at + 1;
        for (int k = 0; k < 2; ++k) {
            Numbers& x = b.of[k];
            Sequence& s = sequences[k];
            const size_t count = s.lines->to.size(), had = x.total;
            x.total = count * b.ticks;
            x.last.resize(count);
            if (b.ticks > 1) { x.before.resize(count); }
            x.front = x.total && s.hasSpare;
            x.blocks = (x.total - x.front) / 8 * 8;
            if (!x.raw || x.total > had) { x.raw = make_buffer(x.total + 8); }
            if (x.front) { x.single[0] = s.spare; s.hasSpare = false; }
        }
    }
    void draw(Batch& b, int k, size_t from, size_t to, bool complete) {
        Numbers& x = b.of[k];
        Sequence& s = sequences[k];
        s.twister.draw(raw(x) + from, to - from);
        if (!complete) { return; }
        for (size_t n = x.front + x.blocks, q = 1; n < x.total; n += 2, q += 2) {
            uint64_t pair[2];
            s.twister.draw(pair, 2);
            const auto [a, c] = Rng::normal_pair(pair[0], pair[1]);
            x.single[q] = a;
            if (n + 1 < x.total) { x.single[q + 1] = c; } else { s.spare = c; s.hasSpare = true; }
        }
    }
    // As Rng::normals_noise() does it on this computer.
    void transform(const uint64_t* from, double* to, size_t count) const {
        if (packed) { detail::normal_pairs(from, to, count); return; }
        for (size_t k = 0; k < count; k += 2) { const auto [a, b] = Rng::normal_pair(from[k], from[k + 1]); to[k] = a; to[k + 1] = b; }
    }
    // Numbers first ... last - 1.
    void normals(Numbers& x, size_t first, size_t last, double* to) const {
        alignas(64) double z[128];
        for (size_t n = first; n < last;) {
            if (n < x.front) { *to++ = x.single[0]; ++n; continue; }
            if (n >= x.front + x.blocks) { *to++ = x.single[1 + n - x.front - x.blocks]; ++n; continue; }
            const size_t at = (n - x.front) / 8 * 8, count = std::min({x.blocks - at, size_t(128), (last - x.front - at + 7) / 8 * 8}), stop = std::min(last, x.front + at + count);
            if (n == x.front + at && stop == n + count) { transform(raw(x) + at, to, count); }
            else { transform(raw(x) + at, z, count); std::copy(z + (n - x.front - at), z + (stop - x.front - at), to); }
            to += stop - n;
            n = stop;
        }
    }
    // The lines of sources a ... b - 1 after the ticks.
    void prepare(Batch& batch, int k, size_t a, size_t b, std::vector<double>& scratch) {
        if (a >= b) { return; }
        Numbers& x = batch.of[k];
        NoiseLines& lines = *sequences[k].lines;
        const size_t ticks = batch.ticks, count = b - a;
        double* values = x.last.data() + a;
        if (ticks > 1) { scratch.resize(std::max(scratch.size(), count * ticks)); values = scratch.data(); }
        normals(x, a * ticks, b * ticks, values);
        for (size_t t = 0; t < ticks; ++t) {
            double* to = x.last.data() + a;
            if (ticks > 1) { for (size_t q = 0; q < count; ++q) { to[q] = values[q * ticks + t]; } }
            divide(to, count, scale);
            size_t at = 0;
            for (auto& run : lines.runs) {
                const size_t first = std::max(a, at), last = std::min(b, at + run.count);
                if (first < last) {
                    for (size_t s = 0; s < run.plain; ++s) { filter(run.stages[s], x.last.data() + first, run.state[s].data() + (first - at), last - first); }
                    if (run.plain < run.stages.size()) { shape(run.stages.data() + run.plain, run.stages.size() - run.plain, x.last.data() + first, run.shaped.data(), first - at, last - at); }
                }
                at += run.count;
            }
            if (t + 2 == ticks) { std::copy_n(to, count, x.before.data() + a); }
        }
    }

  public:
    // From this step on. The clock of the network stands as it does before the step.
    void start(Network& net, double timestep, int64_t step) {
        h = timestep;
        delay = net.clock.delay; interval = net.clock.interval; scale = net.clock.scale; begin = net.clock.begin; end = net.clock.end;
        since = planned = step;
        coming = 0;
        const NoiseStream names[2] = {NoiseStream::Thermal, NoiseStream::Shot};
        for (int k = 0; k < 2; ++k) {
            Sequence& s = sequences[k];
            s.lines = k ? &net.second : &net.first;
            s.twister.follow(Rng::noise(names[k]));
            if (const auto spare = Rng::take_spare(names[k])) { s.hasSpare = true; s.spare = *spare; }
        }
        std::vector<double> scratch;
        plan(batches[0]);
        for (int k = 0; k < 2; ++k) { draw(batches[0], k, 0, batches[0].of[k].blocks, true); }
        plan(batches[1]);
        if (batches[0].step == step) { for (int k = 0; k < 2; ++k) { draw(batches[1], k, 0, batches[1].of[k].blocks, true); prepare(batches[0], k, 0, sequences[k].lines->to.size(), scratch); } }
    }
    int64_t due() const { return batches[coming].step; }
    // The step of a tick has come: bring lines and clock up to date. Returns the number of ticks.
    size_t take(Network& net) {
        Batch& b = batches[coming];
        for (int k = 0; k < 2; ++k) {
            NoiseLines& lines = *sequences[k].lines;
            if (b.ticks == 1) { lines.from.swap(lines.to); } else { lines.from.swap(b.of[k].before); }
            lines.to.swap(b.of[k].last);
        }
        net.clock.begin = b.begin;
        net.clock.end = b.end;
        since = b.step;
        const size_t ticks = b.ticks;
        plan(b);
        coming = 1 - coming;
        return ticks;
    }
    // Which lane draws the raw numbers of a sequence, and how many of them per step.
    static int drawer(int sequence, int lanes) { return std::max(0, lanes - 1 - sequence); }
    double drawn_per_step(int sequence) const { return static_cast<double>(sequences[sequence].lines->to.size()) * h / interval; }
    // The share of a lane in a step, of what has to be ready for the coming ticks.
    void contribute(int64_t step, int lane, int lanes, std::vector<double>& scratch) {
        Batch &first = batches[coming], &second = batches[1 - coming];
        const size_t steps = static_cast<size_t>(first.step - since), at = static_cast<size_t>(step - since);
        for (int k = 0; k < 2; ++k) {
            const size_t count = sequences[k].lines->to.size();
            if (!count) { continue; }
            const size_t a = count * at / steps, b = count * (at + 1) / steps;
            prepare(first, k, a + (b - a) * lane / lanes, a + (b - a) * (lane + 1) / lanes, scratch);
            if (lane == drawer(k, lanes)) { const size_t blocks = second.of[k].blocks / 8; draw(second, k, blocks * at / steps * 8, blocks * (at + 1) / steps * 8, at + 1 == steps); }
        }
    }
};

} // namespace josaic::engine::domains
#endif // JOSAIC_DOMAIN_ENGINE
#endif // JOSAIC_DOMAIN_NOISE_HPP
