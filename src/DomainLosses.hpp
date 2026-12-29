// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_DOMAIN_LOSSES_HPP
#define JOSAIC_DOMAIN_LOSSES_HPP

// Lines with losses in the domain engine. For the groups they are lines like others: a group writes the wave that leaves
// into the row `sent` and finds the one that arrives in the row `heard`. In between, once per step and before the groups,
// each wave waits for its delay and passes the filter of its line, four waves at once. See LineLoss.hpp.

#include "DomainPacket.hpp"
#include "LineLoss.hpp"

#ifdef JOSAIC_DOMAIN_ENGINE
#include <algorithm>
#include <cstring>
#include <memory>
#include <vector>

namespace josaic::engine::domains {

struct LossyWave { // one direction of a line
    std::shared_ptr<const LineLoss> loss;
    int noise = -1;     // its source in Network::noise, and what turns that into a wave
    double loud = 0;
};

class LossyLines {
    // A filter for four waves. Packets: now, before, the last input, and for each section its seven constants and two states.
    static constexpr int head = 3, each = 9;
    struct Filter { size_t at; int sections; };
    struct Lane { std::vector<double> waiting; size_t at = 0; }; // waves on their way, beyond the two steps that a step needs anyway
    std::vector<LossyWave> waves;
    std::vector<Filter> filters, noiseFilters;                   // per packet of waves
    std::vector<Lane> lanes;
    Buffer data;

    static void put(double* p, int lane, const LineFilter& f) {
        p[lane] = f.now;
        p[4 + lane] = f.before;
        for (size_t k = 0; k < f.sections.size(); ++k) {
            const auto& s = f.sections[k];
            const double values[] = {s.vv, s.vw, s.wv, s.ww, s.into, s.x, s.y};
            for (int j = 0; j < 7; ++j) { p[4 * (head + each * k + j) + lane] = values[j]; }
        }
    }
    JOSAIC_INLINE static V pass(double* p, int sections, V input) {
        const V last = load(p + 8);
        V sum = mla(load(p), input, mul(load(p + 4), last));
        store(p + 8, input);
        for (p += 4 * head; sections--; p += 4 * each) {
            const V v = load(p + 28), w = load(p + 32);
            sum = mla(load(p + 20), v, mla(load(p + 24), w, sum));
            store(p + 28, mla(load(p), v, mla(load(p + 4), w, last)));
            store(p + 32, mla(load(p + 8), v, mla(load(p + 12), w, mul(load(p + 16), last))));
        }
        return sum;
    }

  public:
    Buffer sent, heard;
    size_t count() const { return waves.size(); }
    int packets() const { return static_cast<int>(filters.size()); }
    double cost = 0;    // rough nanoseconds per step

    // The waves in the order of the columns of `sent` and `heard`. steps: of the run.
    void build(std::vector<LossyWave> list, int64_t steps) {
        waves = std::move(list);
        const size_t n = waves.size(), rows = (n + 3) / 4;
        size_t total = 0;
        const auto reserve = [&](std::vector<Filter>& to, auto filter) {
            for (size_t q = 0; q < rows; ++q) {
                size_t most = 0;
                bool any = false;
                for (size_t c = 4 * q; c < std::min(n, 4 * q + 4); ++c) { if (const LineFilter* f = filter(waves[c])) { most = std::max(most, f->sections.size()); any = true; } }
                to.push_back({total, any ? static_cast<int>(most) : -1});
                if (any) { total += 4 * (head + each * most); cost += 4 + 4.0 * static_cast<double>(most); }
            }
        };
        const auto wave = [](const LossyWave& w) { return &w.loss->wave; };
        const auto noise = [](const LossyWave& w) { return w.noise >= 0 ? &w.loss->noise : nullptr; };
        reserve(filters, wave);
        reserve(noiseFilters, noise);
        data = make_buffer(total + 8);
        lanes.resize(n);
        for (size_t c = 0; c < n; ++c) {
            put(data.get() + filters[c / 4].at, static_cast<int>(c % 4), waves[c].loss->wave);
            if (waves[c].noise >= 0) { put(data.get() + noiseFilters[c / 4].at, static_cast<int>(c % 4), waves[c].loss->noise); }
            // What arrives after the end of the run needs no room.
            lanes[c].waiting.assign(static_cast<size_t>(std::min(waves[c].loss->wave.steps - 2, steps)), 0.0);
        }
    }
    // Before a step: takes what left two steps ago. noise(k): value of a noise source in this step.
    template <class Noise> JOSAIC_KERNEL void turn(int from, int to, const Noise& noise) {
        alignas(32) double in[4];
        for (int q = from; q < to; ++q) {
            const size_t first = 4 * static_cast<size_t>(q), last = std::min(waves.size(), first + 4);
            in[0] = in[1] = in[2] = in[3] = 0;
            for (size_t c = first; c < last; ++c) {
                Lane& l = lanes[c];
                double x = sent.get()[c];
                if (!l.waiting.empty()) {
                    std::swap(x, l.waiting[l.at]);
                    if (++l.at == l.waiting.size()) { l.at = 0; }
                }
                in[c - first] = x;
            }
            V sum = pass(data.get() + filters[q].at, filters[q].sections, load(in));
            if (noiseFilters[q].sections >= 0) {
                in[0] = in[1] = in[2] = in[3] = 0;
                for (size_t c = first; c < last; ++c) { if (waves[c].noise >= 0) { in[c - first] = waves[c].loud * noise(waves[c].noise); } }
                sum = plus(sum, pass(data.get() + noiseFilters[q].at, noiseFilters[q].sections, load(in)));
            }
            store(heard.get() + first, sum);
        }
    }
};

} // namespace josaic::engine::domains
#endif // JOSAIC_DOMAIN_ENGINE
#endif // JOSAIC_DOMAIN_LOSSES_HPP
