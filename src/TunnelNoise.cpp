// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

// Fluctuations of the tunnel current of a microscopic junction (LEVEL=3), see Tunnel.hpp and docs/tunnel_junctions.md.

#include "Constants.hpp"
#include "Tunnel.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <mutex>
#include <tuple>

using namespace josaic::engine;

namespace {

// Gives white numbers the spectrum of a conductance. The squared response of a filter of second-order stages is, with
// s = tan(pi * f * interval), a product of
//     [(w0^2 - s^2)^2 + (2 d0 w0 s)^2] / [(w1^2 - s^2)^2 + (2 d1 w1 s)^2].
// The logarithms of the frequencies w and dampings d follow from a Levenberg-Marquardt fit to the logarithm of the target.
class ConductanceFilter {
    static constexpr int stages = 5, unknowns = 4 * stages;
    using Numbers = std::vector<double>;
    Numbers s2, target, weight;
    double level = 0;

    // Frequencies and dampings, kept where a filter calculates well.
    static double number(double v, int k) { return std::exp(k % 2 ? std::clamp(v, -6.0, 8.0) : std::clamp(v, -12.0, 12.0)); }
    static double part(double w, double d, double square) { const double a = w * w - square; return a * a + 4 * d * d * w * w * square; }
    double residual(const Numbers& v, Numbers& r) {
        double e[unknowns], mean = 0, total = 0, sum = 0;
        for (int k = 0; k < unknowns; ++k) { e[k] = number(v[k], k); }
        r.resize(s2.size());
        for (size_t j = 0; j < s2.size(); ++j) {
            double y = 0;
            for (int k = 0; k < unknowns; k += 4) { y += std::log(part(e[k], e[k + 1], s2[j]) / part(e[k + 2], e[k + 3], s2[j])); }
            r[j] = y - target[j];
            mean += weight[j] * r[j];
            total += weight[j];
        }
        level = mean / total; // the gain takes care of a constant deviation
        for (size_t j = 0; j < r.size(); ++j) { r[j] = std::sqrt(weight[j]) * (r[j] - level); sum += r[j] * r[j]; }
        return sum;
    }
    // Solves (A + damping * diagonal) x = b for a positive matrix.
    static Numbers solve(Numbers a, Numbers b, double damping) {
        constexpr int n = unknowns;
        for (int i = 0; i < n; ++i) { a[i * n + i] += damping * (a[i * n + i] + 1e-9); }
        for (int k = 0; k < n; ++k) {
            for (int i = k + 1; i < n; ++i) {
                const double f = a[i * n + k] / a[k * n + k];
                for (int j = k; j < n; ++j) { a[i * n + j] -= f * a[k * n + j]; }
                b[i] -= f * b[k];
            }
        }
        for (int k = n; k-- > 0;) { for (int j = k + 1; j < n; ++j) { b[k] -= a[k * n + j] * b[j]; } b[k] /= a[k * n + k]; }
        return b;
    }

  public:
    // x: frequencies in units of the gap; interval in units of hbar / (e Vg)
    ConductanceFilter(const Numbers& x, const Numbers& conductance, double interval) {
        for (size_t j = 0; j < x.size(); ++j) {
            const double s = std::tan(x[j] * interval / 2), below = x[j ? j - 1 : 0], above = x[std::min(j + 1, x.size() - 1)];
            s2.push_back(s * s);
            target.push_back(std::log(conductance[j]));
            weight.push_back(std::max(std::log(above / below) / 2, 2e-3));
        }
    }
    std::vector<NoiseStage> run(double interval) {
        const double highest = Constants::PI / interval;
        Numbers v, r, trial;
        for (int k = 0; k < stages; ++k) {
            // Around the gap, or below the highest frequency if that comes first.
            static constexpr std::array<double, stages> around{0.97, 1.2, 0.55, 0.05, 3.0}, below{0.8, 0.5, 0.25, 0.1, 0.03};
            const double place = highest > 1.3 ? around[k] * std::tan(interval / 2) : std::tan(below[k] * highest * interval / 2), damping = 0.3 * k - 1.5;
            v.insert(v.end(), {std::log(0.95 * place), damping, std::log(1.05 * place), damping});
        }
        double size = residual(v, r), mu = 1e-2;
        for (int round = 0; round < 150; ++round) {
            std::vector<Numbers> slope(unknowns);
            for (int k = 0; k < unknowns; ++k) {
                Numbers near = v;
                near[k] += 1e-5;
                (void)residual(near, slope[k]);
                for (size_t j = 0; j < r.size(); ++j) { slope[k][j] = (slope[k][j] - r[j]) / 1e-5; }
            }
            Numbers a(unknowns * unknowns), b(unknowns);
            for (int i = 0; i < unknowns; ++i) {
                for (size_t j = 0; j < r.size(); ++j) { b[i] -= slope[i][j] * r[j]; }
                for (int k = 0; k < unknowns; ++k) { for (size_t j = 0; j < r.size(); ++j) { a[i * unknowns + k] += slope[i][j] * slope[k][j]; } }
            }
            bool better = false;
            double gain = 0;
            for (int attempt = 0; attempt < 12 && !better; ++attempt) {
                Numbers next = solve(a, b, mu);
                for (int k = 0; k < unknowns; ++k) { next[k] += v[k]; }
                const double now = residual(next, trial);
                better = now < size;
                if (better) { gain = (size - now) / size; size = now; v = next; r = trial; mu = std::max(mu / 6, 1e-9); } else { mu *= 4; }
            }
            if (!better || (gain < 1e-5 && round > 20)) { break; }
        }
        (void)residual(v, r);
        // s = (1 - 1/z) / (1 + 1/z) on the unit circle, times the imaginary unit
        std::vector<NoiseStage> result;
        double scale = std::exp(-level / 2);
        for (int k = 0; k < unknowns; k += 4) {
            double e[4];
            for (int j = 0; j < 4; ++j) { e[j] = number(v[k + j], j); }
            const auto [w0, d0, w1, d1] = std::array<double, 4>{e[0], e[1], e[2], e[3]};
            const double first = 1 + 2 * d1 * w1 + w1 * w1, g = scale / first;
            NoiseStage stage{g * (1 + 2 * d0 * w0 + w0 * w0), -g * 2 * (w0 * w0 - 1), -2 * (w1 * w1 - 1) / first};
            stage.zero2 = -g * (1 - 2 * d0 * w0 + w0 * w0);
            stage.pole2 = -(1 - 2 * d1 * w1 + w1 * w1) / first;
            result.push_back(stage);
            scale = 1;
        }
        return result;
    }
};

} // namespace

std::shared_ptr<const TunnelNoise> josaic::engine::tunnel_noise(const TunnelFluctuations& f, double interval) {
    static std::mutex guard;
    static std::map<std::tuple<double, double, double, double, double, double>, std::shared_ptr<const TunnelNoise>> known;
    const std::lock_guard<std::mutex> lock(guard);
    if (known.size() > 256) { known.clear(); } // sweeps
    auto& entry = known[{f.alpha, f.smoothing, f.pair, f.leak, f.reference, interval}];
    if (entry) { return entry; }
    const double highest = 0.999 * Constants::PI / interval;
    std::vector<double> x;
    const auto add = [&](double y) { if (y > 0 && y < highest) { x.push_back(y); } };
    const double lowest = std::min(3e-3, highest / 100);
    for (int k = 0; k < 110; ++k) { add(lowest * std::pow(highest / lowest, k / 109.0)); }
    for (int k = -30; k <= 30; ++k) { add(1 + 0.15 * std::pow(k / 30.0, 3)); } // the edge of the gap
    for (const double y : {0.5, 0.7, 0.8, 0.9, 1.3, 1.6, 2.0}) { add(y); }
    std::sort(x.begin(), x.end());
    x.erase(std::unique(x.begin(), x.end(), [](double a, double b) { return b - a < 1e-6; }), x.end());
    const double pair = std::min(f.pair, 1.0);
    std::vector<double> cosine, sine;
    for (const double y : x) {
        const auto a = smoothed_amplitudes(y, f.alpha, f.smoothing);
        // More critical current than the theory gives would make the smaller of the two negative.
        const auto conductance = [&](double factor) { return std::max(f.leak + (a.quasiparticle.imag() + factor * a.pair.imag()) / y, 1e-4) / f.reference; };
        cosine.push_back(conductance(pair));
        sine.push_back(conductance(-pair));
    }
    entry = std::make_shared<const TunnelNoise>(TunnelNoise{ConductanceFilter(x, cosine, interval).run(interval), ConductanceFilter(x, sine, interval).run(interval)});
    return entry;
}

std::shared_ptr<const NoiseCurve> josaic::engine::noise_curve(const TunnelFluctuations& f) {
    static std::mutex guard;
    static std::map<std::tuple<double, double, double, double, double>, std::shared_ptr<const NoiseCurve>> known;
    const std::lock_guard<std::mutex> lock(guard);
    if (known.size() > 256) { known.clear(); }
    auto& entry = known[{f.alpha, f.smoothing, f.leak, f.reference, f.rest}];
    if (entry) { return entry; }
    NoiseCurve c;
    for (int k = 0; k <= NoiseCurve::points; ++k) {
        const double y = std::max({k / NoiseCurve::perGap, f.rest, 1e-3}); // at rest that of TunnelFit::leakage
        c.factor[static_cast<size_t>(k)] = (f.leak + smoothed_amplitudes(y, f.alpha, f.smoothing).quasiparticle.imag() / y) / f.reference;
    }
    entry = std::make_shared<const NoiseCurve>(c);
    return entry;
}
