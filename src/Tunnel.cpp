// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "Tunnel.hpp"

#include "Constants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <mutex>
#include <tuple>

namespace josaic::engine {
namespace {

using complex = std::complex<double>;
constexpr double PI = Constants::PI;

// ---- BCS amplitudes

// Double-exponential quadrature. The integrands have inverse square roots at the ends and, close to the gap or to zero
// voltage, another one just outside, so the distance to each end is kept separately.
struct Between { double fromStart, toEnd, weight; };  // on (0, 1)
struct Beyond { double distance, weight; };           // on (0, infinity)
const std::vector<Between>& between_nodes() {
    static const auto nodes = [] {
        std::vector<Between> v;
        constexpr int n = 60;
        constexpr double widest = 4.3, h = widest / n;
        for (int k = -n; k <= n; ++k) {
            const double t = k * h, q = std::exp(-PI * std::sinh(t)), a = 1 / (1 + q), b = q / (1 + q);
            v.push_back({a, b, h * PI * std::cosh(t) * a * b});
        }
        return v;
    }();
    return nodes;
}
const std::vector<Beyond>& beyond_nodes() {
    static const auto nodes = [] {
        std::vector<Beyond> v;
        constexpr int n = 110;
        constexpr double from = -4.3, h = 7.5 / n;
        for (int k = 0; k <= n; ++k) {
            const double t = from + k * h, s = std::exp(PI / 2 * std::sinh(t));
            v.push_back({s, h * PI / 2 * std::cosh(t) * s});
        }
        return v;
    }();
    return nodes;
}

double bounded(double alpha) { return std::min(alpha, 500.0); } // beyond that nothing changes any more

} // namespace

// A. I. Larkin and Yu. N. Ovchinnikov, Sov. Phys. JETP 24, 1035 (1967), with the corrected sign conventions of
// D. R. Gulevich, V. P. Koshelets and F. V. Kusmartsev, Phys. Rev. B 96, 024515 (2017), appendix, for equal gaps.
// Energies are in units of e Vg, so each gap is 1/2.
TunnelAmplitudes bcs_amplitudes(double x, double alpha) {
    alpha = bounded(alpha);
    double pairRe = 0, pairIm = 0, singleRe = 0, singleIm = 0;
    const double length = std::min(x, 1.0), start = std::max(0.5, x - 0.5);
    for (const auto& p : between_nodes()) {
        const double d = p.fromStart * length, e = start + d;
        const double root = std::sqrt((d + (start - 0.5)) * (e + 0.5) * (d + std::max(1 - x, 0.0)) * (p.toEnd * length));
        const double f = std::tanh(alpha * e) * p.weight * length / root;
        pairRe += 0.25 * f;
        singleRe -= f * e * (e - x);
    }
    for (const auto& p : beyond_nodes()) { // thermally excited quasiparticles
        const double s = p.distance, e = 0.5 + s, low = std::exp(-2 * alpha * e), high = std::exp(-2 * alpha * (e + x));
        const double f = 2 * (low - high) / ((1 + low) * (1 + high)) * p.weight / std::sqrt(s * (s + 1) * (s + x) * (s + x + 1));
        pairIm += 0.25 * f;
        singleIm += f * e * (e + x);
    }
    if (x > 1) { // broken pairs
        const double above = x - 1;
        for (const auto& p : between_nodes()) {
            const double a = p.fromStart * above, b = p.toEnd * above, u = 0.5 + a, v = 0.5 + b;
            const double f = (std::tanh(alpha * u) + std::tanh(alpha * v)) * p.weight * above / std::sqrt(a * (1 + a) * b * (1 + b));
            pairIm -= 0.125 * f;
            singleIm += 0.5 * f * u * v;
        }
    }
    return {{pairRe, pairIm}, {singleRe, singleIm}};
}

// A. B. Zorin, I. O. Kulik, K. K. Likharev and J. R. Schrieffer, Sov. J. Low Temp. Phys. 5, 537 (1979), as given in the
// appendix of Gulevich and others: each logarithm and each step gets a finite width.
TunnelAmplitudes smoothed_amplitudes(double x, double alpha, double smoothing) {
    if (std::abs(x - 1) < 1e-9) { x = 1 - 1e-9; } // both singularities are infinite right at the gap, only their sum is not
    auto r = bcs_amplitudes(x, alpha);
    alpha = bounded(alpha);
    const double below = 1 - x, above = 1 + x, w = smoothing * smoothing, critical = PI / 4 * std::tanh(alpha / 2);
    const double logarithm = std::log((below * below + w) / (below * below) * (above * above) / (above * above + w));
    const double thermal = alpha * std::exp(-alpha) / (2 * std::pow(1 + std::exp(-alpha), 2)) * std::log1p(w / (x * x));
    const double step = 2 / PI * (std::atan(below / smoothing) + std::atan(above / smoothing)) - (below > 0 ? 1 : -1) - 1;
    const complex both(-x * critical / (2 * PI) * logarithm, -x * thermal), edge(0, x * critical / 2 * step);
    r.pair += both + edge;
    r.quasiparticle += both - edge;
    return r;
}

namespace {

// ---- fit

// For given poles the best factors follow from linear least squares; only the poles are searched for (variable
// projection, G. H. Golub and V. Pereyra, SIAM J. Numer. Anal. 10, 413 (1973)), by Levenberg-Marquardt steps.
class Fitter {
    static constexpr double floor_ = 0.2;            // errors are relative to the amplitude, or to this if it is smaller
    static constexpr double anchor_ = 1e4;           // weight of the critical current, which the fit has to meet
    const int nc, nr, unknowns;
    double alpha, smoothing, critical;
    std::vector<double> x;
    std::vector<complex> goal[2];
    std::vector<std::array<double, 2>> weight[2];

    // Points at growing distances from an origin, on the side that the sign gives.
    void spread(double from, double end, int n, double origin, double sign) {
        for (int k = 0; k < n; ++k) { x.push_back(origin + sign * from * std::pow(end / from, k / (n - 1.0))); }
    }
    complex pole(const std::vector<double>& v, int k) const { return {-std::exp(v[k]), v[nc + k]}; }
    double realPole(const std::vector<double>& v, int k) const { return -std::exp(v[2 * nc + k]); }

    // Least squares by Householder reflections. a: by columns, one row per equation; b: right-hand side, then residual.
    static void least_squares(std::vector<double>& a, int rows, int columns, std::vector<double>& b, std::vector<double>* solution) {
        std::vector<double> diagonal(columns);
        for (int c = 0; c < columns; ++c) {
            double* u = a.data() + static_cast<size_t>(c) * rows;
            double norm = 0;
            for (int r = c; r < rows; ++r) { norm += u[r] * u[r]; }
            norm = std::sqrt(norm);
            if (u[c] > 0) { norm = -norm; }
            diagonal[c] = norm;
            if (norm == 0) { continue; }
            u[c] -= norm;
            const double scale = -1 / (norm * u[c]);
            const auto reflect = [&](double* y) {
                double s = 0;
                for (int r = c; r < rows; ++r) { s += u[r] * y[r]; }
                s *= scale;
                for (int r = c; r < rows; ++r) { y[r] -= s * u[r]; }
            };
            for (int k = c + 1; k < columns; ++k) { reflect(a.data() + static_cast<size_t>(k) * rows); }
            reflect(b.data());
        }
        if (solution) {
            solution->assign(columns, 0.0);
            for (int c = columns; c-- > 0;) {
                double s = b[c];
                for (int k = c + 1; k < columns; ++k) { s -= a[static_cast<size_t>(k) * rows + c] * (*solution)[k]; }
                (*solution)[c] = diagonal[c] == 0 ? 0 : s / diagonal[c];
            }
        }
        std::fill_n(b.begin(), columns, 0.0);
        for (int c = columns; c-- > 0;) {
            const double* u = a.data() + static_cast<size_t>(c) * rows;
            if (diagonal[c] == 0) { continue; }
            double s = 0;
            for (int r = c; r < rows; ++r) { s += u[r] * b[r]; }
            s *= -1 / (diagonal[c] * u[c]);
            for (int r = c; r < rows; ++r) { b[r] -= s * u[r]; }
        }
    }

  public:
    Fitter(double a, double s, int terms) : nc(terms / 2 + 1), nr(terms - nc), unknowns(2 * nc + nr), alpha(a), smoothing(s), critical(PI / 4 * std::tanh(bounded(a) / 2)) {
        spread(s / 10, 0.45, 40, 0, 1);
        spread(s / 20, 0.5, 50, 1, -1);
        spread(s / 20, 1, 55, 1, 1);
        spread(2.08, 30, 34, 0, 1);
        for (const double q : x) {
            const auto t = smoothed_amplitudes(q, a, s);
            goal[0].push_back(t.pair);
            goal[1].push_back(std::conj(t.quasiparticle) + complex(0, q));
            const double tail = q > 2 ? 0.35 * std::sqrt(2 / q) : 1;
            const auto weigh = [&](complex z) { return std::array<double, 2>{tail / std::max(floor_, std::fabs(z.real())), tail / std::max(floor_, std::fabs(z.imag()))}; };
            weight[0].push_back(weigh(t.pair));
            weight[1].push_back(weigh(t.quasiparticle));
        }
    }

    std::vector<double> start() const {
        std::vector<double> v(2 * nc + nr);
        for (int k = 0; k < nc; ++k) {
            const double width = 1.5 * smoothing * std::pow(0.5 / (1.5 * smoothing), k / (nc - 1.0));
            v[k] = std::log(width);
            v[nc + k] = width < 0.3 ? 1 : 0.9;
        }
        for (int k = 0; k < nr; ++k) { v[2 * nc + k] = std::log(0.09 * std::pow(10 / 0.09, k / std::max(nr - 1.0, 1.0))); }
        return v;
    }

    // Weighted errors at the best factors for these poles; the factors as well, if asked for.
    std::vector<double> residual(const std::vector<double>& v, std::vector<double>* factors = nullptr) const {
        const int points = static_cast<int>(x.size()), rows = 2 * points + 1;
        std::vector<double> basis(static_cast<size_t>(rows) * unknowns), all;
        for (int k = 0; k < nc; ++k) {
            const complex p = pole(v, k);
            for (int r = 0; r < points; ++r) {
                const complex g = 0.5 / (complex(0, x[r]) - p), h = 0.5 / (complex(0, x[r]) - std::conj(p)), even = g + h, odd = complex(0, 1) * (g - h);
                basis[static_cast<size_t>(k) * rows + r] = even.real();
                basis[static_cast<size_t>(k) * rows + points + r] = even.imag();
                basis[static_cast<size_t>(nc + k) * rows + r] = odd.real();
                basis[static_cast<size_t>(nc + k) * rows + points + r] = odd.imag();
            }
            basis[static_cast<size_t>(k) * rows + rows - 1] = (-1.0 / p).real();
            basis[static_cast<size_t>(nc + k) * rows + rows - 1] = (1.0 / p).imag();
        }
        for (int k = 0; k < nr; ++k) {
            const double p = realPole(v, k);
            for (int r = 0; r < points; ++r) {
                const complex g = 1.0 / complex(-p, x[r]);
                basis[static_cast<size_t>(2 * nc + k) * rows + r] = g.real();
                basis[static_cast<size_t>(2 * nc + k) * rows + points + r] = g.imag();
            }
            basis[static_cast<size_t>(2 * nc + k) * rows + rows - 1] = -1 / p;
        }
        if (factors) { factors->clear(); }
        for (const int which : {0, 1}) {
            std::vector<double> a = basis, b(rows), scale(unknowns), solution;
            for (int r = 0; r < points; ++r) {
                const auto& w = weight[which][r];
                b[r] = goal[which][r].real() * w[0];
                b[points + r] = goal[which][r].imag() * w[1];
                for (int c = 0; c < unknowns; ++c) { a[static_cast<size_t>(c) * rows + r] *= w[0]; a[static_cast<size_t>(c) * rows + points + r] *= w[1]; }
            }
            b[rows - 1] = which ? 0 : anchor_ * critical;
            for (int c = 0; c < unknowns; ++c) { a[static_cast<size_t>(c) * rows + rows - 1] *= which ? 0 : anchor_; }
            for (int c = 0; c < unknowns; ++c) {
                double* u = a.data() + static_cast<size_t>(c) * rows;
                double s = 0;
                for (int r = 0; r < rows; ++r) { s += u[r] * u[r]; }
                scale[c] = 1 / std::sqrt(s);
                for (int r = 0; r < rows; ++r) { u[r] *= scale[c]; }
            }
            least_squares(a, rows, unknowns, b, factors ? &solution : nullptr);
            if (factors) { for (int c = 0; c < unknowns; ++c) { factors->push_back(solution[c] * scale[c]); } }
            all.insert(all.end(), b.begin(), b.end());
        }
        return all;
    }

    TunnelFit run() const {
        const auto square = [](const std::vector<double>& r) { double s = 0; for (const double y : r) { s += y * y; } return s; };
        auto v = start();
        auto r = residual(v);
        double size = square(r), damping = 1e-2;
        const int n = static_cast<int>(v.size());
        for (int round = 0; round < 60; ++round) {
            std::vector<std::vector<double>> slope(n);
            for (int k = 0; k < n; ++k) {
                constexpr double h = 1e-6;
                auto u = v;
                u[k] += h;
                slope[k] = residual(u);
                for (size_t q = 0; q < r.size(); ++q) { slope[k][q] = (slope[k][q] - r[q]) / h; }
            }
            bool better = false;
            double gain = 0;
            for (int attempt = 0; attempt < 12 && !better; ++attempt) {
                // The damped step solves a least-squares problem with one more equation per unknown.
                const int m = static_cast<int>(r.size()), rows = m + n;
                std::vector<double> a(static_cast<size_t>(rows) * n, 0.0), b(rows, 0.0), change;
                for (int k = 0; k < n; ++k) {
                    double s = 1e-12;
                    for (int q = 0; q < m; ++q) { const double y = slope[k][q]; a[static_cast<size_t>(k) * rows + q] = y; s += y * y; }
                    a[static_cast<size_t>(k) * rows + m + k] = std::sqrt(damping * s);
                }
                for (int q = 0; q < m; ++q) { b[q] = -r[q]; }
                least_squares(a, rows, n, b, &change);
                auto u = v;
                for (int k = 0; k < n; ++k) { u[k] += std::clamp(change[k], -0.5, 0.5); }
                auto next = residual(u);
                const double now = square(next);
                if (now < size) { gain = 1 - now / size; v = std::move(u); r = std::move(next); size = now; damping = std::max(damping / 5, 1e-9); better = true; }
                else { damping *= 4; }
            }
            if (!better || gain < 1e-4) { break; }
        }
        std::vector<double> f;
        r = residual(v, &f);
        TunnelFit fit;
        const double* q = f.data() + unknowns; // the factors of the quasiparticle kernel come second
        for (int k = 0; k < nc; ++k) { fit.complex.push_back({pole(v, k), {f[k], f[nc + k]}, {q[k], q[nc + k]}}); }
        for (int k = 0; k < nr; ++k) { fit.real.push_back({realPole(v, k), f[2 * nc + k], q[2 * nc + k]}); }
        fit.critical = critical;
        constexpr double small = 1e-3;
        fit.leakage = smoothed_amplitudes(small, alpha, smoothing).quasiparticle.imag() / small;
        constexpr double usual = 0.8; // where the subgap resistance of a junction is read off
        fit.subgap = smoothed_amplitudes(usual, alpha, smoothing).quasiparticle.imag() / usual;
        fit.error = std::sqrt(size / static_cast<double>(r.size()));
        for (const double y : x) { if (y <= 2) { fit.passive = fit.passive && fit.at(y).quasiparticle.imag() > 0; } }
        return fit;
    }
};

} // namespace

TunnelAmplitudes TunnelFit::at(double x) const {
    TunnelAmplitudes r{};
    const std::complex<double> s(0, x);
    const auto add = [&](const Term& t) {
        r.pair += 0.5 * (t.pair / (s - t.pole) + std::conj(t.pair) / (s - std::conj(t.pole)));
        r.quasiparticle += 0.5 * (t.quasiparticle / (s - t.pole) + std::conj(t.quasiparticle) / (s - std::conj(t.pole)));
    };
    for (const auto& t : complex) { add(t); }
    for (const auto& t : real) { add(t); }
    r.quasiparticle = std::conj(r.quasiparticle) + s;
    return r;
}

std::shared_ptr<const TunnelFit> tunnel_fit(double alpha, double smoothing, int terms) {
    static std::mutex guard;
    static std::map<std::tuple<double, double, int>, std::shared_ptr<const TunnelFit>> known;
    const std::lock_guard<std::mutex> lock(guard);
    auto& fit = known[{alpha, smoothing, terms}];
    if (!fit) { fit = std::make_shared<const TunnelFit>(Fitter(alpha, smoothing, terms).run()); }
    return fit;
}

std::shared_ptr<const TunnelTable> tunnel_table(const std::shared_ptr<const TunnelFit>& fit, double normal, double step) {
    static std::mutex guard;
    static std::map<std::tuple<const TunnelFit*, double, double>, std::shared_ptr<const TunnelTable>> known;
    const std::lock_guard<std::mutex> lock(guard);
    if (known.size() > 256) { known.clear(); } // sweeps
    auto& entry = known[{fit.get(), normal, step}];
    if (entry) { return entry; }
    TunnelTable t;
    const auto term = [&](const TunnelFit::Term& f) {
        const complex a = f.pair / fit->critical, b = normal * f.quasiparticle, q = f.pole * step, decay = std::exp(q);
        // Between the steps, cos(theta) and sin(theta) are parabolas through their last three values. The exponential
        // is integrated exactly; m0, m1, m2 are the integrals of exp(q y), y exp(q y) and y^2 exp(q y) over (0, 1).
        complex m0, m1, m2;
        if (std::abs(q) < 0.5) {
            complex power = 1; // q^k / k!
            for (int k = 0; k < 20; ++k) { m0 += power / (k + 1.0); m1 += power / (k + 2.0); m2 += power / (k + 3.0); power *= q / (k + 1.0); }
        } else { m0 = (decay - 1.0) / q; m1 = (decay - m0) / q; m2 = (decay - 2.0 * m1) / q; }
        const complex now = step * (m0 - 1.5 * m1 + 0.5 * m2), last = step * (2.0 * m1 - m2), before = step * 0.5 * (m2 - m1);
        const complex rest = before + decay * (last + decay * now), cosine = a + b, sine = a - b;
        t.steady += (cosine / -f.pole).real();
        t.cosine0 += (cosine * now).real();
        t.sine0 += (sine * now).real();
        t.cosine1 += (cosine * (last + decay * now)).real();
        t.sine1 += (sine * (last + decay * now)).real();
        return TunnelTable::Term{decay, cosine * rest, sine * rest};
    };
    for (const auto& f : fit->complex) { t.complex.push_back(term(f)); }
    for (const auto& f : fit->real) { t.real.push_back(term(f)); }
    entry = std::make_shared<const TunnelTable>(std::move(t));
    return entry;
}

void TunnelState::rest_at(const TunnelTable& table, double phase) {
    cosine1_ = cosine2_ = std::cos(phase / 2) - 1;
    sine1_ = sine2_ = std::sin(phase / 2);
    complexCosine_.clear(); complexSine_.clear(); realCosine_.clear(); realSine_.clear();
    for (const auto& t : table.complex) { complexCosine_.push_back(cosine1_ / (1.0 - t.decay)); complexSine_.push_back(sine1_ / (1.0 - t.decay)); }
    for (const auto& t : table.real) { realCosine_.push_back(cosine1_ / (1.0 - t.decay.real())); realSine_.push_back(sine1_ / (1.0 - t.decay.real())); }
}

double TunnelState::advance(const TunnelTable& table, double solved, double predicted) {
    if (complexCosine_.size() != table.complex.size()) { rest_at(table, 0.0); }
    cosine1_ = std::cos(solved / 2) - 1;
    sine1_ = std::sin(solved / 2);
    double c = table.steady, s = 0;
    for (size_t k = 0; k < table.complex.size(); ++k) {
        const auto& t = table.complex[k];
        complexCosine_[k] = t.decay * complexCosine_[k] + cosine2_;
        complexSine_[k] = t.decay * complexSine_[k] + sine2_;
        c += (t.cosine * complexCosine_[k]).real();
        s += (t.sine * complexSine_[k]).real();
    }
    for (size_t k = 0; k < table.real.size(); ++k) {
        const auto& t = table.real[k];
        realCosine_[k] = t.decay.real() * realCosine_[k] + cosine2_;
        realSine_[k] = t.decay.real() * realSine_[k] + sine2_;
        c += t.cosine.real() * realCosine_[k];
        s += t.sine.real() * realSine_[k];
    }
    c += table.cosine1 * cosine1_;
    s += table.sine1 * sine1_;
    cosine2_ = cosine1_;
    sine2_ = sine1_;
    const double cosine = std::cos(predicted / 2), sine = std::sin(predicted / 2);
    return sine * (c + table.cosine0 * (cosine - 1)) + cosine * (s + table.sine0 * sine);
}

} // namespace josaic::engine
