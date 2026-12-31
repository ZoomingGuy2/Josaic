// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "LineLoss.hpp"

#include "Constants.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <mutex>
#include <utility>

namespace josaic::engine {
namespace {

using complex = std::complex<double>;
constexpr double pi = 3.14159265358979323846, vacuum = 4e-7 * pi, planck = 6.62607015e-34;
constexpr double lowest = 1e7, highest = 1e15, reference = 1e10; // Hz; at the last one the insulator has its nominal permittivity
constexpr int terms = 60;

// ---- Chebyshev series on [-1, 1]
double node(int k) { return std::cos(pi * (k + 0.5) / terms); }
std::vector<double> series(const std::vector<double>& values) {
    std::vector<double> c(terms);
    for (int j = 0; j < terms; ++j) {
        for (int k = 0; k < terms; ++k) { c[j] += values[k] * std::cos(pi * j * (k + 0.5) / terms); }
        c[j] *= (j ? 2.0 : 1.0) / terms;
    }
    return c;
}
double sum_series(const std::vector<double>& c, double t) {
    double a = 0, b = 0;
    for (int j = terms; j-- > 1;) { const double next = 2 * t * a - b + c[j]; b = a; a = next; }
    return t * a - b + c[0];
}
// Both sides of the gap are smooth in the square root of the distance from it.
double stretched(double t) { return 1 - (1 - t) * (1 - t) / 4; }
double squeezed(double x) { return 1 - 2 * std::sqrt(std::max(0.0, 1 - x)); }

// ---- linear least squares: columns of A, m rows. Householder; A and b are overwritten.
std::vector<double> least_squares(std::vector<double>& A, std::vector<double>& b, size_t m, size_t n) {
    std::vector<double> scale(n), diagonal(n), x(n);
    for (size_t j = 0; j < n; ++j) {
        double sum = 0;
        for (size_t i = 0; i < m; ++i) { sum += A[j * m + i] * A[j * m + i]; }
        scale[j] = sum > 0 ? 1 / std::sqrt(sum) : 0;
        for (size_t i = 0; i < m; ++i) { A[j * m + i] *= scale[j]; }
    }
    for (size_t j = 0; j < n; ++j) {
        double* v = &A[j * m];
        double norm = 0;
        for (size_t i = j; i < m; ++i) { norm += v[i] * v[i]; }
        norm = std::sqrt(norm);
        if (norm < 1e-13) { diagonal[j] = 0; continue; } // depends on the columns before
        if (v[j] > 0) { norm = -norm; }
        diagonal[j] = norm;
        v[j] -= norm;
        double square = 0;
        for (size_t i = j; i < m; ++i) { square += v[i] * v[i]; }
        const auto reflect = [&](double* y) {
            double dot = 0;
            for (size_t i = j; i < m; ++i) { dot += v[i] * y[i]; }
            dot *= 2 / square;
            for (size_t i = j; i < m; ++i) { y[i] -= dot * v[i]; }
        };
        for (size_t k = j + 1; k < n; ++k) { reflect(&A[k * m]); }
        reflect(b.data());
    }
    for (size_t j = n; j-- > 0;) {
        if (diagonal[j] == 0) { continue; }
        double sum = b[j];
        for (size_t k = j + 1; k < n; ++k) { sum -= A[k * m + j] * x[k]; }
        x[j] = sum / diagonal[j];
    }
    for (size_t j = 0; j < n; ++j) { x[j] *= scale[j]; }
    return x;
}

// ---- vector fitting (Gustavsen and Semlyen 1999) of H(s) with a given value at s = 0
struct Samples { std::vector<double> f, weight; std::vector<complex> s, H; double start = 1; }; // start: H(0)

// The functions of each pole at s: one for a real pole, two for a pair. minus: what they are at s = 0.
void functions(const std::vector<complex>& poles, complex s, std::vector<complex>& out) {
    out.clear();
    for (const auto p : poles) {
        if (p.imag() == 0) { out.push_back(1.0 / (s - p)); continue; }
        const complex a = 1.0 / (s - p), b = 1.0 / (s - std::conj(p));
        out.push_back(a + b);
        out.push_back(complex(0, 1) * (a - b));
    }
}
size_t order(const std::vector<complex>& poles) { size_t n = 0; for (const auto p : poles) { n += p.imag() == 0 ? 1 : 2; } return n; }

// Weights of these functions, with `poles` as they are. moving: also those of the function whose zeros are better poles.
std::vector<double> solve_weights(const Samples& d, const std::vector<complex>& poles, bool moving) {
    const size_t n = order(poles), m = d.s.size(), columns = moving ? 2 * n : n;
    std::vector<double> A(2 * m * columns), b(2 * m);
    std::vector<complex> at, zero;
    functions(poles, 0, zero);
    for (size_t i = 0; i < m; ++i) {
        functions(poles, d.s[i], at);
        const auto put = [&](size_t column, complex value) { A[column * 2 * m + 2 * i] = d.weight[i] * value.real(); A[column * 2 * m + 2 * i + 1] = d.weight[i] * value.imag(); };
        for (size_t j = 0; j < n; ++j) {
            const complex value = at[j] - zero[j];
            put(j, value);
            if (moving) { put(n + j, -value * d.H[i]); }
        }
        const complex rest = d.weight[i] * (d.H[i] - d.start);
        b[2 * i] = rest.real(); b[2 * i + 1] = rest.imag();
    }
    return least_squares(A, b, 2 * m, columns);
}

// 1 + sum of weight (1 / (s - pole) - 1 / -pole), with the conjugate poles written out.
struct Rational {
    std::vector<complex> poles, weight;
    double constant = 1;

    Rational(const std::vector<complex>& half, const double* c) {
        for (const auto p : half) {
            if (p.imag() == 0) { poles.push_back(p); weight.push_back(*c++); }
            else { poles.push_back(p); poles.push_back(std::conj(p)); weight.push_back({c[0], c[1]}); weight.push_back({c[0], -c[1]}); c += 2; }
        }
        for (size_t k = 0; k < poles.size(); ++k) { constant += (weight[k] / poles[k]).real(); }
    }
    // The step from the k-th estimate towards a zero, by the method of Aberth.
    complex step(const std::vector<complex>& z, size_t k) const {
        const auto apart = [&](complex other) { const complex r = z[k] - other; return r == 0.0 ? complex(1e-14 * (1 + std::abs(other))) : r; };
        complex value = constant, slope = 0, sum = 0;
        for (size_t j = 0; j < z.size(); ++j) {
            const complex r = apart(poles[j]);
            value += weight[j] / r;
            slope -= weight[j] / (r * r);
            sum += 1.0 / r;
            if (j != k) { sum -= 1.0 / apart(z[j]); }
        }
        return value / (slope + value * sum);
    }
};
// One of each conjugate pair, moved to the left where needed. Empty if the zeros don't pair up.
std::vector<complex> stable_half(const std::vector<complex>& z) {
    std::vector<complex> kept;
    size_t count = 0;
    for (const auto x : z) {
        if (std::fabs(x.imag()) < 1e-8 * std::abs(x)) { kept.push_back(x.real()); ++count; }
        else if (x.imag() > 0) { kept.push_back(x); count += 2; }
    }
    if (count != z.size()) { return {}; }
    for (auto& x : kept) { x = {std::min(-std::fabs(x.real()), -1e-7), x.imag()}; }
    std::sort(kept.begin(), kept.end(), [](complex a, complex b) { return std::pair(a.imag(), a.real()) < std::pair(b.imag(), b.real()); });
    return kept;
}
// Zeros of 1 + sum of c (functions(s) - functions(0)). Empty if the search does not converge.
std::vector<complex> zeros_of(const std::vector<complex>& half, const double* c) {
    const Rational f(half, c);
    const size_t n = f.poles.size();
    if (std::fabs(f.constant) < 1e-10) { return {}; }
    std::vector<complex> z(n);
    for (size_t k = 0; k < n; ++k) { z[k] = f.poles[k] * complex(1.02, 0.013 * static_cast<double>(k % 3 + 1)) + f.weight[k] * -1e-3 / f.constant; }
    std::vector<char> done(n, 0);
    for (int round = 0; round < 200; ++round) {
        bool all_done = true;
        for (size_t k = 0; k < n; ++k) {
            if (done[k]) { continue; }
            const complex step = f.step(z, k);
            if (!std::isfinite(step.real()) || !std::isfinite(step.imag())) { return {}; }
            z[k] -= step;
            if (std::abs(step) < 1e-11 * std::abs(z[k])) { done[k] = 1; } else { all_done = false; }
        }
        if (all_done) { return stable_half(z); }
    }
    return {};
}

LineFit with_poles(const Samples& d, const std::vector<complex>& poles) {
    LineFit fit;
    fit.poles = poles;
    fit.direct = d.start;
    const auto c = solve_weights(d, poles, false);
    size_t j = 0;
    for (const auto p : poles) {
        if (p.imag() == 0) { fit.residues.push_back(c[j]); fit.direct += c[j] / p.real(); ++j; }
        else { const complex r(c[j], c[j + 1]); fit.residues.push_back(r); fit.direct += 2 * (r / p).real(); j += 2; }
    }
    for (size_t i = 0; i < d.s.size(); ++i) { fit.error = std::max(fit.error, d.weight[i] * std::abs(fit(d.f[i]) - d.H[i])); }
    if (!std::isfinite(fit.error)) { fit.error = std::numeric_limits<double>::infinity(); }
    return fit;
}
LineFit vector_fit(const Samples& d, std::vector<complex> poles, int rounds) {
    for (int k = 0; k < rounds; ++k) {
        const auto c = solve_weights(d, poles, true);
        auto better = zeros_of(poles, c.data() + order(poles));
        if (better.empty()) { break; }
        poles = std::move(better);
    }
    return with_poles(d, poles);
}

// How much the fit amplifies where it should not. It is a rational function, so a fine grid shows it.
double excess(const LineFit& fit, double& narrowest) { // narrowest: largest pole (1/ps) of a first-order lowpass that takes the excess away
    double most = std::max(0.0, std::fabs(fit.direct) - 1);
    narrowest = std::numeric_limits<double>::infinity();
    const auto look = [&](double f) {
        const double over = std::norm(fit(f)) - 1;
        if (over > 1e-15) { most = std::max(most, over); narrowest = std::min(narrowest, 2 * pi * f * 1e-12 / std::sqrt(over)); }
    };
    for (int k = 0; k <= 1200; ++k) { look(1e6 * std::pow(10.0, k / 1200.0 * 8.5)); }
    for (const auto p : fit.poles) { if (p.imag() != 0) { for (int k = -4; k <= 4; ++k) { look(std::fabs(p.imag() + 0.5 * k * p.real()) / (2 * pi) * 1e12); } } }
    return most;
}
// fit * 1 / (1 - s / p), p < 0. The delay takes back the -1/p that this adds.
void add_lowpass(LineFit& fit, double p) {
    const double value = [&] { complex sum = fit.direct; for (size_t k = 0; k < fit.poles.size(); ++k) { sum += fit.residues[k] / (p - fit.poles[k]); if (fit.poles[k].imag() != 0) { sum += std::conj(fit.residues[k]) / (p - std::conj(fit.poles[k])); } } return sum.real(); }();
    for (size_t k = 0; k < fit.poles.size(); ++k) { fit.residues[k] *= -p / (fit.poles[k] - p); }
    fit.poles.push_back(p);
    fit.residues.push_back(-p * value);
    fit.direct = 0;
    fit.delay += 1 / p;
}

// Where to compare the fit with the theory, for a line that passes on frequencies up to `top`.
std::vector<double> frequencies(double gap, double top) {
    std::vector<double> f;
    const auto spread = [&](double from, double to, int n) { for (int k = 0; k < n; ++k) { f.push_back(from + (to - from) * k / (n - 1)); } };
    const auto rise = [&](double from, double to, int n) { for (int k = 0; k < n; ++k) { f.push_back(from * std::pow(to / from, k / (n - 1.0))); } };
    rise(1e-4 * top, 0.05 * top, 28);
    spread(0.06 * top, 1.1 * top, 90);
    if (gap < 1.4 * top) { spread(0.94 * gap, 1.06 * gap, 25); }
    rise(1.15 * top, std::max(4 * top, 2.5e12), 30);
    std::sort(f.begin(), f.end());
    return f;
}
constexpr double tolerance = 3e-3;
constexpr int mostTerms = 40;

struct Prepared { // for lines with delays of about the same length
    std::vector<complex> poles;
    double ahead = 0; // share of the delay that belongs to the filter
};

} // namespace

complex mattis_bardeen(double x, double t) {
    const auto occupied = [t](double e) { return t > 0 ? 1 / (std::exp(std::min(e / t, 700.0)) + 1) : 0.0; };
    const auto pairs = [x](double e) { return e * (e + x) + 1; };
    double sigma1 = 0, sigma2 = 0;
    // Electrons that are already above the gap: E = 1 + x sinh(v)^2 removes both square roots.
    if (t > 0) {
        const double end = std::asinh(std::sqrt((40 * t + 1) / x)), root = std::sqrt(x);
        constexpr int n = 400;
        for (int k = 0; k < n; ++k) {
            const double s = root * std::sinh((k + 0.5) * end / n), e = 1 + s * s;
            sigma1 += occupied(e) * (1 - occupied(e + x)) * pairs(e) / std::sqrt((s * s + 2) * (s * s + x + 2));
        }
        sigma1 *= -std::expm1(-x / t) * 2 / x * 2 * end / n;
    }
    // Pairs that a photon breaks: E = -x/2 + (x/2 - 1) cos(v).
    if (x > 2) {
        constexpr int n = 200;
        double sum = 0;
        for (int k = 0; k < n; ++k) {
            const double e = -x / 2 + (x / 2 - 1) * std::cos((k + 0.5) * pi / n), c = e + x / 2;
            sum += (1 - 2 * occupied(e + x)) * std::fabs(pairs(e)) / std::sqrt((1 + x / 2 - c) * (1 + x / 2 + c));
        }
        sigma1 += sum * pi / n / x;
    }
    // The supercurrent: E between max(1 - x, -1) and 1, as middle + half sin(v).
    const double low = std::max(1 - x, -1.0), middle = (1 + low) / 2, half = (1 - low) / 2;
    const int n = 1000;
    for (int k = 0; k < n; ++k) {
        const double e = middle + half * std::sin(pi * ((k + 0.5) / n - 0.5));
        sigma2 += (1 - 2 * occupied(e + x)) * pairs(e) / (x <= 2 ? std::sqrt((1 + e) * (e + x + 1)) : std::sqrt((e + x) * (e + x) - 1));
    }
    return {sigma1, -sigma2 * pi / n / x};
}

LinePropagation::LinePropagation(const LineModel& m) : gap_(m.gapVoltage * Constants::EV / planck), share_(m.kinetic_share()), lossTangent_(m.lossTangent), thickness_(m.thickness) {
    const double temperature = Constants::BOLTZMANN * m.temperature / (m.gapVoltage * Constants::EV / 2);
    std::vector<double> value[2][2];
    const auto photon = [&](double f) { return 2 * f / gap_; };
    for (int k = 0; k < terms; ++k) {
        const double x = stretched(node(k));
        for (const int side : {0, 1}) {
            const double f = side ? std::min(gap_ / x, highest) : lowest * std::pow(gap_ / lowest, x);
            const complex s = mattis_bardeen(photon(f), temperature);
            value[side][0].push_back(s.real());
            value[side][1].push_back(-s.imag() * f / gap_);
        }
    }
    for (const int part : {0, 1}) { below_[part] = series(value[0][part]); above_[part] = series(value[1][part]); }
    // The normal conductivity that goes with the penetration depth
    scale_ = 1;
    scale_ = 1 / (vacuum * 2 * pi * 1e9 * m.penetration * m.penetration) / -conductivity(1e9).imag();
    inductance_ = impedance(1e8).imag() / (2 * pi * 1e8);
}
complex LinePropagation::conductivity(double f) const {
    f = std::max(f, lowest);
    const bool above = f > gap_;
    const double t = squeezed(above ? gap_ / f : std::log(f / lowest) / std::log(gap_ / lowest));
    const auto& c = above ? above_ : below_;
    return scale_ * complex(sum_series(c[0], t), -sum_series(c[1], t) * gap_ / f);
}
complex LinePropagation::impedance(double f) const {
    const complex j(0, 2 * pi * f * vacuum), k = std::sqrt(j * conductivity(f)), d = k * thickness_;
    return j / k / (d.real() > 20 ? complex(1) : std::tanh(d));
}
double LinePropagation::surface_resistance(double f) const { const complex j(0, 2 * pi * f * vacuum); return std::sqrt(j / conductivity(f)).real(); }
complex LinePropagation::operator()(double f) const {
    const complex kinetic = share_ > 0 ? impedance(f) / complex(0, 2 * pi * f * inductance_) : complex(1);
    // A constant loss tangent goes with a permittivity that falls slowly with frequency (Kjartansson 1979).
    const complex insulator = std::pow(complex(0, f / reference), -2 / pi * std::atan(lossTangent_));
    return std::sqrt((1 - share_ + share_ * kinetic) * insulator);
}
double LineModel::kinetic_share() const {
    if (kinetic >= 0) { return kinetic; }
    const double inner = 2 * penetration / std::tanh(thickness / penetration);
    return inner / (height + inner);
}

complex LineFit::operator()(double f) const {
    const complex s(0, 2 * pi * f * 1e-12);
    complex sum = direct;
    for (size_t k = 0; k < poles.size(); ++k) { sum += residues[k] / (s - poles[k]); if (poles[k].imag() != 0) { sum += std::conj(residues[k]) / (s - std::conj(poles[k])); } }
    return sum;
}

LineFilter::LineFilter(const LineFit& fit, double h, double total) {
    const double T = h * 1e12, position = fit.delay / T;
    steps = static_cast<int64_t>(std::floor(position + 1e-9));
    const double older = std::max(0.0, position - static_cast<double>(steps)), part = 1 - older; // what arrives left between two samples
    // With z = p T: integral of exp(p t) over a step in which the input goes from u1 (at its start) to u0: a u0 + b u1
    const auto integral = [](complex z, double length) {
        if (std::abs(z) < 1e-2) { return std::pair(length * (0.5 + z / 6.0 + z * z / 24.0 + z * z * z / 120.0 + z * z * z * z / 720.0), length * (0.5 + z / 3.0 + z * z / 8.0 + z * z * z / 30.0 + z * z * z * z / 144.0)); }
        const complex e = std::exp(z);
        return std::pair(length * (e - 1.0 - z) / (z * z), length * (1.0 + e * (z - 1.0)) / (z * z));
    };
    double direct = fit.direct, first = 0, atRest = 0;
    const double* pending = nullptr;
    double store[3];
    for (size_t k = 0; k < fit.poles.size(); ++k) {
        const complex p = fit.poles[k];
        const double twice = p.imag() != 0 ? 2 : 1;
        const complex z = p * T, e = std::exp(z), r = twice * fit.residues[k];
        const auto [a, b] = integral(z, T);
        const auto [c, d] = integral(z * part, T * part);
        const complex reach = r * std::exp(z * part), into = e * a + b;
        direct += (r * c).real();
        first += (r * d + reach * a).real();
        const complex out = reach * into; // of a state that takes in the input as it is
        atRest += (out / (1.0 - e)).real();
        if (p.imag() != 0) { sections.push_back({e.real(), -e.imag(), e.imag(), e.real(), 0, out.real(), -out.imag()}); }
        else if (!pending) { store[0] = e.real(); store[1] = out.real(); pending = store; }
        else { sections.push_back({store[0], 0, 0, e.real(), 1, store[1], out.real()}); pending = nullptr; }
    }
    if (pending) { sections.push_back({store[0], 0, 0, 0, 0, store[1], 0}); }
    now = part * direct;
    before = older * direct + first;
    before += total - (now + before + atRest); // rounding must not leave a resistance at zero frequency
}
complex LineFilter::response(double phase) const {
    const complex z = std::polar(1.0, -phase); // one step later
    complex sum = now + before * z;
    for (const auto& s : sections) { // (1 - A z) x = b z
        const complex a = 1.0 - s.vv * z, b = -s.vw * z, c = -s.wv * z, d = 1.0 - s.ww * z, det = a * d - b * c;
        sum += (s.x * (d - b * s.into) + s.y * (a * s.into - c)) / det * z * z;
    }
    return sum * std::polar(1.0, -phase * static_cast<double>(steps));
}

namespace {
double pulse_weight(double f) { return 1 / (1 + std::pow(f / 9e11, 4)); } // little of an SFQ pulse is above that

// Fits what a line of a certain length does to a wave.
class LineFitter {
    const LinePropagation& q;
    double                 step;
    Samples                d;
    std::vector<complex>   bare;
    double                 top = 1, fastest = 0; // the band that a line passes on, in Hz; how much earlier than its delay the fastest part arrives, as a share of the delay

    void band(double length) {
        top = 1e9;
        fastest = 0;
        for (double f = 1e8; f < 2.5e12; f *= 1.05) {
            const complex x = q(f);
            if (pulse_weight(f) * std::exp(2 * pi * f * 1e-12 * length * x.imag()) > 0.02) { top = f; fastest = std::max(fastest, 1 - x.real()); }
        }
        d.f = frequencies(q.gap(), top);
        d.s.clear(); d.weight.clear(); bare.clear();
        for (const double f : d.f) { d.s.push_back({0, 2 * pi * f * 1e-12}); d.weight.push_back(pulse_weight(f)); bare.push_back(q(f)); }
    }
    void sample(double length, double ahead) {
        d.H.resize(d.f.size());
        for (size_t i = 0; i < d.f.size(); ++i) { d.H[i] = std::exp(-d.s[i] * length * (bare[i] - (1 - ahead))); }
    }
    std::vector<complex> first_poles(int n) const {
        const int real = n >= 10 ? 4 : 2, pairs = (n - real) / 2;
        const double edge = 2 * pi * top * 1e-12;
        std::vector<complex> start;
        for (int k = 0; k < real; ++k) { start.push_back(-edge * 0.005 * std::pow(100.0, k / (real - 1.0))); }
        for (int k = 1; k <= pairs; ++k) { start.push_back(edge * k / pairs * complex(-0.1, 1)); }
        return start;
    }
    // A narrow resonance can hide between two samples.
    double hidden_error(const LineFit& fit, double length, double ahead) const {
        double hidden = 0;
        for (const auto p : fit.poles) {
            const double f = p.imag() / (2 * pi) * 1e12;
            if (f < d.f.front() || f > d.f.back()) { continue; }
            hidden = std::max(hidden, pulse_weight(f) * std::abs(fit(f) - std::exp(-complex(0, p.imag()) * length * (q(f) - (1 - ahead)))));
        }
        return hidden;
    }

  public:
    LineFitter(const LinePropagation& propagation, double timestep) : q(propagation), step(timestep) {}
    double highest() const { return top; }

    // The filter starts before the main part of the wave arrives, because its front is not infinitely steep and some
    // frequencies are faster than others. At least two steps must be left.
    double room(double length) const { return std::max(0.0, 1 - 2.01 * step / length); }
    Prepared prepare(double length, double limit) {
        band(length);
        std::vector<double> tries{0};
        for (const double x : {1.0, 1.7, 3.0}) {
            const double a = std::min({fastest + x / (top * 1e-12 * length), 0.25, limit});
            if (a > tries.back() * 1.05 + 1e-12) { tries.push_back(a); }
        }
        Prepared best;
        double least = std::numeric_limits<double>::infinity();
        for (int n = 4; n <= mostTerms && !(least < tolerance); n += n < 16 ? 2 : 4) {
            for (const double ahead : tries) {
                sample(length, ahead);
                const LineFit fit = vector_fit(d, first_poles(n), 6);
                double narrowest;
                const double score = std::max({fit.error, hidden_error(fit, length, ahead), excess(fit, narrowest) > 1e-6 ? tolerance * 1.5 : 0.0});
                if (score < least) { least = score; best = {fit.poles, ahead}; }
            }
        }
        return best;
    }
    LineFit fit(const Prepared& p, double length) {
        band(length);
        sample(length, p.ahead);
        LineFit fit = with_poles(d, p.poles);
        fit.delay = length * (1 - p.ahead);
        double narrowest;
        if (excess(fit, narrowest) > 0) {
            if (std::fabs(fit.direct) > 1 && !std::isfinite(narrowest)) { narrowest = 100; }
            add_lowpass(fit, -std::min(narrowest * 0.98, 1e6));
        }
        if (fit.delay < 2 * step) { fit.delay = 2 * step; }
        return fit;
    }
};

// What the line absorbs it also emits. The filter needs the size of 1 - |H|^2 and the phase that makes it causal, which
// follows from the size: phase(w) = 1/pi * integral of (A(v) - A(w)) / sinh(ln v - ln w) over ln v, A = ln |F|.
LineFit noise_fit(const LineFit& wave, double top) {
    const auto size = [&](double f) { return 0.5 * std::log(std::max(1 - std::norm(wave(f)), 1e-12)); };
    constexpr int n = 1400;
    const double from = std::log(1e6), width = std::log(1e10) / n;
    std::vector<double> A(n);
    for (int k = 0; k < n; ++k) { A[k] = size(std::exp(from + (k + 0.5) * width)); }
    std::vector<double> where;
    for (int k = 0; k < 40; ++k) { where.push_back(1e8 * std::pow(3e4, k / 39.0)); }
    for (int k = 1; k < 40; ++k) { where.push_back(top * (0.5 + 0.03 * k)); }
    Samples e;
    e.start = 0;
    for (const double wanted : where) {
        const int middle = static_cast<int>((std::log(wanted) - from) / width);
        const double u = from + middle * width, f = std::exp(u), here = size(f);
        double phase = 0;
        for (int j = 0; j < n; ++j) { phase += (A[j] - here) / std::sinh(from + (j + 0.5) * width - u); }
        e.f.push_back(f);
        e.s.push_back(complex(0, 2 * pi * f * 1e-12));
        e.H.push_back(std::polar(std::exp(here), phase * width / pi));
        e.weight.push_back(1 / (0.02 + std::exp(here)) / (1 + std::pow(f / 1.5e12, 2)));
    }
    std::vector<complex> start;
    for (int k = 0; k < 4; ++k) { start.push_back(-2 * pi * 1e-4 * std::pow(10.0, k)); }
    for (const double x : {0.5, 0.85, 1.0, 1.2}) { start.push_back(2 * pi * top * 1e-12 * x * complex(-0.1, 1)); }
    return vector_fit(e, start, 8);
}
} // namespace

std::shared_ptr<const LineLoss> line_loss(const LineModel& model, double delay, double h, bool withNoise) {
    static std::mutex guard;
    static std::map<std::vector<double>, std::shared_ptr<const LinePropagation>> known;
    static std::map<std::vector<double>, Prepared> prepared;
    static std::map<std::vector<double>, std::shared_ptr<const LineLoss>> results;
    const auto key = model.key();
    auto full = key;
    full.insert(full.end(), {delay, h, withNoise ? 1.0 : 0.0});
    std::unique_lock<std::mutex> lock(guard);
    if (const auto it = results.find(full); it != results.end()) { return it->second; }
    // The model is immutable. Only lookup and publication need the cache lock.
    auto& entry = known[key];
    if (!entry) { entry = std::make_shared<const LinePropagation>(model); }
    const auto propagation = entry;

    const double length = delay * 1e12;
    LineFitter fitter(*propagation, h * 1e12);
    // Lines of similar length share the poles.
    const double bucket = std::round(std::log(length) / std::log(1.1));
    auto at = key;
    at.push_back(bucket);
    auto it = prepared.find(at);
    if (it == prepared.end()) {
        lock.unlock();
        auto poles = fitter.prepare(std::pow(1.1, bucket), 1);
        lock.lock();
        it = prepared.emplace(at, std::move(poles)).first;
    }
    Prepared use = it->second;
    lock.unlock();
    if (use.ahead > fitter.room(length)) { use = fitter.prepare(length, fitter.room(length)); }
    auto loss = std::make_shared<LineLoss>();
    loss->fit = fitter.fit(use, length);
    loss->wave = LineFilter(loss->fit, h, 1);
    if (withNoise) { loss->noise = LineFilter(noise_fit(loss->fit, fitter.highest()), h, 0); }
    lock.lock();
    if (results.size() > 100000) { results.clear(); }
    return results.emplace(full, std::move(loss)).first->second;
}

} // namespace josaic::engine
