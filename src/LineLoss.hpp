// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_LINELOSS_HPP
#define JOSAIC_LINELOSS_HPP

// Transmission lines with losses: superconducting films with the conductivity of Mattis and Bardeen on an insulator
// with a constant loss tangent.
//
// A line without losses passes on the wave a = V + Z0 I that enters at one end after its delay. With losses the wave also
// goes through the filter H(f) = exp(-2 pi j f TD (q(f) - 1)), where q is 1 well below the gap. Z0 stays a constant.
// H is fitted by a delay and a sum of exponentials in time, so that a step costs the same however long the line is.

#include <complex>
#include <cstdint>
#include <memory>
#include <vector>

namespace josaic::engine {

// .model name ptl(...)
struct LineModel {
    double gapVoltage = 2.8e-3;    // VG: 2 Delta / e of the films at the temperature T
    double temperature = 4.2;      // T: sets the unpaired electrons
    double penetration = 90e-9;    // LAMBDA
    double thickness = 200e-9;     // THICK: of the strip and of the ground plane
    double height = 200e-9;        // HEIGHT: of the insulator between them
    double lossTangent = 1.2e-3;   // TAND
    double kinetic = -1;           // KIN: share of the kinetic inductance in the inductance of the line; negative: that of a wide strip

    double kinetic_share() const;
    bool lossless() const { return lossTangent == 0 && kinetic == 0; }
    auto key() const { return std::vector<double>{gapVoltage, temperature, penetration, thickness, height, lossTangent, kinetic}; }
};

// Conductivity of a superconductor in the dirty limit, as a share of the normal one: sigma1 - j sigma2, for a photon energy and
// a temperature in units of the gap Delta (half of e VG).
std::complex<double> mattis_bardeen(double energy, double temperature);

// The factor q(f) by which the losses change the propagation constant 2 pi j f TD.
class LinePropagation {
    double gap_, share_, lossTangent_, thickness_, scale_, inductance_ = 0;
    std::vector<double> below_[2], above_[2]; // Chebyshev coefficients of sigma1 and sigma2 on both sides of the gap
    std::complex<double> impedance(double f) const;

  public:
    explicit LinePropagation(const LineModel& model);
    double gap() const { return gap_; }       // as a frequency
    std::complex<double> conductivity(double f) const;
    std::complex<double> operator()(double f) const;
    double surface_resistance(double f) const; // of a thick film, in ohms
};

// d + sum of residues / (s - poles), s in 1/ps, times exp(-s delay). Complex poles come as pairs; only one of each is listed.
struct LineFit {
    double delay = 0, direct = 0, error = 0; // delay in ps; largest weighted deviation
    std::vector<std::complex<double>> poles, residues;
    std::complex<double> operator()(double f) const;       // without the delay
};

// The filter at a timestep. With u[n] what goes in,
//     y[n] = now u[n - steps] + before u[n - steps - 1] + sum(x u v + y w)[n - 1],
// where v and w are the two states of a section. The input counts as a straight line between two samples, which keeps
// |response| <= 1 if the fit does.
struct LineFilter {
    struct Section { double vv, vw, wv, ww, into, x, y; };  // v' = vv v + vw w + u, w' = wv v + ww w + into u
    int64_t steps = 0;
    double now = 1, before = 0;
    std::vector<Section> sections;
    LineFilter() = default;
    LineFilter(const LineFit& fit, double h, double total); // total: response at frequency 0
    std::complex<double> response(double phase) const;      // for exp(j phase) from step to step
};

// What a line of a model does at a timestep h. Lines need a delay of at least 2 steps.
struct LineLoss {
    LineFilter wave;
    LineFilter noise; // turns white noise into that of the losses: |noise|^2 = 1 - |wave|^2
    LineFit fit;
};
constexpr double shortestLossyLine = 2.5; // in steps
std::shared_ptr<const LineLoss> line_loss(const LineModel& model, double delay, double h, bool withNoise);

// One direction of one line, for the solvers without a faster form of it.
struct LineFilterState {
    std::vector<double> v, w;
    double last = 0;
    double pass(const LineFilter& f, double input) { // input: u[n - steps]
        v.resize(f.sections.size()); w.resize(f.sections.size());
        double sum = f.now * input + f.before * last;
        for (size_t k = 0; k < v.size(); ++k) {
            const auto& s = f.sections[k];
            sum += s.x * v[k] + s.y * w[k];
            const double next = s.vv * v[k] + s.vw * w[k] + last;
            w[k] = s.wv * v[k] + s.ww * w[k] + s.into * last;
            v[k] = next;
        }
        last = input;
        return sum;
    }
};

} // namespace josaic::engine
#endif // JOSAIC_LINELOSS_HPP
