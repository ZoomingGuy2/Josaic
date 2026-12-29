// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_TUNNEL_HPP
#define JOSAIC_TUNNEL_HPP

#include "Noise.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <memory>
#include <vector>

// Microscopic tunnel junction model (LEVEL=3). With theta = phase / 2 and s = sin(theta), c = cos(theta), the
// tunnel current is the one of N. R. Werthamer, Phys. Rev. 147, 255 (1966), in the form of A. A. Odintsov,
// V. K. Semenov and A. B. Zorin, IEEE Trans. Magn. 23, 763 (1987):
//
//     I(t) = V / Rn + integral over the past u of
//            Ip jp(u) [s(t) c(t - u) + c(t) s(t - u)] + Iq jq(u) [s(t) c(t - u) - c(t) s(t - u)],
//
// with Ip = Ic / Re jp(0) and Iq = Vg / Rn. u counts in units of hbar / (e Vg). The two kernels are sums of decaying
// exponentials, fitted to the BCS amplitudes. So the integral only needs two running sums per exponential.
// docs/tunnel_junctions.md has the equations, the smoothing of the gap and the measured errors.
namespace josaic::engine {

// Fourier transforms of the kernels at angular frequency x * e Vg / hbar, x > 0, for two equal electrodes.
// alpha = e Vg / (2 kB T). quasiparticle includes the normal conductance: its imaginary part is I(V) Rn / Vg at
// V = x Vg. pair is Re jp + i Im jp.
struct TunnelAmplitudes { std::complex<double> pair, quasiparticle; };
TunnelAmplitudes bcs_amplitudes(double x, double alpha);
// The same with the singularities at the gap and at zero voltage rounded off over a width `smoothing`.
TunnelAmplitudes smoothed_amplitudes(double x, double alpha, double smoothing);

struct TunnelFit {
    struct Term { std::complex<double> pole, pair, quasiparticle; }; // kernel = Re sum of factor * exp(pole * u)
    std::vector<Term> complex, real;
    double critical = 0;                       // Re jp(0): Ic Rn / Vg of the BCS theory
    double leakage = 0;                        // zero-voltage quasiparticle conductance times Rn
    double subgap = 0;                         // the same at 80% of the gap, as current over voltage
    bool passive = true;                       // takes up energy at every voltage up to twice the gap
    double error = 0;                          // rms of the weighted error of the fit
    TunnelAmplitudes at(double x) const;       // the amplitudes the exponentials stand for
};
// Fits are kept, so every distinct set of parameters costs time only once per process.
std::shared_ptr<const TunnelFit> tunnel_fit(double alpha, double smoothing, int terms);
constexpr int tunnelTermsLeast = 5, tunnelTermsMost = 16, tunnelTermsUsual = 8;

// The fit turned into a recurrence for one step size. Currents are in units of Ic.
struct TunnelTable {
    struct Term { std::complex<double> decay, cosine, sine; };
    std::vector<Term> complex, real;           // real: only the real parts count
    double steady = 0;                         // response to cos(theta) = 1
    double cosine0 = 0, cosine1 = 0, sine0 = 0, sine1 = 0; // weights of cos(theta) - 1 and sin(theta) now and one step ago
};
// normal = Vg / (Rn Ic); step in units of hbar / (e Vg).
std::shared_ptr<const TunnelTable> tunnel_table(const std::shared_ptr<const TunnelFit>& fit, double normal, double step);

// Past of one junction for the reference path. The domain engine has the same recurrence in packets.
class TunnelState {
    std::vector<std::complex<double>> complexCosine_, complexSine_;
    std::vector<double> realCosine_, realSine_;
    double cosine1_ = 0, sine1_ = 0, cosine2_ = 0, sine2_ = 0;

  public:
    void rest_at(const TunnelTable& table, double phase); // as if the phase had always been the same
    // Take in the solved phase of the last step, and return the current, in units of Ic, at the predicted next phase.
    double advance(const TunnelTable& table, double solved, double predicted);
};

// Fluctuations of the tunnel current. At a constant phase, the junction conducts a current of the frequency f, here in units
// of e Vg / h, like the conductance Im jq(f) / f + cos(phi) * Im jp(f) / f, in units of 1 / Rn. So the noise of an equilibrium
// needs two independent currents with the quantum noise of the conductances (Im jq + Im jp) / f and (Im jq - Im jp) / f,
//     i(t) = i1(t) * cos(phi/2) + i2(t) * sin(phi/2).
// This also holds while the phase moves: V. Ambegaokar, U. Eckern and G. Schoen, Phys. Rev. Lett. 48, 1745 (1982), and
// Phys. Rev. B 30, 6419 (1984), equations 47 and 56. At a constant voltage it is the shot noise of the quasiparticle current.
struct TunnelFluctuations {
    double alpha = 0, smoothing = 0;           // as for the amplitudes
    double pair = 0;                           // critical current as a share of that of the theory: factor of jp
    double leak = 0;                           // conductance of what the electrodes do not explain, times Rn
    double reference = 1;                      // conductance that the amplitude of the noise stands for, times Rn
    double rest = 0;                           // voltage below which that conductance holds, in units of Vg
};
// Filters for the numbers of i1 and i2, drawn at this interval, in units of hbar / (e Vg). They come after those of the
// quantum noise.
struct TunnelNoise { std::vector<NoiseStage> cosine, sine; };
std::shared_ptr<const TunnelNoise> tunnel_noise(const TunnelFluctuations& f, double interval);
// Without quantum noise there is one white current that follows the voltage. This is I(V) / V for the quasiparticle
// current, as a share of the reference.
struct NoiseCurve {
    static constexpr int points = 512;
    static constexpr double perGap = 128;
    std::array<double, points + 1> factor{};
    double at(double voltage) const { // in units of Vg
        const double y = std::min(std::fabs(voltage) * perGap, points - 1e-9);
        const auto k = static_cast<size_t>(y);
        return factor[k] + (factor[k + 1] - factor[k]) * (y - static_cast<double>(k));
    }
};
std::shared_ptr<const NoiseCurve> noise_curve(const TunnelFluctuations& f);

} // namespace josaic::engine
#endif // JOSAIC_TUNNEL_HPP
