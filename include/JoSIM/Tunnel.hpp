// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_TUNNEL_HPP
#define JOSIM_TUNNEL_HPP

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
namespace JoSIM {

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

} // namespace JoSIM
#endif // JOSIM_TUNNEL_HPP
