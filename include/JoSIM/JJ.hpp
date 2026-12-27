// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_JJ_HPP
#define JOSIM_JJ_HPP

#include "JoSIM/AnalysisType.hpp"
#include "JoSIM/BasicComponent.hpp"
#include "JoSIM/Function.hpp"
#include "JoSIM/IndirectFunction.hpp"
#include "JoSIM/Input.hpp"
#include "JoSIM/Model.hpp"
#include "JoSIM/ParameterName.hpp"
#include "JoSIM/Parameters.hpp"
#include "JoSIM/SmoothGap.hpp"
#include "JoSIM/Spread.hpp"
#include "JoSIM/Tunnel.hpp"

#include <optional>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace JoSIM {

/*
  Blabel V+ V- jjmodel area=value

  V - (hbar/2e)(3/2h)phi = (hbar/2e)(-(2/h)phin-1 + (1/2h)phin-2)
  V - (2Rh/(3RC + 2h))Io =
    -(2Rh/(3RC + 2h))*( Ic*sin(phi0) - (2C/h)Vn-1 + (C/2h)Vn-2 )
  phi0 = (4/3)phin-1 - (1/3)phin-2 + (2e/hbar)(2h/3)v0
  v0   = (5/2)Vn-1 - 2Vn-2 + (1/2)Vn-3

  [ 0  0                0                 1 ] [ V+ ]   [    0 ]
  | 0  0                0                -1 | | V- | = |    0 |
  | 1 -1 -(hbar/2e)(3/2h)                 0 | |phi |   | RHS1 |
  [ 1 -1                0 -(2Rh/(3RC + 2h)) ] [ Io ]   [ RHS2 ]

  RHS1 = (hbar/2e)(-(2/h)phin-1 + (1/2h)phin-2)
  RHS2 = -(2Rh/(3RC + 2h))*( Ic*sin(phi0) - (2C/h)Vn-1 + (C/2h)Vn-2 )

  (PHASE)
  phi - (2e/hbar)(2h/3)V = (4/3)phin-1 - (1/3)phin-2

  [ 0  0                0                 1 ] [ phi+ ]   [    0 ]
  | 0  0                0                -1 | | phi- | = |    0 |
  | 1 -1 -(2e/hbar)(2h/3)                 0 | |  V   |   | RHS1 |
  [ 1 -1                0 -(2Rh/(3RC + 2h)) ] [  Io  ]   [ RHS2 ]

  RHS1 = (4/3)phin-1 - (1/3)phin-2
*/

class JJ : public BasicComponent {
  private:
    int64_t hDepPos_ = 0;
    int64_t state_   = 0;
    double  h_       = 0.0;
    bool    shot_    = false;
    double  leak_    = 0.0;

  public:
    std::optional<int64_t>  gateIndex_;
    double                  gatePn1_ = 0.0, gatePn2_ = 0.0;
    int64_t                 variableIndex_ = 0;
    double                  area_          = 1.0;
    std::optional<double>   Ic_, temp_, neb_, spAmp_;
    Model                   model_;
    double                  phaseConst_ = 0.0;
    double                  lowerB_ = 0.0, upperB_ = 0.0, gLarge_ = 0.0;
    SmoothGap               smooth_;                                       // RTYPE=2
    SmoothGap::Line         line_{0.0, 0.0};                               // its tangent at the last voltage
    double                  del0_ = 0.0, del_ = 0.0;
    double                  pn1_ = 0.0, pn2_ = pn1_, pn3_ = pn2_, pn4_ = pn3_, phi0_ = 0.0;
    double                  vn1_ = 0.0, vn2_ = vn1_, vn3_ = vn2_, vn4_ = vn3_, vn5_ = vn4_, vn6_ = vn5_;
    double                  it_ = 0.0;
    // LEVEL=3: the memory of the tunnel currents. The model's RN and R0 then both hold the constant conductance beside
    // it, that of the barrier in the normal state and of a leak together.
    std::shared_ptr<const TunnelTable> tunnel_;
    TunnelFluctuations      fluctuations_;
    std::shared_ptr<const NoiseCurve> noiseCurve_;                         // shot noise without quantum noise
    void                    follow_voltage(double v);                      // sets the strength of that noise
    TunnelState             past_;
    JoSIM::AnalysisType     at_;
    IndirectFunction thermalNoise;
    IndirectFunction shotNoise; // with quantum noise: a second current, see noise_current()
    IndirectFunction icNoise;

    JJ(const std::pair<tokens_t, string_o>& s,
       const NodeConfig&                    ncon,
       const nodemap&                       nm,
       std::unordered_set<std::string>&     lm,
       nodeconnections&                     nc,
       Input&                               iObj,
       Spread&                              spread,
       int64_t&                             bi);
    JJ(const std::pair<tokens_t, string_o>& s,const NodeConfig& ncon,const nodemap& nm,
       std::unordered_set<std::string>& lm,nodeconnections& nc,Input& iObj,Spread& spread,
       int64_t& bi,const detail::ModelIndex* models);

    double subgap_impedance();
    double transient_impedance();
    double normal_impedance();

    void   set_matrix_info();
    void   set_tunnel();

    void   set_model(const tokens_t& t, const vector_pair_t<Model, string_o>& models, const string_o& subc);
    void   set_model(const tokens_t& t, const Model* model);

    bool   update_value(const double& v);
    double supercurrent(double phase, double scale = 1.0) const;
    double conductance() const;
    // What damps small oscillations below the gap, and makes the thermal noise there.
    double leak() const { return tunnel_ ? leak_ : 1.0 / model_.r0(); }
    double leak_resistance() const { return tunnel_ ? 1.0 / leak_ : model_.r0(); }
    bool   shot() const { return shot_; }
    double noise_current(double time);

    void   step_back() override {
        pn2_ = pn4_;
        vn3_ = vn6_;
        vn2_ = vn5_;
    }
}; // class JJ

} // namespace JoSIM
#endif // JOSIM_JJ_HPP
