// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_MODEL_HPP
#define JOSIM_MODEL_HPP

#include "JoSIM/Constants.hpp"
#include "JoSIM/LineLoss.hpp"
#include "JoSIM/Parameters.hpp"
#include "JoSIM/TypeDefines.hpp"
#include <cmath>
#include <map>
#include <memory>
#include <optional>
#include <unordered_map>

namespace JoSIM {
class Model {
  private:
    std::string         modelName_;
    double              vg_;
    double              ic_;
    std::vector<double> cpr_;
    int64_t             rtype_;
    double              rn_;
    double              r0_;
    double              c_;
    double              t_;
    double              tc_;
    double              deltaV_;
    double              d_;
    double              icFct_;
    double              phiOff_;
    double              gwidth_;
    std::optional<double> kf_;
    int                 level_ = 1, tunnelTerms_ = 8;
    double              smoothing_ = 0.008;
    bool                gateWidthSpecified_ = false;
    bool                tDep_;
    std::shared_ptr<const LineModel> line_;

  public:
    Model()
        : vg_(2.8E-3), ic_(1E-3), cpr_({1.0}), rtype_(1), rn_(5), r0_(30), c_(2.5E-12), t_(4.2), tc_(9.1),
          deltaV_(0.1E-3), d_(0), icFct_(Constants::PI / 4), phiOff_(0), gwidth_(0.1E-3), tDep_(false) {};

    std::string         modelName() const { return modelName_; }

    void                modelName(const std::string& n) { modelName_ = n; }

    double              vg() const { return vg_; }

    void                vg(const double& v) { vg_ = v; }

    double              ic() const { return ic_; }

    void                ic(const double& i) { ic_ = i; }

    std::vector<double> cpr() const { return cpr_; }

    const std::vector<double>& cpr_view() const noexcept { return cpr_; }

    void                cpr(const std::vector<double>& i) { cpr_ = i; }

    int64_t             rtype() const { return rtype_; }

    void                rtype(const int64_t& r) { rtype_ = r; }

    double              rn() const { return rn_; }

    void                rn(const double& r) { rn_ = r; }

    double              r0() const { return r0_; }

    void                r0(const double& r) { r0_ = r; }

    double              c() const { return c_; }

    void                c(const double& c) { c_ = c; }

    double              t() const { return t_; }

    void                t(const double& t) { t_ = t; }

    double              tc() const { return tc_; }

    void                tc(const double& t) { tc_ = t; }

    double              deltaV() const { return deltaV_; }

    void                deltaV(const double& d) { deltaV_ = d; }

    double              d() const { return d_; }

    void                d(const double& t) { d_ = t; }

    double              icFct() const { return icFct_; }

    void                icFct(const double& r) { icFct_ = r; }

    double              phiOff() const { return phiOff_; }

    void                phiOff(const double& o) { phiOff_ = o; }

    double              gwidth() const { return gwidth_; }

    void                gwidth(double value) { gwidth_ = value; gateWidthSpecified_ = true; }

    bool                gateWidthSpecified() const { return gateWidthSpecified_; }

    // 1/f noise: power density of the relative fluctuation of the critical current at 1 Hz and 4.2 K. Without a value
    // of its own a junction has what Nb/AlOx/Nb junctions show, 2e-12/Hz for 1 um^2, at 100 uA per um^2.
    double              kf() const { return kf_ ? *kf_ : 2e-12 * (100e-6 / std::fabs(ic_)); }

    void                kf(double value) { kf_ = value; }

    bool                kfSpecified() const { return kf_.has_value(); }

    // LEVEL=3: the microscopic tunnel junction model, see Tunnel.hpp.
    bool                microscopic() const { return level_ == 3; }

    int                 level() const { return level_; }

    void                level(int value) { level_ = value; }

    double              smoothing() const { return smoothing_; }

    void                smoothing(double value) { smoothing_ = value; }

    int                 tunnelTerms() const { return tunnelTerms_; }

    void                tunnelTerms(int value) { tunnelTerms_ = value; }

    // A model of type PTL describes the losses of transmission lines instead of junctions, see LineLoss.hpp.
    const std::shared_ptr<const LineModel>& line() const { return line_; }

    void                line(const LineModel& value) { line_ = std::make_shared<LineModel>(value); }

    bool                tDep() { return tDep_; }

    bool                tDep() const { return tDep_; }

    void                tDep(bool b) { tDep_ = b; }

    void                validate() const;

    static void
    parse_model(const std::pair<tokens_t, string_o>& s, vector_pair_t<Model, string_o>& models, const param_map& p);

    static const Model* find_model(const std::string& name, const vector_pair_t<Model, string_o>& models,
                                  string_o scope);
};

namespace detail {
// The owning vector may append during expansion. Keep positions instead of
// pointers so reallocations do not invalidate the index.
class ModelIndex {
    const vector_pair_t<Model,string_o>& models_;
    std::unordered_map<std::string,std::map<string_o,size_t>> index_;
    size_t indexed_=0;

  public:
    explicit ModelIndex(const vector_pair_t<Model,string_o>& models) : models_(models) { append(); }
    void append();
    const Model* find(const std::string& name,string_o scope) const;
};
} // namespace detail
} // namespace JoSIM

#endif // JOSIM_MODEL_HPP
