// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_MODEL_HPP
#define JOSAIC_MODEL_HPP

#include "Constants.hpp"
#include "LineLoss.hpp"
#include "Parameters.hpp"
#include "TypeDefines.hpp"

#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <unordered_map>
#include <variant>
#include <vector>

namespace josaic::engine {

// RTYPE: what carries the current of the quasiparticles.
enum class Conduction { Constant, Stepped, Smooth };

// .model name jj(...)
struct JunctionModel {
    double                vg = 2.8E-3, ic = 1E-3, rn = 5, r0 = 30, c = 2.5E-12, t = 4.2, tc = 9.1, deltaV = 0.1E-3, d = 0;
    double                icFct = Constants::PI / 4, phiOff = 0;
    std::vector<double>   cpr = {1.0};
    Conduction            conduction = Conduction::Stepped;
    bool                  tDep = false;        // the current-phase relation follows the temperature
    bool                  microscopic = false; // LEVEL=3, see Tunnel.hpp, with the next two
    double                smoothing = 0.008;
    int                   tunnelTerms = 8;
    std::optional<double> gwidth, kf;

    double gate_width() const { return gwidth.value_or(0.1E-3); }
    // 1/f noise: power density of the relative fluctuation of the critical current at 1 Hz and 4.2 K.
    double flicker() const;
    void   validate(const std::string& name) const;
};

struct Model {
    std::string                            name;
    string_o                               scope;
    std::variant<JunctionModel, LineModel> kind; // a LineModel, .model name ptl(...), has the losses of transmission lines
};
Model parse_model(const tokens_t& line, const string_o& scope, const param_map& parameters);

class Models {
    std::vector<Model>                                         models_;
    std::unordered_map<std::string, std::map<string_o, size_t>> index_;

  public:
    // The first one of a name counts.
    void add(Model model);
    // The model that a line in this scope means, if it is of this kind.
    template <class Kind> const Kind* find(const std::string& name, const string_o& scope) const {
        const auto* model = find(name, scope);
        return model ? std::get_if<Kind>(&model->kind) : nullptr;
    }
    const Model* find(const std::string& name, string_o scope) const;
};

} // namespace josaic::engine

#endif // JOSAIC_MODEL_HPP
