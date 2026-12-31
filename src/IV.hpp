// Copyright (c) 2021 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_IV_HPP
#define JOSAIC_IV_HPP

#include "Input.hpp"
#include "Matrix.hpp"
#include "Model.hpp"
#include "Simulation.hpp"

namespace josaic::engine {

class IV {
  public:
    struct Curve {
        std::string                            model;
        std::vector<std::pair<double, double>> points; // voltage, current
    };

    IV() = default;
    // Calculates and writes the curves of all .iv lines.
    IV(const Input& iObj);
    // The curve of one .iv line. The file that the line names is checked and returned, if it is asked for.
    Curve                                  calculate(const tokens_t& i, const Input& iObj, std::string* file = nullptr);
    void                                   setup_iv(const tokens_t& i, const Input& iObj);
    std::vector<std::pair<double, double>> generate_iv(double maxC, double currentIncrement, Input ivInp);
    std::vector<std::pair<double, double>> generate_iv(double maxC, Input ivInp) {
        return generate_iv(maxC, 25E-7, std::move(ivInp));
    }
    std::pair<double, double>              do_simulate(Input& ivInp, Matrix& ivMat);
    void write_iv(std::vector<std::pair<double, double>>& iv_data, const std::string& output_path);
};

} // namespace josaic::engine

#endif // JOSAIC_IV_HPP
