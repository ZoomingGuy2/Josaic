// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_SPREAD_HPP
#define JOSAIC_SPREAD_HPP

#include "Input.hpp"

namespace josaic::engine {

class Spread {
  private:
    double gspread_ = 1.0, lspread_ = 1.0, rspread_ = 1.0, cspread_ = 1.0, bspread_ = 1.0;

  public:
    Spread() {}

    void   get_spreads(Input& iObj);
    bool   deterministic_capacitance() const { return cspread_ == 1.0 && gspread_ == 1.0; }
    double spread_value(double value, int64_t type = GLB, double spread = 1.0) const;

    enum { GLB, RES, IND, CAP, JJ };
};

} // namespace josaic::engine

#endif // JOSAIC_SPREAD_HPP
