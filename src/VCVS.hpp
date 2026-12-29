// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_VCVS_HPP
#define JOSAIC_VCVS_HPP

#include "AnalysisType.hpp"
#include "BasicComponent.hpp"
#include "ParameterName.hpp"
#include "Parameters.hpp"

#include <optional>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace josaic::engine {

/*
  Elabel Vo+ Vo- Vc+ Vc- G

  Vo = G Vc

  [  0  0  0  0   -1 ] [ Vo+ ]   [ 0 ]
  |  0  0  0  0    1 | | Vo- |   | 0 |
  |  0  0  0  0    0 | | Vc+ | = | 0 |
  |  0  0  0  0    0 | | Vc- |   | 0 |
  [ -1  1  G -G    0 ] [ Io  ]   [ 0 ]
*/

class VCVS : public BasicComponent {
  public:
    NodeConfig nodeConfig2_;
    int_o      posIndex2_, negIndex2_;

    VCVS(const std::pair<tokens_t, string_o>& s,
         const NodeConfig&                    ncon,
         const std::optional<NodeConfig>&     ncon2,
         const nodemap&                       nm,
         std::unordered_set<std::string>&     lm,
         nodeconnections&                     nc,
         const param_map&                     pm,
         int64_t&                             bi);

    void set_node_indices(const tokens_t& t, const nodemap& nm, nodeconnections& nc);
    void set_matrix_info();
}; // class VCVS

} // namespace josaic::engine
#endif // JOSAIC_VCVS_HPP
