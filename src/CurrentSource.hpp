// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_CURRENTSOURCE_HPP
#define JOSAIC_CURRENTSOURCE_HPP

#include "BasicComponent.hpp"

#include <optional>
#include <string>
#include <unordered_map>
#include <unordered_set>

namespace josaic::engine {

/*
  Ilabel V+ V- sourcetype

  [ 0  0 ] [ V+ ] = [  Io ]
  [ 0  0 ] [ V- ]   [ -Io ]
*/

class CurrentSource : public BasicComponent {
  public:
    int64_t sourceIndex_;

    CurrentSource(const std::pair<tokens_t, string_o>& s,
                  const NodeConfig&                    ncon,
                  const nodemap&                       nm,
                  std::unordered_set<std::string>&     lm,
                  const int64_t&                       si);

    void set_node_indices(const tokens_t& t, const nodemap& nm);
}; // class CurrentSource

} // namespace josaic::engine
#endif // JOSAIC_CURRENTSOURCE_HPP
