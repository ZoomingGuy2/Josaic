// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_NETLIST_HPP
#define JOSAIC_NETLIST_HPP

#include "Model.hpp"
#include "Parameters.hpp"
#include "TypeDefines.hpp"

#include <map>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace josaic::engine {

struct Subcircuit {
    tokens_t              io;
    std::vector<tokens_t> lines;
};

// How often each node is used, for the option -s.
using NodeCounts = std::unordered_map<std::string, int>;

class Netlist {
    std::unordered_map<std::string, NodeCounts> subcircuitNodes_;
    NodeCounts                                  mainNodes_;

  public:
    // As read
    std::vector<tokens_t>                                   maindesign;
    std::unordered_map<std::string, Subcircuit>             subcircuits;
    std::map<std::pair<std::string, string_o>, tokens_t>    modelLines; // by name and subcircuit
    bool                                                    sanityCheck = false;
    std::unordered_set<std::string>                         sanityCheckSubckts;
    // One line per device, with the scope of its parameters
    std::vector<std::pair<tokens_t, string_o>>              expNetlist;
    Models                                                  models;
    std::unordered_map<std::string, std::string>            nodeAliases; // nodes of an instance that are pins
    size_t                                                  maindesignLines = 0, subcktTotal = 0;

    // Checks the instances in all subcircuits.
    void check_subcircuits();
    void expand_maindesign(param_map& parameters);
    // Expand a previously checked circuit into this run's private storage.
    void expand_from(const Netlist& source, param_map& parameters);
    void sanity_check();
    // Once there are devices and traces, only a retry with a smaller timestep needs the netlist: first of all not the lines
    // as they were read, and then neither what they became.
    void take_expansion(Netlist&& other);
    void release_layout();
    void release_retry_data();
};

} // namespace josaic::engine
#endif // JOSAIC_NETLIST_HPP
