// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_MATRIX_HPP
#define JOSAIC_MATRIX_HPP

#include "Devices.hpp"
#include "Function.hpp"
#include "Input.hpp"
#include "Names.hpp"
#include "RelevantTrace.hpp"
#include "Spread.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace josaic::engine {

// A circuit with its devices and the sparse matrix of its equations.
class Matrix {
  public:
    std::vector<Function>                                sourcegen;
    Components                                           components;
    Spread                                               spread;
    Names                                                nm; // nodes
    size_t                                               nodesExpected = 0;
    std::vector<std::array<int64_t, 4>>                  ends; // per line of the netlist, while the devices are created: its nodes, -1 for ground
    struct Flow { int64_t node; double factor; int64_t current; };
    std::vector<Flow>                                    flows; // what enters the nodes, for Kirchhoff's current law at each
    Names                                                lm; // labels in use
    int64_t                                              branchIndex = 0; // number of unknowns
    // First the current laws of all nodes, then the rows of the devices
    std::vector<double>                                  nz;
    std::vector<int64_t>                                 ci, rp;
    std::vector<RelevantTrace>                           relevantTraces;
    std::vector<int64_t>                                 relevantIndices;

    void create_matrix(Input& iObj);
    // Forgets the circuit, to read it again at another timestep. Advice that was given is not repeated.
    void start_over();
    // Takes the values of all devices again.
    void create_device_values();
    // Gives back the memory of what only the start of a run needs.
    void release_devices();
    void release_simulation_storage();
    void update_coefficient(size_t device, size_t localIndex, double value);

  private:
    bool                warnedAboutNoise_ = false, warnedAboutWords_ = false;
    std::vector<size_t> deviceOffsets_;

    void number_nodes(Input& iObj);
    void create_csr();
};

// Adds up capacitors between the same nodes, unless an output asks for one of them.
void merge_parallel_capacitors(Input& iObj);

} // namespace josaic::engine

#endif // JOSAIC_MATRIX_HPP
