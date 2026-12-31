// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_TRANSIENT_HPP
#define JOSAIC_TRANSIENT_HPP

#include "Parameters.hpp"
#include "TypeDefines.hpp"

#include <cstdint>
#include <vector>

namespace josaic::engine {

// .tran tstep tstop [prstart [prstep [prfirwindow]]] [DST]
struct Transient {
    double  tstep = 0.25E-12, tstop = 0, prstart = 0, prstep = 1E-12;
    double  prfirwindow = 0; // seconds that a filter of the output averages, 0: no filter
    bool    startup     = true;
    int64_t simsize() const;
    void    validate_output() const;
};

// Reads the .tran lines. The last one counts.
void read_transient(const std::vector<tokens_t>& controls, Transient& transient, const param_map& parameters);

} // namespace josaic::engine

#endif // JOSAIC_TRANSIENT_HPP
