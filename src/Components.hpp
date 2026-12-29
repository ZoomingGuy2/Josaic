// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_COMPONENTS_HPP
#define JOSAIC_COMPONENTS_HPP

#include "CCCS.hpp"
#include "CCVS.hpp"
#include "Capacitor.hpp"
#include "Constants.hpp"
#include "CurrentSource.hpp"
#include "Errors.hpp"
#include "Inductor.hpp"
#include "Input.hpp"
#include "JJ.hpp"
#include "Misc.hpp"
#include "Parameters.hpp"
#include "PhaseSource.hpp"
#include "Resistor.hpp"
#include "TransmissionLine.hpp"
#include "VCCS.hpp"
#include "VCVS.hpp"
#include "VoltageSource.hpp"

#include <variant>

namespace josaic::engine {

class Components {
  public:
    std::vector<std::variant<Resistor,
                             Inductor,
                             Capacitor,
                             JJ,
                             VoltageSource,
                             PhaseSource,
                             TransmissionLine,
                             VCCS,
                             CCCS,
                             VCVS,
                             CCVS>>
                               devices;
    std::vector<CurrentSource> currentsources;
    std::vector<int64_t> junctionIndices, resistorIndices, inductorIndices, capacitorIndices, vsIndices, psIndices,
            txIndices, vccsIndices, cccsIndices, vcvsIndices, ccvsIndices;
    std::vector<std::pair<tokens_t, string_o>> mutualinductances;
}; // class Components

} // namespace josaic::engine
#endif // JOSAIC_COMPONENTS_HPP
