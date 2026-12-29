#ifndef JOSAIC_PHASE_EVENTS_HPP
#define JOSAIC_PHASE_EVENTS_HPP
#include <array>
#include <vector>
namespace josaic::engine::detail {
// qCS phase_events operation order, with no fast math or FP contraction.
std::array<std::vector<double>,2> phase_events(const std::vector<double>& times,
    const std::vector<double>& phase,double window,double momentum,double speed,double threshold);
double csv_round(double value);
}
#endif
