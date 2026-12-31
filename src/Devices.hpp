// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_DEVICES_HPP
#define JOSAIC_DEVICES_HPP

// The devices of a circuit, as plain data, and the matrix entries that belong to them.

#include "Boxed.hpp"
#include "Function.hpp"
#include "LineLoss.hpp"
#include "Model.hpp"
#include "SmoothGap.hpp"
#include "Tunnel.hpp"
#include "TypeDefines.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

namespace josaic::engine {

class Input;
class Matrix;

struct Port { int_o positive, negative; }; // nodes; none: ground

// The rows of the matrix that a device adds: their entries one after the other, and how many each row has.
struct Stamp {
    std::vector<double>  values;
    std::vector<int64_t> columns, widths;
};

struct Element {
    std::string label;
    double      value = 0.0;
    Port        port;
    int64_t     current = 0; // the unknown that is its current
    Stamp       stamp;
};

struct Resistor : Element {
    std::optional<double> temperature;
    Boxed<WhiteNoise>     noise;
    double                lastPhase = 0.0;
};

struct Inductor : Element {
    double                                  alpha = 0.0; // of the current-dependent inductance L0 * (1 + alpha * I^2)
    std::vector<std::pair<int64_t, double>> mutual;      // device and inductance
    size_t                                  self = 0;    // position of its own entry in the stamp

    double flux(double at) const;
    double differential_inductance(double at) const;
    // Puts the tangent at this current into the stamp. True if that changed it.
    bool linearize(double at);
};

struct Capacitor : Element {
    std::optional<double> initialVoltage;
    std::array<double, 3> lastPhases{}; // the latest first
};

struct JJ : Element {
    int64_t               variable = 0; // the unknown that is its voltage
    int_o                 gate;
    std::optional<double> temperature;
    double                bandwidth = 0.0; // of its noise
    Model                 model;
    double                step = 0.0;
    double                lower = 0.0, upper = 0.0, gLarge = 0.0; // where the gap begins and ends, and the conductance between
    double                delta = 0.0;                            // energy gap of the temperature-dependent model
    SmoothGap             smooth;                                 // RTYPE=2
    double                conductance = 0.0, offset = 0.0;        // at the latest voltage, I = conductance * V + offset
    double                phase = 0.0, voltage = 0.0, lastPhase = 0.0, lastVoltage = 0.0, voltageBefore = 0.0;
    std::array<double, 2> gatePhases{};

    // LEVEL=3
    std::shared_ptr<const TunnelTable> tunnel;
    TunnelFluctuations                 fluctuations;
    TunnelState                        past;
    double                             tunnelLeak = 0.0; // what stands for the subgap conductance in the noise

    bool                              shot = false; // shot noise of its own conductance
    Boxed<WhiteNoise>                 noise;
    Boxed<WhiteNoise>                 shotNoise;  // with quantum noise: a second current, see noise_current()
    Boxed<Function>                   icNoise;
    std::shared_ptr<const NoiseCurve> noiseCurve; // shot noise of LEVEL=3 without quantum noise

    double leak() const { return tunnel ? tunnelLeak : 1.0 / model.r0(); }
    double leak_resistance() const { return tunnel ? 1.0 / tunnelLeak : model.r0(); }
    // The entry of the matrix that stands for this conductance and the capacitance.
    double entry(double conductance) const;
    // Follows the current-voltage curve to this voltage. True if that changed the matrix.
    bool   update_value(double v);
    void   follow_voltage(double v); // the same for noiseCurve
    double supercurrent(double phase, double scale = 1.0) const;
    double noise_current(double time);
};

struct VoltageSource : Element { int64_t source = 0; double lastPhase = 0.0; };
struct PhaseSource : Element { int64_t source = 0; };

struct TransmissionLine : Element {
    Port                             port2;
    int64_t                          current2   = 0;
    double                           delay      = 0.0; // in seconds
    double                           exactSteps = 0.0;
    int64_t                          steps      = 0;     // rounded
    bool                             fractional = false; // calculated with exactSteps
    std::shared_ptr<const LineModel> lossModel;
    std::shared_ptr<const LineLoss>  loss;
    std::optional<double>            temperature;
    std::array<Boxed<WhiteNoise>, 2> noise;            // current of Z0 at this temperature, for each end
    std::array<LineFilterState, 2>   wave, noiseWave;  // of the reference solver, by the end where they arrive
    std::array<double, 2>            last{}, before{}; // phase of each port one and two steps ago

    bool within_step() const { return fractional && exactSteps < 1.0; }
};

struct VCCS : Element { Port port2; double lastPhase = 0.0; }; // port2 controls it
struct CCCS : Element { Port port2; };                         // the current through port2 controls it
struct VCVS : Element { Port port2; };
struct CCVS : Element { Port port2; int64_t current2 = 0; double lastPhase = 0.0; };

struct CurrentSource {
    std::string label;
    Port        port;
    int64_t     source = 0;
};

using Device = std::variant<Resistor, Inductor, Capacitor, JJ, VoltageSource, PhaseSource, TransmissionLine, VCCS, CCCS, VCVS, CCVS>;

struct Components {
    std::vector<Device>                         devices;
    std::vector<CurrentSource>                  currentsources;
    std::vector<std::pair<tokens_t, string_o>>  mutualinductances;

    template <class T> T& add() {
        indices_[kind<T>()].push_back(static_cast<int64_t>(devices.size()));
        return std::get<T>(devices.emplace_back(std::in_place_type<T>));
    }
    // Where the devices of one kind are.
    template <class T> const std::vector<int64_t>& of() const { return indices_[kind<T>()]; }
    template <class T> const T& get(int64_t index) const { return std::get<T>(devices[static_cast<size_t>(index)]); }
    template <class T> T&       get(int64_t index) { return std::get<T>(devices[static_cast<size_t>(index)]); }
    template <class T> const T& nth(size_t n) const { return get<T>(of<T>().at(n)); }
    template <class T> T&       nth(size_t n) { return get<T>(of<T>().at(n)); }

  private:
    template <class T, size_t K = 0> static constexpr size_t kind() {
        if constexpr (std::is_same_v<T, std::variant_alternative_t<K, Device>>) { return K; } else { return kind<T, K + 1>(); }
    }
    std::array<std::vector<int64_t>, std::variant_size_v<Device>> indices_;
};

// Creates the devices of the netlist. The matrix already knows its nodes.
void create_devices(Input& iObj, Matrix& mObj);
// Adds the mutual inductances to the stamps of the inductors, and checks them.
void couple_inductors(const Input& iObj, Components& components);

} // namespace josaic::engine

#endif // JOSAIC_DEVICES_HPP
