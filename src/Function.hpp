// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_FUNCTION_HPP
#define JOSAIC_FUNCTION_HPP

#include "Input.hpp"
#include "Noise.hpp"
#include "Rng.hpp"

#include <memory>
#include <optional>
#include <vector>

namespace josaic::engine {

enum class FunctionType {
    PWL      = 0,
    PULSE    = 1,
    SINUSOID = 2,
    CUS      = 3,
    NOISE    = 4,
    PWS      = 5,
    DC       = 6,
    EXP      = 7,
    PNOISE   = 8,
    FNOISE   = 9,
    ICNOISE  = 10
};

struct PNoiseState {
    // User parameters
    double              A1    = 0.0; // ASD at 1 Hz [units/sqrt(Hz)]
    double              alpha = 1.0; // exponent
    double              td    = 0.0; // start delay [s]
    double              dt    = 0.0; // noise update interval [s]
    double              tcorr = 0.0; // correlation time [s]
    int                 N     = 48;  // number of OU processes

    // Derived band limits
    double              fL    = 0.0; // ~ 1/tcorr
    double              fH    = 0.0; // ~ 1/(2*dt)

    // OU bank (all length N)
    std::vector<double> tau; // time constants [s]
    std::vector<double> a;   // exp(-dt/tau)
    std::vector<double> b;   // sqrt(var*(1-a^2))
    std::vector<double> var; // stationary variances
    std::vector<double> y;   // current states

    // Helpful for debug/verification
    double              scale = 1.0; // variance scaling applied to base weights
    double              S1Hz  = 0.0; // continuous-OU diagnostic PSD at 1 Hz, before sampling/interpolation
};

// What follows the nodes of a source: "[DC] value" or "name(values)".
struct SourceDefinition {
    std::string name;          // of the waveform, in capitals; empty for a constant
    std::string values;        // the constant, or what stands between the parentheses
    std::string unused;        // words that belong to neither
    bool        closed = true; // the parentheses
    explicit SourceDefinition(const std::string& definition);
};

class Function {
  public:
    Function(const Function& other);
    Function& operator=(const Function& other);
    Function(Function&&) noexcept = default;
    Function& operator=(Function&&) noexcept = default;
    ~Function() = default;

    struct NoiseInterpolation {
        double time,begin=0.0,end=0.0,fraction=0.0;
        bool valid=false;
    };
    // State of a random source: after `delay`, a straight line between numbers,
    // one per `interval`. Those of a NOISE source are normal deviates divided by `scale`.
    struct NoiseLine { double from, to, begin, end, delay, interval, scale; };

  private:
    FunctionType               fType_ = FunctionType::PWL;
    NoiseStream                stream_ = NoiseStream::Thermal;
    std::vector<double>        timeValues_;
    std::vector<double>        ampValues_;
    std::vector<double>        miscValues_;
    std::unique_ptr<PNoiseState> pnoise_;
    std::vector<NoiseStage>    stages_; // of a NOISE source: they make it quantum noise
    size_t                    segment_ = 0;
    size_t                    find_segment(double x);

    void                       parse_pwl(const tokens_t& t, const Input& iObj, const string_o& s);
    void                       parse_pulse(const tokens_t& t, const Input& iObj, const string_o& s);
    void                       parse_sin(const tokens_t& t, const Input& iObj, const string_o& s);
    void                       parse_cus(const tokens_t& t, const Input& iObj, const string_o& s);
    void                       parse_noise(const tokens_t& t, const Input& iObj, const string_o& s);
    void                       initialize_pnoise(PNoiseState& state);
    void                       parse_pnoise(const tokens_t& t, const Input& iObj, const string_o& s);
    void                       parse_fnoise(const tokens_t& t, const Input& iObj, const string_o& s);
    void                       parse_icnoise(const tokens_t& t, const Input& iObj, const string_o& s);
    void                       parse_exp(const tokens_t& t, const Input& iObj, const string_o& s);
    double                     return_pwl(double& x);
    double                     return_pulse(double& x);
    double                     return_sin(double& x);
    double                     return_cus(double& x);
    double                     return_noise(double& x,NoiseInterpolation* scratch=nullptr);
    double                     draw(double denominator);
    double                     return_pnoise(double& x);
    double                     return_fnoise(double& x);
    double                     return_icnoise(double& x);
    double                     return_pws(double& x);
    double                     return_dc();
    double                     return_exp(double& x);

  public:
    Function() {};
    // Noise current of a resistance, with one random number per interval. Without a temperature it is white, with one
    // it is quantum noise. `amplitude` is the spectral density at low frequencies.
    static Function            resistance_noise(double amplitude, double interval, std::optional<double> quantumTemperature = std::nullopt,
                                                NoiseStream stream = NoiseStream::Thermal);
    // Further stages for the numbers of a resistance_noise(), before the first of them is used.
    void                       shape_noise(const std::vector<NoiseStage>& stages);
    // Relative fluctuation of a critical current with the power density `power` / f from 1 Hz up.
    static Function            flicker_noise(double power, double step);
    // Messages show the line, if it is given, instead of the definition alone.
    void                       parse_function(const std::string& definition, const Input& iObj, const string_o& subckt, const std::string& line = "");
    double                     value(double x);
    // These functions hold a constant value at and after the returned time.
    std::optional<double>      constant_after() const;
    bool                       zero_before_start() const;
    // The value stays exactly as it is at x from x up to (not including) the
    // returned time; x itself if nothing is known.
    double                     held_until(double x) const;
    std::optional<NoiseLine>   noise_line() const;
    const std::vector<NoiseStage>& stages() const { return stages_; }
    bool                       automatic_flicker() const { return stream_ == NoiseStream::Flicker; }
    double                     thermal_value(NoiseInterpolation& scratch);
    bool stochastic() const {
        return fType_ == FunctionType::NOISE || fType_ == FunctionType::PNOISE
            || fType_ == FunctionType::FNOISE || fType_ == FunctionType::ICNOISE;
    }
    void                       ampValues(std::vector<double> values);

    std::vector<double>&       ampValuesRef() { return ampValues_; }

    const std::vector<double>& ampValues() const { return ampValues_; }

    void                       clearMisc() { miscValues_.clear(); segment_ = 0; }



}; // class Function

} // namespace josaic::engine

#endif // JOSAIC_FUNCTION_HPP
