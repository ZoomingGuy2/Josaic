// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "Errors.hpp"
#include "FileNames.hpp"
#include "Function.hpp"
#include "Misc.hpp"
#include "Parameters.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>

namespace josaic::engine {
namespace {

// The values between the parentheses.
struct Values {
    const tokens_t& words;
    const Input&    input;
    const string_o& subckt;

    size_t size() const { return words.size(); }
    double at(size_t k) const { return parse_param(words.at(k), input.parameters, subckt); }
    double at(size_t k, double usual) const { return k < size() ? at(k) : usual; }
    double timestep() const { return input.transSim.tstep; }
    double stop() const { return input.transSim.tstop; }
    void   expect(size_t least, size_t most, const std::string& waveform, const std::string& definition) const {
        if (size() < least || size() > most) { fail::argument_count(waveform, waveform + definition, std::to_string(size())); }
    }
    void warn_without_effect(double size, const std::string& waveform, const std::string& quantity) const {
        if (input.argVerb && size == 0.0) { warn::no_effect(waveform, quantity); }
    }
};

// (0 V0 T1 V1 T2 V2 ... Tn Vn)
template <class Shape> Function points(const Values& v) {
    if (v.size() < 2 || v.size() % 2 != 0) {
        fail::with("Function", "Total values specified do not match the timesteps specified.\n" + std::to_string(v.size()) + (v.size() == 1 ? " number" : " numbers")
                                   + " specified.\nPlease refer to the PWL definition:\nPWL(0 V0 T1 V1 T2 V2 ... Tn Vn)");
    }
    Shape        shape;
    const double first = v.at(0), start = v.at(1);
    if (!std::isfinite(first) || first < 0.0 || !std::isfinite(start)) {
        fail::piecewise("First time must be finite and non-negative; amplitudes must be finite");
    }
    if (first != 0.0) {
        warn::with("Function", "The first time of a PWL or PWS source is " + v.words[0] + " instead of 0.\nUntil then the source has its first value.");
        shape.times.push_back(0.0);
        shape.values.push_back(start);
    }
    shape.times.push_back(first);
    shape.values.push_back(start);
    for (size_t i = 2; i < v.size(); i += 2) {
        const double time = v.at(i), value = v.at(i + 1);
        if (!std::isfinite(time) || !std::isfinite(value)) { fail::piecewise("Time/value pairs must be finite"); }
        if (time < shape.times.back()) { fail::piecewise("Times must not decrease, but " + v.words[i] + " comes after " + v.words[i - 2]); }
        shape.times.push_back(time);
        shape.values.push_back(value);
    }
    return {shape};
}

Function pulse(const Values& v) {
    v.expect(2, std::string::npos, "PULSE", "(V1 V2 [TD [TR [TF [PW [PER]]]]])");
    if (v.size() > 7) { fail::pulse("Expected at most 7 arguments"); }
    const Pulse p{v.at(0), v.at(1), v.at(2, 0.0), v.at(3, v.timestep()), v.at(4, v.timestep()), v.at(5, v.stop()), v.at(6, v.stop())};
    const auto  time = [](double t) { return std::isfinite(t) && t >= 0; };
    if (!std::isfinite(p.low) || !std::isfinite(p.high) || !time(p.delay) || !time(p.rise) || !time(p.fall) || !time(p.width)
        || !time(p.period) || p.period == 0) {
        fail::pulse("Amplitudes must be finite; TD/TR/TF/PW must be finite and nonnegative; PER must be finite and positive");
    }
    return {p};
}

Function sine(const Values& v) {
    const std::string definition = "(VO VA [FREQ [TD [THETA [PHASE_DEG [NCYCLES]]]]])";
    v.expect(2, 7, "SIN", definition);
    const double offset = v.at(0), amplitude = v.at(1);
    v.warn_without_effect(amplitude, "SIN", "amplitude");
    const Sine s{offset, amplitude, v.at(2, v.stop() > 0.0 ? 1.0 / v.stop() : 0.0), v.at(3, 0.0), v.at(4, 0.0),
                 v.at(5, 0.0) * (Constants::PI / 180.0), v.at(6, 0.0)};
    if (s.cycles > 0.0 && s.frequency <= 0.0) { fail::argument_count("SIN", "SIN" + definition, "NCYCLES requires positive FREQ"); }
    return {s};
}

Function exponential(const Values& v) {
    v.expect(2, std::string::npos, "EXP", "(V1 V2 [TD1 [TAU1 [TD2 [TAU2]]]])");
    return {Exponential{v.at(0), v.at(1), v.at(2, 0.0), v.at(3, v.timestep()), v.at(4, v.timestep()), v.at(5, v.timestep())}};
}

// The first line of the file, which is relative to the netlist. Its name may be in lower case.
std::string read_samples(const Values& v) {
    auto path = FileNames::path(v.words[0]);
    if (path.is_relative()) { path = FileNames::path(v.input.fileParentPath.value_or(".")) / path; }
    if (!std::filesystem::exists(path)) {
        auto name = FileNames::text(path.filename());
        std::transform(name.begin(), name.end(), name.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        path = path.parent_path() / FileNames::path(name);
        if (!std::filesystem::exists(path)) { fail::custom_file(FileNames::text(path) + " (requested " + v.words[0] + ")"); }
    }
    std::ifstream file(std::filesystem::absolute(path));
    std::string   line;
    if (!file.good()) { fail::custom_file(line); }
    std::getline(file, line);
    return line;
}

// Half the second derivatives of the cubic spline through values at equal distances, with none at its ends.
std::vector<double> natural_curvatures(const std::vector<double>& values, double spacing) {
    const size_t        last = values.size() - 1;
    std::vector<double> c(last + 1, 0.0), factor(last + 1, 0.0);
    // c[k-1] + 4 c[k] + c[k+1] = 3 / spacing^2 * (values[k-1] - 2 values[k] + values[k+1])
    for (size_t k = 1; k < last; ++k) {
        const double change = (values[k + 1] - values[k]) / spacing - (values[k] - values[k - 1]) / spacing;
        factor[k] = 1.0 / (4.0 - factor[k - 1]);
        c[k]      = (3.0 * change / spacing - c[k - 1]) * factor[k];
    }
    for (size_t k = last; k-- > 1;) { c[k] -= factor[k] * c[k + 1]; }
    return c;
}

void read_values(Samples& s, const Values& v, double scale) {
    const auto& file  = v.words[0];
    const auto  words = Misc::tokenize(read_samples(v), " ,;\t\r\n");
    if (words.empty() || (s.between == Samples::Between::Cubic && words.size() < 3)) {
        fail::custom("Waveform " + file + " needs at least one sample, or three samples for cubic interpolation");
    }
    if (!std::isfinite(s.delay + static_cast<double>(words.size()) * s.spacing)) { fail::custom("Waveform duration is not finite: " + file); }
    for (const auto& word : words) {
        s.values.push_back(Misc::modifier(word) * scale);
        if (!std::isfinite(s.values.back())) { fail::custom("Waveform samples must be finite: " + file); }
    }
}

Function custom(const Values& v) {
    v.expect(2, 6, "CUS", "(WaveFile.dat TS [SF [IM [TD [PER]]]])");
    const double spacing = v.at(1), scale = v.at(2, 1.0), method = v.at(3, 1.0), delay = v.at(4, 0.0), periodic = v.at(5, 0.0);
    const bool   timed   = std::isfinite(spacing) && spacing > 0.0 && std::isfinite(delay) && delay >= 0.0 && delay + spacing > delay;
    if (!timed || !std::isfinite(scale) || (periodic != 0.0 && periodic != 1.0)) {
        fail::custom("TS must be finite and positive, SF finite, TD finite and non-negative, and PER either 0 or 1");
    }
    if (method != 0.0 && method != 1.0 && method != 2.0) {
        fail::with("Function", "CUS waveform has unknown interpolation method.\n" + Misc::vector_to_string(v.words) + " specified.\nProgram will terminate.");
    }
    v.warn_without_effect(scale, "CUS", "scale factor");
    Samples s{{}, {}, spacing, delay, static_cast<Samples::Between>(static_cast<int>(method)), periodic != 0.0};
    read_values(s, v, scale);
    if (s.between == Samples::Between::Cubic) { s.curvatures = natural_curvatures(s.values, spacing); }
    return {s};
}

Function white_noise(const Values& v) {
    if (v.size() > 3) { fail::noise("NOISE accepts at most 3 arguments"); }
    const double bandwidth = v.input.neB;
    const double usual     = bandwidth != 0.0 ? Noise::determine_sampling_interval(bandwidth, v.timestep()) : v.timestep();
    const double amplitude = v.at(0), delay = v.at(1, 0.0), interval = v.at(2, usual);
    if (!std::isfinite(amplitude) || amplitude < 0.0 || !std::isfinite(delay) || delay < 0.0 || !std::isfinite(interval)
        || interval <= 0.0 || !(delay + interval > delay)) {
        fail::noise("ASD and delay must be non-negative; TSTEP must be finite and positive");
    }
    WhiteNoise noise(amplitude, delay, std::max(interval, v.timestep()));
    v.warn_without_effect(amplitude, "NOISE", "amplitude");
    return {noise};
}

// The delay and what follows it are at `rest`.
ColoredNoise::Shape colored_shape(const Values& v, double unit, size_t rest) {
    if (v.size() < 2) { fail::argument_count("NOISE", "NOISE(VA [TD [TSTEP]])", std::to_string(v.size())); }
    ColoredNoise::Shape s{unit * v.at(0), v.at(1), v.at(rest, 0.0), v.at(rest + 1, v.timestep()), v.at(rest + 2, v.stop()), 48};
    const double        count = v.at(rest + 3, s.processes);
    if (!std::isfinite(count) || std::floor(count) != count || count < 4.0 || count > 512.0) { fail::noise("N must be an integer from 4 to 512"); }
    s.processes = static_cast<int>(count);
    if (s.longest == 0.0) { s.longest = v.stop(); }
    const auto usable = [](double x) { return std::isfinite(x) && x >= 0.0; };
    if (!usable(s.amplitude) || !usable(s.exponent) || s.exponent > 2.0 || !usable(s.delay) || !usable(s.interval) || s.interval == 0.0
        || !usable(s.longest) || s.longest == 0.0 || !(s.delay + s.interval > s.delay)) {
        fail::noise("ASD and delay must be non-negative; alpha must be in [0,2]; timing must be finite and positive");
    }
    s.interval = std::max(s.interval, v.timestep());
    return s;
}
// (A ALPHA [TD [TSTEP [TCORR [N]]]]), A: density at 1 Hz
Function colored_noise(const Values& v) {
    if (v.size() > 6) { fail::noise("PNOISE/ICNOISE accepts at most 6 arguments"); }
    return {ColoredNoise(colored_shape(v, 1.0, 2))};
}
// (A ALPHA [PHIDC [TD [TSTEP [TCORR [N]]]]]) in flux quanta, as a phase
Function flux_noise(const Values& v) {
    if (v.size() > 7) { fail::noise("FNOISE accepts at most 7 arguments"); }
    const auto   shape    = colored_shape(v, 2.0 * Constants::PI, 3);
    const double constant = v.at(2, 0.0);
    if (!std::isfinite(constant)) { fail::noise("PHIDC must be finite"); }
    return {ColoredNoise(shape, 2.0 * Constants::PI * constant)};
}

const std::map<std::string, Function (*)(const Values&)> waveforms = {
    {"PWL", points<Lines>}, {"PWS", points<Swings>},   {"PULSE", pulse},          {"SIN", sine},          {"SINE", sine},           {"EXP", exponential},
    {"CUS", custom},        {"NOISE", white_noise},    {"PNOISE", colored_noise}, {"FNOISE", flux_noise}, {"ICNOISE", colored_noise}};

const char* const separators = " \t,";

tokens_t words(const std::string& text, size_t first, size_t last) { return Misc::tokenize(text.substr(first, last - first), separators); }
std::string joined(const tokens_t& list) { return Misc::trim(Misc::vector_to_string(list)); }
bool in_word(unsigned char c) { return std::isalnum(c) || c == '_'; }

// Behind "DC" or "DC =" at the given position, or none if that isn't there.
std::optional<size_t> behind_dc(const std::string& text, size_t begin) {
    if (text.compare(begin, 2, "DC") != 0 || (begin + 2 < text.size() && in_word(text[begin + 2]))) { return std::nullopt; }
    begin = text.find_first_not_of(separators, begin + 2);
    return begin != std::string::npos && text[begin] == '=' ? text.find_first_not_of(separators, begin + 1) : begin;
}
// The parenthesis that closes the one at `open`, or the end.
size_t closing(const std::string& text, size_t open) {
    int depth = 0;
    for (size_t k = open; k < text.size(); ++k) {
        depth += (text[k] == '(') - (text[k] == ')');
        if (depth == 0) { return k; }
    }
    return text.size();
}
} // namespace

// "DC 0 SIN(0 1M 5G)" is a waveform, "2*(IB+1U)", "DC SQRT(2)" and "1M (bias)" are constants. What follows a semicolon
// is meant as a comment.
SourceDefinition::SourceDefinition(const std::string& definition) {
    const std::string text = definition.substr(0, definition.find(';')), upper = Misc::upper(text);
    size_t            begin = upper.find_first_not_of(separators);
    if (begin == std::string::npos) { return; }
    const auto dc = behind_dc(upper, begin);
    begin = dc.value_or(begin);
    if (begin == std::string::npos) { return; }
    const size_t open   = text.find('(', begin);
    tokens_t     others = open == std::string::npos ? tokens_t{} : words(upper, begin, open);
    const auto   names  = [&](const std::string& word) {
        return !std::isdigit(static_cast<unsigned char>(word.front())) && std::all_of(word.begin(), word.end(), in_word) && (!dc || waveforms.count(word) != 0);
    };
    if (others.empty() || !names(others.back())) {
        others = words(text, begin, text.size());
        values = others.front();
        others.erase(others.begin());
        unused = joined(others);
        return;
    }
    name = others.back();
    others.pop_back();
    // SPICE has the value for the operating point here, which a transient analysis does not need.
    if (others.size() == 1) { others.clear(); }
    const size_t end = closing(text, open);
    closed = end < text.size();
    values = text.substr(open + 1, end - open - 1);
    if (closed) {
        const auto after = words(text, end + 1, text.size());
        others.insert(others.end(), after.begin(), after.end());
    }
    unused = joined(others);
}

Function parse_function(const std::string& definition, const Input& iObj, const string_o& subckt, const std::string& line) {
    const SourceDefinition source(definition);
    const auto explained = [&](const std::string& reason) { return reason + "\nLine: " + Misc::trim(line.empty() ? definition : line); };
    if (source.name.empty()) {
        if (source.values.empty()) { fail::source(explained("The source has no value.")); }
        const auto word = Misc::upper(source.values);
        if (waveforms.count(word) != 0 && !source.unused.empty()) { fail::source(explained("The values of " + word + " have to be in parentheses.")); }
        const double value = parse_param(source.values, iObj.parameters, subckt);
        if (std::isnan(value)) { fail::source(explained(source.values + " is not a value.")); }
        return {Constant{value}};
    }
    const auto waveform = waveforms.find(source.name);
    if (waveform == waveforms.end()) { fail::source(explained("There is no waveform called " + source.name + ".")); }
    const tokens_t words = Misc::tokenize(source.values, " ,");
    if (!source.closed || words.empty()) {
        fail::with("Function", explained("The parentheses of " + source.name + (source.closed ? " are empty." : " are not closed.")));
    }
    return waveform->second({words, iObj, subckt});
}

} // namespace josaic::engine
