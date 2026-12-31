// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

// What to tell somebody whose netlist or settings do something else than they expect.

#include "Advice.hpp"

#include "Constants.hpp"
#include "Errors.hpp"
#include "Function.hpp"
#include "LineLoss.hpp"
#include "Misc.hpp"
#include "Noise.hpp"
#include "Parameters.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <iomanip>
#include <limits>
#include <locale>
#include <set>
#include <sstream>

using namespace josaic::engine;

namespace {

std::string number(double x) {
    std::ostringstream text;
    text.imbue(std::locale::classic());
    if (std::fabs(x) >= 1000) { text << std::fixed << std::setprecision(0) << x; } else { text << std::setprecision(3) << x; }
    return text.str();
}
double plasma_frequency(const JJ& d) { return std::sqrt(std::fabs(d.model.ic) / (Constants::SIGMA * d.model.c)); } // in radians per second
// How many radians a junction with this conductance oscillates before it calms down.
double quality(const JJ& d, double conductance) { return plasma_frequency(d) * d.model.c / conductance; }
constexpr double ringing = 3; // quality above which a junction counts as hardly damped

// How strongly the circuit around a junction damps it. An inductor in the way is no obstacle, but what lies behind two
// of them or behind the supply has little effect.
class Surroundings {
    struct Way { int64_t to; bool passes; double value; size_t device; }; // an inductor lets the current pass; anything else ends in a resistance
    std::vector<std::vector<Way>> ways;                                   // per node

    void add(const std::optional<int64_t>& a, const std::optional<int64_t>& b, bool passes, double value, size_t device) {
        for (const auto& [from, to] : {std::pair(a, b), std::pair(b, a)}) {
            if (!from) { continue; }
            if (ways.size() <= static_cast<size_t>(*from)) { ways.resize(*from + 1); }
            ways[*from].push_back({to.value_or(-1), passes, value, device});
        }
    }
    // Seen from a node, for the junction `self`: without the device that led here, behind this inductance.
    struct Junction { size_t self; double omega; };
    double from(int64_t node, const Junction& j, size_t before, double inductance, int depth) const {
        constexpr size_t supply = 16; // more devices than that at one node
        if (static_cast<size_t>(node) >= ways.size()) { return 0; }
        double sum = 0;
        for (const auto& w : ways[node]) {
            if (w.device == j.self || w.device == before) { continue; }
            if (!w.passes) { sum += std::real(1.0 / std::complex<double>(w.value, j.omega * inductance)); }
            else if (depth > 0 && w.to >= 0 && ways[w.to].size() <= supply) { sum += from(w.to, j, w.device, inductance + w.value, depth - 1); }
        }
        return sum;
    }

  public:
    explicit Surroundings(const Components& c) {
        for (const auto k : c.of<Inductor>()) { const auto& d = c.get<Inductor>(k); add(d.port.positive, d.port.negative, true, d.value, k); }
        for (const auto k : c.of<Resistor>()) { const auto& d = c.get<Resistor>(k); add(d.port.positive, d.port.negative, false, d.value, k); }
        for (const auto k : c.of<JJ>()) { // with a shunt that is part of the model; others only move along
            const auto& d = c.get<JJ>(k);
            if (d.model.c > 0 && quality(d, d.leak()) < ringing) { add(d.port.positive, d.port.negative, false, 1 / d.leak(), k); }
        }
        for (const auto k : c.of<TransmissionLine>()) {
            const auto& d = c.get<TransmissionLine>(k);
            add(d.port.positive, d.port.negative, false, d.value, k);
            add(d.port2.positive, d.port2.negative, false, d.value, k);
        }
    }
    // Conductance across a junction, at a frequency
    double damping(const JJ& d, size_t index, double omega) const {
        double sum = d.leak();
        for (const auto& node : {d.port.positive, d.port.negative}) { if (node) { sum += from(*node, {index, omega}, index, 0, 2); } }
        return sum;
    }
};

// Share of the noise power that is left of frequency f, with one random number per interval and straight lines between.
double kept(double f, double interval) {
    const double x = Constants::PI * f * interval, s = x < 1e-6 ? 1 : std::sin(x) / x;
    return x < Constants::PI ? s * s * s * s : 0;
}
// The integration with a finite step damps an oscillation too, by this rate.
double numerical_damping(double omega, double step) { return omega * std::pow(omega * step, 3) / 4; }

// The largest of the numbers 1, 2, 2.5, 5, 10, ... times 10^k for which `good` holds, from `start` down.
template <class Test> double round_number_below(double start, double floor, Test good) {
    for (int decade = static_cast<int>(std::ceil(std::log10(start))); std::pow(10.0, decade) >= floor; --decade) {
        for (const double digit : {5.0, 2.5, 2.0, 1.0}) { const double x = digit * std::pow(10.0, decade); if (x <= start * (1 + 1e-9) && good(x)) { return x; } }
    }
    return 0;
}

} // namespace

namespace {
// Says so when temperatures look like thousands of kelvin. noisy: whether there is any noise.
std::string hot_parts(const Components& c, bool& noisy) {
    size_t hot = 0;
    double temperature = 0;
    std::string where;
    const auto look = [&](const auto& device) {
        if (!device.temperature || !(*device.temperature > 0)) { return; }
        noisy = true;
        if (*device.temperature < 1000) { return; }
        if (!hot++) { where = device.label; temperature = *device.temperature; }
    };
    for (const auto k : c.of<JJ>()) { look(c.get<JJ>(k)); }
    for (const auto k : c.of<Resistor>()) { look(c.get<Resistor>(k)); }
    for (const auto k : c.of<TransmissionLine>()) { if (c.get<TransmissionLine>(k).loss) { look(c.get<TransmissionLine>(k)); } }
    if (!hot) { return {}; }
    return "The noise of " + where + (hot > 1 ? " and " + std::to_string(hot - 1) + " more" : "") + " is that of a temperature of " + number(temperature) + " kelvin.\nA K after a number means a factor of 1000, so 4.2 kelvin are written as .temp 4.2 or TEMP=4.2.";
}

// Whether the bandwidth of the noise and the timestep suit the junctions.
class NoiseCheck {
    const Components& c;
    const Input&      input;
    const double      step;
    struct Worst {
        size_t count = 0; const JJ* junction = nullptr; double share = 2, f = 0;
        void note(const JJ& d, double kept, double frequency, double enough) {
            if (kept >= enough) { return; }
            ++count;
            if (kept < share) { share = kept; junction = &d; f = frequency; }
        }
    } free, damped; // free: with little damping
    std::optional<Surroundings> around;
    double fastest = 0, slowestLoss = 1e300, highest = 0;
    size_t all = 0;

    void look(int64_t k, const JJ& d) {
        ++all;
        const double interval = Noise::determine_sampling_interval(d.bandwidth, step, input.noiseKinds.quantum);
        // The inductors of a circuit raise the frequency of a junction, typically by a factor of 1.6.
        const double omega = 1.6 * plasma_frequency(d);
        double conductance = d.leak();
        if (quality(d, conductance) > ringing) { if (!around) { around.emplace(c); } conductance = around->damping(d, k, omega); }
        // With little damping, all of the noise that matters is at the junction's own frequency, and it builds up over many periods.
        const double Q = quality(d, conductance);
        if (Q > ringing) {
            const double loss = conductance / (2 * d.model.c), f = omega / (2 * Constants::PI);
            free.note(d, kept(f, interval) / (1 + numerical_damping(omega, step) / loss), f, 0.93);
            fastest = std::max(fastest, omega);
            slowestLoss = std::min(slowestLoss, loss);
        } else {
            const double f = std::min(1.0, Q) * plasma_frequency(d) / (2 * Constants::PI);
            damped.note(d, kept(f, interval), f, 0.5);
            highest = std::max(highest, f);
        }
    }
    static std::string percent(double share) { return share < 0.01 ? std::string("less than 1%") : "about " + number(std::round(100 * share)) + "%"; }
    // What to change, as " Better: ..." after a separator, if there is anything.
    std::string remedy(const char* separator, double interval, double better) const {
        const double neb = 1 / (3 * interval);
        std::string s;
        if (neb > 1 / (3 * std::max(step, 1 / (3 * input.neB))) * (1 + 1e-6)) { s = ".neb " + (neb < 0.999e12 ? number(neb / 1e9) + "G" : number(neb / 1e12) + "T"); }
        if (better < step * (1 - 1e-6)) { s += (s.empty() ? "" : " and ") + std::string("a timestep of ") + number(better * 1e12) + " ps (first value of .tran)"; }
        return s.empty() ? s : separator + ("Better: " + s + ".");
    }
    static double interval_for(double f, double enough) { // that of a round .neb
        for (double decade = 1e9; decade < 1e18; decade *= 10) { for (const double digit : {1.0, 2.0, 5.0}) { if (kept(f, 1 / (3 * digit * decade)) >= enough) { return 1 / (3 * digit * decade); } } }
        return 1e-18;
    }

  public:
    NoiseCheck(const Components& components, const Input& iObj) : c(components), input(iObj), step(iObj.transSim.tstep) {
        for (const auto k : c.of<JJ>()) {
            const auto& d = c.get<JJ>(k);
            if (d.temperature && *d.temperature > 0 && d.model.c > 0 && d.model.ic != 0) { look(k, d); }
        }
    }
    std::string text() const {
        if (free.count) {
            const double interval = interval_for(fastest / (2 * Constants::PI), 0.985);
            const double better = round_number_below(std::min(step, interval), 1e-18, [&](double h) { return numerical_damping(fastest, h) <= 0.03 * slowestLoss; });
            return "Noise comes out too weak in " + std::to_string(free.count) + " of " + std::to_string(all) + " junctions. They have little damping, so nearly all of their noise is at their own frequency.\n"
                + free.junction->label + ", at about " + number(free.f / 1e9) + " GHz, gets " + percent(free.share) + " of its noise power with these settings." + remedy(" ", interval, better);
        }
        if (!damped.count) { return {}; }
        const double interval = interval_for(highest, 0.9), better = round_number_below(std::min(step, interval), 1e-18, [](double) { return true; });
        return "The bandwidth of the noise is too small for " + std::to_string(damped.count) + " of " + std::to_string(all) + " junctions. " + damped.junction->label + ", for example, responds up to about "
            + number(damped.f / 1e9) + " GHz, where " + percent(damped.share) + " of the noise power is left." + remedy("\n", interval, better);
    }
};
} // namespace

std::string Advice::noise(const Components& c, const Input& iObj) {
    bool noisy = false;
    const auto hot = hot_parts(c, noisy);
    const auto& kinds = iObj.noiseKinds;
    if (!noisy && (kinds.quantum || kinds.shot || kinds.flicker)) { return "There is no noise, because .option noise= only chooses its kind and nothing in this netlist has a temperature.\nAdd .temp 4.2 for the noise at 4.2 K."; }
    const auto weak = noisy ? NoiseCheck(c, iObj).text() : std::string();
    return hot + (hot.empty() || weak.empty() ? "" : "\n") + weak;
}

// Delays are rounded to whole steps. That is harmless for a line of many steps, but it can stretch a chain of short
// segments a lot. Says so when the lines that are more than 10% off add up to more than a step and more than 0.1 ps.
std::string Advice::rounded_lines(const Components& components, const Input& iObj) {
    const double step = iObj.transSim.tstep;
    const auto rounded = [](double delay, double h) { return std::max(1.0, std::round(delay / h)) * h; };
    const TransmissionLine* worst = nullptr;
    double worstError = 0, total = 0;
    size_t count = 0;
    std::vector<double> delays;
    for (const auto k : components.of<TransmissionLine>()) {
        const auto& line = components.get<TransmissionLine>(k);
        if (line.fractional || line.loss || !(line.delay > 0)) { continue; }
        delays.push_back(line.delay);
        const double difference = std::fabs(static_cast<double>(line.steps) * step - line.delay), error = difference / line.delay;
        if (error <= 0.1) { continue; }
        ++count;
        total += difference;
        if (error > worstError) { worstError = error; worst = &line; }
    }
    if (!worst || total <= std::max(step, 1e-13)) { return {}; }
    // The largest round step that keeps every line within 1% of its delay, if there is one of at least 1 fs.
    double better = 0;
    for (int decade = 0; decade >= -15 && better == 0; --decade) {
        for (const double digit : {5.0, 2.0, 1.0}) {
            const double candidate = digit * std::pow(10.0, decade);
            if (candidate >= step || candidate < 0.999e-15) { continue; }
            if (std::all_of(delays.begin(), delays.end(), [&](double delay) { return std::fabs(rounded(delay, candidate) - delay) <= 0.01 * delay; })) { better = candidate; break; }
        }
    }
    const auto ps = [](double seconds) { std::ostringstream text; text.imbue(std::locale::classic()); text << std::setprecision(4) << seconds * 1e12 << " ps"; return text.str(); };
    const std::string exact = "the option -A, which uses the exact delays at any timestep";
    return "Delays are rounded to whole timesteps of " + ps(step) + ". That makes " + std::to_string(count) + " of " + std::to_string(components.of<TransmissionLine>().size())
        + " transmission lines more than 10% too long or too short, by " + ps(total) + " in total.\nFor example, " + worst->label + " takes "
        + ps(static_cast<double>(worst->steps) * step) + " instead of " + ps(worst->delay) + ". Along lines in series such errors add up.\n"
        + (better > 0 ? "A timestep of " + ps(better) + " (first value of .tran) keeps every line within 1%. So does " + exact + "." : "This does not happen with " + exact + ".");
}

// The losses of a line need a delay of a few steps.
std::string Advice::short_lossy_lines(const Components& components, const Input& iObj) {
    size_t count = 0;
    double shortest = std::numeric_limits<double>::infinity();
    std::string label;
    for (const auto k : components.of<TransmissionLine>()) {
        const auto& line = components.get<TransmissionLine>(k);
        if (!line.lossModel || line.loss) { continue; }
        ++count;
        if (line.delay < shortest) { shortest = line.delay; label = line.label; }
    }
    if (!count) { return {}; }
    std::ostringstream text;
    text.imbue(std::locale::classic());
    text << "Lines shorter than 2.5 timesteps have no losses. That leaves out those of " << count << " of " << components.of<TransmissionLine>().size() << " transmission lines.\nThe shortest one, "
         << label << ", takes " << std::setprecision(4) << shortest * 1e12 << " ps, at a timestep of " << iObj.transSim.tstep * 1e12 << " ps. The losses of such a line are small, but they add up if many are in series.";
    return text.str();
}

// An element reads its nodes, a value and a few attributes. Whatever else its line contains has no effect, although
// "R1 1 0 2 * RX" and "I1 0 1 DC 1m * bias" look as if it had. Says so once, with the first few lines as examples.
// NFREE after a resistance is a mark of some layout tools, like FCHECK after an inductance.
namespace {
struct Words { std::string used, unused; };

// The words from the given one on, except these attributes.
Words after(const tokens_t& tokens, size_t first, std::initializer_list<const char*> attributes) {
    if (tokens.size() <= first) { return {}; }
    Words words{tokens[first - 1], ""};
    for (size_t k = first; k < tokens.size(); ++k) {
        if (std::none_of(attributes.begin(), attributes.end(), [&](const char* name) { return tokens[k].rfind(name, 0) == 0; })) { words.unused += tokens[k] + " "; }
    }
    return words;
}
Words capacitor_words(const tokens_t& tokens) {
    if (tokens.size() <= 4) { return {}; }
    Words words{tokens[3], ""};
    for (const auto& [name, value] : parameter_assignments(tokens, 4)) {
        if (name != "IC" && name != "SPREAD") { words.unused += name + "=" + value + " "; }
    }
    return words;
}
Words source_words(const tokens_t& tokens) {
    const SourceDefinition source(Misc::vector_to_string(tokens_t(tokens.begin() + 3, tokens.end())));
    return {source.name.empty() ? source.values : source.name + "(...)", source.unused.empty() ? "" : source.unused + " "};
}
Words line_words(const tokens_t& tokens, const std::optional<std::string>& scope, const Models& models) {
    auto words = after(tokens, 5, {"Z0=", "TD=", "TEMP=", "NEB="});
    if (!words.unused.empty() && models.find<LineModel>(words.unused.substr(0, words.unused.size() - 1), scope)) { words.unused.clear(); }
    words.used = "Z0=, TD= and a model of type PTL";
    return words;
}
Words words_of(const tokens_t& tokens, const std::optional<std::string>& scope, const Models& models) {
    switch (tokens.front().front()) {
        case 'R': return after(tokens, 4, {"SPREAD=", "TEMP=", "NEB=", "NFREE"});
        case 'K': return after(tokens, 4, {});
        case 'E': case 'F': case 'G': case 'H': return after(tokens, 6, {});
        case 'C': return capacitor_words(tokens);
        case 'I': case 'P': case 'V': return source_words(tokens);
        case 'T': return line_words(tokens, scope, models);
        default: return {};
    }
}
} // namespace

std::string Advice::unused_words(const Input& iObj) {
    std::set<std::string> lines; // a line of a subcircuit counts once, however often the subcircuit is used
    std::string           examples;
    for (const auto& [tokens, scope] : iObj.netlist.expNetlist) {
        auto [used, unused] = words_of(tokens, scope, iObj.netlist.models);
        // What follows a semicolon is meant as a comment.
        unused.erase(std::min(unused.find(';'), unused.size()));
        while (!unused.empty() && unused.back() == ' ') { unused.pop_back(); }
        if (unused.empty()) { continue; }
        const auto& label = tokens.front();
        if (!lines.insert(label.substr(0, label.find('|')) + " " + used + " " + unused).second || lines.size() > 5) { continue; }
        examples += "\n" + label + ": \"" + unused + "\" (used: " + used + ")";
    }
    if (lines.empty()) { return {}; }
    return "Components\nThese words in the netlist have no effect:" + examples
        + (lines.size() > 5 ? "\nand " + std::to_string(lines.size() - 5) + " more lines like these" : "")
        + "\nExpressions with spaces need braces, {2 * RX}. Attributes have no spaces, TEMP=4.2. Comments need a line of their own.";
}


bool Advice::give(const std::string& advice) {
    if (advice.empty()) { return false; }
    warn::message(advice);
    return true;
}
