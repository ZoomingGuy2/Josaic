// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_ERRORS_HPP
#define JOSAIC_ERRORS_HPP

#include <cstddef>
#include <string>
#include <vector>

namespace josaic::engine {

// Each of these ends the run with a std::runtime_error. Its first line names what was at work.
namespace fail {
[[noreturn]] void with(const std::string& area, const std::string& message);
[[noreturn]] void usage(const std::string& reason);
[[noreturn]] void argument_count(const std::string& waveform, const std::string& definition, const std::string& given);
[[noreturn]] void model(const std::string& what);
[[noreturn]] void noise(const std::string& what);
[[noreturn]] void component(const std::string& what);
[[noreturn]] void expression(const std::string& what);
[[noreturn]] void output_request(const std::string& what);
[[noreturn]] void duplicate_label(const std::string& what);
[[noreturn]] void transient(const std::string& what);
[[noreturn]] void iv(const std::string& what);
[[noreturn]] void argument(const std::string& what);
[[noreturn]] void solver(const std::string& what);
[[noreturn]] void matrix(const std::string& what);
[[noreturn]] void storage(const std::string& what);
[[noreturn]] void singular();
[[noreturn]] void unknown_variables(const std::string& what);
[[noreturn]] void declaration(const std::string& what);
[[noreturn]] void write(const std::string& what);
[[noreturn]] void model_parenthesis(const std::string& what);
[[noreturn]] void number(const std::string& what);
[[noreturn]] void source(const std::string& what);
[[noreturn]] void custom(const std::string& what);
[[noreturn]] void line(const std::string& what);
[[noreturn]] void open(const std::string& what);
[[noreturn]] void control(const std::string& what);
[[noreturn]] void piecewise(const std::string& what);
[[noreturn]] void pulse(const std::string& what);
[[noreturn]] void plot(const std::string& what);
[[noreturn]] void parenthesis(const std::string& what);
[[noreturn]] void subcircuit_nodes();
[[noreturn]] void subcircuit_mismatch(const std::string& what);
[[noreturn]] void custom_file(const std::string& what);
[[noreturn]] void trace(const std::string& what);
[[noreturn]] void coupling(const std::string& what);
[[noreturn]] void missing_model(const std::string& what);
[[noreturn]] void missing_inductor(const std::string& what);
[[noreturn]] void unknown_option(const std::string& what);
[[noreturn]] void overwrite(const std::string& what);
} // namespace fail

// The run goes on after these.
namespace warn {
void message(const std::string& text);
void with(const std::string& area, const std::string& message);
void no_effect(const std::string& waveform, const std::string& quantity);
void model_parameter(const std::string& what);
void subcircuit_controls(const std::string& what);
} // namespace warn

// Collects the warnings of this thread, instead of writing them to the terminal, as long as it lives.
class WarningCollector {
    std::vector<std::string>* previous_;

  public:
    explicit WarningCollector(std::vector<std::string>& warnings);
    ~WarningCollector();
    WarningCollector(const WarningCollector&) = delete;
    WarningCollector& operator=(const WarningCollector&) = delete;
};

} // namespace josaic::engine
#endif // JOSAIC_ERRORS_HPP
