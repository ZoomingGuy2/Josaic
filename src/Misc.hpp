// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_MISC_HPP
#define JOSAIC_MISC_HPP

#include "TypeDefines.hpp"

#include <string>

namespace josaic::engine::Misc {

std::string upper(std::string text);
std::string trim(const std::string& text);

// Every word is followed by the separator, the last one too.
std::string vector_to_string(const tokens_t& words);

// The parts of a text that are not empty.
tokens_t tokenize(const std::string& text, const char* separators = " \t");

// A number, perhaps with a suffix: X, MEG, M, U, N, P, F, K, G or T and any unit after it.
double_o number(const std::string& text);
// The same, or an error message. It also refuses numbers that are too large or too small.
double modifier(const std::string& text);

// With all digits
std::string precise_to_string(double value);

} // namespace josaic::engine::Misc

#endif // JOSAIC_MISC_HPP
