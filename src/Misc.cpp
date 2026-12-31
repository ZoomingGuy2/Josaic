// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "Misc.hpp"

#include "Errors.hpp"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <iomanip>
#include <limits>
#include <sstream>

namespace josaic::engine {
namespace {

char capital(char c) { return static_cast<char>(std::toupper(static_cast<unsigned char>(c))); }

double scale_of(const char* suffix) {
    switch (capital(*suffix)) {
        case 'T': return 1E12;
        case 'G': return 1E9;
        case 'X': return 1E6;
        case 'K': return 1E3;
        case 'M': return capital(suffix[1]) == 'E' && capital(suffix[2]) == 'G' ? 1E6 : 1E-3;
        case 'U': return 1E-6;
        case 'N': return 1E-9;
        case 'P': return 1E-12;
        case 'F': return 1E-15;
        default: return 1;
    }
}

} // namespace

std::string Misc::upper(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(), capital);
    return text;
}

std::string Misc::trim(const std::string& text) {
    const char* blanks = " \t\n\v\f\r";
    const auto  first  = text.find_first_not_of(blanks);
    return first == std::string::npos ? "" : text.substr(first, text.find_last_not_of(blanks) - first + 1);
}

std::string Misc::vector_to_string(const tokens_t& words) {
    std::string text;
    for (const auto& word : words) { text += word + " "; }
    return text;
}

tokens_t Misc::tokenize(const std::string& text, const char* separators) {
    tokens_t tokens;
    for (size_t begin = 0; (begin = text.find_first_not_of(separators, begin)) != std::string::npos;) {
        const auto end = std::min(text.find_first_of(separators, begin), text.size());
        tokens.push_back(text.substr(begin, end - begin));
        begin = end;
    }
    return tokens;
}

double_o Misc::number(const std::string& text) {
    char*        suffix = nullptr;
    const double value  = std::strtod(text.c_str(), &suffix);
    if (suffix == text.c_str() || capital(*suffix) == 'E') { return std::nullopt; }
    const auto letter = [](char c) { return std::isalpha(static_cast<unsigned char>(c)) != 0; };
    if (!std::all_of(static_cast<const char*>(suffix), text.c_str() + text.size(), letter)) { return std::nullopt; }
    return value * scale_of(suffix);
}

double Misc::modifier(const std::string& text) {
    errno            = 0;
    const auto value = number(text);
    if (!value || errno == ERANGE) { fail::number(text); }
    return *value;
}

std::string Misc::precise_to_string(double value) {
    std::ostringstream out;
    // At least the digits that give the same number when it is read again. On some platforms long double has no more.
    constexpr int digits = std::max(std::numeric_limits<long double>::digits10 + 1, std::numeric_limits<double>::max_digits10);
    out << std::uppercase << std::setprecision(digits) << value;
    return out.str();
}

} // namespace josaic::engine
