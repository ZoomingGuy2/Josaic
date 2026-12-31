// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_ADVICE_HPP
#define JOSAIC_ADVICE_HPP

#include "Devices.hpp"
#include "Input.hpp"

#include <string>

namespace josaic::engine::Advice {

// Each of these is empty if there is nothing to say.
std::string rounded_lines(const Components& components, const Input& iObj);
std::string short_lossy_lines(const Components& components, const Input& iObj);
std::string unused_words(const Input& iObj);
std::string noise(const Components& components, const Input& iObj);

// Prints it as a warning. False if it is empty.
bool give(const std::string& advice);

} // namespace josaic::engine::Advice

#endif // JOSAIC_ADVICE_HPP
