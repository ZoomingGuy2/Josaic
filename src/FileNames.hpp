// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_FILENAMES_HPP
#define JOSAIC_FILENAMES_HPP

#include <filesystem>
#include <string>
#include <vector>

// Names of files are kept as strings. On Windows such a string is in UTF-8, because the code page of the system may lack
// letters of the name: an English Windows cannot write a Chinese folder in its own. Elsewhere a name is taken as it is.
namespace josaic::engine::FileNames {

// A name that is not valid UTF-8, as in a netlist saved in the code page of the system, is read in that code page.
std::filesystem::path path(const std::string& name);

std::string text(const std::filesystem::path& path);

// The arguments of the program. Windows passes those of main() in the code page of the system.
std::vector<std::string> arguments(int argc, const char** argv);

} // namespace josaic::engine::FileNames

#endif // JOSAIC_FILENAMES_HPP
