// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_OUTPUTFILE_HPP
#define JOSAIC_OUTPUTFILE_HPP

#include <string>

namespace josaic::engine {

enum class FileFormat { Csv, Dat, Raw };

// The ending of the name decides about the format.
struct OutputFile {
    std::string name;
    FileFormat  format;
    explicit OutputFile(std::string file);
};

} // namespace josaic::engine

#endif // JOSAIC_OUTPUTFILE_HPP
