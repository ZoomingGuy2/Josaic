// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_FILEOUTPUTTYPE_HPP
#define JOSAIC_FILEOUTPUTTYPE_HPP

#include "Errors.hpp"
#include "FileNames.hpp"

#include <algorithm>
#include <cctype>
#include <filesystem>

namespace josaic::engine {

enum class FileOutputType { Csv = 0, Dat = 1, Raw = 2 };

class OutputFile {
  private:
    FileOutputType type_ = FileOutputType::Csv;
    std::string    name_;

  public:
    OutputFile() {};

    explicit OutputFile(std::string value) {
        name(value);
        type(value);
    };

    const std::string& name() const { return name_; }

    void           name(std::string value) { name_ = value; }

    FileOutputType type() const { return type_; }

    void           type(std::string value) {
        std::string ext = FileNames::text(FileNames::path(value).extension());
        std::transform(ext.begin(), ext.end(), ext.begin(), [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
        if (ext.empty()) {
            type_ = FileOutputType::Raw;
        } else if (ext == ".CSV") {
            type_ = FileOutputType::Csv;
        } else if (ext == ".DAT") {
            type_ = FileOutputType::Dat;
        } else if (ext == ".RAW") {
            type_ = FileOutputType::Raw;
        } else {
            fail::with("Command Line Interface", "Unknown output type " + ext + ". Use CSV, DAT or RAW.");
        }
    }
};

} // namespace josaic::engine

#endif // JOSAIC_FILEOUTPUTTYPE_HPP
