// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_LINEINPUT_HPP
#define JOSAIC_LINEINPUT_HPP

#include "Errors.hpp"
#include "FileNames.hpp"

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <string_view>

namespace josaic::engine {

class LineInput {
  public:
    virtual std::string_view line() = 0;
    virtual bool             next() = 0;
};

class ConsoleInput : public LineInput {
    std::string buffer_;

  public:
    std::string_view line() override { return buffer_; }

    bool             next() override { return bool(std::getline(std::cin, buffer_)); }

    ConsoleInput() {};
};

class TextInput : public LineInput {
    std::string        buffer_;
    std::istringstream text_;

  public:
    std::string_view line() override { return buffer_; }

    bool             next() override { return bool(std::getline(text_, buffer_)); }

    explicit TextInput(const std::string& text) : text_(text) {}
};

class FileInput : public LineInput {
    std::string   buffer_;
    std::ifstream file_;

  private:
    bool open(const std::string& file) {
        file_.open(FileNames::path(file), std::ios::in | std::ios::binary);
        if (!file_.is_open()) { fail::with("Input", "Input file " + file + " cannot be found or opened.\nPlease ensure that the file exists and can be opened.\n\nFor further help use the -h switch"); }
        return true;
    }

  public:
    std::string_view line() override { return buffer_; }

    bool             next() override { return bool(std::getline(file_, buffer_)); }

    FileInput(const std::string& file) { open(file); }
};

} // namespace josaic::engine

#endif // JOSAIC_LINEINPUT_HPP
