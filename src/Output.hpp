// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_OUTPUT_HPP
#define JOSAIC_OUTPUT_HPP

#include "Input.hpp"
#include "Matrix.hpp"
#include "Misc.hpp"
#include "Simulation.hpp"

namespace josaic::engine {
class Trace {
  public:
    std::string         name_;
    char                type_;
    int64_t             fileIndex = -1;
    std::vector<double> data_;

    Trace(const std::string& name) { name_ = name; }

    ~Trace() {};
};

class Output {
  public:
    std::vector<Trace>  traces;
    std::vector<double> timesteps;
    Output() {};
    Output(Input& iObj, Matrix& mObj, Simulation& sObj);
    Output(Input& iObj, Matrix& mObj, Simulation& sObj, bool releaseHistory);
    void write_output(const Input& iObj, Matrix& mObj, Simulation& sObj);
    void write_output(const Input& iObj, Matrix& mObj, Simulation& sObj, bool releaseHistory);

    // In the format of the file. All traces, or those that follow a certain .file line.
    void write_file(const OutputFile& file, bool argmin = true, int64_t fIndex = -1) const;

    void format_csv_or_dat(const std::string& filename, const char& delimiter, bool argmin = true, int64_t fIndex = -1) const;

    void format_raw(const std::string& filename, bool argmin = true, int64_t fIndex = -1) const;

    void format_cout(const bool& argMin);
};
} // namespace josaic::engine

#endif // JOSAIC_OUTPUT_HPP
