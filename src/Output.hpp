// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_OUTPUT_HPP
#define JOSAIC_OUTPUT_HPP

#include "Input.hpp"
#include "Matrix.hpp"
#include "Simulation.hpp"

#include <string>
#include <vector>

namespace josaic::engine {

struct Trace {
    std::string         name_;
    char                type_     = 'T';
    int64_t             fileIndex = -1;
    std::vector<double> data_;
};

class Output {
  public:
    std::vector<Trace> traces; // the first one is the time

    Output() = default;
    // Calculates the traces and writes all files that the program and the netlist ask for.
    Output(const Input& iObj, const Matrix& mObj, Simulation& sObj);

    // Calculates the traces. Takes the histories out of the simulation, one after the other, to keep memory low.
    void write_output(const Input& iObj, const Matrix& mObj, Simulation& sObj);
    // Files with an index hold only the traces requested below their own .file line.
    void write_file(const OutputFile& file, bool argmin = true, int64_t fIndex = -1) const;
    void format_cout() const;

  private:
    using Columns = std::vector<const Trace*>;
    static void format_csv_or_dat(const Columns& columns, const std::string& filename, char delimiter, bool argmin);
    static void format_raw(const Columns& columns, const std::string& filename, bool argmin);
};

} // namespace josaic::engine
#endif // JOSAIC_OUTPUT_HPP
