// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "Output.hpp"

#include "Constants.hpp"
#include "Errors.hpp"
#include "FileNames.hpp"
#include "NumberText.hpp"
#include "OutputSamples.hpp"
#include "ProgressBar.hpp"

#include <algorithm>
#include <cmath>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <locale>
#include <mutex>
#include <unordered_map>

namespace josaic::engine {
namespace {

// Writes numbers with the same characters as a stream, but consults the locale only once.
class FastText {
    static constexpr size_t   chunk   = 64 * 1024, number = detail::NumberText::longest;
    const detail::NumberText& numbers = detail::NumberText::get();
    std::ostream&             out;
    const char                point;
    std::string               text = std::string(chunk, ' '); // as large as it ever was; what counts ends at `used`
    size_t                    used = 0;

    char* room(size_t count) {
        if (text.size() < used + count) { text.resize(used + count + chunk); }
        return &text[used];
    }
    void append(char* digits, const char* end) {
        if (point != '.') { std::replace(digits, digits + (end - digits), '.', point); }
        used += static_cast<size_t>(end - digits);
    }

  public:
    explicit FastText(std::ostream& stream) : out(stream), point(std::use_facet<std::numpunct<char>>(stream.getloc()).decimal_point()) {}
    void scientific(double value) {
        char* const digits = room(number);
        append(digits, numbers.scientific(digits, value));
    }
    void general(double value) {
        char* const digits = room(number);
        append(digits, numbers.general(digits, value));
    }
    void pad(size_t begin, size_t width) { // on the left, what was written since `begin`
        if (used - begin >= width) { return; }
        const size_t missing = width - (used - begin);
        room(missing);
        std::copy_backward(&text[begin], &text[used], &text[used + missing]);
        std::fill_n(&text[begin], missing, ' ');
        used += missing;
    }
    size_t size() const { return used; }
    void   add(const std::string& s) {
        std::copy(s.begin(), s.end(), room(s.size()));
        used += s.size();
    }
    void spaces(size_t count) {
        std::fill_n(room(count), count, ' ');
        used += count;
    }
    void end_field(char c) {
        *room(1) = c;
        if (++used >= chunk) { flush(); }
    }
    void flush() {
        out.write(text.data(), static_cast<std::streamsize>(used));
        used = 0;
    }
};

struct Row {
    int64_t step, shift; // the histories have this step at step - shift
};

std::vector<Row> rows_of(const Transient& tran, const Results& results) {
    if (results.timeAxis.empty()) { fail::transient("Output contains no simulation samples"); }
    const auto&      stored = results.storedSteps;
    const auto       steps  = stored.empty() ? static_cast<int64_t>(results.timeAxis.size()) : results.simulatedSteps;
    std::vector<Row> rows;
    size_t           position = 0;
    for (const auto step : detail::output_rows(tran, steps)) {
        while (position < stored.size() && stored[position] < step) { ++position; }
        if (!stored.empty() && (position == stored.size() || stored[position] != step)) { fail::transient("A step of the output was not stored"); }
        rows.push_back({step, stored.empty() ? 0 : step - static_cast<int64_t>(position)});
    }
    if (rows.empty()) { fail::transient("Output window contains no simulation samples"); }
    return rows;
}

// Hann window with an odd number of taps and a sum of 1. A single tap: no filter.
std::vector<double> filter_weights(int64_t half) {
    std::vector<double> weights;
    double              sum = 0;
    for (int64_t k = 0; k < 2 * half + 1; ++k) {
        weights.push_back(1. - std::cos((static_cast<double>(k) + 0.5) * (2. * Constants::PI / static_cast<double>(2 * half + 1))));
        sum += weights.back();
    }
    const double scale = 1. / sum;
    for (auto& weight : weights) { weight = scale * weight; }
    return weights;
}

// Turns the histories of a run into output columns, and releases each history after its last use.
class Sampler {
    Results&                             results_;
    const std::vector<Row>               rows_;
    const std::vector<double>            weights_;
    const int64_t                        half_, last_;
    const double                         derivative_;
    std::unordered_map<History*, size_t> uses_;

    template <class Use> void for_each_history(const Signal& signal, Use&& use) {
        if (const auto* s = std::get_if<SourceCurrent>(&signal)) { use(results_.sourceCurrents.at(static_cast<size_t>(s->source))); }
        for_each_unknown(signal, [&](int64_t index) { use(results_.xVector.at(static_cast<size_t>(index))); });
    }
    template <class At> std::vector<double> filtered(At at) const {
        std::vector<double> column;
        column.reserve(rows_.size());
        for (const auto& row : rows_) {
            double sum = 0;
            if (half_ == 0) { sum += at(row.step, row.shift); }
            for (int64_t k = 0; half_ > 0 && k < 2 * half_ + 1; ++k) {
                sum += weights_[static_cast<size_t>(k)] * at(std::clamp<int64_t>(row.step + half_ - k, 0, last_), row.shift);
            }
            column.push_back(sum);
        }
        return column;
    }
    std::vector<double> plain(History& history) {
        if (half_ > 0 || history->size() != rows_.size()) {
            const double* samples = history->data();
            return filtered([samples](int64_t step, int64_t shift) { return samples[step - shift]; });
        }
        std::vector<double> column = uses_.at(&history) == 1 ? std::move(*history) : *history;
        for (auto& sample : column) { sample += 0.0; } // no negative zeros, as with a filter
        return column;
    }
    struct Phase { // of a node, or zero for ground
        const double*         samples = nullptr;
        std::array<double, 2> before{};
        double operator()(int64_t step, int64_t shift) const {
            if (!samples) { return 0.0; }
            return step >= 0 ? samples[step - shift] : before[static_cast<size_t>(-step - 1)];
        }
    };
    Phase phase(int_o node) const {
        if (!node) { return {}; }
        const auto before = results_.phaseBefore.find(*node);
        return {results_.xVector.at(static_cast<size_t>(*node)).value().data(),
                before == results_.phaseBefore.end() ? std::array<double, 2>{} : before->second};
    }

  public:
    Sampler(const Transient& tran, Results& results, const std::vector<RelevantTrace>& traces)
        : results_(results), rows_(rows_of(tran, results)), weights_(filter_weights(detail::half_filter(tran))), half_(detail::half_filter(tran)),
          last_((results.storedSteps.empty() ? static_cast<int64_t>(results.timeAxis.size()) : results.simulatedSteps) - 1),
          derivative_((3.0 * Constants::SIGMA) / (2.0 * tran.tstep)) {
        for_each_signal(traces, [&](const Signal& signal) { for_each_history(signal, [&](History& history) { ++uses_[&history]; }); });
        for (auto& history : results.xVector) {
            if (!uses_.count(&history)) { history.reset(); }
        }
    }
    std::vector<double> time(double step) {
        if (results_.timeAxis.size() == rows_.size()) { return std::move(results_.timeAxis); }
        std::vector<double> column;
        for (const auto& row : rows_) { column.push_back(static_cast<double>(row.step) * step); }
        return column;
    }
    std::vector<double> column(const Signal& signal) {
        auto samples = std::visit(match{
            [&](const PhaseAcross& s) {
                if (s.positive && !s.negative) { return plain(results_.xVector.at(static_cast<size_t>(*s.positive))); }
                return filtered([a = phase(s.positive), b = phase(s.negative)](int64_t step, int64_t shift) { return a(step, shift) - b(step, shift); });
            },
            [&](const VoltageAcross& s) {
                return filtered([a = phase(s.positive), b = phase(s.negative), scale = derivative_](int64_t i, int64_t shift) {
                    return scale * ((a(i, shift) - b(i, shift)) - (4.0 / 3.0) * (a(i - 1, shift) - b(i - 1, shift))
                                    + (1.0 / 3.0) * (a(i - 2, shift) - b(i - 2, shift)));
                });
            },
            [&](const Unknown& s) { return plain(results_.xVector.at(static_cast<size_t>(s.index))); },
            [&](const SourceCurrent& s) { return plain(results_.sourceCurrents.at(static_cast<size_t>(s.source))); }}, signal);
        for_each_history(signal, [&](History& history) { if (--uses_.at(&history) == 0) { history.reset(); } });
        return samples;
    }
};

} // namespace

void Output::write_files(const Input& iObj) const {
    if (iObj.cli_output_file) { iObj.ensure_safe_output(iObj.cli_output_file->name); }
    for (const auto& output : iObj.output_files) { iObj.ensure_safe_output(output.name); }
    if (iObj.cli_output_file) { write_file(*iObj.cli_output_file, iObj.argMin); }
    for (size_t i = 0; i < iObj.output_files.size(); ++i) { write_file(iObj.output_files[i], iObj.argMin, static_cast<int64_t>(i)); }
    if (!iObj.cli_output_file && iObj.output_files.empty() && !iObj.argMin) { format_cout(); }
}

void Output::write_output(const Input& iObj, const Matrix& mObj, Simulation& sObj) {
    iObj.transSim.validate_output();
    Sampler sampler(iObj.transSim, sObj.results, mObj.relevantTraces);
    traces.push_back({"time", 'T', -1, sampler.time(iObj.transSim.tstep)});
    ProgressBar bar(!iObj.argMin, "Formatting Output", mObj.relevantTraces.size());
    for (const auto& request : mObj.relevantTraces) {
        auto samples = sampler.column(request.signal);
        if (request.subtract) {
            const auto second = sampler.column(*request.subtract);
            for (size_t k = 0; k < samples.size(); ++k) { samples[k] -= second[k]; }
        }
        traces.push_back({request.label, static_cast<char>(request.quantity), request.file, std::move(samples)});
        bar.update(static_cast<double>(traces.size() - 1));
    }
    bar.complete();
    for (const auto& trace : traces) {
        const auto bad = std::find_if(trace.data_.begin(), trace.data_.end(), [](double x) { return !std::isfinite(x); });
        if (bad != trace.data_.end()) {
            fail::with("Output", "Non-finite output sample: " + trace.name_ + " at output sample " + std::to_string(bad - trace.data_.begin()));
        }
    }
}

void Output::write_file(const OutputFile& file, bool argmin, int64_t fIndex) const {
    Columns columns{&traces.front()};
    for (size_t i = 1; i < traces.size(); ++i) {
        if (fIndex == -1 || traces[i].fileIndex == fIndex) { columns.push_back(&traces[i]); }
    }
    switch (file.format) {
        case FileFormat::Csv: return format_csv_or_dat(columns, file.name, ',', argmin);
        case FileFormat::Dat: return format_csv_or_dat(columns, file.name, ' ', argmin);
        case FileFormat::Raw: return format_raw(columns, file.name, argmin);
    }
}

void Output::format_csv_or_dat(const Columns& columns, const std::string& filename, char delimiter, bool argmin) {
    std::ofstream outfile(FileNames::path(filename));
    if (!outfile.is_open()) { fail::open(filename); }
    const auto end_of = [&](size_t k) { return k + 1 == columns.size() ? '\n' : delimiter; };
    const auto rows   = columns.front()->data_.size();
    ProgressBar bar(!argmin, "Writing Output", rows);
    FastText    text(outfile);
    for (size_t k = 0; k < columns.size(); ++k) {
        text.add(columns[k]->name_);
        text.end_field(end_of(k));
    }
    for (size_t row = 0; row < rows; ++row) {
        bar.update(static_cast<double>(row));
        for (size_t k = 0; k < columns.size(); ++k) {
            text.scientific(columns[k]->data_[row]);
            text.end_field(end_of(k));
        }
    }
    text.flush();
    outfile.close();
    if (!outfile) { fail::write(filename); }
    bar.complete("\n\n");
}

namespace {
std::string raw_variable(const Trace& trace) {
    std::string name = trace.name_;
    name.erase(std::remove(name.begin(), name.end(), '"'), name.end());
    if (trace.type_ == 'V') { return name + " Voltage"; }
    if (trace.type_ == 'P') { return name + " Phase"; }
    std::replace(name.begin(), name.end(), '|', '.');
    return name.substr(2, name.size() - 3) + "#branch Current";
}
std::string date() {
    static std::mutex                 guard; // localtime() and asctime() share their storage
    const std::lock_guard<std::mutex> lock(guard);
    const std::time_t                 now = std::time(nullptr);
    return std::asctime(std::localtime(&now));
}
} // namespace

void Output::format_raw(const Columns& columns, const std::string& filename, bool argmin) {
    std::ofstream outfile(FileNames::path(filename));
    if (!outfile.is_open()) { fail::open(filename); }
    const auto rows = columns.front()->data_.size();
    outfile << "Title: " << std::quoted(FileNames::text(FileNames::path(filename).stem())) << "\nDate: " << date()
            << "Plotname: Transient Analysis\nFlags: real\nNo. Variables: " << columns.size() << "\nNo. Points: " << rows
            << "\nCommand: Josaic v" << VERSION << "\nVariables:\n 0 time Seconds\n";
    for (size_t i = 1; i < columns.size(); ++i) { outfile << " " << i << " " << raw_variable(*columns[i]) << "\n"; }
    outfile << "Values:\n";
    const size_t width = std::to_string(rows).size() + 1;
    ProgressBar  bar(!argmin, "Writing Output", rows);
    FastText     text(outfile);
    for (size_t row = 0; row < rows; ++row) {
        bar.update(static_cast<double>(row));
        const std::string point = std::to_string(row);
        text.add(point);
        text.spaces(width - point.size());
        for (size_t k = 0; k < columns.size(); ++k) {
            if (k) { text.spaces(width); }
            text.general(columns[k]->data_[row]);
            text.end_field('\n');
        }
    }
    text.flush();
    outfile.close();
    if (!outfile) { fail::write(filename); }
    bar.complete("\n\n");
}

void Output::format_cout() const {
    FastText text(std::cout);
    for (size_t k = 0; k < traces.size(); ++k) {
        text.add(traces[k].name_);
        text.end_field(k + 1 == traces.size() ? '\n' : ' ');
    }
    for (size_t row = 0; row < traces.front().data_.size(); ++row) {
        for (size_t k = 0; k < traces.size(); ++k) {
            const size_t begin = text.size();
            text.scientific(traces[k].data_[row]);
            text.pad(begin, 15);
            text.end_field(k + 1 == traces.size() ? '\n' : ' ');
        }
    }
    text.flush();
    std::cout.flush();
    if (!std::cout) { fail::write("standard output"); }
}

} // namespace josaic::engine
