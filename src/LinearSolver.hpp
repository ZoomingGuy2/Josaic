// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_LINEARSOLVER_HPP
#define JOSAIC_LINEARSOLVER_HPP

#include "Errors.hpp"

#include <suitesparse/klu.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace josaic::engine {

// Solves sparse systems of equations with KLU.
class LinearSolver {
    using Analysis = std::shared_ptr<klu_l_symbolic>;

    klu_l_common         common_{};
    Analysis             analysis_;
    klu_l_symbolic       symbolic_{};
    std::vector<double>  estimates_;
    klu_l_numeric*       numeric_ = nullptr;
    std::vector<int64_t> rows_, columns_;

    [[noreturn]] void fail() const {
        if (common_.status == KLU_SINGULAR) { fail::singular(); }
        fail::solver("Status " + std::to_string(common_.status));
    }

    // Runs of the same circuit share the analysis of its pattern.
    static Analysis analyze(std::vector<int64_t>& rows, std::vector<int64_t>& columns, klu_l_common& common) {
        struct Entry { std::vector<int64_t> rows, columns; decltype(klu_l_common::btf) btf; Analysis analysis; };
        static thread_local std::vector<Entry> cache;
        for (const auto& entry : cache) {
            if (entry.btf == common.btf && entry.rows == rows && entry.columns == columns) { return entry.analysis; }
        }
        Analysis analysis(klu_l_analyze(static_cast<int64_t>(rows.size()) - 1, rows.data(), columns.data(), &common), [](klu_l_symbolic* value) {
            klu_l_common release{};
            klu_l_defaults(&release);
            klu_l_free_symbolic(&value, &release);
        });
        if (analysis) {
            if (cache.size() == 8) { cache.erase(cache.begin()); }
            cache.push_back({rows, columns, common.btf, analysis});
        }
        return analysis;
    }

    bool accurate(std::vector<int64_t>& rp, std::vector<int64_t>& ci, std::vector<double>& nz) {
        return klu_l_rgrowth(rp.data(), ci.data(), nz.data(), &symbolic_, numeric_, &common_)
            && std::isfinite(common_.rgrowth) && common_.rgrowth >= 1e-3
            && klu_l_rcond(&symbolic_, numeric_, &common_)
            && std::isfinite(common_.rcond) && common_.rcond >= 1e-12;
    }
    void release() { klu_l_free_numeric(&numeric_, &common_); }

  public:
    // Blocks: orders the equations into blocks that can be solved one after the other.
    explicit LinearSolver(bool blocks) {
        klu_l_defaults(&common_);
        common_.btf = blocks ? 1 : 0;
    }
    ~LinearSolver() { release(); }
    LinearSolver(const LinearSolver&)            = delete;
    LinearSolver& operator=(const LinearSolver&) = delete;

    // KLU keeps a pivot on the diagonal down to common.tol of the largest entry
    // in its column. The matrices here reach ratios where that loses all
    // digits: a high-impedance line next to a small shunt inductor is enough.
    // Accept a factorization only if its growth is harmless, and otherwise
    // factor again with stricter pivoting.
    void factor(std::vector<int64_t>& rp, std::vector<int64_t>& ci, std::vector<double>& nz) {
        if (rows_ != rp || columns_ != ci) {
            release();
            rows_     = rp;
            columns_  = ci;
            analysis_ = analyze(rp, ci, common_);
            if (!analysis_) { fail(); }
            // KLU factorization may update Lnz sizing estimates. Keep them private
            // to this solver, even though permutations/connectivity are shared.
            symbolic_ = *analysis_;
            estimates_.assign(symbolic_.Lnz, symbolic_.Lnz + symbolic_.nblocks);
            symbolic_.Lnz = estimates_.data();
        }
        if (numeric_ && klu_l_refactor(rp.data(), ci.data(), nz.data(), &symbolic_, numeric_, &common_) && accurate(rp, ci, nz)) { return; }
        release();
        constexpr double smallest = 1e-6;
        numeric_ = klu_l_factor(rp.data(), ci.data(), nz.data(), &symbolic_, &common_);
        while (numeric_ && common_.tol < 1.0 && klu_l_rgrowth(rp.data(), ci.data(), nz.data(), &symbolic_, numeric_, &common_)
               && !(common_.rgrowth >= smallest)) {
            release();
            common_.tol = common_.tol < 0.1 ? 0.1 : 1.0;
            numeric_    = klu_l_factor(rp.data(), ci.data(), nz.data(), &symbolic_, &common_);
        }
        if (!numeric_) { fail(); }
    }
    // Replaces the right-hand side by the solution.
    void solve(std::vector<double>& rhs) {
        if (!klu_l_tsolve(&symbolic_, numeric_, symbolic_.n, 1, rhs.data(), &common_)) { fail(); }
    }
};

} // namespace josaic::engine

#endif // JOSAIC_LINEARSOLVER_HPP
