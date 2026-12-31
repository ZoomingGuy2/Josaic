// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "SymmetricSolve.hpp"
#include "NodalReduction.hpp"
#include "SeparatorOrdering.hpp"
#include <deque>
#include <suitesparse/amd.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <tuple>
#include <limits>
#include "CpuFeatures.hpp"
#if defined(JOSAIC_X86) && (defined(__GNUC__) || defined(__clang__))
#define JOSAIC_AVX2_SWEEP 1
#endif
using namespace josaic::engine::detail;
#if defined(JOSAIC_AVX2_SWEEP)
__attribute__((always_inline,target("avx2")))
static inline __m256d load_indexed(const double* x,const std::array<int32_t,4>& i) {
    const auto low=_mm_set_pd(x[i[1]],x[i[0]]);
    const auto high=_mm_set_pd(x[i[3]],x[i[2]]);
    return _mm256_insertf128_pd(_mm256_castpd128_pd256(low),high,1);
}
#endif

bool SymmetricSolve::factor(const std::vector<int64_t>& rp,const std::vector<int64_t>& ci,
                            const std::vector<double>& nz) {
    // Separators only pay with vector sweeps, so without those the usual ordering gets a try.
    return factor_ordered(rp,ci,nz,true) || (structure_.reordered && factor_ordered(rp,ci,nz,false));
}

bool SymmetricSolve::factor_ordered(const std::vector<int64_t>& rp,const std::vector<int64_t>& ci,
                                    const std::vector<double>& nz,bool trySeparators) {
    *this=SymmetricSolve{};
    const size_t n=rp.size()-1;
    if(!n) { return true; }
    bool canPack=false;
#ifdef JOSAIC_AVX2_SWEEP
    canPack=n>=96 && n<=static_cast<size_t>(std::numeric_limits<int32_t>::max())
        && cpu_has_avx2();
#endif
    Rows matrix(n);
    for(size_t i=0;i<n;++i) {
        for(auto k=rp[i];k<rp[i+1];++k) { matrix[i][ci[k]]+=nz[k]; }
    }
    if(!scale(matrix) || !find_structure(rp,ci,trySeparators && canPack)) { return false; }
    lower_.resize(structure_.indices.size());diagonal_.resize(n);work_.resize(n);
    if(!eliminate(matrix)) { return false; }
#ifdef JOSAIC_AVX2_SWEEP
    if (canPack) { make_sweeps(); }
#endif
    if (structure_.reordered && !vectorSweep_) { return false; }
    if (!vectorSweep_) {
        layoutScale_.resize(n);
        for (size_t k=0;k<n;++k) { layoutScale_[k]=scale_[structure_.permutation[k]]; }
    }
    return true;
}

// False if the matrix isn't symmetric with a positive diagonal.
bool SymmetricSolve::scale(const Rows& matrix) {
    scale_.resize(matrix.size());
    for(size_t i=0;i<matrix.size();++i) {
        const auto diag=matrix[i].find(i);
        if(diag==matrix[i].end() || !std::isfinite(diag->second) || diag->second<=0) { return false; }
        scale_[i]=1/std::sqrt(diag->second);
        for(const auto& term:matrix[i]) {
            const auto other=matrix[term.first].find(i);
            if(!std::isfinite(term.second) || other==matrix[term.first].end() || other->second!=term.second) { return false; }
        }
    }
    return true;
}

// Circuits return to the same few matrices, so the last structures are kept.
bool SymmetricSolve::find_structure(const std::vector<int64_t>& rp,const std::vector<int64_t>& ci,bool trySeparators) {
    struct Pattern {
        std::vector<int64_t> rows,columns;
        bool trySeparators;
        Structure structure;
    };
    static thread_local std::deque<Pattern> cache;
    const auto cached=std::find_if(cache.begin(),cache.end(),[&](const Pattern& p){
        return p.trySeparators==trySeparators && p.rows==rp && p.columns==ci;
    });
    if(cached!=cache.end()) { structure_=cached->structure;return true; }
    if(!analyze(rp,ci,trySeparators)) { return false; }
    if(cache.size()==8) { cache.pop_front(); }
    cache.push_back({rp,ci,trySeparators,structure_});
    return true;
}

// The order of the elimination and the entries it fills in. False if there are too many.
bool SymmetricSolve::analyze(const std::vector<int64_t>& rp,const std::vector<int64_t>& ci,bool trySeparators) {
    auto& [permutation,offsets,indices,inverse,predecessors,reordered]=structure_;
    const size_t n=rp.size()-1;
    permutation.resize(n);
    if(amd_l_order(n,rp.data(),ci.data(),permutation.data(),nullptr,nullptr)<0) { return false; }
    reordered=trySeparators && order_by_separators(rp,ci,permutation);
    inverse.resize(n);
    for(size_t i=0;i<n;++i) { inverse[permutation[i]]=i; }
    std::vector<std::set<size_t>> pattern(n);
    for(size_t old=0;old<n;++old) {
        for(auto k=rp[old];k<rp[old+1];++k) {
            const auto i=inverse[old],j=inverse[ci[k]];
            if(i>j) { pattern[j].insert(i); }
        }
    }
    size_t operations=0;
    const size_t entryLimit=std::max<size_t>(ci.size()*16,n*32);
    const size_t operationLimit=std::max<size_t>(ci.size()*512,1000000);
    offsets.push_back(0);
    for(const auto& neighbors:pattern) {
        for(auto i=neighbors.begin();i!=neighbors.end();++i) {
            for(auto j=std::next(i);j!=neighbors.end();++j) {
                if(++operations>operationLimit) { return false; }
                pattern[*i].insert(*j);
            }
        }
        indices.insert(indices.end(),neighbors.begin(),neighbors.end());
        if(indices.size()>entryLimit) { return false; }
        offsets.push_back(indices.size());
    }
    predecessors.resize(n);
    for(size_t j=0;j<n;++j) {
        for(auto p=offsets[j];p<offsets[j+1];++p) { predecessors[indices[p]].push_back({j,p}); }
    }
    return true;
}

bool SymmetricSolve::eliminate(const Rows& matrix) {
    const auto& [permutation,offsets,indices,inverse,predecessors,reordered]=structure_;
    double minimum=1,maximum=0;
    for(size_t k=0;k<matrix.size();++k) {
        work_[k]=0;
        for(auto p=offsets[k];p<offsets[k+1];++p) { work_[indices[p]]=0; }
        const auto old=permutation[k];
        for(const auto& term:matrix[old]) {
            const auto i=inverse[term.first];
            if(i>=k) { work_[i]=term.second*scale_[old]*scale_[term.first]; }
        }
        for(const auto& [j,position]:predecessors[k]) {
            const double multiplier=lower_[position]*diagonal_[j];
            work_[k]-=lower_[position]*multiplier;
            for(size_t p=position+1,end=offsets[j+1];p<end;++p) { work_[indices[p]]-=lower_[p]*multiplier; }
        }
        const double pivot=work_[k];
        if(!std::isfinite(pivot) || pivot<=0) { return false; }
        diagonal_[k]=pivot;minimum=std::min(minimum,pivot);maximum=std::max(maximum,pivot);
        for(auto p=offsets[k];p<offsets[k+1];++p) {
            lower_[p]=work_[indices[p]]/pivot;if(!std::isfinite(lower_[p])) { return false; }
        }
    }
    return minimum>=1e-12*maximum;
}

#ifdef JOSAIC_AVX2_SWEEP
size_t SymmetricSolve::sweep_width(size_t row,bool forward) const {
    return forward?structure_.predecessors[row].size():structure_.offsets[row+1]-structure_.offsets[row];
}
std::pair<int32_t,double> SymmetricSolve::sweep_term(size_t row,size_t j,bool forward) const {
    if(forward) {
        const auto [column,position]=structure_.predecessors[row][j];
        return {static_cast<int32_t>(column),lower_[position]};
    }
    const auto position=structure_.offsets[row]+j;
    return {static_cast<int32_t>(structure_.indices[position]),lower_[position]};
}

// Rows at the same depth never depend on each other.
std::vector<std::vector<int32_t>> SymmetricSolve::sweep_levels(bool forward) const {
    const size_t n=diagonal_.size();
    std::vector<size_t> depth(n,0);
    std::vector<std::vector<int32_t>> levels;
    for(size_t i=0;i<n;++i) {
        const auto row=forward?i:n-1-i;
        const auto count=sweep_width(row,forward);
        if(!count) { continue; }
        size_t level=1;
        for(size_t j=0;j<count;++j) { level=std::max(level,depth[sweep_term(row,j,forward).first]+1); }
        depth[row]=level;
        if(levels.size()<=level) { levels.resize(level+1); }
        levels[level].push_back(static_cast<int32_t>(row));
    }
    return levels;
}

// The last of the rows is the widest.
void SymmetricSolve::pack_terms(SweepPlan& plan,const std::array<int32_t,4>& rows,bool forward) const {
    const size_t count=sweep_width(rows[3],forward);
    for(size_t j=0;j<count;++j) {
        LaneTerm term{};
        for(size_t lane=0;lane<4;++lane) {
            if(j<sweep_width(rows[lane],forward)) {
                std::tie(term.indices[lane],term.coefficients[lane])=sweep_term(rows[lane],j,forward);
            }
        }
        plan.terms.push_back(term);
    }
}

// Groups rows of similar width within a level, and keeps the order of each row's terms.
// False if too few rows find a group.
bool SymmetricSolve::make_plan(SweepPlan& plan,bool forward) const {
    size_t active=0,packed=0;
    for(auto& rows:sweep_levels(forward)) {
        std::stable_sort(rows.begin(),rows.end(),[&](int32_t a,int32_t b) { return sweep_width(a,forward)<sweep_width(b,forward); });
        active+=rows.size();
        packed+=rows.size()/4*4;
        for(size_t i=0;i<rows.size();) {
            SweepJob job{{rows[i],0,0,0},plan.terms.size(),0,rows.size()-i>=4};
            // Scalar rows reuse the original sparse factor arrays.
            if(!job.packed) { ++i; }
            else {
                std::copy_n(rows.begin()+i,4,job.rows.begin());
                pack_terms(plan,job.rows,forward);
                i+=4;
            }
            job.end=plan.terms.size();
            plan.jobs.push_back(job);
        }
    }
    return active && packed>=active/2;
}

void SymmetricSolve::make_sweeps() {
    vectorSweep_=make_plan(forwardPlan_,true) && make_plan(backwardPlan_,false);
    if(!vectorSweep_) { forwardPlan_=SweepPlan{};backwardPlan_=SweepPlan{};return; }
    // Lay out each forward packet contiguously. The backward sweep reuses
    // these slots in reverse dependency order.
    const size_t n=diagonal_.size();
    std::vector<size_t> layout;
    layout.reserve(n);
    for(size_t row=0;row<n;++row) {
        if(structure_.predecessors[row].empty()) { layout.push_back(row); }
    }
    for(const auto& job:forwardPlan_.jobs) {
        for(size_t lane=0;lane<(job.packed?4:1);++lane) { layout.push_back(job.rows[lane]); }
    }
    placed_.resize(n);layoutPermutation_.resize(n);layoutScale_.resize(n);layoutDiagonal_.resize(n);
    for(size_t slot=0;slot<n;++slot) {
        const auto row=layout[slot];
        placed_[row]=slot;
        layoutPermutation_[slot]=structure_.permutation[row];
        layoutScale_[slot]=scale_[structure_.permutation[row]];
        layoutDiagonal_[slot]=diagonal_[row];
    }
    layoutInverse_.reserve(n);
    for (auto diagonal:layoutDiagonal_) {
        const double inverse=1.0/diagonal;
        if (!std::isnormal(inverse)) { layoutInverse_.clear(); break; }
        layoutInverse_.push_back(inverse);
    }
    place_plan(forwardPlan_,false);
    place_plan(backwardPlan_,true);
}

// Rewrites a plan from rows to slots of the layout. The lanes of the backward plan are sorted by slot.
void SymmetricSolve::place_plan(SweepPlan& plan,bool sortLanes) const {
    const auto contiguous=[](const std::array<int32_t,4>& slots) {
        return slots[1]-slots[0]==1 && slots[2]-slots[1]==1 && slots[3]-slots[2]==1;
    };
    for(auto& job:plan.jobs) {
        job.originalRow=job.rows[0];
        if(!job.packed) { job.rows[0]=placed_[job.rows[0]];continue; }
        std::array<int32_t,4> slots;
        for(size_t lane=0;lane<4;++lane) { slots[lane]=placed_[job.rows[lane]]; }
        std::array<size_t,4> lanes{0,1,2,3};
        if(sortLanes) { std::sort(lanes.begin(),lanes.end(),[&](size_t a,size_t b) { return slots[a]<slots[b]; }); }
        for(size_t lane=0;lane<4;++lane) { job.rows[lane]=slots[lanes[lane]]; }
        job.contiguous=contiguous(job.rows);
        for (size_t i=job.begin;i<job.end;++i) {
            const auto original=plan.terms[i];
            auto& term=plan.terms[i];
            for (size_t lane=0;lane<4;++lane) {
                term.indices[lane]=placed_[original.indices[lanes[lane]]];
                term.coefficients[lane]=original.coefficients[lanes[lane]];
            }
            if(contiguous(term.indices)) { term.indices[0]=-1-term.indices[0]; }
        }
    }
}

template<bool forward>
__attribute__((target("avx2")))
void SymmetricSolve::run_sweep(const SweepPlan& plan) {
    for(const auto& job:plan.jobs) {
        const auto row=job.rows[0];
        if(job.packed) {
            auto value=(forward || job.contiguous)?_mm256_loadu_pd(work_.data()+row):load_indexed(work_.data(),job.rows);
            for(size_t j=job.begin;j<job.end;++j) {
                const auto& term=plan.terms[j];
                const auto previous=term.indices[0]<0
                    ?_mm256_loadu_pd(work_.data()+(-1-term.indices[0]))
                    :load_indexed(work_.data(),term.indices);
                value=_mm256_sub_pd(value,_mm256_mul_pd(_mm256_loadu_pd(term.coefficients.data()),previous));
            }
            if(forward || job.contiguous) { _mm256_storeu_pd(work_.data()+row,value); }
            else {
                alignas(32) double values[4];
                _mm256_store_pd(values,value);
                for(size_t lane=0;lane<4;++lane) { work_[job.rows[lane]]=values[lane]; }
            }
        } else if(forward) {
            double value=work_[row];
            for(const auto& [column,position]:structure_.predecessors[job.originalRow]) { value-=lower_[position]*work_[placed_[column]]; }
            work_[row]=value;
        } else {
            double value=work_[row];
            for(auto j=structure_.offsets[job.originalRow];j<structure_.offsets[job.originalRow+1];++j) { value-=lower_[j]*work_[placed_[structure_.indices[j]]]; }
            work_[row]=value;
        }
    }
}
#endif

void SymmetricSolve::pack_projection(NodalReduction& reduction) const {
    reduction.bind_projection_layout(vectorSweep_ ? layoutPermutation_ : structure_.permutation);
}
const std::vector<double>& SymmetricSolve::solve_projected(const NodalReduction& reduction,
                                                           const std::vector<double>& input) {
    reduction.project_scaled(input,layoutScale_,work_);
#ifdef JOSAIC_AVX2_SWEEP
    if (vectorSweep_) {
        run_sweep<true>(forwardPlan_);
        if (layoutInverse_.size()==work_.size()) {
            for(size_t k=0;k<work_.size();++k) { work_[k]*=layoutInverse_[k]; }
        } else {
            for(size_t k=0;k<work_.size();++k) { work_[k]/=layoutDiagonal_[k]; }
        }
        run_sweep<false>(backwardPlan_);
    } else
#endif
    { solve_scalar(); }
    for(size_t k=0;k<layoutScale_.size();++k) { work_[k]*=layoutScale_[k]; }
    return work_;
}
void SymmetricSolve::solve(std::vector<double>& rhs) {
    const size_t n=structure_.permutation.size();
#ifdef JOSAIC_AVX2_SWEEP
    if(vectorSweep_) {
        for(size_t k=0;k<n;++k) { work_[k]=rhs[layoutPermutation_[k]]*layoutScale_[k]; }
        run_sweep<true>(forwardPlan_);
        for(size_t k=0;k<n;++k) { work_[k]/=layoutDiagonal_[k]; }
        run_sweep<false>(backwardPlan_);
        for(size_t k=0;k<n;++k) { rhs[layoutPermutation_[k]]=work_[k]*layoutScale_[k]; }
        return;
    }
#endif
    for(size_t k=0;k<n;++k) { const auto old=structure_.permutation[k];work_[k]=rhs[old]*scale_[old]; }
    solve_scalar();
    for(size_t k=0;k<n;++k) { const auto old=structure_.permutation[k];rhs[old]=work_[k]*scale_[old]; }
}

void SymmetricSolve::solve_scalar() {
    const size_t n=structure_.permutation.size();
    for(size_t k=0;k<n;++k) {
        const double value=work_[k];
        size_t p=structure_.offsets[k], end=structure_.offsets[k+1];
        for(;p+4<=end;p+=4) {
            work_[structure_.indices[p]]-=lower_[p]*value;
            work_[structure_.indices[p+1]]-=lower_[p+1]*value;
            work_[structure_.indices[p+2]]-=lower_[p+2]*value;
            work_[structure_.indices[p+3]]-=lower_[p+3]*value;
        }
        for(;p<end;++p) { work_[structure_.indices[p]]-=lower_[p]*value; }
    }
    for(size_t k=0;k<n;++k) { work_[k]/=diagonal_[k]; }
    for(size_t k=n;k-->0;) {
        double value=work_[k];
        size_t p=structure_.offsets[k], end=structure_.offsets[k+1];
        for(;p+4<=end;p+=4) {
            value-=lower_[p]*work_[structure_.indices[p]];
            value-=lower_[p+1]*work_[structure_.indices[p+1]];
            value-=lower_[p+2]*work_[structure_.indices[p+2]];
            value-=lower_[p+3]*work_[structure_.indices[p+3]];
        }
        for(;p<end;++p) { value-=lower_[p]*work_[structure_.indices[p]]; }
        work_[k]=value;
    }
}
