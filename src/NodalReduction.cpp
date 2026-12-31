// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "NodalReduction.hpp"
#include "NumericChecks.hpp"
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <map>
#include <limits>
#include <set>
#include "CpuFeatures.hpp"
#if defined(JOSAIC_X86) && (defined(__GNUC__) || defined(__clang__))
#define JOSAIC_AVX2_AFFINE 1
#endif
using namespace josaic::engine::detail;

namespace {
using SparseRow = std::vector<std::pair<size_t,double>>;
inline size_t nodal_row_lower(const SparseRow& row,size_t key) {
    if(row.size()<=16) {
        size_t i=0;
        while(i<row.size() && row[i].first<key) { ++i; }
        return i;
    }
    return static_cast<size_t>(std::lower_bound(row.begin(),row.end(),key,
        [](const auto& item,size_t value) { return item.first<value; })-row.begin());
}
inline size_t nodal_incoming_lower(const std::vector<size_t>& rows,size_t row) {
    if(rows.size()<=16) {
        size_t i=0;
        while(i<rows.size() && rows[i]<row) { ++i; }
        return i;
    }
    return static_cast<size_t>(std::lower_bound(rows.begin(),rows.end(),row)-rows.begin());
}
inline void nodal_incoming_insert(std::vector<size_t>& list,size_t row) {
    const size_t at=nodal_incoming_lower(list,row);
    if(at==list.size() || list[at]!=row) { list.insert(list.begin()+at,row); }
}
inline void nodal_incoming_erase(std::vector<size_t>& list,size_t row) {
    const size_t at=nodal_incoming_lower(list,row);
    if(at<list.size() && list[at]==row) { list.erase(list.begin()+at); }
}
} // namespace
#if defined(JOSAIC_AVX2_AFFINE)
__attribute__((always_inline,target("avx2")))
static inline __m256d load_indexed(const double* x,const std::array<int32_t,4>& i) {
    const auto low=_mm_set_pd(x[i[1]],x[i[0]]);
    const auto high=_mm_set_pd(x[i[3]],x[i[2]]);
    return _mm256_insertf128_pd(_mm256_castpd128_pd256(low),high,1);
}
#endif

// Eliminates unknowns one by one and compiles the eliminations into sparse affine maps, so that a step projects and
// reconstructs without following the order of the pivots. Every function returns false where the reduction does not pay
// or is not exact enough; the caller then solves the whole system.
class NodalReduction::Builder {
  public:
    Builder(NodalReduction& plan,const Problem& problem)
        : plan_(plan),problem_(problem),n_(problem.kinds.size()),rows_(n_),incoming_(n_),eliminated_(n_,false),
          entryLimit_(std::max<size_t>(problem.values.size()*8,n_*16)),
          workLimit_(std::max<size_t>(problem.values.size()*128,1000000)),
          // The sums start at positive zero, so leaving out terms that are always positive zero changes nothing.
          omitZero_(problem.written.size()==n_ && std::fegetround()==FE_TONEAREST) {}

    bool run() {
        read();
        if(!eliminate_elements() || !eliminate_sources()) { return false; }
        // Coupled inductors already make a denser reduced graph. Eliminating nodes there
        // adds more transform traffic than solve work saved.
        if(problem_.removeAlgebraicNodes && !coupledInductors_ && problem_.needed.size()==n_ && !eliminate_nodes()) {
            return false;
        }
        if(plan_.operations_.empty() || !write_matrix() || !choose_observed()) { return false; }
        if(!transform() || !compile_projection() || !bound_hidden() || !solve_back()) { return false; }
        return compile_reconstruction();
    }

  private:
    NodalReduction&                  plan_;
    const Problem&                   problem_;
    size_t                           n_;
    std::vector<SparseRow>           rows_;
    std::vector<std::vector<size_t>> incoming_; // rows with an entry in a column
    std::vector<bool>                eliminated_;
    size_t                           entryLimit_,workLimit_,entries_=0,work_=0,compileWork_=0;
    bool                             omitZero_,coupledInductors_=false;
    std::vector<SparseRow>           transformed_,solvedB_,solvedX_;
    SparseRow                        scratch_;

    static const double* find(const SparseRow& row,size_t column) {
        const size_t at=nodal_row_lower(row,column);
        return at<row.size() && row[at].first==column ? &row[at].second : nullptr;
    }

    // Sorted, with the entries of a column added up, and without zeros.
    static void tidy(SparseRow& row) {
        std::sort(row.begin(),row.end(),[](const auto& a,const auto& b) { return a.first<b.first; });
        size_t write=0;
        for(const auto& term:row) {
            if(write && row[write-1].first==term.first) { row[write-1].second+=term.second; }
            else { row[write++]=term; }
        }
        row.resize(write);
        row.erase(std::remove_if(row.begin(),row.end(),[](const auto& term) { return term.second==0; }),row.end());
    }
    void read() {
        for(size_t i=0;i<n_;++i) {
            for(auto k=problem_.rows[i];k<problem_.rows[i+1];++k) { rows_[i].emplace_back(problem_.columns[k],problem_.values[k]); }
            tidy(rows_[i]);
            entries_+=rows_[i].size();
            for(const auto& term:rows_[i]) {
                incoming_[term.first].push_back(i);
                coupledInductors_|=problem_.kinds[i]==Unknown::InductorCurrent
                    && problem_.kinds[term.first]==Unknown::InductorCurrent && term.first!=i;
            }
        }
    }

    // Sets an entry of a row, or removes it where the new value is zero.
    void store(size_t row,size_t at,size_t column,double next) {
        const bool before=at<rows_[row].size() && rows_[row][at].first==column;
        if(next!=0 && before) { rows_[row][at].second=next; }
        else if(next!=0) {
            rows_[row].insert(rows_[row].begin()+at,{column,next});
            nodal_incoming_insert(incoming_[column],row);
            ++entries_;
        } else if(before) {
            rows_[row].erase(rows_[row].begin()+at);
            nodal_incoming_erase(incoming_[column],row);
            --entries_;
        }
    }
    // For a symmetric pivot, both off-diagonal updates are formed in the same floating-point order.
    bool subtract_pivot(size_t row,const Operation& op,bool symmetricPivot) {
        const size_t pivotAt=nodal_row_lower(rows_[row],op.pivot);
        if(pivotAt==rows_[row].size() || rows_[row][pivotAt].first!=op.pivot) { return false; }
        const double coefficient=rows_[row][pivotAt].second;
        plan_.incoming_.push_back({row,coefficient});
        rows_[row].erase(rows_[row].begin()+pivotAt);
        --entries_;
        size_t outIndex=op.outgoingBegin;
        for(const auto& pivotTerm:rows_[op.pivot]) {
            if(pivotTerm.first==op.pivot) { continue; }
            if(++work_>workLimit_) { return false; }
            const auto& term=plan_.outgoing_[outIndex++];
            const size_t at=nodal_row_lower(rows_[row],term.index);
            const bool before=at<rows_[row].size() && rows_[row][at].first==term.index;
            const double contribution=symmetricPivot && row>term.index
                ? pivotTerm.second*(coefficient*op.inverse) : coefficient*term.value;
            const double next=(before?rows_[row][at].second:0.0)-contribution;
            if(!std::isfinite(next)) { return false; }
            store(row,at,term.index,next);
            if(entries_>entryLimit_) { return false; }
        }
        return true;
    }
    bool eliminate(size_t pivot,bool symmetricPivot=false) {
        const double* found=find(rows_[pivot],pivot);
        if(!found || !std::isfinite(*found)) { return false; }
        double scale=0;
        for(const auto& term:rows_[pivot]) { scale=std::max(scale,std::abs(term.second)); }
        const double diagonal=*found,inverse=1.0/diagonal;
        if(!std::isfinite(inverse) || std::abs(diagonal)<1e-14*scale || diagonal==0) { return false; }
        Operation op{pivot,0,plan_.incoming_.size(),0,plan_.outgoing_.size(),0,inverse,false};
        for(const auto& term:rows_[pivot]) {
            if(term.first!=pivot) { plan_.outgoing_.push_back({term.first,term.second*inverse}); }
        }
        op.outgoingEnd=plan_.outgoing_.size();
        const auto dependents=incoming_[pivot];
        for(auto row:dependents) {
            if(row!=pivot && !subtract_pivot(row,op,symmetricPivot)) { return false; }
        }
        op.incomingEnd=plan_.incoming_.size();
        plan_.operations_.push_back(op);
        for(const auto& term:rows_[pivot]) { nodal_incoming_erase(incoming_[term.first],pivot); }
        entries_-=rows_[pivot].size();
        rows_[pivot].clear();
        incoming_[pivot].clear();
        eliminated_[pivot]=true;
        return true;
    }

    // Currents and junction voltages, by their own equations.
    bool eliminate_elements() {
        for(auto kind:{Unknown::ResistorCurrent,Unknown::JunctionCurrent,Unknown::JunctionVoltage,
                       Unknown::InductorCurrent,Unknown::CapacitorCurrent,Unknown::LineCurrent}) {
            const bool inductor=kind==Unknown::InductorCurrent;
            for(size_t i=0;i<n_;++i) {
                if(problem_.kinds[i]!=kind || (kind==Unknown::ResistorCurrent && !find(rows_[i],i))) { continue; }
                if(inductor && (rows_[i].size()>32 || incoming_[i].size()>32)) { return false; }
                if(!eliminate(i,inductor)) { return false; }
            }
        }
        return true;
    }
    void swap_rows(size_t a,size_t b) {
        for(auto row:{a,b}) {
            for(const auto& term:rows_[row]) { nodal_incoming_erase(incoming_[term.first],row); }
        }
        rows_[a].swap(rows_[b]);
        for(auto row:{a,b}) {
            for(const auto& term:rows_[row]) { nodal_incoming_insert(incoming_[term.first],row); }
        }
        plan_.operations_.push_back({a,b,0,0,0,0,0,true});
    }
    // Sources and resistors of zero ohms set the phase of a node, whose equation then gives their current.
    bool eliminate_sources() {
        for(size_t current=0;current<n_;++current) {
            const auto kind=problem_.kinds[current];
            if(kind!=Unknown::SourceCurrent && (kind!=Unknown::ResistorCurrent || eliminated_[current])) { continue; }
            if(rows_[current].size()!=1) { return false; }
            const size_t node=rows_[current][0].first;
            if(problem_.kinds[node]!=Unknown::Node || eliminated_[node] || incoming_[current].size()!=1
                || incoming_[current][0]!=node) { return false; }
            swap_rows(node,current);
            if(!eliminate(node) || !eliminate(current)) { return false; }
        }
        return true;
    }
    bool eligible_node(size_t node,size_t width) const {
        if(eliminated_[node] || problem_.kinds[node]!=Unknown::Node || rows_[node].size()>width
            || incoming_[node].size()!=rows_[node].size()) { return false; }
        const double* diagonal=find(rows_[node],node);
        if(!diagonal || *diagonal<=0 || !std::isfinite(*diagonal)) { return false; }
        return std::all_of(rows_[node].begin(),rows_[node].end(),[&](const auto& term) {
            const double* reverse=find(rows_[term.first],node);
            return reverse && *reverse==term.second;
        });
    }
    bool eliminate_nodes() {
        // Recover unobserved phases only for full residual checks.
        for(size_t node=0;node<n_;++node) {
            if(problem_.needed[node] || !eligible_node(node,4)) { continue; }
            if(!eliminate(node,true)) { return false; }
            ++plan_.algebraicNodes_;
        }
        // Wider pivots can preempt the smaller ones that would have removed more rows altogether. A second, narrower
        // pass removes nodes unlocked by the first independent set without the transform blow-up of wider cascades.
        for(size_t width:{3,2}) {
            std::vector<bool> adjacent(n_,false);
            for(size_t node=0;node<n_;++node) {
                if(adjacent[node] || !eligible_node(node,width)) { continue; }
                for(const auto& term:rows_[node]) { adjacent[term.first]=true; }
                if(!eliminate(node,true)) { return false; }
                ++plan_.algebraicNodes_;
            }
        }
        return true;
    }

    bool write_matrix() {
        std::vector<int64_t> map(n_,-1);
        for(size_t i=0;i<n_;++i) {
            if(eliminated_[i]) { continue; }
            if(problem_.kinds[i]!=Unknown::Node) { return false; }
            map[i]=static_cast<int64_t>(plan_.retained_.size());
            plan_.retained_.push_back(i);
        }
        plan_.rp.push_back(0);
        for(auto row:plan_.retained_) {
            for(const auto& term:rows_[row]) {
                if(map[term.first]<0) { return false; }
                plan_.ci.push_back(map[term.first]);
                plan_.nz.push_back(term.second);
            }
            plan_.rp.push_back(static_cast<int64_t>(plan_.ci.size()));
        }
        return true;
    }
    bool choose_observed() {
        plan_.needed_=problem_.needed.empty()?std::vector<bool>(n_,true):problem_.needed;
        if(plan_.needed_.size()!=n_) { return false; }
        for(size_t i=0;i<plan_.retained_.size();++i) {
            const auto variable=plan_.retained_[i];
            if(plan_.needed_[variable]) { plan_.observedRetained_.push_back({i,variable}); }
        }
        return true;
    }

    // destination += multiplier*source
    bool accumulate(SparseRow& destination,const SparseRow& source,double multiplier) {
        if(source.empty()) { return true; }
        compileWork_+=source.size();
        if(compileWork_>workLimit_*4) { return false; }
        return (source.size()<=8?insert_terms(destination,source,multiplier):merge_terms(destination,source,multiplier))
            && destination.size()<=entryLimit_;
    }
    static bool insert_terms(SparseRow& destination,const SparseRow& source,double multiplier) {
        for(const auto& term:source) {
            const size_t at=nodal_row_lower(destination,term.first);
            const bool before=at<destination.size() && destination[at].first==term.first;
            const double next=before?destination[at].second+multiplier*term.second:multiplier*term.second;
            if(!std::isfinite(next)) { return false; }
            if(before && next==0) { destination.erase(destination.begin()+at); }
            else if(before) { destination[at].second=next; }
            else if(next!=0) { destination.insert(destination.begin()+at,{term.first,next}); }
        }
        return true;
    }
    bool merge_terms(SparseRow& destination,const SparseRow& source,double multiplier) {
        scratch_.clear();
        scratch_.reserve(destination.size()+source.size());
        auto old=destination.begin();
        for(const auto& term:source) {
            while(old!=destination.end() && old->first<term.first) { scratch_.push_back(*old++); }
            const bool before=old!=destination.end() && old->first==term.first;
            const double next=before?old++->second+multiplier*term.second:multiplier*term.second;
            if(!std::isfinite(next)) { return false; }
            if(next!=0) { scratch_.push_back({term.first,next}); }
        }
        scratch_.insert(scratch_.end(),old,destination.end());
        destination.swap(scratch_);
        return true;
    }

    // What the eliminations do to the right-hand side.
    bool transform() {
        transformed_.resize(n_);
        for(size_t i=0;i<n_;++i) { transformed_[i].emplace_back(i,1.0); }
        for(const auto& op:plan_.operations_) {
            if(op.swap) { transformed_[op.pivot].swap(transformed_[op.other]);continue; }
            for(auto& term:transformed_[op.pivot]) {
                term.second*=op.inverse;
                if(!std::isfinite(term.second)) { return false; }
            }
            for(size_t j=op.incomingBegin;j<op.incomingEnd;++j) {
                const auto& term=plan_.incoming_[j];
                if(!accumulate(transformed_[term.index],transformed_[op.pivot],-term.value)) { return false; }
            }
        }
        return true;
    }
    // Appends the terms that are read, with those of equal rows added up.
    bool write_terms(const SparseRow& expression,std::vector<Term>& destination) const {
        const auto read=[&](size_t slot) { return !omitZero_ || problem_.written[slot]; };
        const auto& aliases=problem_.aliases;
        const bool aliased=!aliases.empty() && std::any_of(expression.begin(),expression.end(),
            [&](const auto& term) { return term.first!=aliases[term.first]; });
        if(!aliased) {
            for(const auto& term:expression) {
                if(read(term.first)) { destination.push_back({term.first,term.second}); }
            }
            return true;
        }
        SparseRow combined;
        for(const auto& term:expression) {
            if(!read(term.first)) { continue; }
            const size_t key=aliases[term.first],at=nodal_row_lower(combined,key);
            if(at<combined.size() && combined[at].first==key) { combined[at].second+=term.second; }
            else { combined.insert(combined.begin()+at,{key,term.second}); }
        }
        for(const auto& [row,value]:combined) {
            if(!std::isfinite(value)) { return false; }
            if(value!=0) { destination.push_back({row,value}); }
        }
        return true;
    }
    bool compile_projection() {
        auto& offsets=plan_.forwardOffsets_;
        offsets.push_back(0);
        for(size_t row=0;row<plan_.retained_.size();++row) {
            if(!write_terms(transformed_[plan_.retained_[row]],plan_.forward_)) { return false; }
            offsets.push_back(plan_.forward_.size());
            plan_.rowsByWidth_[std::min(offsets[row+1]-offsets[row],shortRowMax_+1)].push_back(row);
        }
        return true;
    }

    // Bounds the affine formulas of unobserved variables without compiling them. Normal runs do not reconstruct these
    // variables, but an extreme reduced value must still trigger full reconstruction rather than hide an overflow.
    bool bound_hidden() {
        std::vector<double> boundB(n_,0.0),boundX(n_,0.0);
        for(size_t i=0;i<n_;++i) {
            if(!eliminated_[i]) { boundX[i]=1.0;continue; }
            for(const auto& term:transformed_[i]) { boundB[i]+=std::abs(term.second); }
            if(!std::isfinite(boundB[i])) { return false; }
        }
        for(auto op=plan_.operations_.rbegin();op!=plan_.operations_.rend();++op) {
            if(op->swap) { continue; }
            double b=boundB[op->pivot],x=0.0;
            for(size_t j=op->outgoingBegin;j<op->outgoingEnd;++j) {
                const auto& term=plan_.outgoing_[j];
                b+=std::abs(term.value)*boundB[term.index];
                x+=std::abs(term.value)*boundX[term.index];
            }
            if(!std::isfinite(b) || !std::isfinite(x)) { return false; }
            boundB[op->pivot]=b;boundX[op->pivot]=x;
        }
        for(size_t i=0;i<n_;++i) {
            if(eliminated_[i] && !plan_.needed_[i]) {
                plan_.reconstructionGain_=std::max(plan_.reconstructionGain_,boundB[i]+boundX[i]);
            }
        }
        return std::isfinite(plan_.reconstructionGain_);
    }

    // The needed variables in terms of the right-hand side and of the unknowns that are left.
    bool solve_back() {
        solvedB_.resize(n_);
        solvedX_.resize(n_);
        for(size_t i=0;i<plan_.retained_.size();++i) { solvedX_[plan_.retained_[i]].emplace_back(i,1.0); }
        // A pivot depends on variables that were eliminated after it, so what is
        // needed spreads in the order of elimination.
        const auto& operations=plan_.operations_;
        std::vector<bool> needed=plan_.needed_;
        for(const auto& op:operations) {
            if(op.swap || !needed[op.pivot]) { continue; }
            for(size_t j=op.outgoingBegin;j<op.outgoingEnd;++j) { needed[plan_.outgoing_[j].index]=true; }
        }
        for(auto op=operations.rbegin();op!=operations.rend();++op) {
            if(op->swap || !needed[op->pivot]) { continue; }
            solvedB_[op->pivot].swap(transformed_[op->pivot]);
            for(size_t j=op->outgoingBegin;j<op->outgoingEnd;++j) {
                const auto& term=plan_.outgoing_[j];
                if(!accumulate(solvedB_[op->pivot],solvedB_[term.index],-term.value)
                    || !accumulate(solvedX_[op->pivot],solvedX_[term.index],-term.value)) { return false; }
            }
        }
        return true;
    }
    bool compile_reconstruction() {
        for(size_t i=0;i<n_;++i) {
            if(!eliminated_[i] || !plan_.needed_[i]) { continue; }
            Formula formula{i,plan_.reconstructB_.size(),0,plan_.reconstructX_.size(),0};
            if(!write_terms(solvedB_[i],plan_.reconstructB_)) { return false; }
            double gain=0;
            for(const auto& term:solvedB_[i]) { gain+=std::abs(term.second); }
            for(const auto& term:solvedX_[i]) {
                plan_.reconstructX_.push_back({term.first,term.second});
                gain+=std::abs(term.second);
            }
            formula.bEnd=plan_.reconstructB_.size();
            formula.xEnd=plan_.reconstructX_.size();
            plan_.reconstructionGain_=std::max(plan_.reconstructionGain_,gain);
            plan_.observed_.push_back(formula);
        }
        plan_.rhs.resize(plan_.retained_.size());
        return true;
    }
};

bool NodalReduction::build(const Problem& problem) {
    *this=NodalReduction{};
    const size_t n=problem.kinds.size();
    const auto& aliases=problem.aliases;
    if(!n || problem.rows.size()!=n+1 || (!aliases.empty() && aliases.size()!=n)
        || std::any_of(aliases.begin(),aliases.end(),[&](size_t row) { return row>=n; })) { return false; }
    return Builder(*this,problem).run();
}
void NodalReduction::project(std::vector<double>& full) {
    input_=full;
    project_from(input_);
}
template<size_t width> void NodalReduction::project_short(const double* input) {
    for(const size_t row:rowsByWidth_[width]) {
        const auto* terms=forward_.data()+forwardOffsets_[row];
        double value=0.0;
        for(size_t j=0;j<width;++j) {
            value+=terms[j].value*input[terms[j].index];
        }
        rhs[row]=value;
    }
}
void NodalReduction::project_from(const std::vector<double>& input) {
    project_short<0>(input.data());
    project_short<1>(input.data());
    project_short<2>(input.data());
    project_short<3>(input.data());
    project_short<4>(input.data());
    project_short<5>(input.data());
    project_short<6>(input.data());
    project_short<7>(input.data());
    project_short<8>(input.data());
    for(const size_t row:rowsByWidth_[shortRowMax_+1]) {
        double value=0;
        for(size_t j=forwardOffsets_[row];j<forwardOffsets_[row+1];++j) {
            const auto& term=forward_[j];value+=term.value*input[term.index];
        }
        rhs[row]=value;
    }
}
void NodalReduction::bind_projection_layout(const std::vector<int64_t>& permutation) {
    layoutOffsets_.clear();layoutForward_.clear();layoutRetained_.clear();
    layoutObservedRetained_.clear();
    layoutOffsets_.reserve(permutation.size()+1);
    layoutForward_.reserve(forward_.size());layoutRetained_.reserve(permutation.size());
    std::vector<size_t> placed(permutation.size());
    layoutOffsets_.push_back(0);
    for(size_t slot=0;slot<permutation.size();++slot) {
        const size_t row=permutation[slot];
        placed[row]=slot;
        layoutRetained_.push_back(retained_[row]);
        if(needed_[retained_[row]]) { layoutObservedRetained_.push_back({slot,retained_[row]}); }
        layoutForward_.insert(layoutForward_.end(),forward_.begin()+forwardOffsets_[row],
                              forward_.begin()+forwardOffsets_[row+1]);
        layoutOffsets_.push_back(layoutForward_.size());
    }
    layoutReconstructX_=reconstructX_;
    for(auto& term:layoutReconstructX_) { term.index=placed[term.index]; }
#ifdef JOSAIC_AVX2_AFFINE
    if (permutation.size()>=128 && needed_.size()<=static_cast<size_t>(std::numeric_limits<int32_t>::max())
        && cpu_has_avx2()) { make_layout_packets(); }
#endif
}

#ifdef JOSAIC_AVX2_AFFINE
void NodalReduction::make_layout_packets() {
    projectionPackets_.clear(); projectionTerms_.clear(); scalarProjection_.clear();
    reconstructionPackets_.clear(); reconstructionTerms_.clear(); scalarReconstruction_.clear();
    const auto contiguous=[](const auto& slots) {
        return slots[1]==slots[0]+1 && slots[2]==slots[0]+2 && slots[3]==slots[0]+3;
    };
    const auto width_at=[&](size_t row) { return layoutOffsets_[row+1]-layoutOffsets_[row]; };
    const auto pack_projection=[&](const std::array<int32_t,4>& rows,size_t width) {
        const auto begin=projectionTerms_.size();
        for (size_t term=0;term<width;++term) {
            PacketTerm packed;
            for (size_t lane=0;lane<4;++lane) {
                const auto& source=layoutForward_[layoutOffsets_[rows[lane]]+term];
                packed.columns[lane]=static_cast<int32_t>(source.index);
                packed.weights[lane]=source.value;
            }
            if(contiguous(packed.columns)) { packed.columns[0]=-1-packed.columns[0]; }
            projectionTerms_.push_back(packed);
        }
        projectionPackets_.push_back({rows,begin,projectionTerms_.size(),contiguous(rows)});
    };
    std::map<size_t,std::vector<int32_t>> scattered;
    for (int32_t row=0;row<static_cast<int32_t>(layoutRetained_.size());) {
        const auto width=width_at(row);
        const bool adjacent=layoutRetained_.size()-row>=4 &&
            width_at(row+1)==width && width_at(row+2)==width && width_at(row+3)==width;
        if (adjacent) {
            pack_projection({row,row+1,row+2,row+3},width);
            row+=4;
        } else {
            scattered[width].push_back(row++);
        }
    }
    // Projection rows are independent, so fill groups left over from the
    // contiguous pass without changing any row's accumulation order.
    for (const auto& [width,rows]:scattered) {
        size_t i=0;
        for (;i+4<=rows.size();i+=4) { pack_projection({rows[i],rows[i+1],rows[i+2],rows[i+3]},width); }
        scalarProjection_.insert(scalarProjection_.end(),rows.begin()+i,rows.end());
    }
    std::map<std::pair<size_t,size_t>,std::vector<const Formula*>> widths;
    for (const auto& formula:observed_) {
        widths[{formula.bEnd-formula.bBegin,formula.xEnd-formula.xBegin}].push_back(&formula);
    }
    for (const auto& entry:widths) {
        const auto& width=entry.first;
        const auto& formulas=entry.second;
        size_t i=0;
        for (;i+4<=formulas.size();i+=4) {
            ReconstructionPacket packet;
            for (size_t lane=0;lane<4;++lane) { packet.variables[lane]=formulas[i+lane]->variable; }
            packet.contiguous=contiguous(packet.variables);
            packet.begin=reconstructionTerms_.size();
            const auto append=[&](size_t terms,const std::vector<Term>& from,size_t Formula::* offset) {
                for (size_t j=0;j<terms;++j) {
                    PacketTerm packed;
                    for (size_t lane=0;lane<4;++lane) {
                        const auto& term=from[(formulas[i+lane]->*offset)+j];
                        packed.columns[lane]=static_cast<int32_t>(term.index);
                        packed.weights[lane]=term.value;
                    }
                    if(contiguous(packed.columns)) { packed.columns[0]=-1-packed.columns[0]; }
                    reconstructionTerms_.push_back(packed);
                }
            };
            append(width.first,reconstructB_,&Formula::bBegin);
            packet.mid=reconstructionTerms_.size();
            append(width.second,layoutReconstructX_,&Formula::xBegin);
            packet.end=reconstructionTerms_.size();
            reconstructionPackets_.push_back(packet);
        }
        for (;i<formulas.size();++i) { scalarReconstruction_.push_back(*formulas[i]); }
    }
}

__attribute__((target("avx2")))
void NodalReduction::project_packets(const double* input,const double* scale,double* output) const {
    for (const auto& packet:projectionPackets_) {
        const auto one=[&](size_t j) __attribute__((target("avx2"))) {
            const auto& term=projectionTerms_[j];
            const auto samples=term.columns[0]<0
                ?_mm256_loadu_pd(input+(-1-term.columns[0])):load_indexed(input,term.columns);
            return _mm256_mul_pd(samples,_mm256_loadu_pd(term.weights.data()));
        };
        __m256d v0=_mm256_setzero_pd(),v1=_mm256_setzero_pd(),v2=_mm256_setzero_pd(),v3=_mm256_setzero_pd();
        size_t j=packet.begin;
        for (;j+4<=packet.end;j+=4) {
            v0=_mm256_add_pd(v0,one(j));
            v1=_mm256_add_pd(v1,one(j+1));
            v2=_mm256_add_pd(v2,one(j+2));
            v3=_mm256_add_pd(v3,one(j+3));
        }
        for (;j<packet.end;++j) { v0=_mm256_add_pd(v0,one(j)); }
        const auto value=_mm256_add_pd(_mm256_add_pd(v0,v1),_mm256_add_pd(v2,v3));
        if (packet.contiguous) {
            const auto start=packet.rows[0];
            _mm256_storeu_pd(output+start,_mm256_mul_pd(value,_mm256_loadu_pd(scale+start)));
        } else {
            const auto rows=_mm_loadu_si128(reinterpret_cast<const __m128i*>(packet.rows.data()));
            alignas(32) double results[4];
            _mm256_store_pd(results,_mm256_mul_pd(value,load_indexed(scale,packet.rows)));
            for (size_t lane=0;lane<4;++lane) { output[packet.rows[lane]]=results[lane]; }
        }
    }
}

__attribute__((target("avx2")))
bool NodalReduction::reconstruct_packets(const double* input,const double* reduced,double* output) const {
    const auto sign=_mm256_set1_pd(-0.0),maxValue=_mm256_set1_pd(std::numeric_limits<double>::max());
    auto invalid=_mm256_setzero_pd();
    for (const auto& packet:reconstructionPackets_) {
        const auto accumulate=[&](size_t begin,size_t end,const double* values) __attribute__((target("avx2"))) {
            const auto one=[&](size_t j) __attribute__((target("avx2"))) {
                const auto& term=reconstructionTerms_[j];
                const auto samples=term.columns[0]<0
                    ?_mm256_loadu_pd(values+(-1-term.columns[0])):load_indexed(values,term.columns);
                return _mm256_mul_pd(samples,_mm256_loadu_pd(term.weights.data()));
            };
            __m256d v0=_mm256_setzero_pd(),v1=_mm256_setzero_pd(),v2=_mm256_setzero_pd(),v3=_mm256_setzero_pd();
            size_t j=begin;
            for (;j+4<=end;j+=4) {
                v0=_mm256_add_pd(v0,one(j));
                v1=_mm256_add_pd(v1,one(j+1));
                v2=_mm256_add_pd(v2,one(j+2));
                v3=_mm256_add_pd(v3,one(j+3));
            }
            for (;j<end;++j) { v0=_mm256_add_pd(v0,one(j)); }
            return _mm256_add_pd(_mm256_add_pd(v0,v1),_mm256_add_pd(v2,v3));
        };
        const auto value=_mm256_add_pd(accumulate(packet.begin,packet.mid,input),
                                       accumulate(packet.mid,packet.end,reduced));
        invalid=_mm256_or_pd(invalid,_mm256_cmp_pd(_mm256_andnot_pd(sign,value),maxValue,_CMP_NLE_UQ));
        if (packet.contiguous) {
            _mm256_storeu_pd(output+packet.variables[0],value);
        } else {
            alignas(32) double results[4];
            _mm256_store_pd(results,value);
            for (size_t lane=0;lane<4;++lane) { output[packet.variables[lane]]=results[lane]; }
        }
    }
    return _mm256_movemask_pd(invalid)==0;
}
#endif

void NodalReduction::project_scaled(const std::vector<double>& input,const std::vector<double>& scales,
                                    std::vector<double>& work) const {
    const auto scalar=[&](size_t slot) {
        double value=0.0;
        for(size_t j=layoutOffsets_[slot];j<layoutOffsets_[slot+1];++j) {
            const auto& term=layoutForward_[j];
            value+=term.value*input[term.index];
        }
        work[slot]=value*scales[slot];
    };
#ifdef JOSAIC_AVX2_AFFINE
    if (!projectionPackets_.empty()) {
        project_packets(input.data(),scales.data(),work.data());
        for (auto row:scalarProjection_) { scalar(row); }
        return;
    }
#endif
    for(size_t slot=0;slot<scales.size();++slot) { scalar(slot); }
}
void NodalReduction::expand(std::vector<double>& full,bool reconstructAll) const {
    expand_into(input_,full,reconstructAll);
}
bool NodalReduction::expand_into(const std::vector<double>& input,std::vector<double>& output,
                                bool reconstructAll,const std::vector<double>* layoutRhs) const {
    const auto& reduced=layoutRhs?*layoutRhs:rhs;
    const auto& retained=layoutRhs?layoutRetained_:retained_;
    const auto& termsX=layoutRhs?layoutReconstructX_:reconstructX_;
    // Direct affine formulas preserve every requested unknown. The reduced
    // vector is bounded before reconstruction; the reconstructed outputs are
    // checked for non-finite values below. Large inputs only matter through
    // those outputs, so scanning the whole input vector is unnecessary.
    bool certified=false;
    if(!reconstructAll) {
        const double limit=std::numeric_limits<double>::max()/reconstructionGain_/4;
        reconstructAll=!std::isfinite(reconstructionGain_)
            || !bounded_values(reduced.data(),reduced.size(),limit);
        constexpr uint64_t roundingHeadroomTerms=uint64_t{1}<<48;
        certified=!reconstructAll && std::isfinite(limit)
            && reconstructB_.size()<roundingHeadroomTerms && reconstructX_.size()<roundingHeadroomTerms;
    }
    if(reconstructAll) {
        // Replay the recorded eliminations numerically for full-state checks.
        // This avoids compiling affine formulas for variables that normal runs
        // never request while still validating every original equation.
        std::vector<double> values(input);
        for(const auto& op:operations_) {
            if(op.swap) { std::swap(values[op.pivot],values[op.other]); continue; }
            values[op.pivot]*=op.inverse;
            const double pivot=values[op.pivot];
            for(size_t j=op.incomingBegin;j<op.incomingEnd;++j) {
                const auto& term=incoming_[j];
                values[term.index]-=term.value*pivot;
            }
        }
        for(size_t i=0;i<retained.size();++i) { output[retained[i]]=reduced[i]; }
        for(size_t k=operations_.size();k-->0;) {
            const auto& op=operations_[k];
            if(op.swap) { continue; }
            double value=values[op.pivot];
            for(size_t j=op.outgoingBegin;j<op.outgoingEnd;++j) {
                const auto& term=outgoing_[j];
                value-=term.value*output[term.index];
            }
            output[op.pivot]=value;
        }
        return false;
    }
    bool observedFinite=true;
    const auto& selected=layoutRhs?layoutObservedRetained_:observedRetained_;
    if (reconstructAll || selected.size()*4>=retained.size()*3) {
        for(size_t i=0;i<retained.size();++i) { output[retained[i]]=reduced[i]; }
    } else {
        for(const auto& copy:selected) { output[copy.variable]=reduced[copy.slot]; }
    }
    const auto* formulas=&observed_;
#ifdef JOSAIC_AVX2_AFFINE
    if (layoutRhs && !reconstructionPackets_.empty()) {
        observedFinite=reconstruct_packets(input.data(),reduced.data(),output.data());
        formulas=&scalarReconstruction_;
    }
#endif
    for(const auto& formula:*formulas) {
        double value=0;
        for(size_t j=formula.bBegin;j<formula.bEnd;++j) {
            const auto& term=reconstructB_[j];value+=term.value*input[term.index];
        }
        for(size_t j=formula.xBegin;j<formula.xEnd;++j) {
            const auto& term=termsX[j];value+=term.value*reduced[term.index];
        }
        output[formula.variable]=value;
        if (!std::isfinite(value)) { observedFinite=false; }
    }
    certified=certified && observedFinite;
    return certified;
}
