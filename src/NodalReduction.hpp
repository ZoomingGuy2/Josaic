// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_NODALREDUCTION_HPP
#define JOSAIC_NODALREDUCTION_HPP
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>
namespace josaic::engine::detail {
enum class Unknown : uint8_t {
    Node,ResistorCurrent,JunctionCurrent,JunctionVoltage,InductorCurrent,SourceCurrent,CapacitorCurrent,LineCurrent
};
// Compiled scalar Schur eliminations. Row swaps apply only to equations/RHS;
// reconstruction always returns the original unknown numbering.
class NodalReduction {
    class Builder;
    struct Term { size_t index; double value; };
    struct Operation {
        size_t pivot, other, incomingBegin, incomingEnd, outgoingBegin, outgoingEnd;
        double inverse;
        bool swap;
    };
    std::vector<Operation> operations_;
    std::vector<Term> incoming_, outgoing_;
    std::vector<size_t> retained_;
    struct Formula { size_t variable,bBegin,bEnd,xBegin,xEnd; };
    std::vector<size_t> forwardOffsets_;
    std::vector<size_t> layoutOffsets_,layoutRetained_;
    std::vector<Term> layoutForward_;
    std::vector<Term> layoutReconstructX_;
    std::vector<bool> needed_;
    struct Copy { size_t slot,variable; };
    std::vector<Copy> observedRetained_,layoutObservedRetained_;
    struct PacketTerm {
        std::array<int32_t,4> columns;
        std::array<double,4> weights;
    };
    struct ProjectionPacket {
        std::array<int32_t,4> rows;
        size_t begin,end;
        bool contiguous;
    };
    struct ReconstructionPacket {
        std::array<size_t,4> variables;
        size_t begin,mid,end;
        bool contiguous;
    };
    std::vector<ProjectionPacket> projectionPackets_;
    std::vector<PacketTerm> projectionTerms_;
    std::vector<size_t> scalarProjection_;
    std::vector<ReconstructionPacket> reconstructionPackets_;
    std::vector<PacketTerm> reconstructionTerms_;
    std::vector<Formula> scalarReconstruction_;
    void make_layout_packets();
    void pack_projection(const std::array<int32_t,4>& rows,size_t width);
    void pack_reconstruction(const std::array<const Formula*,4>& formulas,size_t widthB,size_t widthX);
    void replay(const std::vector<double>& input,const std::vector<double>& reduced,
                const std::vector<size_t>& retained,std::vector<double>& output) const;
    void project_packets(const double* input,const double* scale,double* output) const;
    bool reconstruct_packets(const double* input,const double* reduced,double* output) const;
    static constexpr size_t shortRowMax_=8;
    std::array<std::vector<size_t>,shortRowMax_+2> rowsByWidth_;
    template<size_t width> void project_short(const double* input);
    std::vector<Term> forward_,reconstructB_,reconstructX_;
    std::vector<Formula> observed_;
    std::vector<double> input_;
    double reconstructionGain_ = 1;
    size_t algebraicNodes_ = 0;
  public:
    std::vector<int64_t> rp, ci;
    std::vector<double> nz, rhs;
    size_t size() const { return retained_.size(); }
    size_t algebraicNodes() const { return algebraicNodes_; }
    // Row-compressed, and what is known about it.
    struct Problem {
        const std::vector<int64_t>& rows;
        const std::vector<int64_t>& columns;
        const std::vector<double>&  values;
        const std::vector<Unknown>& kinds;
        std::vector<bool>           needed{};  // unknowns that a step reads, by default all
        std::vector<bool>           written{}; // rows of the right-hand side that can differ from positive zero
        std::vector<size_t>         aliases{}; // for each row, one with the same right-hand side
        bool                        removeAlgebraicNodes=false;
    };
    // False where the whole system has to be solved instead.
    bool build(const Problem& problem);
    void project(std::vector<double>& full);
    void expand(std::vector<double>& full,bool reconstructAll=true) const;
    void project_from(const std::vector<double>& input);
    void bind_projection_layout(const std::vector<int64_t>& permutation);
    void project_scaled(const std::vector<double>& input,const std::vector<double>& scales,
                        std::vector<double>& work) const;
    // Returns true when the overflow guard proves that all live outputs
    // are finite. Untouched entries retain their prior, validated values.
    bool expand_into(const std::vector<double>& input,std::vector<double>& output,
                     bool reconstructAll,const std::vector<double>* layoutRhs=nullptr) const;
};
}
#endif
