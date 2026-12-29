// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "Input.hpp"
#include "Matrix.hpp"
#include "Simulation.hpp"
#include "NodalReduction.hpp"
#include "SymmetricSolve.hpp"
#include "Transient.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
namespace {
enum class Policy { Normal,CorruptSymmetric,CorruptReconstruction };
Policy policy=Policy::Normal;bool corrupted=false;
}
extern "C" void real_symmetric(josaic::engine::detail::SymmetricSolve*,std::vector<double>&)
    asm("__real__ZN6josaic6engine6detail14SymmetricSolve5solveERSt6vectorIdSaIdEE");
extern "C" void wrap_symmetric(josaic::engine::detail::SymmetricSolve*,std::vector<double>&)
    asm("__wrap__ZN6josaic6engine6detail14SymmetricSolve5solveERSt6vectorIdSaIdEE");
extern "C" void wrap_symmetric(josaic::engine::detail::SymmetricSolve* solver,std::vector<double>& rhs) {
    real_symmetric(solver,rhs);
    if(policy==Policy::CorruptSymmetric && !corrupted && !rhs.empty()) {rhs[0]+=1;corrupted=true;}
}
extern "C" bool real_expand(const josaic::engine::detail::NodalReduction*,const std::vector<double>&,
                            std::vector<double>&,bool,const std::vector<double>*)
    asm("__real__ZNK6josaic6engine6detail14NodalReduction11expand_intoERKSt6vectorIdSaIdEERS5_bPS6_");
extern "C" bool wrap_expand(const josaic::engine::detail::NodalReduction*,const std::vector<double>&,
                            std::vector<double>&,bool,const std::vector<double>*)
    asm("__wrap__ZNK6josaic6engine6detail14NodalReduction11expand_intoERKSt6vectorIdSaIdEERS5_bPS6_");
extern "C" bool wrap_expand(const josaic::engine::detail::NodalReduction* plan,const std::vector<double>& rhs,
                            std::vector<double>& solution,bool all,const std::vector<double>* permuted) {
    const bool finite=real_expand(plan,rhs,solution,all,permuted);
    if(policy==Policy::CorruptReconstruction && all && !corrupted && !solution.empty()) {
        solution[0]+=1;corrupted=true;
    }
    return finite;
}
struct Run {josaic::engine::Results result;josaic::engine::SimulationStatistics stats;};
Run run(const char* path,Policy requested,bool nodal,bool symmetric) {
    policy=requested;corrupted=false;
    josaic::engine::Input input(josaic::engine::AnalysisType::Phase,0,true);input.parse_input(path);
    input.netlist.expand_maindesign(input.parameters);
    josaic::engine::Transient::identify_simulation(input.controls,input.transSim,input.parameters);
    josaic::engine::Matrix matrix;matrix.create_matrix(input);josaic::engine::find_relevant_traces(input,matrix);
    josaic::engine::SimulationOptions options;options.parallelBlocks=false;options.maxWorkers=1;
    options.condenseNodes=nodal;options.symmetricSolve=symmetric;
    josaic::engine::Simulation simulation(input,matrix,options);
    if(requested!=Policy::Normal && !corrupted) {throw std::runtime_error("Failure injection did not run");}
    return {std::move(simulation.results),simulation.statistics()};
}
void compare(const Run& expected,const Run& actual) {
    if(expected.result.timeAxis!=actual.result.timeAxis) {throw std::runtime_error("Recovery changed time grid");}
    const auto histories=[](const auto& a,const auto& b) {
        if(a.size()!=b.size()) {throw std::runtime_error("Recovery changed storage count");}
        for(size_t i=0;i<a.size();++i) {
            if(a[i].has_value()!=b[i].has_value() || (a[i] && a[i]->size()!=b[i]->size())) {throw std::runtime_error("Recovery changed trace capture");}
            if(!a[i]) {continue;}
            for(size_t k=0;k<a[i]->size();++k) {
                if(!std::isfinite((*b[i])[k]) || std::abs((*a[i])[k]-(*b[i])[k])>1e-10+1e-8*std::abs((*a[i])[k])) {throw std::runtime_error("Recovery changed waveform");}
            }
        }
    };
    histories(expected.result.xVector,actual.result.xVector);histories(expected.result.sourceCurrents,actual.result.sourceCurrents);
}
int main(int argc,char** argv) {
    try {
        if(argc!=2) {throw std::runtime_error("Expected chain fixture");}
        const auto nodal=run(argv[1],Policy::Normal,true,false);
        const auto restored=run(argv[1],Policy::CorruptSymmetric,true,true);
        if(!restored.stats.symmetricFallbacks) {throw std::runtime_error("Bad LDL result did not trigger KLU recovery");}
        compare(nodal,restored);
        const auto full=run(argv[1],Policy::Normal,false,false);
        const auto restoredFull=run(argv[1],Policy::CorruptReconstruction,true,true);
        if(!restoredFull.stats.nodalFallbacks || restoredFull.stats.condensedBlocks) {throw std::runtime_error("Bad reconstruction did not restore the full system");}
        compare(full,restoredFull);
    }catch(const std::exception& error) {std::cerr<<error.what()<<'\n';return 1;}
}
