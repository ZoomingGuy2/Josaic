// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_BLOCKPACKETS_HPP
#define JOSAIC_BLOCKPACKETS_HPP

// Four devices of a block at once, with AVX2. The results are the same as those of BlockDevices.hpp, bit by bit.

#include "BlockDevices.hpp"
#include "PhaseOffset.hpp"

#include <array>
#include <cstdint>
#include <map>
#include <vector>

namespace josaic::engine::blocks {

#ifdef JOSAIC_AVX2_DEVICES
#    define JOSAIC_AVX2 __attribute__((target("avx2")))
#    define JOSAIC_AVX2_INLINE __attribute__((target("avx2"), always_inline)) inline

extern "C" __m256d _ZGVdN4v_sin(__m256d);

using Four = std::array<double, 4>;
JOSAIC_AVX2_INLINE __m256d all(double value) { return _mm256_set1_pd(value); }
JOSAIC_AVX2_INLINE __m256d load(const Four& values) { return _mm256_loadu_pd(values.data()); }
JOSAIC_AVX2_INLINE void    store(Four& values, __m256d v) { _mm256_storeu_pd(values.data(), v); }
JOSAIC_AVX2_INLINE __m256d times(double factor, __m256d v) { return _mm256_mul_pd(all(factor), v); }
JOSAIC_AVX2_INLINE __m256d size_of(__m256d v) { return _mm256_andnot_pd(all(-0.0), v); }

// Where four values are
class Lanes {
    enum class Layout : uint8_t { Anywhere, Same, Adjacent };
    std::array<int32_t, 4> index_{};
    Layout                 layout_ = Layout::Anywhere;

  public:
    template <class Index> explicit Lanes(Index&& index) {
        for (size_t lane = 0; lane < 4; ++lane) { index_[lane] = static_cast<int32_t>(index(lane)); }
        const auto all_at = [&](int32_t distance) {
            return index_[1] == index_[0] + distance && index_[2] == index_[0] + 2 * distance && index_[3] == index_[0] + 3 * distance;
        };
        if (all_at(0)) { layout_ = Layout::Same; }
        if (all_at(1)) { layout_ = Layout::Adjacent; }
    }
    JOSAIC_AVX2_INLINE __m256d read(const double* values) const {
        if (layout_ == Layout::Same) { return _mm256_broadcast_sd(values + index_[0]); }
        if (layout_ == Layout::Adjacent) { return _mm256_loadu_pd(values + index_[0]); }
        const auto low  = _mm_set_pd(values[index_[1]], values[index_[0]]);
        const auto high = _mm_set_pd(values[index_[3]], values[index_[2]]);
        return _mm256_insertf128_pd(_mm256_castpd128_pd256(low), high, 1);
    }
    JOSAIC_AVX2_INLINE void write(double* values, __m256d v) const {
        if (layout_ == Layout::Adjacent) { return _mm256_storeu_pd(values + index_[0], v); }
        Four lanes;
        store(lanes, v);
        for (size_t lane = 0; lane < 4; ++lane) { values[index_[lane]] = lanes[lane]; }
    }
};

struct ResistorPacket {
    Lanes positive, negative, current;
    Four  last;

    explicit ResistorPacket(const CompactResistor* d)
        : positive([d](size_t k) { return d[k].positive; }), negative([d](size_t k) { return d[k].negative; }),
          current([d](size_t k) { return d[k].current; }), last{d[0].lastPhase, d[1].lastPhase, d[2].lastPhase, d[3].lastPhase} {}
    JOSAIC_AVX2_INLINE void stamp(const Step& s) {
        const auto phase = _mm256_sub_pd(positive.read(s.x), negative.read(s.x));
        const auto next  = _mm256_sub_pd(times(4.0 / 3.0, phase), times(1.0 / 3.0, load(last)));
        store(last, phase);
        current.write(s.rhs, next);
    }
};

struct CapacitorPacket {
    Lanes               positive, negative, current;
    std::array<Four, 3> last{};

    explicit CapacitorPacket(const Capacitor* d)
        : positive([d](size_t k) { return d[k].positive; }), negative([d](size_t k) { return d[k].negative; }),
          current([d](size_t k) { return d[k].current; }) {}
    JOSAIC_AVX2_INLINE void stamp(const Step& s) {
        const auto phase = _mm256_sub_pd(positive.read(s.x), negative.read(s.x));
        const auto last0 = load(last[0]), last1 = load(last[1]), last2 = load(last[2]);
        auto next = _mm256_sub_pd(times(8.0 / 3.0, phase), times(22.0 / 9.0, last0));
        next = _mm256_add_pd(next, times(8.0 / 9.0, last1));
        next = _mm256_sub_pd(next, times(1.0 / 9.0, last2));
        store(last[2], last1);
        store(last[1], last0);
        store(last[0], phase);
        current.write(s.rhs, next);
    }
};

struct VoltagePacket {
    Lanes current, source;
    Four  phase{}, last{};

    explicit VoltagePacket(const VoltageSource* d)
        : current([d](size_t k) { return d[k].current; }), source([d](size_t k) { return d[k].source; }) {}
    JOSAIC_AVX2_INLINE void stamp(const Step& s) {
        const auto latest = load(phase);
        auto next = _mm256_add_pd(times(s.voltageScale, source.read(s.sources)), times(4.0 / 3.0, latest));
        next = _mm256_sub_pd(next, times(1.0 / 3.0, load(last)));
        store(last, latest);
        store(phase, next);
        current.write(s.rhs, next);
    }
};

struct alignas(32) JunctionPacket {
    struct Model {
        double critical, harmonic, offset, cap1, cap2;
        double lower, upper, transitionCurrent, subgap, transition, normal;
        bool   variableResistance;
        double offsetCosine = std::cos(offset);

        explicit Model(const Junction& j)
            : critical(j.d.critical), harmonic(j.d.harmonic), offset(j.d.offset), cap1(j.cap1), cap2(j.cap2), lower(j.d.lower), upper(j.d.upper),
              transitionCurrent(j.d.transitionCurrent), subgap(j.d.subgap), transition(j.d.transition), normal(j.d.normal),
              variableResistance(j.d.variableResistance) {}
        std::array<double, 12> key() const {
            return {critical, harmonic, offset, cap1, cap2, lower, upper, transitionCurrent, subgap, transition, normal, variableResistance ? 1.0 : 0.0};
        }
    };

    Lanes                 positive, negative, variable, current;
    std::array<size_t, 4> coefficient;
    size_t                model;
    bool                  allSubgap;
    Four                  stamp, it{}, last{}, before{}, latestVoltage{}, lastVoltage{}, voltageBefore{};

    JunctionPacket(const std::array<const Junction*, 4>& d, size_t modelIndex)
        : positive([&](size_t k) { return d[k]->d.positive; }), negative([&](size_t k) { return d[k]->d.negative; }),
          variable([&](size_t k) { return d[k]->d.variable; }), current([&](size_t k) { return d[k]->d.current; }),
          coefficient{d[0]->coefficient, d[1]->coefficient, d[2]->coefficient, d[3]->coefficient}, model(modelIndex),
          allSubgap(d[0]->d.variableResistance), stamp{d[0]->d.stamp, d[1]->d.stamp, d[2]->d.stamp, d[3]->d.stamp} {}

    // The phases, less the offset of the model, and what offset_sine() adds for them
    struct Angles { __m256d angles, lost; };

    template <bool derive> JOSAIC_AVX2_INLINE Prepared prepare(const Step& s, const Model& m, Angles& result) {
        const auto phase = _mm256_sub_pd(positive.read(s.x), negative.read(s.x)), last0 = load(last);
        __m256d    voltage;
        if constexpr (derive) {
            const auto past = _mm256_sub_pd(times(4.0 / 3.0, last0), times(1.0 / 3.0, load(before)));
            voltage = _mm256_mul_pd(_mm256_sub_pd(phase, past), all(1.0 / s.advance));
        } else {
            voltage = variable.read(s.x);
        }
        const auto voltage1  = load(lastVoltage);
        const auto predicted = _mm256_add_pd(_mm256_sub_pd(times(5.0 / 2.0, voltage), times(2.0, voltage1)), times(1.0 / 2.0, load(voltageBefore)));
        const auto past      = _mm256_sub_pd(times(4.0 / 3.0, phase), times(1.0 / 3.0, last0));
        const auto next      = _mm256_add_pd(past, times(s.advance, predicted));
        if (s.checkAdvance && _mm256_movemask_pd(_mm256_cmp_pd(size_of(_mm256_sub_pd(next, phase)), all(largestAdvance), _CMP_GT_OQ))) {
            return Prepared::StepTooLarge;
        }
        store(before, last0);
        store(last, phase);
        store(latestVoltage, voltage);
        store(voltageBefore, voltage1);
        const auto offset = all(m.offset);
        result.angles = _mm256_sub_pd(next, offset);
        if (m.offset != 0.0) { // see PhaseOffset.hpp; so close to zero the cosine is that of the offset
            const auto small = _mm256_cmp_pd(size_of(next), all(detail::smallPhase), _CMP_LT_OQ);
            result.lost = _mm256_and_pd(small, times(m.offsetCosine, _mm256_sub_pd(next, _mm256_add_pd(result.angles, offset))));
        }
        variable.write(s.rhs, past);
        return m.variableResistance && follow(s, m, predicted) ? Prepared::NewStamp : Prepared::Same;
    }

    // Selects the part of the current-voltage curve. True if that changed the matrix.
    JOSAIC_AVX2_INLINE bool follow(const Step& s, const Model& m, __m256d voltage) {
        const auto zero = _mm256_setzero_pd(), size = size_of(voltage), low = _mm256_cmp_pd(size, all(m.lower), _CMP_LT_OQ);
        const bool below = _mm256_movemask_pd(low) == 15;
        if (allSubgap && below) {
            store(it, zero);
            return false;
        }
        allSubgap = below;
        const auto middle = _mm256_cmp_pd(size, all(m.upper), _CMP_LT_OQ), old = load(stamp);
        const auto fresh  = _mm256_blendv_pd(_mm256_blendv_pd(all(m.normal), all(m.transition), middle), all(m.subgap), low);
        const auto sign   = _mm256_and_pd(all(-0.0), _mm256_cmp_pd(voltage, zero, _CMP_LT_OQ));
        store(it, _mm256_and_pd(_mm256_andnot_pd(low, middle), _mm256_xor_pd(all(m.transitionCurrent), sign)));
        const int updates = _mm256_movemask_pd(_mm256_cmp_pd(old, fresh, _CMP_NEQ_UQ));
        if (!updates) { return false; }
        store(stamp, fresh);
        for (size_t lane = 0; lane < 4; ++lane) { s.nz[coefficient[lane]] = stamp[lane]; }
        return true;
    }

    JOSAIC_AVX2_INLINE void finish(double* rhs, __m256d sine, const Model& m) {
        const auto voltage = load(latestVoltage);
        const auto supercurrent = times(m.critical, times(m.harmonic, sine));
        const auto balance = _mm256_add_pd(_mm256_sub_pd(supercurrent, times(m.cap1, voltage)), times(m.cap2, load(lastVoltage)));
        current.write(rhs, _mm256_mul_pd(load(stamp), _mm256_add_pd(balance, load(it))));
        store(lastVoltage, voltage);
    }

    JOSAIC_AVX2_INLINE static __m256d sine(__m256d angles) {
        if (_mm256_movemask_pd(_mm256_cmp_pd(size_of(angles), all(1e6), _CMP_LT_OQ)) == 15) { return _ZGVdN4v_sin(angles); }
        Four lanes;
        store(lanes, angles);
        for (auto& lane : lanes) { lane = std::sin(lane); }
        return load(lanes);
    }
};

// Takes the devices that come in groups of four alike, and leaves the others to the caller.
class Packets {
    std::vector<JunctionPacket::Model> models_;
    std::vector<JunctionPacket>        junctions_;
    std::vector<ResistorPacket>        resistors_;
    std::vector<CapacitorPacket>       capacitors_;
    std::vector<VoltagePacket>         voltages_;

    template <class Packet, class Device> static void take(std::vector<Packet>& packets, std::vector<Device>& devices) {
        const size_t taken = devices.size() / 4 * 4;
        packets.reserve(taken / 4);
        for (size_t k = 0; k < taken; k += 4) { packets.emplace_back(&devices[k]); }
        devices.erase(devices.begin(), devices.begin() + static_cast<std::ptrdiff_t>(taken));
    }
    void take(std::vector<Junction>& junctions) {
        std::map<std::array<double, 12>, size_t> known;
        std::vector<std::vector<size_t>>         groups; // of the same model
        for (size_t k = 0; k < junctions.size(); ++k) {
            const JunctionPacket::Model model(junctions[k]);
            const auto [entry, isNew] = known.emplace(model.key(), models_.size());
            if (isNew) {
                models_.push_back(model);
                groups.emplace_back();
            }
            groups[entry->second].push_back(k);
        }
        std::map<size_t, JunctionPacket> ordered; // by the first junction, so that neighbors stay together
        std::vector<char>                taken(junctions.size());
        for (size_t model = 0; model < groups.size(); ++model) {
            const auto& group = groups[model];
            for (size_t k = 0; k + 4 <= group.size(); k += 4) {
                const auto at = [&](size_t lane) { return &junctions[group[k + lane]]; };
                ordered.emplace(group[k], JunctionPacket({at(0), at(1), at(2), at(3)}, model));
                for (size_t lane = 0; lane < 4; ++lane) { taken[group[k + lane]] = 1; }
            }
        }
        for (const auto& packet : ordered) { junctions_.push_back(packet.second); }
        std::vector<Junction> left;
        for (size_t k = 0; k < junctions.size(); ++k) {
            if (!taken[k]) { left.push_back(junctions[k]); }
        }
        junctions.swap(left);
    }

    template <bool derive> JOSAIC_AVX2 __attribute__((noinline)) Prepared stamp_junctions(const Step& s) {
        bool changed = false;
        for (auto& packet : junctions_) {
            const auto&            model = models_[packet.model];
            JunctionPacket::Angles a{_mm256_setzero_pd(), _mm256_setzero_pd()};
            const auto             outcome = packet.template prepare<derive>(s, model, a);
            if (outcome == Prepared::StepTooLarge) { return outcome; }
            changed = changed || outcome == Prepared::NewStamp;
            auto sine = JunctionPacket::sine(a.angles);
            if (model.offset != 0.0) { sine = _mm256_add_pd(sine, a.lost); }
            packet.finish(s.rhs, sine, model);
        }
        return changed ? Prepared::NewStamp : Prepared::Same;
    }
    template <class Packet> JOSAIC_AVX2 static void stamp_all(std::vector<Packet>& packets, const Step& s) {
        for (auto& packet : packets) { packet.stamp(s); }
    }

  public:
    void take_all(std::vector<Junction>& junctions, std::vector<CompactResistor>& resistors, std::vector<Capacitor>& capacitors,
                  std::vector<VoltageSource>& voltages) {
        // Noise is drawn device by device.
        if (std::none_of(junctions.begin(), junctions.end(), [](const Junction& j) { return j.d.noise.function; })) { take(junctions); }
        if (std::none_of(resistors.begin(), resistors.end(), [](const CompactResistor& r) { return r.noise; })) { take(resistors_, resistors); }
        take(capacitors_, capacitors);
        take(voltages_, voltages);
    }
    size_t   junction_count() const { return 4 * junctions_.size(); }
    Prepared junctions(const Step& s) { return s.deriveVoltage ? stamp_junctions<true>(s) : stamp_junctions<false>(s); }
    void     resistors(const Step& s) { stamp_all(resistors_, s); }
    void     capacitors(const Step& s) { stamp_all(capacitors_, s); }
    void     voltages(const Step& s) { stamp_all(voltages_, s); }
};

#else

class Packets { // Everything is left to the caller.
  public:
    void     take_all(std::vector<Junction>&, std::vector<CompactResistor>&, std::vector<Capacitor>&, std::vector<VoltageSource>&) {}
    size_t   junction_count() const { return 0; }
    Prepared junctions(const Step&) { return Prepared::Same; }
    void     resistors(const Step&) {}
    void     capacitors(const Step&) {}
    void     voltages(const Step&) {}
};

#endif

} // namespace josaic::engine::blocks

#endif // JOSAIC_BLOCKPACKETS_HPP
