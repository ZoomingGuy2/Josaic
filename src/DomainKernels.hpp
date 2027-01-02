// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_DOMAIN_KERNELS_HPP
#define JOSAIC_DOMAIN_KERNELS_HPP

// The inner loops of the domain engine (see DomainRuntime.cpp). A packet is four doubles.
//
// Terminal pairs are processed in rows of four: four pairs of one domain, or the same pair of four identical domains
// (a "stack"). The branches between the terminals hang on the row, and each kind of row has its own function.

#include "DomainPacket.hpp"
#include "Noise.hpp"
#include "Tunnel.hpp"
#include <cstdint>
#include <initializer_list>

namespace josaic::engine::domains {

// What hangs on a row. A capacitance or resistance in parallel to a junction is part of the junction.
enum : unsigned {
    Junction = 1, Capacitor = 2, Resistor = 4,
    Line = 8, NearLine = 16,  // NearLine: a delay of one step, so the wave leaves before anything else happens in the step
    Folded = 32,              // branch phase = a * pair phase + b * J: a series inductance was folded in
    Driven = 64,              // the branch adds its own current: a source, or thermal noise
    Extra = 128,              // more branches for a row that already has some
    Shifted = 256,            // junction with a phase offset
    Tunnel = 512,             // junction with a microscopic tunnel current, see Tunnel.hpp
    Between = 1024,           // line with a delay between two steps: what arrives is interpolated between the waves of both
    Section = 2048            // part of lines that are shorter than a step, see Branch::memory
};
// Packets a row takes from the two streams of its group:
//   coefficients  [a b] if folded, then  junction: k0 k1 k2 Ic [offset]  tunnel junction: k0 k1 k2 Ic, number of its table  capacitor: k0 k1 k2  resistor: k0  line: Y, Y of the line [share of the older wave]
//                 section: k0 k1 k2 gain decay
//   state         junction, capacitor: four past phases [J]   resistor: past phase [J]   line: past phase, 2H + wave [J H wave]
//                 tunnel junction: four past phases [J], then what TunnelSize lists
//                 section: past phase, history of the step, S [J]
//                 driven branches: value and slope of the current
// J = k0 P0 + k1 P1 + k2 P2 + k3 P3 with P0 the newest phase. Two of the four are always related: k3 = -k2 / 8 for a
// capacitance, and k1 = -k0 / 4 for a pure resistance.
// What a tunnel junction keeps, in packets: the predicted phase and, for one and two steps ago, cos(phase / 2) - 1 and
// sin(phase / 2); then the sums over the past, for each exponential one of the cosines and one of the sines. Complex exponentials
// have two numbers per sum, those of the last two steps.
struct TunnelSize {
    int complex = 0, real = 0;
    static constexpr int fixed = 5, constants = 5;
    int state() const { return fixed + 4 * complex + 2 * real; }
    int table() const { return constants + 6 * complex + 3 * real; } // the constants, then decay and weights of each exponential
};
struct TunnelRow { const double* table = nullptr; TunnelSize size; }; // TunnelTable for the four lanes of a packet
constexpr int rowKindCount = 79;
struct RowKinds { unsigned kind[rowKindCount]; };
// Every combination a row can start with, then the ones that add branches to a started row.
constexpr RowKinds row_kinds() {
    RowKinds r{};
    int n = 0;
    r.kind[n++] = 0;
    for (const unsigned b : {Junction + 0u, Junction | Resistor, Junction | Capacitor, Junction | Capacitor | Resistor, Capacitor + 0u, Capacitor | Resistor, Resistor + 0u, Line + 0u, NearLine + 0u,
                             Tunnel + 0u, Tunnel | Resistor, Tunnel | Capacitor, Tunnel | Capacitor | Resistor}) {
        for (const unsigned f : {0u, Folded + 0u}) { r.kind[n++] = b | f; if (b != Capacitor) { r.kind[n++] = b | f | Driven; } }
    }
    for (const unsigned b : {Junction + 0u, Capacitor + 0u, Resistor + 0u, Line + 0u, NearLine + 0u, Junction | Shifted, Tunnel + 0u}) { r.kind[n++] = b | Folded | Extra; if (b != Capacitor) { r.kind[n++] = b | Folded | Extra | Driven; } }
    for (const unsigned b : {Line | Between, NearLine | Between}) { for (const unsigned f : {0u, Folded + 0u, Folded | Extra}) { r.kind[n++] = b | f; r.kind[n++] = b | f | Driven; } }
    for (const unsigned f : {0u, Folded + 0u, Folded | Extra}) { r.kind[n++] = Section | f; }
    return r;
}
inline int row_kind_index(unsigned kind) {
    static constexpr RowKinds all = row_kinds();
    for (int k = 0; k < rowKindCount; ++k) { if (all.kind[k] == kind) { return k; } }
    return -1;
}

constexpr int packets(int n) { return (n + 3) / 4; }
constexpr int maxRows = 250;                       // per group
constexpr int maxSeparators = 1024;                // unknowns, or boundary values, of a block of separator equations
struct Run { uint8_t kind = 0, rows = 0; uint16_t row = 0, coef = 0, state = 0; }; // consecutive rows of one kind; no rows: end of the list
struct Check { uint16_t state, lead; };            // a junction row, for the exact test
struct Group;
struct Crossing { const Group* group; int check, lane; double past, ahead; }; // a junction beyond its subgap region: past phases, and predicted change against them
struct NearRow { uint16_t row, state, coef, port, folded; };
// A packet of junctions whose noise depends on their phase, see unsteady_noise(). Its data, in packets:
enum UnsteadyData { SteadyValue, SteadySlope,      // what else drives the branch, as value and slope
    FoldA, FoldB, PhaseOffset, MinusCritical, NoiseGain, FirstLine, FirstRise, SecondLine, SecondRise, DriftLine, DriftRise, Heat, NoiseNow, unsteadyPackets };
struct UnsteadyRow { uint16_t row = 0, state = 0, drive = 0; bool folded = false, shot = false, quantum = false, drifts = false; double* data = nullptr;
    const NoiseCurve* curve[4] = {}; double perPhase[4] = {}; bool curved = false; }; // no data: end of the list
struct Port { int wave = 0, column = 0, partner = 0; }; // place of a line port in the rings, and of the port at the other end

} // namespace josaic::engine::domains

#ifdef JOSAIC_DOMAIN_ENGINE
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <limits>
#include <utility>
#include <vector>

namespace josaic::engine::domains {

// sin(x). The nearest multiple of pi is removed in one fused step, which leaves less error than the rounding already
// present in x; an odd polynomial then covers [-pi/2, pi/2] to 1.6e-16.
JOSAIC_INLINE V sine_near(V t, V r) { // r: x without that multiple, whose number is in t
    const V s = mul(r, r);
    V p = mla(all(-7.373312128139531e-13), s, all(1.6048093034560196e-10));
    p = mla(p, s, all(-2.505188020760467e-08));
    p = mla(p, s, all(2.7557316599663514e-06));
    p = mla(p, s, all(-0.00019841269825050345));
    p = mla(p, s, all(0.008333333333285524));
    p = mla(p, s, all(-0.16666666666666186));
    return flip_if_odd(mla(mul(p, s), r, r), t);
}
JOSAIC_INLINE V sine(V x) {
    const V magic = all(6755399441055744.0), t = mla(x, all(0.3183098861837907), magic), n = minus(t, magic);
    return sine_near(t, mls(n, all(3.141592653589793), x));
}
// sin(x - offset) for a junction with PHI, which begins at the top of its potential if PHI is pi. There two tiny things
// decide: the double closest to pi is not quite pi, so its sine is 1.2e-16 and not 0; and what rounding takes from a tiny x
// has to be put back, or nothing pushes the junction further down.
JOSAIC_INLINE V sine(V x, V offset) {
    const V d = minus(x, offset), lost = minus(x, plus(d, offset));
    const V magic = all(6755399441055744.0), t = mla(d, all(0.3183098861837907), magic), n = minus(t, magic);
    return sine_near(t, plus(mls(n, all(1.2246467991473532e-16), mls(n, all(3.141592653589793), d)), lost));
}

// Sine and cosine - 1 of x / 2.
JOSAIC_INLINE void half_angle(V x, V& s, V& c) {
    const V half = mul(all(0.5), x), magic = all(6755399441055744.0), t = mla(half, all(0.3183098861837907), magic), n = minus(t, magic);
    const V r = mls(n, all(3.141592653589793), half), q = mul(r, r);
    V p = mla(all(-7.373312128139531e-13), q, all(1.6048093034560196e-10));
    p = mla(p, q, all(-2.505188020760467e-08));
    p = mla(p, q, all(2.7557316599663514e-06));
    p = mla(p, q, all(-0.00019841269825050345));
    p = mla(p, q, all(0.008333333333285524));
    p = mla(p, q, all(-0.16666666666666186));
    s = flip_if_odd(mla(mul(p, q), r, r), t);
    V e = all(4.110317623312165e-19); // Taylor series; what it leaves out is below 1e-17
    e = mla(e, q, all(-1.5619206968586225e-16));
    e = mla(e, q, all(4.779477332387385e-14));
    e = mla(e, q, all(-1.1470745597729725e-11));
    e = mla(e, q, all(2.08767569878681e-09));
    e = mla(e, q, all(-2.755731922398589e-07));
    e = mla(e, q, all(2.48015873015873e-05));
    e = mla(e, q, all(-0.001388888888888889));
    e = mla(e, q, all(0.041666666666666664));
    e = mla(e, q, all(-0.5));
    c = minus(flip_if_odd(mla(e, q, all(1.0)), t), all(1.0));
}

// x * coth(x), see Noise::excess(). With e = exp(-2|x|) - 1 it is -|x| * (2 + e) / e.
JOSAIC_INLINE V excess(V x) {
    const V magic = all(6755399441055744.0 + 1023), a = smaller(larger(magnitude(x), all(1e-30)), all(100.0));
    const V t = mla(a, all(-2.8853900817779268), magic), n = minus(t, magic), r = mls(n, all(0.6931471805599453), mul(a, all(-2.0)));
    V p = mla(all(1.0 / 479001600), r, all(1.0 / 39916800)); // (exp(r) - 1) / r for |r| < 0.35
    p = mla(p, r, all(1.0 / 3628800));
    p = mla(p, r, all(1.0 / 362880));
    p = mla(p, r, all(1.0 / 40320));
    p = mla(p, r, all(1.0 / 5040));
    p = mla(p, r, all(1.0 / 720));
    p = mla(p, r, all(1.0 / 120));
    p = mla(p, r, all(1.0 / 24));
    p = mla(p, r, all(1.0 / 6));
    p = mla(p, r, all(0.5));
    p = mla(p, r, all(1.0));
    const V scale = power_of_two(t), e = mla(scale, mul(p, r), minus(scale, all(1.0)));
    return mul(larger(magnitude(x), a), quotient(plus(all(2.0), e), minus(zero(), e)));
}

// An operator has one number per row. The rows of a stack are packets with four identical domains, so there a number is
// loaded into all four lanes, which takes no longer than loading a packet and needs a quarter of the memory.
template <bool Stack> constexpr int rowWidth = Stack ? 1 : 4; // numbers per packet of rows
template <bool Stack> JOSAIC_INLINE V weights(const double* a) { if constexpr (Stack) { return all(*a); } else { return load(a); } }
constexpr int column_size(int R, bool stack) { return stack ? 4 * packets(R) : 4 * R; } // of an operator with R packets of rows

// M packets in registers. A recursive struct, because GCC keeps an array of packets in memory and stores every
// accumulator back on every pass through a loop.
template <int M> struct Packets {
    Packets<M - 1> rest;
    V top;
    JOSAIC_INLINE void clear() { rest.clear(); top = zero(); }
    JOSAIC_INLINE void get(const double* y) { rest.get(y); top = load(y + 4 * (M - 1)); }
    JOSAIC_INLINE void put(double* y) const { rest.put(y); store(y + 4 * (M - 1), top); }
    JOSAIC_INLINE void add(const Packets& o) { rest.add(o.rest); top = plus(top, o.top); }
    template <bool Stack> JOSAIC_INLINE void axpy(V x, const double* a, ptrdiff_t stride) { rest.template axpy<Stack>(x, a, stride); top = mla(x, weights<Stack>(a + stride * (M - 1)), top); }
    template <bool Stack> JOSAIC_INLINE V dot(const double* a, ptrdiff_t stride, V sum) const { return mla(top, weights<Stack>(a + stride * (M - 1)), rest.template dot<Stack>(a, stride, sum)); }
};
template <> struct Packets<0> {
    JOSAIC_INLINE void clear() {}
    JOSAIC_INLINE void get(const double*) {}
    JOSAIC_INLINE void put(double*) const {}
    JOSAIC_INLINE void add(const Packets&) {}
    template <bool Stack> JOSAIC_INLINE void axpy(V, const double*, ptrdiff_t) {}
    template <bool Stack> JOSAIC_INLINE V dot(const double*, ptrdiff_t, V sum) const { return sum; }
};
template <int M> JOSAIC_INLINE V packet(const Packets<M>& a, int k) { if constexpr (M == 0) { return zero(); } else { return k == M - 1 ? a.top : packet(a.rest, k); } }
template <int M> JOSAIC_INLINE V sums(const Packets<M>& a) { // the horizontal sums of up to four packets
    return sums(packet(a, 0), packet(a, 1), packet(a, 2), packet(a, 3));
}

// ---- dense operators, stored by column
// A stack multiplies packet by packet; otherwise one number per column serves all four lanes.
template <bool Stack> JOSAIC_INLINE V operand(const double* x, int j) { if constexpr (Stack) { return load(x + 4 * j); } else { return all(x[j]); } }
// y = y0 + A x with M packet rows. Short columns are taken two at a time.
// NOLINTNEXTLINE(readability-function-size): passed in registers, in the innermost loops
template <int M, bool Stack> JOSAIC_INLINE void product(const double* A, ptrdiff_t stride, const double* x, int n, const double* y0, double* y) {
    Packets<M> a;
    a.get(y0);
    int j = 0;
    if constexpr (M <= 6) {
        Packets<M> b;
        b.clear();
        for (; j + 2 <= n; j += 2, A += 2 * stride) { a.template axpy<Stack>(operand<Stack>(x, j), A, rowWidth<Stack>); b.template axpy<Stack>(operand<Stack>(x, j + 1), A + stride, rowWidth<Stack>); }
        a.add(b);
        if (j < n) { a.template axpy<Stack>(operand<Stack>(x, j), A, rowWidth<Stack>); }
    } else { for (; j < n; ++j, A += stride) { a.template axpy<Stack>(operand<Stack>(x, j), A, rowWidth<Stack>); } }
    a.put(y);
}
// NOLINTNEXTLINE(readability-function-size): passed in registers, in the innermost loops
template <bool Stack> JOSAIC_INLINE void multiply(const double* A, int M, const double* x, int n, const double* y0, double* y) {
    const ptrdiff_t stride = column_size(M, Stack);
    int d = 0;
    while (M - d > 12) { product<8, Stack>(A + rowWidth<Stack> * d, stride, x, n, y0 + 4 * d, y + 4 * d); d += 8; }
    A += rowWidth<Stack> * d; y0 += 4 * d; y += 4 * d;
    switch (M - d) {
#define JOSAIC_CASE(k) case k: product<k, Stack>(A, stride, x, n, y0, y); break;
        JOSAIC_CASE(1) JOSAIC_CASE(2) JOSAIC_CASE(3) JOSAIC_CASE(4) JOSAIC_CASE(5) JOSAIC_CASE(6)
        JOSAIC_CASE(7) JOSAIC_CASE(8) JOSAIC_CASE(9) JOSAIC_CASE(10) JOSAIC_CASE(11) JOSAIC_CASE(12)
#undef JOSAIC_CASE
        default: break;
    }
}
// NOLINTNEXTLINE(readability-function-size): passed in registers, in the innermost loops
JOSAIC_KERNEL inline void combine(const double* A, int M, const double* x, int n, const double* y0, double* y) { multiply<false>(A, M, x, n, y0, y); }

// Small groups driven by one to three signals (often clock phases) change
// every step. Broadcast directly from the source table. Match product()'s
// two accumulators for <= 6 packet rows and its single sum for 7 to 12.
// NOLINTNEXTLINE(readability-function-size): passed in registers, in the innermost loops
JOSAIC_KERNEL inline void mix_few(const double* A, int M, const double* x, const int* indices, int n, double* y) {
    const V a = all(x[indices[0]]);
    const V b = n > 1 ? all(x[indices[1]]) : zero();
    const V c = n > 2 ? all(x[indices[2]]) : zero();
    const int stride = 4 * M;
    for (int r = 0; r < stride; r += 4) {
        V p = mla(a, load(A + r), zero());
        if (n > 1) {
            const V q = load(A + r + stride);
            p = M <= 6 ? plus(p, mla(b, q, zero())) : mla(b, q, p);
        }
        if (n > 2) { p = mla(c, load(A + r + 2 * stride), p); }
        store(y + r, p);
    }
}

// ---- transmission lines: one ring per distinct delay, each row holding the waves that left in one step
// If the delays are between two steps, two rows arrive, the second of which may be the one that is just leaving.
struct Wave {
    double* ring; int ports; int64_t delay; bool between; double* out; const double *in, *newer;
    void turn(int64_t& at) { // on to the next step
        out = ring + at * ports; // the last step leaves here; what left `delay` steps before the coming one arrives
        if (++at == delay) { at = 0; }
        in = ring + at * ports;
        newer = between ? ring + (at + 1 == delay ? 0 : at + 1) * ports : in;
    }
};

struct Context {
    alignas(64) double current[4 * maxRows];       // J of every pair of the group at hand, then the predicted junction phases
    double lead[5 * 4 * maxRows];                  // (kept for the exact test; one block each for the first junction of a pair, the second, the shifted one, and two tunnel junctions)
    alignas(32) double ramp[4] = {0, 0, 0, 0};     // position between two noise samples
    alignas(32) double drift[4] = {0, 0, 0, 0};    // the same for critical currents that drift
    alignas(32) double begun[4] = {0, 0, 0, 0};    // a mask, set once the first sample is reached; until then lines rest
    double *X = nullptr, *arena = nullptr;         // separator values; state of all groups
    const Wave* waves = nullptr;
    const Port* port = nullptr;
    const TunnelRow* tunnel = nullptr;
    alignas(64) double z[maxSeparators + 8];       // operand of a separator block
    std::vector<Crossing>* crossings = nullptr;    // found in the step at hand
};
JOSAIC_INLINE V running(const Context* c) { return load(c->begun); }
JOSAIC_INLINE const double* arriving(const Wave* w, Port p) { return w[p.wave].in + p.partner; } // the wave that left at the other end
JOSAIC_INLINE V arriving(const Wave* w, const Port* p) { return collect(arriving(w, p[0]), arriving(w, p[1]), arriving(w, p[2]), arriving(w, p[3])); }
JOSAIC_INLINE const double* newer(const Wave* w, Port p) { return w[p.wave].newer + p.partner; }
JOSAIC_INLINE V newer(const Wave* w, const Port* p) { return collect(newer(w, p[0]), newer(w, p[1]), newer(w, p[2]), newer(w, p[3])); }
JOSAIC_INLINE double* leaving(const Wave* w, Port p) { return w[p.wave].out + p.column; }
JOSAIC_INLINE void send(const Wave* w, const Port* p, V v) { scatter(v, leaving(w, p[0]), leaving(w, p[1]), leaving(w, p[2]), leaving(w, p[3])); }

// ---- rows
// The sine is taken at a predicted phase: the BDF2 history of the coming step plus an extrapolated voltage.
constexpr double lead0 = 23.0 / 6.0, lead1 = -17.0 / 3.0, lead2 = 4.0, lead3 = -4.0 / 3.0, lead4 = 1.0 / 6.0;
JOSAIC_INLINE V predicted(V p0, V p1, V p2, V p3, V p4) { return mla(all(lead0), p0, mla(all(lead1), p1, mla(all(lead2), p2, mla(all(lead3), p3, mul(all(lead4), p4))))); }

template <unsigned K> JOSAIC_INLINE V branch_phase(V pair, const double*& q, const double* J) {
    if constexpr ((K & Folded) != 0) { const V p = mla(load(q), pair, mul(load(q + 4), load(J))); q += 8; return p; }
    else { return pair; }
}
template <unsigned K> JOSAIC_INLINE V with_drive(V J, const double* drive, const Context* c) {
    if constexpr ((K & Driven) != 0) { return plus(J, mla(load(drive + 4), load(c->ramp), load(drive))); } else { return J; }
}

// The tunnel current at the predicted phase x, in units of Ic; z: see TunnelSize. This is the recurrence of
// TunnelState::advance(), but each pair of complex sums has the form of a second-order recurrence,
//     w = u + p w1 + q w2,  contribution = g w + h w1,
// which takes 4 operations instead of 6 and replaces one number instead of two. Odd: of the step, w1 is in the other place.
template <bool Odd, int Complex, int Real> JOSAIC_INLINE V tunnel_current(const TunnelRow& row, V solved, V x, double* z) {
    // Cosine and sine of the last step belong to its predicted phase. What the solution changed is small enough for a
    // short series, which spares another sine and cosine.
    const V one = all(1.0), half = all(0.5), d = mul(half, minus(solved, load(z))), dd = mul(d, d);
    const V turn = mla(mul(d, dd), mla(dd, mla(dd, all(-1.0 / 5040), all(1.0 / 120)), all(-1.0 / 6)), d);  // sin(d)
    const V fall = mul(dd, mla(dd, mla(dd, mla(dd, all(1.0 / 40320), all(-1.0 / 720)), all(1.0 / 24)), all(-0.5))); // cos(d) - 1
    const V c1 = load(z + 4), s1 = load(z + 8), C1 = plus(one, c1);
    V cosine1 = mls(turn, s1, mla(fall, C1, c1)), sine1 = mla(turn, C1, mla(fall, s1, s1));
    if (JOSAIC_UNLIKELY(any(above(dd, all(0.0625))))) { // happens in a coarse start-up; the other lanes keep what they have
        const V large = above(dd, all(0.0625)), small = not_below(all(0.0625), dd);
        V sine, cosine;
        half_angle(solved, sine, cosine);
        sine1 = either(both(large, sine), both(small, sine1));
        cosine1 = either(both(large, cosine), both(small, cosine1));
    }
    const V cosine2 = load(z + 12), sine2 = load(z + 16);
    store(z, x); store(z + 12, cosine1); store(z + 16, sine1);
    const double* q = row.table;
    V c = mla(load(q + 4), cosine1, load(q)), s = mul(load(q + 8), sine1), otherC = zero(), otherS = zero();
    const V cosine0 = load(q + 12), sine0 = load(q + 16);
    q += 4 * TunnelSize::constants;
    double* m = z + 4 * TunnelSize::fixed;
    constexpr int now = Odd ? 4 : 0, last = 4 - now;
    for (int k = Complex ? Complex : row.size.complex; k; --k, q += 24, m += 16) {
        const V p = load(q), r = load(q + 4), a1 = load(m + last), b1 = load(m + 8 + last);
        const V a = mla(p, a1, mla(r, load(m + now), cosine2)), b = mla(p, b1, mla(r, load(m + 8 + now), sine2));
        store(m + now, a); store(m + 8 + now, b);
        // Two sums in turn, because a single one would have to wait for itself.
        const V cosines = mla(load(q + 8), a, mla(load(q + 12), a1, otherC)), sines = mla(load(q + 16), b, mla(load(q + 20), b1, otherS));
        otherC = c; c = cosines;
        otherS = s; s = sines;
    }
    // Sums of their own, so that they do not depend on how many exponentials the other lanes have.
    const V complexC = plus(c, otherC), complexS = plus(s, otherS);
    c = otherC = s = otherS = zero();
    for (int k = Complex ? Real : row.size.real; k; --k, q += 12, m += 8) {
        const V p = load(q), a = mla(p, load(m), cosine2), b = mla(p, load(m + 4), sine2);
        store(m, a); store(m + 4, b);
        const V cosines = mla(load(q + 4), a, otherC), sines = mla(load(q + 8), b, otherS);
        otherC = c; c = cosines;
        otherS = s; s = sines;
    }
    c = plus(complexC, plus(c, otherC)); s = plus(complexS, plus(s, otherS));
    V sine, cosine;
    half_angle(x, sine, cosine);
    store(z + 4, cosine); store(z + 8, sine);
    return mla(sine, mla(cosine0, cosine, c), mul(plus(one, cosine), mla(sine0, sine, s)));
}

using RowFunction = V (JOSAIC_PACKET_CALL *)(V, const double*, double*, const double*, double*, int, Context*);
// Four consecutive steps use four versions of each function, so that past phases can stay where they are: the phase of
// n steps ago sits at position (Turn - n) & 3 of its row. `motion` sums up squares of how far junction phases move.
// NOLINTNEXTLINE(readability-function-size): compiled once per kind of row, and most of it drops out of each
template <unsigned K, int Turn> JOSAIC_KERNEL V JOSAIC_PACKET_CALL rows_of(V motion, const double* phase, double* current, const double* q, double* z, int rows, Context* c) {
    constexpr bool folded = K & Folded, driven = K & Driven, extra = K & Extra, shifted = K & Shifted, tunnel = K & Tunnel;
    constexpr int n1 = 4 * ((Turn + 3) & 3), n2 = 4 * ((Turn + 2) & 3), n3 = 4 * ((Turn + 1) & 3), n4 = 4 * (Turn & 3);
    constexpr ptrdiff_t leadAt = (tunnel ? (extra ? 5 : 4) : shifted ? 3 : extra ? 2 : 1) * 4 * maxRows;
    static_assert(offsetof(Context, lead) == offsetof(Context, current) + 32 * maxRows);
    do {
        const V pair = load(phase);
        V sum = extra ? load(current) : zero();
        if constexpr ((K & (Junction | Tunnel)) != 0) {
            const V p0 = branch_phase<K>(pair, q, z + 16), p1 = load(z + n1), p2 = load(z + n2), p3 = load(z + n3);
            V x = predicted(p0, p1, p2, p3, load(z + n4));
            store(z + n4, p0);
            store(current + leadAt, x);
            const V step = minus(p0, p1), ahead = minus(x, p0);
            motion = mla(step, step, mla(ahead, ahead, motion));
            const V linear = mla(load(q), p0, mla(load(q + 4), p1, mul(load(q + 8), mls(p3, all(0.125), p2))));
            V wave;
            double* rest = z + (folded ? 20 : 16);
            if constexpr (tunnel) {
                const TunnelRow& row = c->tunnel[static_cast<int>(q[16])];
                // The usual number of exponentials has a version of its own.
                wave = row.size.complex == 5 && row.size.real == 3 ? tunnel_current<(Turn & 1) != 0, 5, 3>(row, p0, x, rest) : tunnel_current<(Turn & 1) != 0, 0, 0>(row, p0, x, rest);
                rest += 4 * row.size.state();
            } else if constexpr (shifted) { wave = sine(x, load(q + 16)); } else { wave = sine(x); }
            const V J = with_drive<K>(mls(load(q + 12), wave, linear), rest, c);
            if constexpr (folded) { store(z + 16, J); }
            q += shifted || tunnel ? 20 : 16;
            z = rest + (driven ? 8 : 0);
            sum = extra ? plus(sum, J) : J;
        }
        if constexpr ((K & Capacitor) != 0) {
            const V p0 = branch_phase<K>(pair, q, z + 16);
            const V J = mla(load(q), p0, mla(load(q + 4), load(z + n1), mul(load(q + 8), mls(load(z + n3), all(0.125), load(z + n2)))));
            store(z + n4, p0);
            if constexpr (folded) { store(z + 16, J); }
            q += 12;
            z += 16 + (folded ? 4 : 0);
            sum = extra || (K & (Junction | Tunnel)) ? plus(sum, J) : J;
        }
        if constexpr ((K & Resistor) != 0) {
            const V p0 = branch_phase<K>(pair, q, z + 4);
            const V change = mls(load(z), all(0.25), p0), Y = load(q), J = with_drive<K>(mul(Y, change), z + (folded ? 8 : 4), c);
            store(z, p0);
            if constexpr (folded) { store(z + 4, J); }
            q += 4;
            z += 4 + (folded ? 4 : 0) + (driven ? 8 : 0);
            // Compilers may join the product with this sum or not, depending on what else needs J. Beside a tunnel junction it
            // makes a difference whether J is recorded, so there the operation is spelled out.
            if constexpr (tunnel && !driven) { sum = mla(Y, change, sum); }
            else { sum = extra || (K & (Junction | Capacitor | Tunnel)) ? plus(sum, J) : J; }
        }
        if constexpr ((K & (Line | NearLine)) != 0) {
            const V p0 = both(branch_phase<K>(pair, q, z + 8), running(c));
            const Port* p = c->port;
            c->port = p + 4;
            if constexpr ((K & Line) != 0) { send(c->waves, p, minus(plus(p0, p0), load(z + 4))); }
            V wave = arriving(c->waves, p);
            if constexpr ((K & Between) != 0) { const V later = newer(c->waves, p); wave = mla(load(q + 8), minus(wave, later), later); }
            const V H = mla(minus(p0, load(z)), all(1.0 / 3.0), p0);
            const V J = with_drive<K>(mla(load(q), H, mul(load(q + 4), wave)), z + (folded ? 20 : 8), c);
            store(z, p0);
            store(z + 4, mla(all(2.0), H, wave));
            if constexpr (folded) { store(z + 8, J); store(z + 12, H); store(z + 16, wave); }
            q += K & Between ? 12 : 8;
            z += 8 + (folded ? 12 : 0) + (driven ? 8 : 0);
            sum = extra ? plus(sum, J) : J;
        }
        if constexpr ((K & Section) != 0) {
            const V p0 = both(branch_phase<K>(pair, q, z + 12), running(c)), p1 = load(z);
            const V S = mls(load(q + 16), load(z + 8), mul(load(q + 12), minus(p0, load(z + 4))));
            const V J = mla(load(q), p0, mla(load(q + 4), p1, mul(load(q + 8), S)));
            store(z, p0);
            store(z + 4, mla(minus(p0, p1), all(1.0 / 3.0), p0));
            store(z + 8, S);
            if constexpr (folded) { store(z + 12, J); }
            q += 20;
            z += 12 + (folded ? 4 : 0);
            sum = extra ? plus(sum, J) : J;
        }
        store(current, sum);
        phase += 4;
        current += 4;
    } while (--rows);
    return motion;
}
struct RowTable { RowFunction of[rowKindCount]; };
template <int Turn, size_t... I> constexpr RowTable row_table(std::index_sequence<I...>) {
    constexpr RowKinds k = row_kinds();
    return {{rows_of<k.kind[I], (k.kind[I] & (Junction | Tunnel | Capacitor)) ? Turn : 0>...}};
}
inline const RowFunction* row_functions(int turn) {
    using All = std::make_index_sequence<rowKindCount>;
    static constexpr RowTable table[4] = {row_table<0>(All{}), row_table<1>(All{}), row_table<2>(All{}), row_table<3>(All{})};
    return table[turn].of;
}

// ---- groups: a domain, or a stack of four identical ones
struct alignas(64) Group {
    double *phase = nullptr, *slot = nullptr, *state = nullptr; // pair phases; contributions to the separator equations; branch state
    const double *F = nullptr, *N = nullptr, *coef = nullptr, *source = nullptr;
    const Run* run = nullptr;
    const int* boundary = nullptr;                              // where its boundary values are in X
    const Port* port = nullptr;
    void (*finish)(const double*, const Group&) = nullptr;
    void (*solve)(const Group&, const double*) = nullptr;
    double alarm = std::numeric_limits<double>::infinity();     // squared motion that calls for the exact test
    const double* limits = nullptr;
    const Check* check = nullptr;
    const UnsteadyRow* unsteady = nullptr;                      // none: null
    uint16_t n = 0, checks = 0;                                 // columns of F
    uint8_t R = 0, S = 0, s = 0;                                // rows of F; slots in packets; boundary values
    bool stack = false;
    int watch = -1;                                             // values recorded from here
};

enum : int { StepTooLarge = 1, LeftSubgap = 2, NotFinite = 4 };
// Which limit a group exceeded; needed only when the combined test on the squared motion trips.
JOSAIC_KERNEL JOSAIC_COLD inline int exact_limits(Context& c, const Group& g, int turn) {
    int r = 0;
    const double* q = g.limits;
    for (int k = 0; k < g.checks; ++k, q += 8) {
        const double* z = g.state + 4 * g.check[k].state;
        const V a = load(z + 4 * turn), b = load(z + 4 * ((turn + 3) & 3)), x = load(c.lead + 4 * g.check[k].lead), H = mla(minus(a, b), all(1.0 / 3.0), a), ahead = minus(x, a);
        if (any(differs(minus(ahead, ahead), zero()))) { r |= NotFinite; }
        if (any(above(magnitude(ahead), load(q)))) { r |= StepTooLarge; }
        if (const int lanes = lanes_of(not_below(magnitude(minus(x, H)), load(q + 4)))) {
            r |= LeftSubgap;
            alignas(32) double past[4], change[4];
            store(past, H);
            store(change, minus(x, H));
            for (int lane = 0; lane < 4; ++lane) { if (lanes >> lane & 1) { c.crossings->push_back({&g, k, lane, past[lane], change[lane]}); } }
        }
    }
    return r;
}

// phase += N X: completes the previous solution once the boundary values are known.
template <bool Stack> JOSAIC_INLINE V boundary_value(const double* X, const int* b, int k) {
    if constexpr (Stack) { b += 4 * k; return collect(X + b[0], X + b[1], X + b[2], X + b[3]); } else { return all(X[b[k]]); }
}
template <bool Stack, int M> JOSAIC_INLINE void boundary_values(Packets<M>& x, const double* X, const int* b, int k) {
    if constexpr (M > 0) { boundary_values<Stack>(x.rest, X, b, k); x.top = boundary_value<Stack>(X, b, k + M - 1); }
}
// NOLINTNEXTLINE(readability-function-size): passed in registers, in the innermost loops
template <bool Stack, int M> JOSAIC_INLINE void add_columns(const double* X, const int* b, int k, const double* N, double* y, int R) {
    Packets<M> x;
    boundary_values<Stack>(x, X, b, k);
    const ptrdiff_t stride = column_size(R, Stack);
    const double* end = y + 4 * static_cast<ptrdiff_t>(R);
    do { store(y, x.template dot<Stack>(N, stride, load(y))); y += 4; N += rowWidth<Stack>; } while (y != end);
}
template <bool Stack, int K> JOSAIC_KERNEL void finish_group(const double* X, const Group& g) {
    [[maybe_unused]] const double* N = g.N;
    [[maybe_unused]] const int R = g.R;
    if constexpr (K == 0) { return; }
    else if constexpr (K <= 4) { add_columns<Stack, K>(X, g.boundary, 0, N, g.phase, R); }
    else {
        for (int k = 0; k < g.s; k += 4, N += 4 * static_cast<ptrdiff_t>(column_size(R, Stack))) {
            switch (g.s - k) {
                case 1: add_columns<Stack, 1>(X, g.boundary, k, N, g.phase, R); break;
                case 2: add_columns<Stack, 2>(X, g.boundary, k, N, g.phase, R); break;
                case 3: add_columns<Stack, 3>(X, g.boundary, k, N, g.phase, R); break;
                default: add_columns<Stack, 4>(X, g.boundary, k, N, g.phase, R);
            }
        }
    }
}
inline auto finish_function(int s, bool stack) {
    static constexpr void (*table[6][2])(const double*, const Group&) = {
        {finish_group<false, 0>, finish_group<true, 0>}, {finish_group<false, 1>, finish_group<true, 1>}, {finish_group<false, 2>, finish_group<true, 2>},
        {finish_group<false, 3>, finish_group<true, 3>}, {finish_group<false, 4>, finish_group<true, 4>}, {finish_group<false, 5>, finish_group<true, 5>}};
    return table[std::min(s, 5)][stack];
}

// The part of the next solution that does not depend on the boundary: phase = source + F J, slots = source + N' J.
template <bool Stack, int K> JOSAIC_INLINE void slot_rows(const double* N, int R, const double* J, const double* source, double* slot) {
    Packets<K> a;
    if constexpr (Stack) { a.get(source); } else { a.clear(); }
    const ptrdiff_t stride = column_size(R, Stack);
    const double* end = J + 4 * static_cast<ptrdiff_t>(R);
    do { a.template axpy<Stack>(load(J), N, stride); J += 4; N += rowWidth<Stack>; } while (J != end);
    if constexpr (Stack) { a.put(slot); } else { store(slot, plus(load(source), sums(a))); }
}
template <int M, bool Stack> JOSAIC_KERNEL void solve_group(const Group& g, const double* J) {
    const int R = M ? M : g.R;
    if constexpr (M > 0) { product<M, Stack>(g.F, column_size(M, Stack), J, g.n, g.source, g.phase); } else { multiply<Stack>(g.F, R, J, g.n, g.source, g.phase); }
    const double *N = g.N, *source = g.source + 4 * R;
    double* slot = g.slot;
    constexpr int width = Stack ? 16 : 4;
    for (int k = 0; k < g.s; k += 4, N += 4 * static_cast<ptrdiff_t>(column_size(R, Stack)), source += width, slot += width) {
        switch (g.s - k) {
            case 1: slot_rows<Stack, 1>(N, R, J, source, slot); break;
            case 2: slot_rows<Stack, 2>(N, R, J, source, slot); break;
            case 3: slot_rows<Stack, 3>(N, R, J, source, slot); break;
            default: slot_rows<Stack, 4>(N, R, J, source, slot);
        }
    }
}
inline auto solve_function(int R, bool stack) {
#define JOSAIC_PAIR(k) {solve_group<k, false>, solve_group<k, true>}
    static constexpr void (*table[13][2])(const Group&, const double*) = {
        JOSAIC_PAIR(0), JOSAIC_PAIR(1), JOSAIC_PAIR(2), JOSAIC_PAIR(3), JOSAIC_PAIR(4), JOSAIC_PAIR(5), JOSAIC_PAIR(6),
        JOSAIC_PAIR(7), JOSAIC_PAIR(8), JOSAIC_PAIR(9), JOSAIC_PAIR(10), JOSAIC_PAIR(11), JOSAIC_PAIR(12)};
#undef JOSAIC_PAIR
    return table[R <= 12 ? R : 0][stack];
}

// Noise that depends on the phase of a junction. It is evaluated before the rows are, at the phase they will use, and
// reaches them as part of the current that drives the branch.
// NOLINTNEXTLINE(readability-function-size): runs at every step
JOSAIC_KERNEL inline void unsteady_noise(const Context& c, const Group& g, int turn) {
    for (const UnsteadyRow* r = g.unsteady; r->data; ++r) {
        const double* z = g.state + 4 * r->state;
        double* const d = r->data;
        const auto at = [&](int k) { return d + 4 * k; };
        V p0 = load(g.phase + 4 * r->row);
        if (r->folded) { p0 = mla(load(at(FoldA)), p0, mul(load(at(FoldB)), load(z + 16))); }
        const V p1 = load(z + 4 * ((turn + 3) & 3)), x = predicted(p0, p1, load(z + 4 * ((turn + 2) & 3)), load(z + 4 * ((turn + 1) & 3)), load(z + 4 * (turn & 3)));
        const V ramp = load(c.ramp);
        V J = mla(load(at(SteadySlope)), ramp, load(at(SteadyValue)));
        if (r->shot) { // see JJ::noise_current()
            const V first = mla(load(at(FirstRise)), ramp, load(at(FirstLine)));
            if (r->quantum) {
                const V half = mul(all(0.5), x), second = mla(load(at(SecondRise)), ramp, load(at(SecondLine)));
                store(at(NoiseNow), mla(first, sine(plus(half, all(1.5707963267948966))), mul(second, sine(half))));
            } else {
                const V voltage = minus(x, mla(minus(p0, p1), all(1.0 / 3.0), p0));
                V power = excess(mul(load(at(Heat)), voltage));
                if (JOSAIC_UNLIKELY(r->curved)) {
                    alignas(32) double v[4], factor[4];
                    store(v, voltage);
                    for (int lane = 0; lane < 4; ++lane) { factor[lane] = r->curve[lane] ? r->curve[lane]->at(v[lane] * r->perPhase[lane]) : 1; }
                    power = mul(power, load(factor));
                }
                store(at(NoiseNow), mul(first, root(power)));
            }
            J = mla(load(at(NoiseGain)), load(at(NoiseNow)), J);
        }
        if (r->drifts) {
            const V change = larger(mla(load(at(DriftRise)), load(c.drift), load(at(DriftLine))), all(-0.99));
            J = mla(mul(load(at(MinusCritical)), change), sine(minus(x, load(at(PhaseOffset)))), J);
        }
        store(g.state + 4 * r->drive, J);
    }
}
// The noise of the sources that drive a packet of branches: between two ticks it is a line from `low` to `goal`, which
// starts at the goal of the last line, or, without one, at the sum of `from`.
struct LoudRow { double* data = nullptr; int lane = 0, first = 0, count = 0; }; // value and slope; four lanes from here; packets of sources
struct NoiseMix { const double *gain, *fed; const int* source; double *level, *goal; }; // per source, per lane, per source, per lane
JOSAIC_INLINE V sum_noise(const NoiseMix& m, const LoudRow& r, const double* x) {
    V sum = zero();
    for (int k = 4 * r.first; k < 4 * (r.first + r.count); k += 4) { const int* s = m.source + k; sum = mla(load(m.gain + k), collect(x + s[0], x + s[1], x + s[2], x + s[3]), sum); }
    return sum;
}
// NOLINTNEXTLINE(readability-function-size): passed in registers, in the innermost loops
JOSAIC_KERNEL inline void mix_noise(const NoiseMix& m, const LoudRow* r, const LoudRow* end, const double* from, const double* to) {
    for (; r != end; ++r) {
        const V low = from ? sum_noise(m, *r, from) : load_anywhere(m.goal + r->lane), goal = sum_noise(m, *r, to);
        store_anywhere(m.level + r->lane, low);
        store_anywhere(m.goal + r->lane, goal);
        store(r->data, plus(load_anywhere(m.fed + r->lane), low));
        store(r->data + 4, minus(goal, low));
    }
}
// x / by, rounded as a division is: two corrections of x * (1 / by) leave nothing of its error, and take less time.
JOSAIC_KERNEL inline void divide(double* x, size_t count, double by) {
    const double inverse = 1 / by;
    size_t k = 0;
    for (; k + 4 <= count; k += 4) {
        const V a = load_anywhere(x + k), b = all(by), y = all(inverse);
        V q = mul(a, y);
        q = mla(mls(q, b, a), y, q);
        store_anywhere(x + k, mla(mls(q, b, a), y, q));
    }
    for (; k < count; ++k) { x[k] /= by; }
}
// The next numbers of the consecutive noise sources first ... last - 1, through the second-order stages of a filter that
// shapes their spectrum. Sixteen sources pass all stages before the next ones do, and have their states next to each other.
// Several threads may share the sources in any way: each source is rounded in the same way, alone or in a packet.
// NOLINTNEXTLINE(readability-function-size): passed in registers, in the innermost loops
JOSAIC_KERNEL inline void shape(const NoiseStage* stages, size_t stageCount, double* x, double* states, size_t first, size_t last) {
    for (size_t k = first; k < last;) {
        const size_t lane = k % shapedAtOnce, here = std::min(last - k, shapedAtOnce - lane);
        double* state = states + 2 * (k - lane) * stageCount;
        for (size_t s = 0; s < stageCount; ++s, state += 2 * shapedAtOnce) {
            const NoiseStage& f = stages[s];
            if (here == shapedAtOnce) {
                const V gain = all(f.gain), zero = all(f.zero), pole = all(f.pole), zero2 = all(f.zero2), pole2 = all(f.pole2);
                for (size_t j = 0; j < shapedAtOnce; j += 4) {
                    const V in = load_anywhere(x + j), out = mla(gain, in, load_anywhere(state + j));
                    store_anywhere(state + j, mla(pole, out, mls(zero, in, load_anywhere(state + shapedAtOnce + j))));
                    store_anywhere(state + shapedAtOnce + j, mls(zero2, in, mul(pole2, out)));
                    store_anywhere(x + j, out);
                }
            } else {
                for (size_t j = 0; j < here; ++j) {
                    double &one = state[lane + j], &two = state[shapedAtOnce + lane + j];
                    const double in = x[j], out = std::fma(f.gain, in, one);
                    one = std::fma(f.pole, out, std::fma(-f.zero, in, two));
                    two = std::fma(-f.zero2, in, f.pole2 * out);
                    x[j] = out;
                }
            }
        }
        x += here;
        k += here;
    }
}
// The same through one stage of the filter that makes them quantum noise.
JOSAIC_KERNEL inline void filter(const NoiseStage& s, double* x, double* state, size_t count) {
    const double gain = s.gain, zero = s.zero, pole = s.pole; // copies, so that compilers see that they do not change
    // Rounded in the same way for every k, whether compilers put it into a packet or not.
    for (size_t k = 0; k < count; ++k) {
        const double y = std::fma(gain, x[k], state[k]);
        state[k] = std::fma(pole, y, -(zero * x[k]));
        x[k] = y;
    }
}

// One step of a group whose previous solution is complete.
JOSAIC_INLINE int advance(Context& c, Group& g, const RowFunction* rows, int turn) {
    V motion = zero();
    if (JOSAIC_UNLIKELY(g.unsteady != nullptr)) { unsteady_noise(c, g, turn); }
    c.port = g.port;
    for (const Run* r = g.run; r->rows; ++r) { motion = rows[r->kind](motion, g.phase + 4 * r->row, c.current + 4 * r->row, g.coef + 4 * r->coef, g.state + 4 * r->state, r->rows, &c); }
    const int limits = JOSAIC_UNLIKELY(any(above(motion, all(g.alarm)))) ? exact_limits(c, g, turn) : 0;
    g.solve(g, c.current);
    return limits;
}
JOSAIC_KERNEL inline int step_group(Context& c, Group& g, const RowFunction* rows, int turn) { return advance(c, g, rows, turn); }
// Groups that are all awake and have nothing to record, one after the other.
template <bool Finish> JOSAIC_KERNEL inline int step_groups(Context& c, Group* g, const Group* end, const RowFunction* rows, int turn) {
    int limits = 0;
    for (; g != end; ++g) {
        if constexpr (Finish) { g->finish(c.X, *g); }
        limits |= advance(c, *g, rows, turn);
    }
    return limits;
}
JOSAIC_KERNEL inline void send_near(const Context& c, const Group& g, const NearRow* r, size_t count) {
    for (; count--; ++r) {
        const double *z = g.state + 4 * r->state, *q = g.coef + 4 * r->coef;
        V p = load(g.phase + 4 * r->row);
        if (r->folded) { p = mla(load(q), p, mul(load(q + 4), load(z + 8))); }
        p = both(p, running(&c));
        const Port* ports = g.port + 4 * r->port;
        const V v = minus(plus(p, p), load(z + 4));
        // number_ports() assigns consecutive columns in send order within each
        // ring. A difference of three implies all four belong to this ring.
        if (ports[0].wave == ports[3].wave && ports[3].column - ports[0].column == 3) {
            store_anywhere(leaving(c.waves, ports[0]), v);
        } else { send(c.waves, ports, v); }
    }
}

// ---- recording
// Recorded phases within a domain follow from the currents of its pairs, known right after the step, and from the
// boundary values that the separator equations then give.
struct Tap {
    const double* matrix; double* partial;                      // a column per current, then one per boundary value; two sums over the currents, of every other one
    const int* slots; int count;                                // where the values go
    int n, s, lane, stride;                                     // currents and boundary values; the first one of this domain, and how far it is to the next
};
// Both add up in the order of product().
JOSAIC_KERNEL inline void tap_currents(const Tap* t, const Tap* end, const double* J) {
    for (; t != end; ++t) {
        const double *A = t->matrix, *const x = J + t->lane;
        for (int r = 0; r < t->count; r += 4, A += 4 * (t->n + t->s)) {
            V a = zero(), b = zero();
            int j = 0;
            for (; j + 2 <= t->n; j += 2) { a = mla(all(x[j * t->stride]), load(A + 4 * j), a); b = mla(all(x[(j + 1) * t->stride]), load(A + 4 * j + 4), b); }
            if (!t->s) { a = plus(a, b); b = zero(); }
            if (j < t->n) { a = mla(all(x[j * t->stride]), load(A + 4 * j), a); }
            store(t->partial + 2 * r, a);
            store(t->partial + 2 * r + 4, b);
        }
    }
}
JOSAIC_KERNEL inline void tap_boundary(const Tap* t, const Tap* end, const double* X, const int* boundary, double* values) {
    for (; t != end; ++t) {
        const double* A = t->matrix;
        const int columns = t->n + t->s, *const at = boundary + t->lane;
        for (int r = 0; r < t->count; r += 4, A += 4 * columns) {
            V a = load(t->partial + 2 * r), b = load(t->partial + 2 * r + 4);
            int j = t->n;
            if (j % 2 && j < columns) { b = mla(all(X[at[(j - t->n) * t->stride]]), load(A + 4 * j), b); ++j; }
            for (; j + 2 <= columns; j += 2) { a = mla(all(X[at[(j - t->n) * t->stride]]), load(A + 4 * j), a); b = mla(all(X[at[(j + 1 - t->n) * t->stride]]), load(A + 4 * j + 4), b); }
            a = plus(a, b);
            if (j < columns) { a = mla(all(X[at[(j - t->n) * t->stride]]), load(A + 4 * j), a); }
            alignas(32) double y[4];
            store(y, a);
            for (int k = r; k < t->count && k < r + 4; ++k) { values[t->slots[k]] = y[k - r]; }
        }
    }
}

// ---- rest
JOSAIC_INLINE double largest(V v) { alignas(32) double w[4]; store(w, v); return std::max({w[0], w[1], w[2], w[3]}); }
// Largest change since the last call, and the largest phase.
struct Motion { double change, size; };
JOSAIC_KERNEL inline Motion moved(const double* phase, double* before, int R) {
    V widest = zero(), size = zero();
    for (int r = 0; r < 4 * R; r += 4) { const V p = load(phase + r); widest = larger(widest, magnitude(minus(p, load(before + r)))); size = larger(size, magnitude(p)); store(before + r, p); }
    return {largest(widest), largest(size)};
}
// Whether a step has left the state of a group as it was. That is the only sure sign of rest: phases that are the same
// after many steps may have gone through a whole number of oscillations.
JOSAIC_KERNEL inline void note_state(const double* state, const int* past, size_t count, double* before) { for (; count--; ++past, before += 4) { store(before, load(state + 4 * *past)); } }
// NOLINTNEXTLINE(readability-function-size): passed in registers, in the innermost loops
JOSAIC_KERNEL inline bool repeats(const double* state, const int* rings, size_t ringCount, const int* past, size_t count, const double* before, double tolerance) {
    V widest = zero();
    for (; ringCount--; ++rings) {
        const double* z = state + 4 * *rings;
        const V a = load(z), b = load(z + 4), c = load(z + 8), d = load(z + 12);
        widest = larger(minus(larger(larger(a, b), larger(c, d)), smaller(smaller(a, b), smaller(c, d))), widest);
    }
    for (; count--; ++past, before += 4) { widest = larger(magnitude(minus(load(state + 4 * *past), load(before))), widest); }
    return !any(above(widest, all(tolerance)));
}
// What is at rest keeps the separator values it has seen last, and stirs when one of them moves away from that.
JOSAIC_KERNEL inline double hold_boundary(const double* X, const int* b, int n, double* held) { // returns the largest one
    double size = 0;
    for (int k = 0; k < n; ++k) { held[k] = X[b[k]]; size = std::max(size, std::fabs(held[k])); }
    return size;
}
JOSAIC_KERNEL inline bool boundary_stirs(const double* X, const int* b, int n, const double* held, double tolerance) {
    double widest = 0;
    for (int k = 0; k < n; ++k) { widest = std::max(widest, std::fabs(X[b[k]] - held[k])); }
    return widest > tolerance;
}
// A group with line ports that goes to rest notes its last waves and the last ones it heard ...
JOSAIC_KERNEL inline void note_waves(const Context& c, const Port* p, int rows, double* held) {
    for (; rows--; p += 4, held += 8) {
        for (int q = 0; q < 4; ++q) { held[q] = c.waves[p[q].wave].out[p[q].column]; }
        store(held + 4, arriving(c.waves, p));
    }
}
// ... and repeats them while it rests; true if something new arrives.
template <bool Interpolated> JOSAIC_KERNEL bool repeat_waves(const Context& c, const Port* p, int rows, const double* held, double tolerance) {
    V stir = zero();
    for (; rows--; p += 4, held += 8) {
        send(c.waves, p, load(held));
        const V before = load(held + 4), limit = all(tolerance);
        stir = either(stir, above(magnitude(minus(arriving(c.waves, p), before)), limit));
        if constexpr (Interpolated) { stir = either(stir, above(magnitude(minus(newer(c.waves, p), before)), limit)); }
    }
    return any(stir);
}

// ---- separator equations: small dense blocks, solved up and down a tree
struct Upper { const double *F, *N; double* result; const int *boundary, *first, *slot; int n, R, S, s, at; }; // slot[first[v]..]: contributions to unknown v; at: place of its unknowns in X
JOSAIC_INLINE double gather(const double* arena, const int* slot, int n) {
    double a = 0, b = 0, c = 0, d = 0;
    int k = 0;
    for (; k + 4 <= n; k += 4) { a += arena[slot[k]]; b += arena[slot[k + 1]]; c += arena[slot[k + 2]]; d += arena[slot[k + 3]]; }
    for (; k < n; ++k) { a += arena[slot[k]]; }
    return (a + b) + (c + d);
}
JOSAIC_KERNEL inline void gather_slots(const double* arena, const Upper& u, double* sum) { for (int v = 0; v < u.n; ++v) { sum[v] = gather(arena, u.slot + u.first[v], u.first[v + 1] - u.first[v]); } }
JOSAIC_KERNEL inline void solve_upper(Context& c, const Upper& u) {
    double* x = c.X + u.at;
    if (!u.s) { std::memcpy(x, u.result, 32 * u.R); return; }
    for (int b = 0; b < u.s; ++b) { c.z[b] = c.X[u.boundary[b]]; }
    multiply<false>(u.N, u.R, c.z, u.s, u.result, x);
}

} // namespace josaic::engine::domains
#endif // JOSAIC_DOMAIN_ENGINE
#endif // JOSAIC_DOMAIN_KERNELS_HPP
