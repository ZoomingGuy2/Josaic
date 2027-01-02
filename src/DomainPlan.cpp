// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "DomainPlan.hpp"

#include "Constants.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <numeric>

namespace josaic::engine::domains {
namespace {

// ---- cutting: merge small parts greedily as long as that makes a step cheaper
// The vertex with the largest gain, the first one of equals. A tree in which every node has the larger one of the two gains
// below it: a change only looks at the way up.
class Best {
    size_t base = 1;
    std::vector<double> most; // from 1, the root; the gains themselves begin at `base`

  public:
    explicit Best(const std::vector<double>& gains) {
        while (base < gains.size()) { base *= 2; }
        most.assign(2 * base, 0.0);
        std::copy(gains.begin(), gains.end(), most.begin() + static_cast<std::ptrdiff_t>(base));
        for (size_t k = base; --k > 0;) { most[k] = std::max(most[2 * k], most[2 * k + 1]); }
    }
    int top() const {
        if (!(most[1] > 0)) { return -1; }
        size_t k = 1;
        while (k < base) { k = 2 * k + (most[2 * k] != most[k]); }
        return static_cast<int>(k - base);
    }
    void set(int v, double g) {
        size_t k = base + static_cast<size_t>(v);
        if (most[k] == g) { return; }
        most[k] = g;
        for (k /= 2; k > 0; k /= 2) {
            const double larger = std::max(most[2 * k], most[2 * k + 1]);
            if (most[k] == larger) { return; }
            most[k] = larger;
        }
    }
};

// A part of the circuit once it is cut.
template <class T> void put_bytes(std::string& to, const T& x) {
    const size_t at = to.size();
    to.resize(at + sizeof x);
    std::memcpy(&to[at], &x, sizeof x);
}

struct Piece { bool pairs; std::vector<int> items, inner, boundary; };

class Cutter {
    struct Chain { int first = -1, last = -1, size = 0; };
    struct Part {
        std::array<int, 5> count{};           // junctions, capacitors, resistors, lines, pairs
        Chain items, inner;                   // linked through `after` and `next`
        int at = 0, size = 0;                 // its boundary: ends[at], ends[at + 1], ...
        double cost = 0;
        bool alive = true;
    };
    struct Span { const int *first, *last; const int* begin() const { return first; } const int* end() const { return last; } };
    const bool leaf;
    double weight = 0, reward = 0;
    std::vector<Part> parts;
    std::vector<int> ends, after, next;
    // The parts at a vertex: around[from[v]] and on. Merged parts stay in the list until it is needed, so that a vertex
    // with thousands of neighbours need not be searched on every merge; of[v].degree is always exact.
    std::vector<int> around, from, listed;
    // What the searches note at a vertex, side by side because they need all of it at once.
    struct Vertex { int mark = -1, times = 0, home = -1, degree = 0; };
    std::vector<Vertex> of;
    std::vector<int> touched, some;
    std::vector<char>* eliminated = nullptr;
    int stamp = 0, homeStamp = 0, lone = 0;

    // Rough cycles per step. Only the balance between the terms matters.
    double leaf_cost(const std::array<int, 5>& c, int s) const {
        const int n = c[4], rows = packets(n);
        if (!n) { return 5.0 * s; } // left over for the separator equations
        return 30 + 15.0 * packets(c[0]) + 5.0 * packets(c[1]) + 5.0 * packets(c[2]) + 5.0 * c[3] + weight * (n + 2 * s) * rows + 3.0 * s + 5.0 * packets(s);
    }
    static double upper_cost(int n, int s) { return n ? 25.0 * std::min(1.0, n / 8.0) + 0.6 * (n * (packets(n) + packets(s)) + s * packets(n)) + 3.0 * n + 3.0 * s : 0; }
    double cost(const std::array<int, 5>& count, int inner, int s) const { return leaf ? leaf_cost(count, s) : upper_cost(inner, s); }
    void settle(Part& p) { p.cost = cost(p.count, p.inner.size, p.size); }

    Span boundary(const Part& p) const { return {ends.data() + p.at, ends.data() + p.at + p.size}; }
    Span at(int v) {
        int* const list = around.data() + from[v];
        if (listed[v] != of[v].degree) { listed[v] = static_cast<int>(std::remove_if(list, list + listed[v], [&](int p) { return !parts[p].alive; }) - list); }
        return {list, list + listed[v]};
    }
    // A part that takes the place of others at a vertex. They are gone already, so there is room.
    void list_at(int v, int p) {
        if (listed[v] == from[v + 1] - from[v]) { int* const list = around.data() + from[v]; listed[v] = static_cast<int>(std::remove_if(list, list + listed[v], [&](int q) { return !parts[q].alive; }) - list); }
        around[from[v] + listed[v]++] = p;
    }
    static void append(Chain& a, const Chain& b, std::vector<int>& link) {
        if (!b.size) { return; }
        if (a.size) { link[a.last] = b.first; } else { a.first = b.first; }
        a.last = b.last;
        a.size += b.size;
    }
    void absorb(Part& a, Part& b) {
        for (int k = 0; k < 5; ++k) { a.count[k] += b.count[k]; }
        append(a.inner, b.inner, next);
        append(a.items, b.items, after);
        b.alive = false;
    }
    void enclose(int v, Part& p) { of[v].degree = listed[v] = 0; (*eliminated)[v] = 1; append(p.inner, {v, v, 1}, next); }

    // Remember the boundary of a part for the calls of gain() that follow.
    void stay_at(const Part& p) {
        ++homeStamp;
        lone = 0;
        for (const int w : boundary(p)) { of[w].home = homeStamp; lone += of[w].degree == 1; }
    }
    // What merging everything around a vertex would save. Each vertex that ends up inside earns a reward. Part `here` is
    // the one of stay_at(): around a large part, only its small neighbours have to be looked at.
    double gain(int v, int here) {
        if (of[v].degree > 12) { return 0; }
        double before = 0;
        std::array<int, 5> count{};
        int inner = 0, s = parts[here].size, closed = lone;
        ++stamp;
        touched.clear();
        for (const int q : at(v)) {
            const Part& p = parts[q];
            before += p.cost;
            for (int k = 0; k < 5; ++k) { count[k] += p.count[k]; }
            inner += p.inner.size;
            if (q == here) { continue; }
            for (const int w : boundary(p)) {
                if (of[w].mark != stamp) { of[w].mark = stamp; const bool shared = of[w].home == homeStamp; of[w].times = shared; s += !shared; touched.push_back(w); }
                ++of[w].times;
            }
        }
        for (const int w : touched) { closed += of[w].times == of[w].degree; }
        return std::max(before - cost(count, inner + closed, s - closed) + reward * closed, 0.0);
    }
    void merge_around(int v, Best& best) {
        const auto parties = at(v);
        some.assign(parties.begin(), parties.end());
        const auto size = [&](int p) { return parts[p].items.size + parts[p].inner.size; };
        const int keep = *std::max_element(some.begin(), some.end(), [&](int a, int b) { return size(a) < size(b); });
        Part& p = parts[keep];
        ++stamp;
        touched.clear();
        for (const int q : some) { for (const int w : boundary(parts[q])) { if (of[w].mark != stamp) { of[w].mark = stamp; of[w].times = 0; touched.push_back(w); } ++of[w].times; } }
        for (const int w : boundary(p)) { of[w].times = -of[w].times; } // already knows the kept part
        for (const int q : some) { if (q != keep) { absorb(p, parts[q]); } }
        p.at = static_cast<int>(ends.size());
        for (const int w : touched) {
            of[w].degree -= std::abs(of[w].times) - 1;
            if (of[w].degree == 1) { enclose(w, p); best.set(w, 0); continue; }
            if (of[w].times > 0) { list_at(w, keep); }
            ends.push_back(w);
        }
        p.size = static_cast<int>(ends.size()) - p.at;
        settle(p);
        stay_at(p);
        for (int k = 0; k < p.size; ++k) { const int w = ends[p.at + k]; best.set(w, gain(w, keep)); }
    }
    void merge_around_vertices() {
        std::vector<double> gains(of.size(), -1);
        for (size_t p = 0; p < parts.size(); ++p) {
            stay_at(parts[p]);
            for (const int v : boundary(parts[p])) { if (gains[v] < 0) { gains[v] = gain(v, static_cast<int>(p)); } }
        }
        Best best(gains);
        for (int v; (v = best.top()) >= 0;) { merge_around(v, best); }
    }
    // What folding a small part into another one saves.
    double fold_gain(const Part& small, const Part& other) const {
        std::array<int, 5> count;
        for (int k = 0; k < 5; ++k) { count[k] = small.count[k] + other.count[k]; }
        int n = small.size, closed = 0;
        for (const int w : boundary(other)) { if (of[w].home == homeStamp) { closed += of[w].degree == 2; } else { ++n; } }
        return small.cost + other.cost - leaf_cost(count, n - closed) + reward * closed;
    }
    // The neighbour that saves the most, or -1.
    int best_neighbour(int a) {
        const Part& small = parts[a];
        std::vector<int>& tried = some;
        double most = 0;
        int with = -1;
        tried.clear();
        stay_at(small);
        for (const int v : boundary(small)) {
            if (of[v].degree > 64) { continue; }
            for (const int b : at(v)) {
                if (b == a || std::find(tried.begin(), tried.end(), b) != tried.end()) { continue; }
                tried.push_back(b);
                const double g = fold_gain(small, parts[b]);
                if (g > most) { most = g; with = b; }
            }
        }
        return with;
    }
    void fold(Part& small, int with) {
        Part& p = parts[with];
        absorb(p, small);
        stay_at(p);
        const int old = p.at, had = p.size;
        p.at = static_cast<int>(ends.size());
        for (int k = 0; k < small.size; ++k) { if (const int w = ends[small.at + k]; of[w].home == homeStamp && --of[w].degree == 1) { enclose(w, p); } }
        for (int k = 0; k < had; ++k) { if (const int w = ends[old + k]; of[w].degree) { ends.push_back(w); } }
        for (int k = 0; k < small.size; ++k) { if (const int w = ends[small.at + k]; of[w].home != homeStamp) { list_at(w, with); ends.push_back(w); } }
        p.size = static_cast<int>(ends.size()) - p.at;
        settle(p);
    }
    // Also fold a small part into one neighbour when that alone pays off, typically a lone resistor to ground.
    void fold_small_parts() {
        std::vector<int> order;
        for (size_t p = 0; p < parts.size(); ++p) { if (parts[p].alive && parts[p].size) { order.push_back(static_cast<int>(p)); } }
        std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return parts[a].items.size < parts[b].items.size; });
        for (const int a : order) {
            if (!parts[a].alive || !parts[a].size) { continue; }
            if (const int with = best_neighbour(a); with >= 0) { fold(parts[a], with); }
        }
    }

  public:
    Cutter(int vertices, bool leaves) : leaf(leaves), from(vertices + 1, 0), listed(vertices, 0), of(vertices) {}
    // An item: something that belongs to the vertices it touches.
    template <class Vertices> void add(const Vertices& vertices, const std::array<int, 5>& count) {
        const int k = static_cast<int>(parts.size());
        Part p;
        p.count = count;
        p.items = {k, k, 1};
        p.at = static_cast<int>(ends.size());
        p.size = static_cast<int>(vertices.size());
        ends.insert(ends.end(), vertices.begin(), vertices.end());
        for (const int v : vertices) { ++of[v].degree; }
        parts.push_back(p);
    }
    // inside: marks the vertices that end up inside a part.
    std::vector<Piece> run(double operatorWeight, double insideReward, std::vector<char>& inside) {
        weight = operatorWeight;
        reward = insideReward;
        eliminated = &inside;
        after.assign(parts.size(), -1);
        next.assign(of.size(), -1);
        for (size_t v = 0; v < of.size(); ++v) { from[v + 1] = from[v] + of[v].degree; }
        around.resize(from.back());
        for (size_t k = 0; k < parts.size(); ++k) {
            Part& p = parts[k];
            int left = 0;
            for (int j = 0; j < p.size; ++j) {
                const int v = ends[p.at + j];
                if (leaf && of[v].degree == 1) { enclose(v, p); continue; }
                around[from[v] + listed[v]++] = static_cast<int>(k);
                ends[p.at + left++] = v;
            }
            p.size = left;
            settle(p);
        }
        merge_around_vertices();
        if (leaf) { fold_small_parts(); }
        std::vector<Piece> r;
        const auto chain = [](const Chain& c, const std::vector<int>& link) { std::vector<int> v; v.reserve(c.size); for (int k = c.first, n = c.size; n > 0; k = link[k], --n) { v.push_back(k); } return v; };
        for (const auto& p : parts) { if (p.alive) { const auto b = boundary(p); r.push_back({p.count[4] > 0, chain(p.items, after), chain(p.inner, next), {b.begin(), b.end()}}); } }
        return r;
    }
};

// ---- where things are stored
int find_set(Plan& plan, const std::array<int, 4>& set) {
    auto& known = plan.tunnelSets;
    const auto it = std::find(known.begin(), known.end(), set);
    if (it != known.end()) { return static_cast<int>(it - known.begin()); }
    known.push_back(set);
    return static_cast<int>(known.size()) - 1;
}
// What a branch of each kind stores: constants besides a and b, states without and with a and b, and how many of the
// states are past phases that repeat when nothing moves. Junctions and capacitors keep a ring of past phases instead.
struct Storage { int constants, state, folded, past; };
constexpr Storage storage[memberKinds] = {{3, 4, 5, 0}, {3, 4, 5, 0}, {1, 1, 2, 1}, {2, 2, 5, 2}, {2, 2, 5, 2}, {3, 4, 5, 0}, {3, 4, 5, 0}, {3, 2, 5, 2}, {3, 2, 5, 2}, {3, 3, 4, 3}};

// Arranges the branches of a domain in rows.
class Arranger {
    using Packet = std::array<int, 4>;
    static constexpr double never = std::numeric_limits<double>::infinity();
    Plan&         plan;
    const Domain& d;
    bool          stack, keep;
    Layout        l;
    double        least = never;
    std::vector<std::array<std::vector<Packet>, memberKinds>> rows; // the n-th branch of each kind at the pairs of a row
    std::vector<std::array<bool, memberKinds>> begun;

    // The branches of one kind in one row, and what holds for the whole row.
    struct Part { int kind, row; Packet who; bool folded, driven, extra; };

    template <class Value> void put(std::vector<double>& to, const Packet& who, double none, Value value) {
        for (const int j : who) { to.push_back(j < 0 ? none : value(d.members[j])); }
    }
    void collect() {
        const int lanes = stack ? 1 : 4;
        std::vector<std::array<int, memberKinds>> used(d.n);
        for (size_t j = 0; j < d.members.size(); ++j) {
            const Member& m = d.members[j];
            auto& v = rows[m.pair / lanes][m.kind];
            const size_t nth = used[m.pair][m.kind]++;
            if (v.size() <= nth) { v.push_back({-1, -1, -1, -1}); }
            if (stack) { v[nth].fill(static_cast<int>(j)); } else { v[nth][m.pair % lanes] = static_cast<int>(j); }
        }
    }
    int tunnel_set(const Packet& who) {
        std::array<int, 4> set;
        for (int lane = 0; lane < 4; ++lane) { set[lane] = who[lane] < 0 ? -1 : d.members[who[lane]].tunnel; }
        const int other = *std::max_element(set.begin(), set.end()); // a lane without a junction takes any table, so that sets repeat
        for (int& t : set) { if (t < 0) { t = other; } }
        return find_set(plan, set);
    }
    // The states of the sums over the past of a tunnel junction.
    int junction_constants(const Part& p) {
        put(l.coef, p.who, 0, [](const Member& m) { return m.critical; });
        if (p.kind == OffsetJunction) { put(l.coef, p.who, 0, [](const Member& m) { return m.offset; }); }
        int sums = 0;
        if (p.kind == TunnelJunction) {
            const int memory = tunnel_set(p.who);
            l.coef.insert(l.coef.end(), 4, static_cast<double>(memory));
            sums = plan.size_of(plan.tunnelSets[memory]).state();
        }
        // The exact test finds the predicted phases of a row in one block per version of the row, so only two junctions of a version fit.
        const int version = p.kind == OffsetJunction ? 2 : (p.kind == TunnelJunction ? 3 : 0) + p.extra;
        const auto lead = static_cast<uint16_t>(maxRows * version + p.row);
        if (std::any_of(l.checks.begin(), l.checks.end(), [&](const Check& c) { return c.lead == lead; })) { throw NotCovered{"several junctions in parallel"}; }
        l.checks.push_back({static_cast<uint16_t>(l.state), lead});
        put(l.limits, p.who, never, [](const Member& m) { return m.advance; });
        put(l.limits, p.who, never, [](const Member& m) { return m.subgap; });
        return sums;
    }
    void place_part(const Part& p) {
        const Storage& size = storage[p.kind];
        const int coefAt = static_cast<int>(l.coef.size() / 4), stateAt = l.state;
        if (p.folded) {
            put(l.coef, p.who, 0, [](const Member& m) { return m.a; });
            put(l.coef, p.who, 0, [](const Member& m) { return m.b; });
        }
        for (int w = 0; w < size.constants; ++w) { put(l.coef, p.who, 0, [&](const Member& m) { return m.k[w]; }); }
        if (p.kind == LineSection) {
            put(l.coef, p.who, 0, [](const Member& m) { return m.gain; });
            put(l.coef, p.who, 0, [](const Member& m) { return m.decay; });
        }
        const int sums = is_junction(p.kind) ? junction_constants(p) : 0;
        if (!size.past) { l.rings.push_back(l.state); }
        for (int w = 0; w < size.past; ++w) { l.past.push_back(l.state + w); }
        l.between = l.between || is_between(p.kind);
        l.state += p.folded ? size.folded : size.state;
        for (int w = TunnelSize::fixed; w < sums; ++w) { l.past.push_back(l.state + w); } // what else is stored there follows from the past phases
        l.state += sums;
        const int driveAt = p.driven && p.kind != PlainCapacitor ? l.state : -1;
        if (driveAt >= 0) { l.state += 2; }
        if (is_near(p.kind)) { l.near.push_back({static_cast<uint16_t>(p.row), static_cast<uint16_t>(stateAt), static_cast<uint16_t>(coefAt), static_cast<uint16_t>(l.ports), static_cast<uint16_t>(p.folded)}); }
        for (int lane = 0; lane < 4; ++lane) {
            if (p.who[lane] < 0) { continue; }
            const Member& m = d.members[p.who[lane]];
            l.place[p.who[lane]] = {p.row, stack ? -1 : lane, stateAt, driveAt, is_line(p.kind) ? l.ports : -1, p.folded};
            // |predicted voltage| as a phase is at most sqrt(10/9) times the square root of the motion
            if (is_junction(p.kind)) { least = std::min({least, m.advance, m.subgap / 1.0541}); }
        }
        l.ports += is_line(p.kind);
    }
    void start_row(int r, unsigned kind) {
        const int index = row_kind_index(kind);
        if (index < 0) { throw NotCovered{"combination of branches"}; }
        if (!l.runs.empty() && l.runs.back().kind == index && l.runs.back().row + l.runs.back().rows == r && l.runs.back().rows < 250) { ++l.runs.back().rows; }
        else { l.runs.push_back({static_cast<uint8_t>(index), 1, static_cast<uint16_t>(r), static_cast<uint16_t>(l.coef.size() / 4), static_cast<uint16_t>(l.state)}); }
    }
    // The nth branches of these kinds.
    void place(int r, const std::vector<int>& which, size_t nth, bool extra) {
        unsigned kind = extra ? Extra : 0u;
        bool folded = extra || keep, driven = false;
        for (const int k : which) {
            kind |= rowFlag[k];
            for (const int j : rows[r][k][nth]) {
                if (j < 0) { continue; }
                const Member& m = d.members[j];
                folded = folded || m.a != 1 || m.b != 0;
                driven = driven || m.driven;
            }
        }
        start_row(r, kind | (!which.empty() && folded ? Folded : 0u) | (driven ? Driven : 0u));
        for (const int k : which) { place_part({k, r, rows[r][k][nth], folded, driven, extra}); }
        if (l.state > 65000 || l.coef.size() / 4 > 65000) { throw NotCovered{"domain too large"}; }
    }
    // What a single pass over a row computes. Both kinds of junction in a row: the plain ones are added later.
    std::vector<int> first_kinds(int r) const {
        std::vector<int> which;
        for (const int k : {TunnelJunction, PlainJunction, PlainCapacitor, PlainResistor}) {
            if (!rows[r][k].empty() && (k != PlainJunction || which.empty())) { which.push_back(k); }
        }
        for (const int k : {FarLine, ShortLine, FarBetween, ShortBetween, LineSection}) {
            if (which.empty() && !rows[r][k].empty()) { which.push_back(k); }
        }
        return which;
    }
    void place_rest(int k) {
        size_t most = 0;
        for (const auto& row : rows) { most = std::max(most, row[k].size()); }
        for (size_t nth = 0; nth < most; ++nth) {
            for (int r = 0; r < l.R; ++r) {
                if (rows[r][k].size() > nth && (nth || !begun[r][k])) { place(r, {k}, nth, true); }
            }
        }
    }

  public:
    Arranger(Plan& p, const Domain& domain, bool stacked, bool keepCurrents) : plan(p), d(domain), stack(stacked), keep(keepCurrents) {}
    Layout run() {
        l.R = stack ? d.n : packets(d.n);
        if (l.R > maxRows) { throw NotCovered{"domain too large"}; }
        l.place.resize(d.members.size());
        rows.resize(l.R);
        begun.resize(l.R);
        collect();
        for (int r = 0; r < l.R; ++r) {
            const auto which = first_kinds(r);
            place(r, which, 0, false);
            for (const int k : which) { begun[r][k] = true; }
        }
        for (int k = 0; k < memberKinds; ++k) { place_rest(k); }
        l.runs.push_back({});
        l.alarm = least * least;
        return std::move(l);
    }
};
double price(const Domain& d, const Layout& l) {
    static constexpr RowKinds kinds = row_kinds();
    double c = 40 + 0.6 * (d.n * l.R + 2 * d.s * l.R);
    for (const auto& r : l.runs) { const unsigned k = kinds.kind[r.kind]; c += r.rows * ((k & Junction ? 14 : 0) + (k & Tunnel ? 60 : 0) + (k & Capacitor ? 5 : 0) + (k & Resistor ? 5 : 0) + (k & (Line | NearLine) ? 8 : 0) + (k & Section ? 7 : 0)); }
    return c;
}
const Layout& layout_of(Plan& plan, const std::array<int, 3>& key) {
    const auto it = plan.layouts.find(key);
    if (it != plan.layouts.end()) { return it->second; }
    auto layout = Arranger(plan, *plan.domains[key[0]], key[1], key[2]).run();
    return plan.layouts.emplace(key, std::move(layout)).first->second;
}

// ---- building a plan
// What all candidate plans have in common.
struct Catalogue {
    using Mix = std::array<int, memberKinds + 1>;
    const Network& net;
    std::vector<Member> members;               // per branch, as if it were alone
    std::vector<ShortList<int, 4>> branches;   // per pair, those of a kind together
    std::vector<Mix> mix;                      // per pair: how many branches of each kind and with a source, negative to have most first
    std::vector<int> type;                     // per stamp of a pair: a number for its content
    Cutter cutter;

    static bool driven(const Branch& b) { return b.noisy || !b.current.empty(); }
    int kind_of(const Branch& b) const {
        switch (b.kind) {
            case BranchKind::Junction: return b.tunnel >= 0 ? TunnelJunction : b.offset != 0 ? OffsetJunction : PlainJunction;
            case BranchKind::Capacitor: return PlainCapacitor;
            case BranchKind::Resistor: return PlainResistor;
            case BranchKind::Section: return LineSection;
            default:
                if (net.lineShare[b.port / 2] != 0) { return net.lineDelay[b.port / 2] == 2 ? ShortBetween : FarBetween; }
                return net.lineDelay[b.port / 2] == 1 ? ShortLine : FarLine;
        }
    }
    Member member(const Branch& b) const {
        Member m{};
        m.kind = kind_of(b);
        m.driven = driven(b);
        m.a = static_cast<double>(b.a);
        m.b = static_cast<double>(b.b / b.a);
        m.advance = m.subgap = std::numeric_limits<double>::infinity();
        if (is_line(m.kind)) { m.k[0] = static_cast<double>(b.a * b.Y); m.k[1] = static_cast<double>(b.a * b.lineY); m.k[2] = net.lineShare[b.port / 2]; return m; }
        if (m.kind == LineSection) {
            for (int j = 0; j < 3; ++j) { m.k[j] = static_cast<double>(b.a * b.memory[j]); }
            m.gain = b.gain;
            m.decay = b.decay;
            return m;
        }
        m.k[0] = static_cast<double>(b.a * (4 * b.Y / 3 + b.c1));
        m.k[1] = static_cast<double>(b.a * (-b.Y / 3 - 4 * b.c1 / 3 - b.c2));
        m.k[2] = static_cast<double>(b.a * (b.c1 / 3 + 4 * b.c2 / 3));
        if (is_junction(m.kind)) {
            m.critical = static_cast<double>(b.a * b.critical);
            m.offset = b.offset;
            m.advance = 0.20 * Constants::TWO_PI;
            m.subgap = b.subgap;
            m.tunnel = b.tunnel;
        }
        return m;
    }

    explicit Catalogue(const Network& network) : net(network), branches(net.pairs.size()), mix(net.pairs.size()), cutter(net.vertices, true) {
        members.reserve(net.branches.size());
        for (const auto& b : net.branches) { members.push_back(member(b)); }
        for (size_t p = 0; p < net.pairs.size(); ++p) {
            branches[p] = net.pairs[p].branches;
            if (branches[p].size() > 1) { std::stable_sort(branches[p].begin(), branches[p].end(), [&](int a, int b) { return members[a].kind < members[b].kind; }); }
            mix[p].fill(0);
            for (const int b : branches[p]) { --mix[p][members[b].kind]; mix[p][memberKinds] -= members[b].driven; }
        }
        std::unordered_map<std::string, int> known;
        std::string content;
        const auto put = [&](const auto& x) { put_bytes(content, x); };
        for (const auto& s : net.stamps) {
            std::array<int, 5> count{};
            type.push_back(-1);
            if (s.pair >= 0) {
                content.clear();
                count[4] = 1;
                for (const int b : branches[s.pair]) {
                    const Member& m = members[b];
                    ++count[net.branches[b].kind == BranchKind::Section ? static_cast<int>(BranchKind::Resistor) : static_cast<int>(net.branches[b].kind)]; // costs about as much
                    put(m.kind); put(m.driven);
                    for (const double x : {m.k[0], m.k[1], m.k[2], m.critical, m.a, m.b, m.offset, m.subgap}) { put(x); }
                    if (m.tunnel >= 0) { put(m.tunnel); }
                    if (m.kind == LineSection) { put(m.gain); put(m.decay); }
                }
                type.back() = known.try_emplace(content, static_cast<int>(known.size())).first->second;
            }
            cutter.add(s.vertices, count);
        }
    }
};

// The elimination order and example leaves contain indices only. No references
// to the per-run network or catalogue may survive a margin point.
struct Assembly {
    Plan plan;
    // Equations between separators: those of a stamp without a pair, or what is left of a domain or an upper block.
    struct Block { std::vector<int> vertices; int stamp = -1, domain = -1, upper = -1; };
    std::vector<Block> blocks;
    std::vector<std::vector<int>> made;        // per upper block: the blocks it is made of
    std::vector<int> example;                  // per domain: a leaf
};

class Planner : private Assembly {
    static constexpr double insideReward = 14; // for each vertex that need not become a separator
    static constexpr double stackGain = 0.8;   // a stack must be this much cheaper than four single domains
    const Catalogue& all;
    const Network& net;
    std::vector<Piece> loose;                  // stamps without any pair
    std::vector<int> local;                    // scratch: vertex -> index within a leaf or block
    std::vector<char> inside;

    void number(const std::vector<int>& inner, const std::vector<int>& boundary) {
        int k = 0;
        for (const int v : inner) { local[v] = k++; }
        for (const int v : boundary) { local[v] = k++; }
    }
    int end_of(int pair, bool negative) const { const int v = negative ? net.pairs[pair].negative : net.pairs[pair].positive; return v < 0 ? -1 : local[v]; }

    void cut() {
        inside.assign(net.vertices, 0);
        std::vector<Leaf> leaves;
        Leaf bare; // branches between ground and ground, a few at a time
        for (auto& p : Cutter(all.cutter).run(plan.weight, insideReward, inside)) {
            if (!p.pairs) { loose.push_back(std::move(p)); }
            else if (!p.inner.empty() || !p.boundary.empty()) { leaves.emplace_back(); leaves.back().stamps = std::move(p.items); leaves.back().inner = std::move(p.inner); leaves.back().boundary = std::move(p.boundary); }
            else {
                bare.stamps.insert(bare.stamps.end(), p.items.begin(), p.items.end());
                if (bare.stamps.size() >= 32) { leaves.push_back(std::move(bare)); bare = Leaf{}; }
            }
        }
        if (!bare.stamps.empty()) { leaves.push_back(std::move(bare)); }
        for (auto& l : leaves) { std::sort(l.stamps.begin(), l.stamps.end()); std::sort(l.inner.begin(), l.inner.end()); std::sort(l.boundary.begin(), l.boundary.end()); }
        std::sort(leaves.begin(), leaves.end(), [](const Leaf& a, const Leaf& b) { return a.stamps[0] < b.stamps[0]; });
        plan.innerOf.assign(net.vertices, -1);
        plan.seenBy.assign(net.vertices, -1);
        for (size_t i = 0; i < leaves.size(); ++i) { for (const int v : leaves[i].inner) { plan.innerOf[v] = plan.seenBy[v] = static_cast<int>(i); } }
        for (size_t i = 0; i < leaves.size(); ++i) { for (const int v : leaves[i].boundary) { if (plan.seenBy[v] < 0) { plan.seenBy[v] = static_cast<int>(i); } } }
        plan.leaves = std::move(leaves);
    }

    // The bytes of the numbers that make two leaves alike.
    struct Key {
        std::string bytes;
        template <class T> void put(const T& x) { put_bytes(bytes, x); }
    };
    // Pairs with the same mix of branches side by side, so that rows have few empty lanes.
    void order_pairs(int i, Key& key) {
        Leaf& leaf = plan.leaves[i];
        std::vector<std::pair<Catalogue::Mix, int>> order;
        for (const int k : leaf.stamps) { if (const int p = net.stamps[k].pair; p >= 0) { order.push_back({all.mix[p], k}); } }
        std::sort(order.begin(), order.end());
        if (order.size() > 400 || leaf.boundary.size() > maxRows) { throw NotCovered{"domain too large"}; }
        key.put(static_cast<int>(order.size())); key.put(static_cast<int>(leaf.boundary.size())); key.put(static_cast<int>(leaf.inner.size()));
        leaf.pairs.reserve(order.size());
        for (const auto& o : order) {
            const int p = net.stamps[o.second].pair;
            key.put(all.type[o.second]); key.put(end_of(p, false)); key.put(end_of(p, true));
            leaf.pairs.push_back(p);
            leaf.branches.insert(leaf.branches.end(), all.branches[p].begin(), all.branches[p].end());
            plan.leafOfPair[p] = i;
        }
    }
    // The rest of the matrix, whatever the order and the direction of the inductors.
    void put_matrix(const Leaf& leaf, Key& key) const {
        std::vector<std::pair<int, real>> entries;
        const int size = static_cast<int>(leaf.inner.size() + leaf.boundary.size());
        for (const int k : leaf.stamps) {
            if (net.stamps[k].pair >= 0) { continue; }
            const auto& [vertices, matrix, none] = net.stamps[k];
            for (size_t r = 0; r < vertices.size(); ++r) { for (size_t c = 0; c < vertices.size(); ++c) { if (const int x = local[vertices[r]], y = local[vertices[c]]; x <= y) { entries.push_back({x * size + y, matrix[r * vertices.size() + c]}); } } }
        }
        std::sort(entries.begin(), entries.end());
        for (size_t k = 0; k < entries.size();) {
            const int where = entries[k].first;
            real sum = 0;
            for (; k < entries.size() && entries[k].first == where; ++k) { sum += entries[k].second; }
            key.put(where);
            key.put(static_cast<double>(sum));
        }
    }
    std::unique_ptr<Domain> domain_of(const Leaf& leaf) const {
        auto domain = std::make_unique<Domain>();
        domain->n = static_cast<int>(leaf.pairs.size());
        domain->inner = static_cast<int>(leaf.inner.size());
        domain->s = static_cast<int>(leaf.boundary.size());
        for (int k = 0; k < domain->n; ++k) { for (const int b : all.branches[leaf.pairs[k]]) { domain->members.push_back(all.members[b]); domain->members.back().pair = k; } }
        return domain;
    }
    // Leaves with the same numbers share a domain.
    void build_domains() {
        std::unordered_map<std::string, int> known;
        plan.leafOfPair.assign(net.pairs.size(), -1);
        for (size_t i = 0; i < plan.leaves.size(); ++i) {
            Leaf& leaf = plan.leaves[i];
            number(leaf.inner, leaf.boundary);
            Key key;
            order_pairs(static_cast<int>(i), key);
            put_matrix(leaf, key);
            const auto [it, fresh] = known.try_emplace(std::move(key.bytes), static_cast<int>(plan.domains.size()));
            leaf.domain = it->second;
            if (fresh) { plan.domains.push_back(domain_of(leaf)); example.push_back(static_cast<int>(i)); }
            if (!leaf.boundary.empty()) { blocks.push_back({leaf.boundary, -1, leaf.domain}); }
        }
        for (const auto& p : loose) { // these belong to the separator equations
            for (const int k : p.items) { blocks.push_back({{net.stamps[k].vertices.begin(), net.stamps[k].vertices.end()}, k}); }
            for (const int v : p.inner) { inside[v] = 0; }
        }
    }

    // Everything that is left in one block.
    Piece last_piece(const std::vector<int>& level) {
        Piece p{};
        for (size_t k = 0; k < level.size(); ++k) {
            p.items.push_back(static_cast<int>(k));
            for (const int v : blocks[level[k]].vertices) { if (!inside[v]) { inside[v] = 1; p.inner.push_back(v); } }
        }
        return p;
    }
    void add_upper(Piece&& p) {
        if (p.inner.size() > maxSeparators || p.boundary.size() > maxSeparators) { throw NotCovered{"too many separators in one block"}; }
        std::sort(p.inner.begin(), p.inner.end());
        std::sort(p.boundary.begin(), p.boundary.end());
        const int number = static_cast<int>(plan.uppers.size());
        for (const int v : p.inner) { plan.upperOf[v] = number; }
        if (!p.boundary.empty()) { blocks.push_back({p.boundary, -1, -1, number}); }
        made.push_back(std::move(p.items));
        plan.uppers.emplace_back();
        plan.uppers.back().unknowns = std::move(p.inner);
        plan.uppers.back().boundary = std::move(p.boundary);
    }
    // Eliminate the separators level by level, each level a set of dense blocks.
    void build_uppers() {
        int left = static_cast<int>(std::count(inside.begin(), inside.end(), 0));
        double reward = 1;
        plan.separators = left;
        plan.upperOf.assign(net.vertices, -1);
        std::vector<int> level(blocks.size());
        std::iota(level.begin(), level.end(), 0);
        while (left > 0) {
            std::vector<Piece> pieces;
            if (left <= 32) { pieces.push_back(last_piece(level)); }
            else {
                Cutter cutter(net.vertices, false);
                for (const int k : level) { cutter.add(blocks[k].vertices, {}); }
                pieces = cutter.run(plan.weight, reward * std::max(insideReward, 0.15 * left), inside);
            }
            std::vector<int> next;
            int gone = 0;
            for (auto& p : pieces) {
                for (int& k : p.items) { k = level[k]; }
                if (p.inner.empty()) { next.insert(next.end(), p.items.begin(), p.items.end()); continue; }
                gone += static_cast<int>(p.inner.size());
                if (!p.boundary.empty()) { next.push_back(static_cast<int>(blocks.size())); }
                add_upper(std::move(p));
            }
            level = std::move(next);
            if (gone) { reward = 1; left -= gone; ++plan.levels; }
            else if ((reward *= 1.6) > 1e6) { throw NotCovered{"separators cannot be divided"}; }
        }
    }

    // Eliminate the first `inner` unknowns of K: their inverse, their share of the others, and the equations left between the others.
    struct Eliminated { std::vector<real> &inverse, &share, &schur; };
    static bool eliminate(int inner, int s, const std::vector<real>& K, const Eliminated& to) {
        auto& [inverse, share, schur] = to;
        const int all = inner + s;
        inverse.resize(static_cast<size_t>(inner) * inner);
        for (int r = 0; r < inner; ++r) { std::copy_n(K.begin() + r * all, inner, inverse.begin() + r * inner); }
        if (!invert(inner, inverse)) { return false; }
        share.assign(static_cast<size_t>(inner) * s, 0);
        for (int r = 0; r < inner; ++r) { for (int c = 0; c < inner; ++c) { if (const real x = inverse[r * inner + c]; x != 0) { for (int k = 0; k < s; ++k) { share[r * s + k] -= x * K[c * all + inner + k]; } } } }
        schur.resize(static_cast<size_t>(s) * s);
        for (int a = 0; a < s; ++a) {
            for (int b = 0; b < s; ++b) {
                real x = K[(inner + a) * all + inner + b];
                for (int c = 0; c < inner; ++c) { x += K[(inner + a) * all + c] * share[c * s + b]; }
                schur[a * s + b] = x;
            }
        }
        return true;
    }
    // The equations of some vertices, numbered in `local`.
    template <class Vertices, class Numbers> void add(std::vector<real>& K, int size, const Vertices& vertices, const Numbers& matrix) const {
        const size_t m = vertices.size();
        for (size_t r = 0; r < m; ++r) { for (size_t c = 0; c < m; ++c) { K[static_cast<size_t>(local[vertices[r]]) * size + local[vertices[c]]] += matrix[r * m + c]; } }
    }
    void solve_domains() {
        std::vector<real> K;
        for (size_t k = 0; k < plan.domains.size(); ++k) {
            Domain& d = *plan.domains[k];
            const Leaf& leaf = plan.leaves[example[k]];
            const int size = d.inner + d.s;
            number(leaf.inner, leaf.boundary);
            K.assign(static_cast<size_t>(size) * size, 0);
            for (const int s : leaf.stamps) { add(K, size, net.stamps[s].vertices, net.stamps[s].matrix); }
            if (!eliminate(d.inner, d.s, K, {d.inverse, d.share, d.schur})) { throw NotCovered{"singular domain"}; }
            d.F.resize(static_cast<size_t>(d.n) * d.n);
            d.N.resize(static_cast<size_t>(d.n) * d.s);
            for (int j = 0; j < d.n; ++j) {
                const int p = end_of(leaf.pairs[j], false), q = end_of(leaf.pairs[j], true);
                for (int r = 0; r < d.n; ++r) { d.F[j * d.n + r] = static_cast<double>(d.response(end_of(leaf.pairs[r], false), p, q) - d.response(end_of(leaf.pairs[r], true), p, q)); }
                for (int s = 0; s < d.s; ++s) { d.N[s * d.n + j] = static_cast<double>(d.follows(p, s) - d.follows(q, s)); }
            }
        }
    }
    void solve_uppers() {
        std::vector<std::vector<real>> rest(plan.uppers.size());
        std::vector<real> K, inverse, share;
        for (size_t k = 0; k < plan.uppers.size(); ++k) {
            UpperBlock& u = plan.uppers[k];
            const int n = static_cast<int>(u.unknowns.size()), s = static_cast<int>(u.boundary.size()), n4 = 4 * packets(n), s4 = 4 * packets(s);
            number(u.unknowns, u.boundary);
            K.assign(static_cast<size_t>(n + s) * (n + s), 0);
            for (const int part : made[k]) {
                const Block& b = blocks[part];
                if (b.stamp >= 0) { add(K, n + s, b.vertices, net.stamps[b.stamp].matrix); }
                else { add(K, n + s, b.vertices, b.domain >= 0 ? plan.domains[b.domain]->schur : rest[b.upper]); }
                if (b.upper >= 0) { rest[b.upper] = {}; }
            }
            if (!eliminate(n, s, K, {inverse, share, rest[k]})) { throw NotCovered{"singular separator block"}; }
            u.F.assign(static_cast<size_t>(n4 + s4) * n, 0);
            u.N.assign(static_cast<size_t>(n4) * std::max(s, 1), 0);
            for (int c = 0; c < n; ++c) {
                for (int r = 0; r < n; ++r) { u.F[c * (n4 + s4) + r] = static_cast<double>(inverse[r * n + c]); }
                for (int j = 0; j < s; ++j) { u.F[c * (n4 + s4) + n4 + j] = static_cast<double>(share[c * s + j]); }
            }
            for (int j = 0; j < s; ++j) { for (int r = 0; r < n; ++r) { u.N[j * n4 + r] = static_cast<double>(share[r * s + j]); } }
        }
    }

    void build_groups() {
        std::vector<GroupPlan> groups;
        std::vector<std::vector<int>> alike(plan.domains.size());
        for (size_t i = 0; i < plan.leaves.size(); ++i) { alike[plan.leaves[i].domain].push_back(static_cast<int>(i)); }
        const auto cost = [&](int d, bool stack) { return price(*plan.domains[d], layout_of(plan, {d, stack, false})); };
        for (int d = 0; d < static_cast<int>(alike.size()); ++d) {
            const auto& v = alike[d];
            size_t k = 0;
            if (v.size() >= 4 && plan.domains[d]->n <= 60 && cost(d, true) / 4 < stackGain * cost(d, false)) {
                for (; k + 4 <= v.size(); k += 4) { groups.push_back({d, true, {v[k], v[k + 1], v[k + 2], v[k + 3]}}); }
            }
            for (; k < v.size(); ++k) { groups.push_back({d, false, {v[k]}}); }
        }
        // Equal shapes together, so that branch prediction can follow.
        std::vector<std::pair<std::array<int, 9>, size_t>> order;
        for (size_t k = 0; k < groups.size(); ++k) {
            auto& g = groups[k];
            g.layout = &layout_of(plan, g.key());
            g.cost = cost(g.domain, g.stack);
            const Domain& d = *plan.domains[g.domain];
            const Layout& l = *g.layout;
            const int rank = !l.near.empty() ? 0 : l.ports ? 1 : 2;
            plan.near += rank == 0;
            plan.withLines += rank < 2;
            plan.stacks += g.stack;
            order.push_back({{rank, !g.stack, l.R, l.runs[0].kind, static_cast<int>(l.runs.size()), d.s, d.n, g.domain, g.leaves[0]}, k});
        }
        std::sort(order.begin(), order.end());
        for (const auto& o : order) { plan.groups.push_back(std::move(groups[o.second])); }
    }

  public:
    // Everything but the numbers.
    Planner(const Catalogue& catalogue, double weight) : all(catalogue), net(catalogue.net), local(net.vertices, -1) {
        plan.weight = weight;
        plan.tunnels = net.tunnels;
        cut();
        build_domains();
        build_uppers();
        build_groups();
    }
    double estimate() const { return plan.estimate(); }
    // A changed coefficient can leave the cut and the elimination order intact.
    // Bind new members in the same order. Never reuse an old numeric layout.
    Planner(const Catalogue& catalogue, Assembly&& previous)
        : Assembly(std::move(previous)), all(catalogue), net(catalogue.net), local(net.vertices, -1) {
        for (size_t i = 0; i < example.size(); ++i) {
            const auto& leaf = plan.leaves[example[i]];
            auto& members = plan.domains[i]->members;
            for (size_t j = 0; j < members.size(); ++j) {
                const int pair = members[j].pair;
                members[j] = all.members[leaf.branches[j]];
                members[j].pair = pair;
            }
        }
        plan.layouts.clear();
        for (auto& group : plan.groups) {
            group.keep = false;
            group.layout = &layout_of(plan, group.key());
        }
    }

    Assembly run() {
        solve_domains();
        solve_uppers();
        return std::move(*this);
    }
};

} // namespace

TunnelSize Plan::size_of(const std::array<int, 4>& set) const {
    TunnelSize s;
    for (const int t : set) { s.complex = std::max(s.complex, static_cast<int>(tunnels[t]->complex.size())); s.real = std::max(s.real, static_cast<int>(tunnels[t]->real.size())); }
    return s;
}

// The original fit used nine circuits, each planned with seven different weights.
double Plan::estimate() const {
    static constexpr RowKinds kinds = row_kinds();
    double junctions = 0, shunts = 0, lines = 0, solves = 0, feeds = 0, operators = 0, state = 0;
    std::map<std::array<int, 3>, bool> counted;
    for (const auto& g : groups) {
        const Domain& d = *domains[g.domain];
        const Layout& l = *g.layout;
        for (const auto& r : l.runs) {
            const unsigned k = kinds.kind[r.kind];
            junctions += (k & Junction ? r.rows : 0) + (k & Tunnel ? 4 * r.rows : 0);
            shunts += (k & Capacitor ? r.rows : 0) + (k & Resistor ? r.rows : 0) + (k & Section ? 2 * r.rows : 0);
            lines += k & (Line | NearLine) ? r.rows : 0;
        }
        solves += 0.64 * d.n * l.R + 0.5 * d.s * l.R;
        feeds += static_cast<double>(d.s * g.leaves.size());
        state += 32.0 * (l.R + l.state + (g.stack ? d.s : packets(d.s)));
        if (!std::exchange(counted[g.key()], true)) { operators += 32.0 * l.R * (d.n + d.s) + 8.0 * l.coef.size(); }
    }
    double upper = 0, gathered = feeds;
    for (const auto& u : uppers) {
        const int n = static_cast<int>(u.unknowns.size()), s = static_cast<int>(u.boundary.size()), work = n * (packets(n) + packets(s)) + s * packets(n);
        upper += 3.5 * n + work;
        gathered += s;
        operators += 32.0 * work;
        state += 32.0 * (packets(n) + packets(s));
    }
    // What does not fit into the second-level cache costs extra.
    const double spill = std::clamp((operators + state + 64 * lines - 0.9e6) / 0.4e6, 0.0, 1.0);
    // A separator gathers contributions from slots scattered across the groups.
    // Once the working set spills, cutting into more leaves can cost more in
    // cache misses than it saves in dense products. Charge per gathered value.
    const double gatherCost = 3.5 + 12 * spill;
    return 40.0 * groups.size() + 16 * junctions + 2 * shunts + 31 * lines + solves + 0.25 * feeds + upper + gatherCost * gathered + 16 * operators / 1024 + 27 * spill * (operators + 2 * state) / 1024;
}

namespace {
// The cut depends on the ordered incidence lists,
// branch kinds, packing and which pairs have identical coefficients (type).
// Non-pair stamps also enter the domain equality test, at full precision.
// A session also checks the individual numeric coefficients below.
struct DivisionKey {
    std::vector<int> structure;
    std::vector<real> matrix;

    explicit DivisionKey(const Catalogue& all) {
        const auto& net = all.net;
        structure.reserve(1 + 5 * net.stamps.size() + net.branches.size());
        structure.insert(structure.end(), {net.vertices, static_cast<int>(net.pairs.size()), static_cast<int>(net.branches.size())});
        for (size_t k = 0; k < net.stamps.size(); ++k) {
            const auto& stamp = net.stamps[k];
            structure.push_back(static_cast<int>(stamp.vertices.size()));
            structure.insert(structure.end(), stamp.vertices.begin(), stamp.vertices.end());
            structure.push_back(stamp.pair);
            structure.push_back(all.type[k]);
            if (stamp.pair < 0) {
                matrix.insert(matrix.end(), stamp.matrix.begin(), stamp.matrix.end());
                continue;
            }
            const auto& pair = net.pairs[stamp.pair];
            structure.insert(structure.end(), {pair.positive, pair.negative, static_cast<int>(pair.branches.size())});
            for (const int j : all.branches[stamp.pair]) {
                const auto& m = all.members[j];
                structure.push_back(j);
                structure.push_back(4 * m.kind + 2 * m.driven + (m.a != 1 || m.b != 0));
            }
        }
    }
    bool operator==(const DivisionKey& other) const { return structure == other.structure && matrix == other.matrix; }
};
struct DivisionChoice { DivisionKey key; double weight; };
} // namespace

// The exact numbers in the pair stamps and the branch coefficients used by
// Arranger. Source values do not enter this key. Tunnels bypass the cache.
struct PlanCache {
    DivisionKey key;
    std::vector<real> matrix;
    using Coefficients = std::array<double, 11>;
    std::vector<Coefficients> coefficients;
    Assembly assembly;

    explicit PlanCache(const DivisionKey& structure) : key(structure) {}

    // Compare and update in one pass. Matching structure guarantees the same
    // stamp shapes and branch order. There is no hash collision to check.
    bool bind(const Catalogue& all) {
        bool same = true;
        size_t pos = 0;
        for (const auto& stamp : all.net.stamps) {
            if (stamp.pair < 0) { continue; }
            const size_t end = pos + stamp.matrix.size();
            if (end > matrix.size()) {
                same = false;
                matrix.resize(end);
            }
            if (!same || !std::equal(stamp.matrix.begin(), stamp.matrix.end(), matrix.begin() + pos)) {
                same = false;
                std::copy(stamp.matrix.begin(), stamp.matrix.end(), matrix.begin() + pos);
            }
            pos = end;
        }
        if (coefficients.size() != all.members.size()) {
            same = false;
            coefficients.resize(all.members.size());
        }
        for (size_t j = 0; j < all.members.size(); ++j) {
            const auto& m = all.members[j];
            const Coefficients row{m.k[0], m.k[1], m.k[2], m.critical, m.a, m.b, m.offset,
                                   m.advance, m.subgap, m.gain, m.decay};
            if (coefficients[j] != row) { same = false; coefficients[j] = row; }
        }
        return same;
    }
};

namespace {
// The plan that is kept from the last run of a circuit like this, with today's numbers.
Plan& renew(PlanCache& kept, const Catalogue& catalogue) {
    if (!kept.bind(catalogue)) { kept.assembly = Planner(catalogue, std::move(kept.assembly)).run(); return kept.assembly.plan; }
    auto& plan = kept.assembly.plan;
    // Recorded branch currents are selected afresh by the runtime.
    for (auto& g : plan.groups) {
        if (g.keep) { g.keep = false; g.layout = &layout_of(plan, g.key()); }
    }
    return plan;
}

// How large the leaves should be depends on the circuit. The weight of the dense operators in the cost of a cut steers
// that, so try a few and take the cheapest plan. ranked: whether every try succeeded, so that the choice is the best.
Assembly cheapest(const Catalogue& catalogue, bool& ranked) {
    std::map<std::pair<double, int>, Planner> candidates;
    std::optional<NotCovered> problem;
    int tried = 0;
    for (const double weight : {1.8, 0.8, 3.2, 4.5}) {
        try {
            Planner planner(catalogue, weight);
            const double cost = planner.estimate();
            candidates.emplace(std::make_pair(cost, tried++), std::move(planner));
        } catch (const NotCovered& reason) { if (!problem) { problem = reason; } }
    }
    for (auto& candidate : candidates) {
        try {
            auto best = candidate.second.run();
            ranked = !problem;
            return best;
        } catch (const NotCovered& reason) { if (!problem) { problem = reason; } }
    }
    throw *problem;
}
} // namespace

Plan& make_plan(const Network& net, bool reuseWeight, Plan& temporary, std::shared_ptr<PlanCache>* cache) {
    const Catalogue catalogue(net);
    static thread_local std::optional<DivisionChoice> last;
    std::optional<DivisionKey> key;
    if (reuseWeight && net.tunnels.empty()) { key.emplace(catalogue); }

    // Remove the old entry before updating it, including on an exception. A
    // singular point must never leave a half-solved plan for the next call.
    std::shared_ptr<PlanCache> next;
    if (cache && key) {
        next = std::move(*cache);
        if (next && next->key == *key) {
            try {
                auto& plan = renew(*next, catalogue);
                *cache = next;
                return plan;
            } catch (const NotCovered&) { last.reset(); }
        } else {
            next = std::make_shared<PlanCache>(*key);
            next->bind(catalogue);
        }
    }
    std::optional<Assembly> chosen;
    if (key && last && last->key == *key) {
        try { chosen = Planner(catalogue, last->weight).run(); }
        catch (const NotCovered&) { last.reset(); }
    }
    if (!chosen) {
        bool ranked = false;
        chosen = cheapest(catalogue, ranked);
        // A lower-ranked fallback could change with numerical parameters.
        if (key && ranked) { last = DivisionChoice{std::move(*key), chosen->plan.weight}; }
        if (!ranked) { next.reset(); }
    }
    if (!next) { temporary = std::move(chosen->plan); return temporary; }
    next->assembly = std::move(*chosen);
    *cache = next;
    return next->assembly.plan;
}

void keep_currents(Plan& plan, int group) {
    auto& g = plan.groups[group];
    g.keep = true;
    g.layout = &layout_of(plan, g.key());
}

} // namespace josaic::engine::domains
