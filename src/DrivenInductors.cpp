// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "DrivenInductors.hpp"
#include "Matrix.hpp"
#include <algorithm>
#include <numeric>
#include <unordered_map>

using namespace josaic::engine;

// Node zero in a SPICE deck is represented here by the extra graph vertex n.
class DrivenInductors::Builder {
  public:
    Builder(DrivenInductors& result, const Matrix& matrix, const std::vector<size_t>& retained)
        : result_(result), matrix_(matrix), n_(static_cast<int64_t>(matrix.nm.size())), graph_(n_ + 1), blocked_(n_ + 1, false),
          visited_(n_, false), removed_(matrix.branchIndex, false), requested_(matrix.branchIndex, false) {
        for (auto index : retained) { requested_.at(index) = true; }
    }

    bool run() {
        block_nodes();
        connect();
        for (int64_t start = 0; start < n_; ++start) {
            if (visited_[start] || graph_[start].empty()) { continue; }
            const auto group = connected(start);
            if (is_tree(group)) { eliminate(group); }
        }
        // Avoid a zero-dimensional KLU system; the full solver handles pure I/L decks.
        if (std::find(removed_.begin(), removed_.end(), false) == removed_.end()) { return false; }
        auto& nodes = result_.nodes_;
        for (size_t k = nodes.size(); k-- > 0;) {
            if (nodes[k].reconstruct && nodes[k].parent >= 0) { nodes[nodes[k].parent].reconstruct = true; }
        }
        return !nodes.empty() && write_matrix();
    }

  private:
    struct Edge { int64_t other, device; };
    DrivenInductors&               result_;
    const Matrix&                  matrix_;
    int64_t                        n_;
    std::vector<std::vector<Edge>> graph_;
    std::vector<bool>              blocked_, visited_, removed_, requested_;

    // Nodes with anything but inductors and current sources.
    void block_nodes() {
        for (const auto& variant : matrix_.components.devices) {
            std::visit([&](const auto& device) {
                using T = std::decay_t<decltype(device)>;
                if constexpr (!std::is_same_v<T, Inductor>) {
                    for (auto column : device.stamp.columns) {
                        if (column >= 0 && column < n_) { blocked_[column] = true; }
                    }
                    if constexpr (std::is_same_v<T, JJ>) {
                        if (device.gate) { blocked_[*device.gate] = true; }
                    }
                }
            }, variant);
        }
    }
    void connect() {
        for (auto index : matrix_.components.of<Inductor>()) {
            const auto& device = matrix_.components.get<Inductor>(index);
            const auto p = device.port.positive.value_or(n_), q = device.port.negative.value_or(n_);
            graph_[p].push_back({q, index});
            graph_[q].push_back({p, index});
            if (device.alpha != 0) { blocked_[p] = blocked_[q] = true; }
        }
    }
    std::vector<int64_t> connected(int64_t start) {
        std::vector<int64_t> group, pending{start};
        while (!pending.empty()) {
            const auto node = pending.back();
            pending.pop_back();
            if (node == n_ || visited_[node]) { continue; }
            visited_[node] = true;
            group.push_back(node);
            for (const auto& edge : graph_[node]) { pending.push_back(edge.other); }
        }
        return group;
    }
    // One ground edge and N-1 internal edges: unique currents from KCL.
    // Multiple ground connections or cycles are deliberately left in KLU.
    bool is_tree(const std::vector<int64_t>& group) const {
        size_t edgeEnds = 0, grounds = 0;
        for (auto node : group) {
            if (blocked_[node]) { return false; }
            for (const auto& edge : graph_[node]) { ++(edge.other == n_ ? grounds : edgeEnds); }
        }
        return grounds == 1 && edgeEnds / 2 + grounds == group.size();
    }
    void eliminate(const std::vector<int64_t>& group) {
        struct Pending { int64_t node, device, parent, previous; };
        std::vector<Pending> order;
        for (auto node : group) {
            for (const auto& edge : graph_[node]) {
                if (edge.other == n_) { order.push_back({node, edge.device, -1, n_}); }
            }
        }
        for (size_t k = 0; k < order.size(); ++k) {
            const auto current = order[k];
            const auto position = static_cast<int64_t>(result_.nodes_.size());
            add(current.node, matrix_.components.get<Inductor>(current.device), current.parent);
            for (const auto& edge : graph_[current.node]) {
                if (edge.other != current.previous && edge.other != n_) {
                    order.push_back({edge.other, edge.device, position, current.node});
                }
            }
        }
    }
    void add(int64_t node, const Inductor& inductor, int64_t parent) {
        const auto branch = inductor.current;
        auto& terms = result_.terms_;
        Node added{node, branch, parent, inductor.port.positive == int_o(node) ? 1.0 : -1.0, terms.size(), 0, requested_[node]};
        for (auto j = matrix_.rp[branch]; j < matrix_.rp[branch + 1]; ++j) {
            if (matrix_.ci[j] >= n_) { terms.push_back({matrix_.ci[j], matrix_.nz[j]}); }
        }
        added.end = terms.size();
        result_.nodes_.push_back(added);
        removed_[node] = removed_[branch] = true;
    }
    bool write_matrix() {
        std::vector<int64_t> map(matrix_.branchIndex, -1);
        for (int64_t i = 0; i < matrix_.branchIndex; ++i) {
            if (!removed_[i]) { map[i] = result_.retained_.size(); result_.retained_.push_back(i); }
        }
        result_.rp.push_back(0);
        for (size_t row = 0; row < result_.retained_.size(); ++row) {
            const auto original = result_.retained_[row];
            for (auto k = matrix_.rp[original]; k < matrix_.rp[original + 1]; ++k) {
                const auto column = matrix_.ci[k];
                // All remaining dependencies on eliminated variables must be
                // known branch currents, never a removed node potential.
                if (removed_[column] && column < n_) { return false; }
                if (removed_[column]) { result_.injections_.push_back({row, column, matrix_.nz[k]}); continue; }
                result_.ci.push_back(map[column]);
                result_.nz.push_back(matrix_.nz[k]);
                result_.originalNz_.push_back(k);
            }
            result_.rp.push_back(result_.nz.size());
        }
        return true;
    }
};

void DrivenInductors::build(const Matrix& matrix, const std::vector<size_t>& retained, bool enabled) {
    *this = DrivenInductors{};
    if (!enabled || matrix.components.of<Inductor>().empty()) { return; }
    if (!Builder(*this, matrix, retained).run()) { *this = DrivenInductors{}; return; }
    subtree_.resize(nodes_.size());
    rhs.resize(retained_.size());
}

void DrivenInductors::refresh(const Matrix& matrix) {
    for (size_t i = 0; i < nz.size(); ++i) { nz[i] = matrix.nz[originalNz_[i]]; }
}

void DrivenInductors::project(const std::vector<double>& b, std::vector<double>& full) {
    for (size_t k = 0; k < nodes_.size(); ++k) { subtree_[k] = b[nodes_[k].node]; }
    for (size_t k = nodes_.size(); k-- > 0;) {
        const auto& node = nodes_[k];
        full[node.branch] = node.sign * subtree_[k];
        if (node.parent >= 0) { subtree_[node.parent] += subtree_[k]; }
    }
    for (size_t row = 0; row < retained_.size(); ++row) { rhs[row] = b[retained_[row]]; }
    for (const auto& term : injections_) { rhs[term.row] -= term.value * full[term.column]; }
}

void DrivenInductors::expand(const std::vector<double>& b, std::vector<double>& full) const {
    for (size_t row = 0; row < retained_.size(); ++row) { full[retained_[row]] = rhs[row]; }
    // Original inductor rows retain self/mutual flux and voltage history terms.
    // Reconstruct only observed potentials and their ancestors. Other removed
    // potentials cannot feed any remaining device or equation by construction.
    for (const auto& node : nodes_) {
        if (!node.reconstruct) { continue; }
        double difference = b[node.branch];
        for (auto k = node.begin; k < node.end; ++k) { difference -= terms_[k].value * full[terms_[k].column]; }
        full[node.node] = (node.parent >= 0 ? full[nodes_[node.parent].node] : 0.0) + node.sign * difference;
    }
}
