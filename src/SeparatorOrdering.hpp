// SPDX-License-Identifier: MIT
#ifndef JOSAIC_SEPARATOR_ORDERING_HPP
#define JOSAIC_SEPARATOR_ORDERING_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace josaic::engine::detail {

// A breadth-first layer separates earlier layers from later ones. For a
// long, thin graph, postpone narrow layers to the end of each subproblem.
// The interiors then eliminate independently, exposing wider LDL sweeps.
class SeparatorOrdering {
    const std::vector<int64_t> &offsets_, &columns_;
    size_t                      n_, nextGroup_ = 0, separators_ = 0;
    std::vector<size_t>         queue_, depth_, width_, group_; // depth_: the layer of a row, n_ for rows without one

    // Gives everything connected to the root its distance from it.
    void visit(size_t root) {
        queue_.assign(1, root);
        depth_[root] = 0;
        for (size_t next = 0; next < queue_.size(); ++next) {
            const auto row = queue_[next];
            for (auto k = offsets_[row]; k < offsets_[row + 1]; ++k) {
                const size_t neighbor = columns_[k];
                if (depth_[neighbor] != n_) { continue; }
                depth_[neighbor] = depth_[row] + 1;
                queue_.push_back(neighbor);
            }
        }
    }
    void layers_from(size_t root) {
        depth_.assign(n_, n_);
        visit(root);
    }
    // The narrow layer closest to the middle, or the end if there is none.
    size_t find_cut(size_t begin, size_t end) const {
        const size_t length = end - begin, middle = begin + length / 2;
        size_t cut = end, best = length;
        if (length < 32) { return end; }
        for (size_t level = begin + length / 4; level < end - length / 4; ++level) {
            const size_t distance = level < middle ? middle - level : level - middle;
            if (width_[level] <= 4 && distance < best) { cut = level; best = distance; }
        }
        return cut;
    }
    void order_layers(size_t begin, size_t end) {
        const size_t cut = find_cut(begin, end);
        if (cut == end) { std::fill(group_.begin() + begin, group_.begin() + end, nextGroup_++); return; }
        order_layers(begin, cut);
        order_layers(cut + 1, end);
        group_[cut] = nextGroup_++;
        ++separators_;
    }

  public:
    SeparatorOrdering(const std::vector<int64_t>& offsets, const std::vector<int64_t>& columns)
        : offsets_(offsets), columns_(columns), n_(offsets.size() - 1), depth_(n_, n_) {}

    bool run(std::vector<int64_t>& order) {
        size_t largestRoot = 0, largestSize = 0;
        for (size_t start = 0; start < n_; ++start) {
            if (depth_[start] != n_) { continue; }
            visit(start);
            if (queue_.size() > largestSize) { largestSize = queue_.size(); largestRoot = start; }
        }
        // A dominant connected component can use the separator ordering; small
        // independent components are left in their incoming AMD order behind it.
        if (largestSize * 4 < n_ * 3) { return false; }
        layers_from(largestRoot);
        layers_from(queue_.back());
        const size_t layers = depth_[queue_.back()] + 1;
        if (layers < 64 || largestSize > 8 * layers) { return false; }

        width_.assign(layers, 0);
        group_.assign(layers, 0);
        for (const auto depth : depth_) { if (depth < n_) { ++width_[depth]; } }
        order_layers(0, layers);
        if (separators_ < 7) { return false; }
        // Keep the fill-reducing AMD order within each interior and separator.
        const auto group = [&](int64_t row) { return depth_[row] < n_ ? group_[depth_[row]] : nextGroup_; };
        std::stable_sort(order.begin(), order.end(), [&](auto a, auto b) { return group(a) < group(b); });
        return true;
    }
};

inline bool order_by_separators(const std::vector<int64_t>& offsets, const std::vector<int64_t>& columns, std::vector<int64_t>& order) {
    return order.size() >= 512 && SeparatorOrdering(offsets, columns).run(order);
}

} // namespace josaic::engine::detail

#endif
