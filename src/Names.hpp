// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_NAMES_HPP
#define JOSAIC_NAMES_HPP

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace josaic::engine {

// Names, each of them once, numbered in the order in which they came. A circuit has tens of thousands of them, so their
// letters stand one after the other in a few large blocks, and a flat table leads to them.
class Names {
    static constexpr size_t blockSize = size_t(1) << 16;
    struct Slot { uint32_t hash = 0, place = 0; }; // place: the number plus one, 0: empty
    std::vector<Slot>                                 slots_;
    std::vector<std::string_view>                     names_;
    std::vector<std::shared_ptr<char[]>>              blocks_; // never change once written, so copies can share them
    char*                                             free_ = nullptr;
    size_t                                            left_ = 0;

    static uint32_t hash_of(std::string_view name) {
        uint64_t    h = name.size() * 0x9E3779B97F4A7C15ull;
        const char* p = name.data();
        size_t      n = name.size();
        const auto  mix = [&h](uint64_t word) { h = (h ^ word) * 0xD6E8FEB86659FD93ull; h ^= h >> 32; };
        for (; n >= 8; p += 8, n -= 8) { uint64_t word = 0; std::memcpy(&word, p, 8); mix(word); }
        if (n) { uint64_t word = 0; std::memcpy(&word, p, n); mix(word); }
        return static_cast<uint32_t>(h * 0xD6E8FEB86659FD93ull >> 32);
    }
    // The slot with this name, or the empty one where it belongs.
    size_t slot_of(std::string_view name, uint32_t hash) const {
        const size_t mask = slots_.size() - 1;
        for (size_t k = hash & mask;; k = (k + 1) & mask) {
            const auto& slot = slots_[k];
            if (!slot.place || (slot.hash == hash && names_[slot.place - 1] == name)) { return k; }
        }
    }
    void spread_over(size_t slots) {
        const auto old = std::exchange(slots_, std::vector<Slot>(slots));
        for (const auto& slot : old) {
            size_t k = slot.hash & (slots - 1);
            while (slot.place && slots_[k].place) { k = (k + 1) & (slots - 1); }
            if (slot.place) { slots_[k] = slot; }
        }
    }
    std::string_view keep(std::string_view name) {
        if (name.size() > left_) {
            left_ = name.size() > blockSize ? name.size() : blockSize;
            blocks_.emplace_back(new char[left_]);
            free_ = blocks_.back().get();
        }
        char* const at = free_;
        std::memcpy(at, name.data(), name.size());
        free_ += name.size();
        left_ -= name.size();
        return {at, name.size()};
    }

  public:
    Names() = default;
    Names(Names&&) noexcept = default;
    Names& operator=(Names&&) noexcept = default;
    ~Names() = default;
    // A copy starts a block of its own.
    Names(const Names& other) : slots_(other.slots_), names_(other.names_), blocks_(other.blocks_) {}
    Names& operator=(const Names& other) { return *this = Names(other); }

    size_t                               size() const { return names_.size(); }
    const std::vector<std::string_view>& all() const { return names_; }
    void reserve(size_t count) {
        names_.reserve(count);
        size_t slots = 16;
        while (slots < 2 * count) { slots *= 2; }
        if (slots > slots_.size()) { spread_over(slots); }
    }
    // The number of a name, and whether it is new.
    std::pair<int64_t, bool> add(std::string_view name) {
        if (slots_.size() < 2 * (names_.size() + 1)) { reserve(names_.size() + 8); }
        const auto hash = hash_of(name);
        auto&      slot = slots_[slot_of(name, hash)];
        const bool fresh = !slot.place;
        if (fresh) {
            names_.push_back(keep(name));
            slot = {hash, static_cast<uint32_t>(names_.size())};
        }
        return {static_cast<int64_t>(slot.place) - 1, fresh};
    }
    std::optional<int64_t> find(std::string_view name) const {
        if (names_.empty()) { return std::nullopt; }
        const auto& slot = slots_[slot_of(name, hash_of(name))];
        return slot.place ? std::optional<int64_t>(static_cast<int64_t>(slot.place) - 1) : std::nullopt;
    }
    bool    contains(std::string_view name) const { return find(name).has_value(); }
    int64_t at(std::string_view name) const {
        const auto number = find(name);
        if (!number) { throw std::out_of_range("unknown name"); }
        return *number;
    }
};

} // namespace josaic::engine

#endif // JOSAIC_NAMES_HPP
