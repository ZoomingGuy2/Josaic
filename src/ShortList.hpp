// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_SHORTLIST_HPP
#define JOSAIC_SHORTLIST_HPP

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <type_traits>

namespace josaic::engine {

// A list of numbers that needs memory of its own only if it has more than `Usual` of them.
template <class T, size_t Usual> class ShortList {
    static_assert(std::is_arithmetic_v<T>);
    std::unique_ptr<T[]>  more_;
    std::array<T, Usual>  own_{};
    uint32_t              size_ = 0, room_ = Usual;

  public:
    ShortList() = default;
    ~ShortList() = default;
    ShortList(const ShortList& other) : more_(other.more_ ? std::make_unique<T[]>(other.room_) : nullptr), own_(other.own_), size_(other.size_), room_(other.room_) {
        if (more_) { std::copy(other.begin(), other.end(), more_.get()); }
    }
    ShortList(ShortList&& other) noexcept = default; // what is left of the other one can only be destroyed or assigned to
    ShortList& operator=(ShortList other) noexcept {
        more_ = std::move(other.more_);
        own_  = other.own_;
        size_ = other.size_;
        room_ = other.room_;
        return *this;
    }

    T*       begin() { return more_ ? more_.get() : own_.data(); }
    T*       end() { return begin() + size_; }
    const T* begin() const { return more_ ? more_.get() : own_.data(); }
    const T* end() const { return begin() + size_; }
    size_t   size() const { return size_; }
    bool     empty() const { return size_ == 0; }
    T&       operator[](size_t k) { return begin()[k]; }
    const T& operator[](size_t k) const { return begin()[k]; }
    T&       back() { return begin()[size_ - 1]; }
    const T& back() const { return begin()[size_ - 1]; }
    void     push_back(T value) {
        if (size_ == room_) {
            auto larger = std::make_unique<T[]>(size_t(2) * room_);
            std::copy(begin(), end(), larger.get());
            more_ = std::move(larger);
            room_ *= 2;
        }
        begin()[size_++] = value;
    }
};

} // namespace josaic::engine

#endif // JOSAIC_SHORTLIST_HPP
