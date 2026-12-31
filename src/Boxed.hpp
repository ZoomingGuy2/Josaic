// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_BOXED_HPP
#define JOSAIC_BOXED_HPP

#include <memory>
#include <utility>

namespace josaic::engine {

// An optional value on the heap, which takes only a pointer where most devices have none. Copies are deep.
template <class T> class Boxed {
    std::unique_ptr<T> value_;

  public:
    Boxed() = default;
    Boxed(T value) // NOLINT(google-explicit-constructor): stands for the value
        : value_(std::make_unique<T>(std::move(value))) {}
    Boxed(const Boxed& other) : value_(other.value_ ? std::make_unique<T>(*other.value_) : nullptr) {}
    Boxed(Boxed&&) noexcept = default;
    Boxed& operator=(Boxed other) noexcept {
        value_ = std::move(other.value_);
        return *this;
    }
    ~Boxed() = default;

    explicit operator bool() const { return value_ != nullptr; }
    T*       get() { return value_.get(); }
    T&       operator*() { return *value_; }
    const T& operator*() const { return *value_; }
    T*       operator->() { return value_.get(); }
    const T* operator->() const { return value_.get(); }
};

} // namespace josaic::engine

#endif // JOSAIC_BOXED_HPP
