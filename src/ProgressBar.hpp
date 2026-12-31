// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_PROGRESSBAR_HPP
#define JOSAIC_PROGRESSBAR_HPP

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstddef>
#include <iostream>
#include <mutex>
#include <string>
#include <thread>
#include <utility>

namespace josaic::engine {

// A bar on the terminal, drawn by a thread of its own, so that the work itself only stores a number.
class ProgressBar {
    static constexpr size_t width = 30;
    std::string             status_;
    double                  total_;
    std::atomic<double>     value_{0};
    bool                    finished_ = false;
    std::mutex              mutex_;
    std::condition_variable wake_;
    std::thread             thread_;

    void draw(double percent) const {
        const auto   whole     = static_cast<size_t>(std::min(percent, 100.0));
        const size_t completed = std::min(width, whole * width / 100 + 1);
        std::cout << "\r[" << std::string(completed, 'O') << std::string(width - completed, ' ') << "] " << whole << "% " << status_
                  << std::flush;
    }
    void watch() {
        std::unique_lock<std::mutex> lock(mutex_);
        for (double drawn = 0; !finished_; wake_.wait_for(lock, std::chrono::milliseconds(20), [this] { return finished_; })) {
            const double percent = value_ / total_ * 100;
            if (percent > drawn) { draw(drawn = percent); }
        }
        draw(100);
    }
    void stop() {
        {
            const std::lock_guard<std::mutex> lock(mutex_);
            finished_ = true;
        }
        wake_.notify_all();
        if (thread_.joinable()) { thread_.join(); }
    }

  public:
    ProgressBar(bool shown, std::string status, size_t total) : status_(std::move(status)), total_(static_cast<double>(total)) {
        if (shown) { thread_ = std::thread(&ProgressBar::watch, this); }
    }
    ProgressBar(const ProgressBar&)            = delete;
    ProgressBar& operator=(const ProgressBar&) = delete;
    ~ProgressBar() { stop(); }

    void update(double value) { value_.store(value, std::memory_order_relaxed); }
    void complete(const char* end = "\n") {
        if (!thread_.joinable()) { return; }
        stop();
        std::cout << end;
    }
};

} // namespace josaic::engine

#endif // JOSAIC_PROGRESSBAR_HPP
