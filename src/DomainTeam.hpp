// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_DOMAIN_TEAM_HPP
#define JOSAIC_DOMAIN_TEAM_HPP

// Threads that share the work of every single step of one simulation. A step takes a few microseconds, so between two
// pieces of work they do not go to sleep but watch a counter. Handing work over and collecting it again then costs 0.2
// to 0.4 microseconds. Only when a wait gets long do they offer their processor to other programs.
//
// The team knows nothing about the simulation, and the simulation never depends on how the work was divided.

#include "DomainPacket.hpp"

#ifdef JOSAIC_DOMAIN_ENGINE
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <exception>
#include <memory>
#include <mutex>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

namespace josaic::engine::domains {

inline void relax() {
#ifdef JOSAIC_PACKET_AVX2
    _mm_pause();
#elif defined(__GNUC__) || defined(__clang__)
    __asm__ volatile("isb");
#endif
}

class Team {
    // How far a lane has come: it has done everything before its n-th arrival. Every lane arrives equally often.
    struct alignas(128) Post { std::atomic<uint64_t> reached{0}; uint64_t count = 0; int note = 0; };
    struct alignas(128) Order { std::atomic<uint64_t> number{0}; uint64_t base = 0; void (*call)(void*, int) = nullptr; void* what = nullptr; int lanes = 1, meetings = 0; uint64_t given = 0; };
    // How often to look before offering the processor to other programs: some tenths of a millisecond.
    static constexpr int patience = 20000;
    Order order;
    std::unique_ptr<Post[]> posts;
    std::vector<std::thread> threads;
    int lanes = 1;                                // threads at work, with the one that gives the orders; the others sleep
    std::mutex mutex;
    std::condition_variable wake;
    uint64_t joinAt = 0;                          // from which order on those take part that are woken
    int wanted = 1;
    bool stop = false;
    std::exception_ptr failure;                   // the first one in the order at hand

    static void wait(const std::atomic<uint64_t>& a, uint64_t value) {
        for (int k = 0; a.load(std::memory_order_acquire) < value;) { if (k < patience) { ++k; relax(); } else { std::this_thread::yield(); } }
    }
    void serve(int lane) {
        const FlushToZero guard;                  // a setting of each thread; without it results would differ
        uint64_t seen = 0;
        for (bool asleep = true;;) {
            if (asleep) {
                std::unique_lock<std::mutex> lock(mutex);
                wake.wait(lock, [&] { return stop || lane < wanted; });
                if (stop) { return; }
                seen = joinAt - 1;
                asleep = false;
            }
            wait(order.number, ++seen);
            // Nothing in the order changes before everybody who takes part in it has arrived.
            posts[lane].count = order.base;
            posts[lane].note = 0;
            if (order.call) { attempt(lane, [&] { order.call(order.what, lane); }); } else { asleep = lane >= order.lanes; }
            arrive(lane);
        }
    }
    // An error is reported to the caller once all lanes are done. Nobody waits for a lane that failed: it counts as
    // having been to all meetings.
    template <class Work> void attempt(int lane, const Work& work) {
        try { work(); } catch (...) {
            const std::lock_guard<std::mutex> lock(mutex);
            if (!failure) { failure = std::current_exception(); }
            Post& p = posts[lane];
            p.count = order.base + order.meetings;
            p.reached.store(p.count, std::memory_order_release);
        }
    }
    void give(void (*call)(void*, int), void* what, int count, int meetings) {
        order.base = posts[0].count;
        order.call = call;
        order.what = what;
        order.lanes = count;
        order.meetings = meetings;
        posts[0].note = 0;
        order.number.store(++order.given, std::memory_order_release);
    }
    void collect() { ++posts[0].count; await_all(0); }

  public:
    // With fewer threads if the system does not allow that many.
    explicit Team(int size) : posts(new Post[size]) {
        threads.reserve(size - 1);
        try { for (int k = 1; k < size; ++k) { threads.emplace_back([this, k] { serve(k); }); } } catch (...) {}
    }
    ~Team() {
        use(1);
        { const std::lock_guard<std::mutex> lock(mutex); stop = true; }
        wake.notify_all();
        for (auto& t : threads) { t.join(); }
    }
    Team(const Team&) = delete;
    Team& operator=(const Team&) = delete;

    int size() const { return static_cast<int>(threads.size()) + 1; }
    int at_work() const { return lanes; }
    // How many threads take part from now on.
    void use(int count) {
        if (count == lanes) { return; }
        {
            const std::lock_guard<std::mutex> lock(mutex);
            wanted = count;
            joinAt = order.given + 1;
        }
        // Everybody who takes part before or after the change is there when it happens.
        if (count > lanes) { wake.notify_all(); lanes = count; }
        give(nullptr, nullptr, count, 0);
        collect();
        lanes = count;
    }

    // work(lane) in every lane at once, lane 0 being the caller. Returns when all of them are done.
    // meetings: how often each lane calls arrive() in between.
    template <class Work> void together(Work&& work, int meetings = 0) {
        if (lanes == 1) { posts[0].note = 0; work(0); return; }
        give([](void* w, int lane) { (*static_cast<std::remove_reference_t<Work>*>(w))(lane); }, &work, lanes, meetings);
        attempt(0, [&] { work(0); });
        collect();
        if (failure) { std::rethrow_exception(std::exchange(failure, nullptr)); }
    }
    // Within a piece of work: this lane has finished a part, and wait until all lanes have finished it.
    void arrive(int lane) { Post& p = posts[lane]; ++p.count; p.reached.store(p.count, std::memory_order_release); }
    void await_all(int lane) const { for (int k = 0; k < lanes; ++k) { if (k != lane) { wait(posts[k].reached, posts[lane].count); } } }
    // A few bits that a lane hands to the caller.
    void note(int lane, int bits) { posts[lane].note |= bits; }
    int notes() const { int all = 0; for (int k = 0; k < lanes; ++k) { all |= posts[k].note; } return all; }
};

} // namespace josaic::engine::domains
#endif // JOSAIC_DOMAIN_ENGINE
#endif // JOSAIC_DOMAIN_TEAM_HPP
