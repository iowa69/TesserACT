// fn(i) for i in [0, n), on `threads` threads: for the parts of the second layer. What fn writes must depend on i alone.
// What one of them throws (a sample larger than the memory) reaches the caller as if there were one thread; a thread that the machine
// does not grant is done without.
#pragma once

#include <atomic>
#include <cstddef>
#include <exception>
#include <mutex>
#include <system_error>
#include <thread>
#include <vector>

namespace ts {
namespace secondlayer {

template <class Fn>
void parallel(size_t n, int threads, Fn fn) {
    std::atomic<size_t> next{0};
    std::mutex m;
    std::exception_ptr failed;
    auto stop = [&] {   // from a catch block
        const std::lock_guard<std::mutex> l(m);
        if (!failed) failed = std::current_exception();
        next = n;
    };
    auto work = [&] {
        try {
            for (size_t i; (i = next.fetch_add(1)) < n;) fn(i);
        } catch (...) {
            stop();
        }
    };
    std::vector<std::thread> pool;
    for (int t = 1; t < threads && static_cast<size_t>(t) < n; ++t) {
        try {
            pool.emplace_back(work);
        } catch (const std::system_error&) {
            break;
        } catch (...) {   // no memory to start one: the threads that run are joined first
            stop();
            break;
        }
    }
    work();
    for (auto& t : pool) t.join();
    if (failed) std::rethrow_exception(failed);
}

}  // namespace secondlayer
}  // namespace ts
