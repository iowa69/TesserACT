// Worker threads, with the calls of a std::vector<std::thread>, for a machine that runs short:
// - a thread that is not granted (process limit, no memory for its stack) is done without: the calling thread does its work at once;
// - what a worker throws (no memory) reaches the caller from join(), when all of them have ended, instead of ending the program;
// - the destructor joins.
// Workers that wait for each other are started with start(), which says whether there is a thread for them.
#pragma once

#include <cstddef>
#include <exception>
#include <functional>
#include <mutex>
#include <new>
#include <system_error>
#include <thread>
#include <tuple>
#include <vector>

namespace ts {

class WorkerPool {
public:
    WorkerPool() = default;
    WorkerPool(const WorkerPool&) = delete;
    WorkerPool& operator=(const WorkerPool&) = delete;
    ~WorkerPool() { wait(); }

    void reserve(std::size_t n) { threads_.reserve(n); }
    bool empty() const { return threads_.empty(); }

    template <class F, class... A>
    void emplace_back(const F& f, const A&... a) {
        if (!start(f, a...)) keep([&] { F own(f); std::invoke(own, a...); });
    }

    template <class F, class... A>
    bool start(const F& f, const A&... a) {
        try {
            threads_.emplace_back([this, own = F(f), args = std::make_tuple(a...)]() mutable { keep([&] { std::apply(own, args); }); });
            return true;
        } catch (const std::system_error&) {
            return false;
        } catch (const std::bad_alloc&) {
            return false;
        }
    }

    void wait() noexcept {
        for (std::thread& t : threads_) t.join();
        threads_.clear();
    }
    void join() {
        wait();
        if (failed_) std::rethrow_exception(failed_);
    }

    // "for (auto& t : pool) t.join();" joins all of them in one step: nothing is thrown past a running worker.
    WorkerPool* begin() { return this; }
    WorkerPool* end() { return this + 1; }

private:
    template <class Fn>
    void keep(Fn fn) {
        try {
            fn();
        } catch (...) {
            const std::lock_guard<std::mutex> l(m_);
            if (!failed_) failed_ = std::current_exception();
        }
    }

    std::vector<std::thread> threads_;
    std::mutex m_;
    std::exception_ptr failed_;
};

}  // namespace ts
