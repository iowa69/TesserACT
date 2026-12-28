// A read file unpacked by a thread of its own, some records ahead of whoever takes them: the two files of a library are read at the same
// time, and beside the work on their reads. next() and failed() answer as File itself does when it is asked record by record.
//
// File: open(), failed(), next(seq, qual). Without a thread (the machine grants none) the records are read when they are asked for.
#pragma once

#include <condition_variable>
#include <cstddef>
#include <exception>
#include <memory>
#include <mutex>
#include <string>
#include <system_error>
#include <thread>
#include <vector>

namespace ts {

template <class File>
class ReadAhead {
public:
    explicit ReadAhead(const std::string& path) : file_(new File(path)), open_(file_->open()) {
        if (!open_) return;
        try {
            thread_ = std::thread([this] {
                for (size_t i = 0;; i = (i + 1) % kBlocks) {
                    {
                        std::unique_lock<std::mutex> l(m_);
                        turn_.wait(l, [&] { return stop_ || !block_[i].full; });
                        if (stop_) return;
                    }
                    fill(block_[i]);
                    const bool last = block_[i].last;         // the reader of the block may write to it from here on
                    { std::lock_guard<std::mutex> l(m_); block_[i].full = true; }
                    turn_.notify_all();
                    if (last) return;
                }
            });
        } catch (const std::system_error&) {}
    }
    ~ReadAhead() {
        { std::lock_guard<std::mutex> l(m_); stop_ = true; }
        turn_.notify_all();
        if (thread_.joinable()) thread_.join();
    }
    ReadAhead(const ReadAhead&) = delete;
    ReadAhead& operator=(const ReadAhead&) = delete;

    bool open() const { return open_; }
    bool failed() const { return failed_; }
    bool next(std::string& seq, std::string& qual) {
        if (!open_) return false;
        for (;;) {
            Block& b = block_[now_];
            if (!held_) {
                if (thread_.joinable()) {
                    std::unique_lock<std::mutex> l(m_);
                    turn_.wait(l, [&] { return b.full; });
                } else fill(b);
                held_ = true;
                at_ = 0;
            }
            if (at_ < b.n) {
                seq.swap(b.record[at_].seq);
                qual.swap(b.record[at_].qual);
                failed_ = b.record[at_++].failed;
                return true;
            }
            if (b.last) {
                if (b.error) std::rethrow_exception(b.error);
                failed_ = b.failed;
                return false;
            }
            { std::lock_guard<std::mutex> l(m_); b.full = false; }
            turn_.notify_all();
            held_ = false;
            now_ = (now_ + 1) % kBlocks;
        }
    }

private:
    static constexpr size_t kBlocks = 4, kRecords = 1024;
    struct Record { std::string seq, qual; bool failed = false; };      // failed: what the file said behind it
    struct Block { std::vector<Record> record; size_t n = 0; bool full = false, last = false, failed = false; std::exception_ptr error; };
    void fill(Block& b) {
        b.n = 0;
        try {
            b.record.resize(kRecords);
            for (; b.n < kRecords; ++b.n) {
                Record& r = b.record[b.n];
                if (!file_->next(r.seq, r.qual)) { b.last = true; break; }
                r.failed = file_->failed();
            }
        } catch (...) {
            b.last = true;
            b.error = std::current_exception();
        }
        b.failed = file_->failed();
    }
    std::unique_ptr<File> file_;
    const bool open_;
    Block block_[kBlocks];
    std::mutex m_;
    std::condition_variable turn_;
    std::thread thread_;
    bool stop_ = false, held_ = false, failed_ = false;
    size_t now_ = 0, at_ = 0;                                 // of whoever takes the records
};

}  // namespace ts
