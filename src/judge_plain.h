// The judge of one genome (TESSERACT_LEAN = 0), word for word as it was when it was measured on many isolates: commit 1b3b65a, base_certainty.cpp. The one for
// --meta, leanJudge(), says the same of every letter and needs a fraction of the memory: what one of them learns or decides otherwise from now on, the other has
// to do too. tests/test_two_judges.cpp asks both about the same random samples and compares every field.
// Only what the types ask for is new: `guessed` is a list of today's rows, and the three numbers for which a row of the list has no room any more stand here.
// A part of base_certainty.cpp, inside its unnamed namespace: it uses the reading, the index and the learning that both judges share.
#pragma once

namespace plain {

struct Site : certainty::Site {
    double bestWrong = 1;                    // TESSERACT_BEST_LETTER, of an uncertain letter: the probability that `best` is wrong
    double misread = 1, bestMisread = 1;     // ... that `written`, or `best`, is no real letter of any copy (few molecules only)
};

// Calls, each with the number of its column, as they come: in blocks, so that nothing is copied when they get more.
class Calls {
public:
    struct Call { uint32_t column; Observation o; };
    void add(size_t column, const Observation& o) {
        if (blocks_.empty() || blocks_.back().size() == kBlock) { blocks_.emplace_back(); blocks_.back().reserve(kBlock); }
        blocks_.back().push_back({static_cast<uint32_t>(column), o});
    }
    template <class Fn> void each(const Fn& fn) const { for (const auto& b : blocks_) for (const Call& c : b) fn(c); }
    template <class Fn> void giveUp(const Fn& fn) {      // the same, and a block is freed when all threads are through with it
        for (auto& b : blocks_) { for (const Call& c : b) fn(c); std::vector<Call>().swap(b); }
        blocks_.clear();
    }
private:
    static constexpr size_t kBlock = 1u << 17;             // 1.5 MB, which go back to the system at once (util::keepLittleFreed)
    std::vector<std::vector<Call>> blocks_;
};

// The calls of all threads by column, from column `first` on: those of column first + i are calls[begin[i]] .. calls[begin[i + 1]].
struct ByColumn {
    std::vector<uint32_t> begin;
    ZeroedArray<Observation> calls;                       // the calls come in no order: all of it is soon in use, while the parts still hold most of theirs
    ByColumn(size_t first, size_t columns, std::vector<Calls*> parts, int threads) : begin(columns + 2, 0) {     // counted two columns ahead: placing the calls turns the counts into the beginnings
        secondlayer::parallel(parts.size(), threads, [&](size_t t) { parts[t]->each([&](const Calls::Call& x) { __atomic_fetch_add(&begin[x.column - first + 2], 1u, __ATOMIC_RELAXED); }); });
        for (size_t i = 1; i < begin.size(); ++i) begin[i] += begin[i - 1];
        calls = ZeroedArray<Observation>(begin.back());
        secondlayer::parallel(parts.size(), threads, [&](size_t t) { parts[t]->giveUp([&](const Calls::Call& x) { calls[__atomic_fetch_add(&begin[x.column - first + 1], 1u, __ATOMIC_RELAXED)] = x.o; }); });
    }
};

Stats judgeRecords(const std::vector<std::string>& records, const std::vector<Library>& libraries, int threads, int mode, std::vector<Site>& sites,
                   std::vector<std::vector<float>>* wrongOut, const Placer* placer, std::vector<Site>* better, const std::vector<certainty::Site>* guessed, bool learnOnly = false, Placed* before = nullptr, bool tellAll = false,
                   bool secondLook = false, const std::vector<Stretch>* stretches = nullptr, std::vector<Witness>* seen = nullptr) {
    Stats st;
    const bool thinLetters = secondLook || env::on("TESSERACT_THIN_LETTERS", false) || env::integer("TESSERACT_LOCAL_FLOOR", 0) == 1;
    const bool weighed = secondLook || bestLetter();        // whether a read belongs here is weighed, by its other columns
    // A letter that one molecule at most shows was taken from that molecule, and a read that contradicts it elsewhere may be the better one: it is
    // heard there, if it belongs there, and what is written says nothing. (`weighed` hears all reads as it is.)
    const bool loneJudged = !weighed && !thinLetters && env::on("TESSERACT_LONE_JUDGED", false);
    if (wrongOut) wrongOut->clear();
    if (better) better->clear();
    sites.clear();
    st.mode = mode;
    if (mode == 0) return st;
    const auto began = std::chrono::steady_clock::now();
    auto stop = [&](const char* why) {
        st.idle = why;
        st.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count();
        return st;
    };
    threads = std::max(1, threads);
    std::vector<size_t> offset(records.size() + 1, 0);
    for (size_t c = 0; c < records.size(); ++c) offset[c + 1] = offset[c] + records[c].size();
    if (offset.back() == 0 || offset.back() > UINT32_MAX || libraries.empty()) return stop("no-input");
    util::giveBackMemory();                   // what the step before has freed; many small pieces of the threads stay in use otherwise
    std::vector<uint32_t> chosen;             // columns whose letter is a guess, in order
    if (guessed) for (const certainty::Site& s : *guessed) if ((s.best == 'N' || s.placeholder) && s.record < records.size() && s.position < records[s.record].size()) chosen.push_back(static_cast<uint32_t>(offset[s.record] + s.position));
    ::steady::sort(chosen.begin(), chosen.end());
    chosen.erase(std::unique(chosen.begin(), chosen.end()), chosen.end());
    // tellAll: what a guess says counts for no read and against none, neither where the read is laid nor in what it is worth at its other letters.
    // secondLook: that holds for a placeholder alone, for the other letters are those that the reads showed.
    std::vector<uint32_t> nobodys;
    if (secondLook && guessed) for (const certainty::Site& s : *guessed) if (s.placeholder && s.record < records.size() && s.position < records[s.record].size()) nobodys.push_back(static_cast<uint32_t>(offset[s.record] + s.position));
    ::steady::sort(nobodys.begin(), nobodys.end());
    const std::vector<uint32_t>& silent = tellAll ? chosen : nobodys;
    const std::unique_ptr<const Columns> blank(silent.empty() ? nullptr : new Columns(offset.back(), silent));
    const auto unknown = [&](size_t col) { return blank && blank->has(col); };
    // secondLook: each of the letters is asked and has its site, however sure it is; and the columns of `stretches` say what lies there (`seen`).
    std::vector<uint32_t> told;
    if (stretches) for (const Stretch& x : *stretches) for (size_t p = x.from; p < x.to; ++p) told.push_back(static_cast<uint32_t>(offset[x.record] + p));
    const std::unique_ptr<const Columns> isTold(told.empty() ? nullptr : new Columns(offset.back(), told)), isChosen(secondLook && !chosen.empty() ? new Columns(offset.back(), chosen) : nullptr);
    if (seen) seen->assign(told.size(), Witness());
    std::vector<uint32_t>().swap(told);
    const auto wanted = [&](size_t col) { return (isChosen && isChosen->has(col)) || (isTold && isTold->has(col)); };
    const bool placed = loneJudged || blank;                 // each read that is not heard against the text is asked whether it belongs there
    std::unique_ptr<const Index> own(placer ? nullptr : new Index(records, threads, blank.get(), &offset));
    const Index* const index = placer ? static_cast<const Index*>(placer->index()) : own.get();
    const auto eachRecord = [&](const auto& fn) { secondlayer::parallel(records.size(), threads, fn); };

    // Insert range: pairs whose mates each have one place, facing each other.
    std::vector<int> inserts;
    std::mutex guard;
    if (!eachBatch(libraries, threads, kInsertSample, [&](const Batch& b, int) {
            std::vector<Place> x, y;
            std::vector<int> mine;
            for (size_t i = 0; i + 1 < b.reads.size(); i += 2) {
                index->places(b.reads[i], x);
                index->places(b.reads[i + 1], y);
                if (x.size() != 1 || y.size() != 1) continue;
                const int n = insertOf(x[0], static_cast<int>(b.reads[i].seq.size()), y[0], static_cast<int>(b.reads[i + 1].seq.size()));
                if (n > 0) mine.push_back(n);
            }
            std::lock_guard<std::mutex> l(guard);
            inserts.insert(inserts.end(), mine.begin(), mine.end());
        })) return stop("reads-not-readable");
    if (inserts.size() >= 100) {
        ::steady::sort(inserts.begin(), inserts.end());
        const size_t cut = static_cast<size_t>(static_cast<double>(inserts.size()) / (2.0 * kWrongCost));
        st.insertLow = inserts[cut];
        st.insertHigh = inserts[inserts.size() - 1 - cut];
    }

    // The letters of reads with several places, for each stretch of columns: they are heard at all of them where they agree.
    constexpr int kStretch = 8;                // letters, as a power of two
    std::vector<uint32_t> several;
    // Pass 1: one place per read, or none. called(8 * column + 4 * strand + base)
    // With what the judgement before found (`before`), only for the pairs that the letters written since can have moved.
    std::vector<Kept> kept;
    std::unique_ptr<Counters> tallied;
    const bool again = before && before->tally && before->insertLow == st.insertLow && before->insertHigh == st.insertHigh;
    if (again) { tallied = std::move(before->tally); kept.swap(before->kept); several.swap(before->several); }
    else { if (before) *before = Placed(); tallied.reset(new Counters(offset.back() * 8)); several.assign((offset.back() >> kStretch) + 1, 0); }
    Counters& tally = *tallied;
    const auto called = [&](size_t i) { return std::min<uint32_t>(tally[i], 60000); };
    auto eachCall = [&](const Read& read, const auto& p, const auto& fn) {   // fn(column, base, quality, strand)
        const int len = static_cast<int>(read.seq.size());
        for (int i = p.lo; i < p.hi; ++i) {
            const size_t raw = static_cast<size_t>(p.reverse ? len - 1 - i : i);
            const int b = baseCode(read.seq[raw]);
            if (b < 0) continue;
            const int q = read.qual.empty() ? kNoQuality : std::max(0, std::min(kMaxQuality, read.qual[raw] - 33));
            fn(offset[p.record] + static_cast<size_t>(p.start + i), static_cast<size_t>(p.reverse ? 3 - b : b), q, static_cast<size_t>(p.reverse));
        }
    };
    // TESSERACT_BEST_LETTER: a read is cut before a letter that differs when so few agree behind it, up to its end, that they do not make up for
    // it. An end that agrees was heard and one that contradicts was not. One letter that differs is no reason to leave the end out.
    auto toTheEnds = [&](const Read& read, Place& p) {
        if (!weighed) return;
        const std::string& text = records[p.record];
        const int len = static_cast<int>(read.seq.size());
        const int begin = std::max(0, -p.start), end = static_cast<int>(std::min<long long>(len, static_cast<long long>(text.size()) - p.start));
        const auto oneAtMost = [&](int from, int to) {
            int differ = 0;
            for (int i = from; i < to; ++i) {
                const int b = baseCode(read.seq[static_cast<size_t>(p.reverse ? len - 1 - i : i)]), c = baseCode(text[static_cast<size_t>(p.start + i)]);
                differ += b >= 0 && c >= 0 && c != (p.reverse ? 3 - b : b) && !unknown(offset[p.record] + static_cast<size_t>(p.start + i));
            }
            return differ <= 1;
        };
        if (p.lo > begin && p.lo - begin <= kClear && oneAtMost(begin, p.lo)) p.lo = static_cast<uint16_t>(begin);
        if (p.hi < end && end - p.hi <= kClear && oneAtMost(p.hi, end)) p.hi = static_cast<uint16_t>(end);
    };
    const auto placePair = [&](const Read* read, std::vector<Place>* at, Kept* out) {
        const int len[2] = {static_cast<int>(read[0].seq.size()), static_cast<int>(read[1].seq.size())};
        for (size_t m = 0; m < 2; ++m) { out[m] = Kept(); index->places(read[m], at[m]); }
        for (size_t m = 0; m < 2; ++m) {
            if (at[m].size() < 2 || at[1 - m].size() != 1) continue;
            size_t fits = 0, which = 0;   // the mate knows its place: only one of these faces it
            for (size_t j = 0; j < at[m].size(); ++j) {
                const int d = insertOf(at[m][j], len[m], at[1 - m][0], len[1 - m]);
                if (d > 0 && d >= st.insertLow && d <= st.insertHigh) { ++fits; which = j; }
            }
            if (fits == 1) { at[m][0] = at[m][which]; at[m].resize(1); out[m].rescued = 1; }
        }
        for (size_t m = 0; m < 2; ++m) {
            if (at[m].size() == 1) {
                Place& p = at[m][0];
                toTheEnds(read[m], p);
                out[m].record = p.record; out[m].start = p.start; out[m].lo = p.lo; out[m].hi = p.hi; out[m].reverse = p.reverse;
                eachCall(read[m], p, [&](size_t col, size_t base, int, size_t d) { tally.add(col * 8 + 4 * d + base); });
            } else if (at[m].size() > 1) {
                size_t first = SIZE_MAX, last = 0;
                for (const Place& p : at[m]) {
                    const size_t begin = offset[p.record] + static_cast<size_t>(p.start + p.lo);
                    first = std::min(first, begin);
                    last = std::max(last, begin + static_cast<size_t>(p.hi - p.lo));
                    for (int i = p.lo; i < p.hi; i += 1 << kStretch)
                        __atomic_fetch_add(&several[(offset[p.record] + static_cast<size_t>(p.start + i)) >> kStretch], static_cast<uint32_t>(std::min(p.hi - i, 1 << kStretch)), __ATOMIC_RELAXED);
                }
                out[m].spread(static_cast<uint32_t>(first), static_cast<uint32_t>(last));
            }
        }
    };
    if (again) {
        // `several` keeps what a moved read added before: it only says how many calls to make room for.
        const Perhaps near = wordsNear(records, *before);
        const auto touched = [&](const Read& read) { bool any = false; eachProbe(read, [&](int, uint64_t f, uint64_t r) { any = any || near.has(std::min(f, r)); }); return any; };
        if (!eachBatch(libraries, threads, 0, [&](const Batch& b, int) {
                std::vector<Place> at[2];
                for (size_t i = 0; i + 1 < b.reads.size(); i += 2) {
                    if (!touched(b.reads[i]) && !touched(b.reads[i + 1])) continue;
                    Kept* const k = &kept[2 * b.first + i];
                    for (size_t m = 0; m < 2; ++m) if (k[m].record != UINT32_MAX) eachCall(b.reads[i + m], k[m], [&](size_t col, size_t base, int, size_t d) { tally.take(col * 8 + 4 * d + base); });
                    placePair(&b.reads[i], at, k);
                }
            })) return stop("reads-not-readable");
    } else {
        std::vector<std::vector<std::pair<size_t, std::vector<Kept>>>> parts(static_cast<size_t>(threads));
        std::vector<size_t> longest(static_cast<size_t>(threads), 0);
        if (!eachBatch(libraries, threads, 0, [&](const Batch& b, int t) {
                std::vector<Kept> out(b.reads.size());
                std::vector<Place> at[2];
                for (size_t i = 0; i + 1 < b.reads.size(); i += 2) placePair(&b.reads[i], at, &out[i]);
                for (const Read& r : b.reads) longest[static_cast<size_t>(t)] = std::max(longest[static_cast<size_t>(t)], r.seq.size());
                parts[static_cast<size_t>(t)].push_back({b.first, std::move(out)});
            })) return stop("reads-not-readable");
        size_t pairs = 0;
        for (const auto& p : parts) for (const auto& b : p) pairs = std::max(pairs, b.first + b.second.size() / 2);
        kept.resize(2 * pairs);
        for (auto& p : parts) { for (auto& b : p) std::copy(b.second.begin(), b.second.end(), kept.begin() + static_cast<long>(2 * b.first)); p.clear(); p.shrink_to_fit(); }
        if (before) before->longest = *std::max_element(longest.begin(), longest.end());
    }
    st.pairs = kept.size() / 2;
    for (const Kept& k : kept) {
        st.placed += k.record != UINT32_MAX;
        st.rescued += k.rescued;
        st.ambiguous += k.record == UINT32_MAX && k.to() > 0;
    }

    // TESSERACT_LETTER_TRUST: every column that is contradicted or in doubt waits for what all of them teach. The others are counted by
    // record and depth: columns in which all molecules agree, or nearly all of many.
    const bool trusting = thinLetters && letterTrust() && !learnOnly;
    const bool singleSmall = thinLetters && smallLetters() != 0;              // a letter that one molecule alone shows is never one like any other, however good the read
    constexpr size_t kDepths = depthClass(UINT16_MAX) + 1;
    std::vector<uint32_t> agreeing(trusting ? records.size() * kDepths : 0);
    const auto agree = [&](size_t c, size_t n) { __atomic_fetch_add(&agreeing[c * kDepths + depthClass(std::min<size_t>(n, UINT16_MAX))], 1u, __ATOMIC_RELAXED); };
    // Columns that need a judgement: not confirmed by four calls from both strands and hardly contradicted.
    std::vector<uint32_t> asked;
    {
        std::vector<std::vector<uint32_t>> mine(records.size());
        std::vector<size_t> letters(records.size(), 0), first(records.size() + 1, 0);
        eachRecord([&](size_t c) {
            for (size_t p = 0; p < records[c].size(); ++p) {
                const int w = baseCode(records[c][p]);
                if (w < 0) continue;
                const size_t col = offset[c] + p;
                ++letters[c];
                if (learnOnly) continue;
                uint32_t all = 0;
                for (size_t b = 0; b < 8; ++b) all += called(col * 8 + b);
                const uint32_t f = called(col * 8 + static_cast<size_t>(w)), r = called(col * 8 + 4 + static_cast<size_t>(w));
                if (f > 0 && r > 0 && f + r >= 4 && !unknown(col) && !wanted(col) && (all == f + r || (all - f - r) * 4 <= f + r)) { if (trusting) agree(c, all); continue; }
                mine[c].push_back(static_cast<uint32_t>(col));
            }
        });
        for (size_t c = 0; c < records.size(); ++c) { st.columns += letters[c]; first[c + 1] = first[c] + mine[c].size(); }
        asked.resize(first.back());
        eachRecord([&](size_t c) {
            std::copy(mine[c].begin(), mine[c].end(), asked.begin() + static_cast<long>(first[c]));
            std::vector<uint32_t>().swap(mine[c]);
        });
    }
    const Columns isAsked(offset.back(), asked);

    // Columns with three calls or more on each strand teach how strands fail; a fixed spread over the records.
    std::vector<uint32_t> known;
    {
        auto deep = [&](size_t col) {
            for (size_t d = 0; d < 2; ++d) if (called(col * 8 + 4 * d) + called(col * 8 + 4 * d + 1) + called(col * 8 + 4 * d + 2) + called(col * 8 + 4 * d + 3) < 3) return false;
            return true; };
        struct Deep { size_t all = 0, held = 0, before = 0; std::vector<uint32_t> known; };
        std::vector<Deep> by(records.size());
        eachRecord([&](size_t c) { for (size_t col = offset[c]; col < offset[c + 1]; ++col) if (deep(col)) { ++by[c].all; for (size_t b = 0; b < 8; ++b) by[c].held += called(col * 8 + b); } });
        size_t all = 0, held = 0;
        for (Deep& d : by) { d.before = all; all += d.all; held += d.held; }
        const size_t step = std::max(all / kKnownColumns, held / kKnownCalls) + 1;
        eachRecord([&](size_t c) { size_t i = by[c].before; for (size_t col = offset[c]; col < offset[c + 1]; ++col) if (deep(col) && i++ % step == 0) by[c].known.push_back(static_cast<uint32_t>(col)); });
        for (const Deep& d : by) known.insert(known.end(), d.known.begin(), d.known.end());
    }
    const Columns isKnown(offset.back(), known);

    // The calls at the asked columns are held for as many columns at a time as there is room for, by what the first pass has seen: the
    // second pass is made once for each stretch asked[turn[i]] .. asked[turn[i + 1]]. The first time it also learns. The calls of a stretch
    // are kept in kShares shares of its columns, and only those of one share are put in the order of the columns at a time.
    constexpr size_t kShares = 8;
    std::vector<size_t> turn{0};
    {
        const double besides = 32.0 * kKnownCalls + 52.0 * static_cast<double>(asked.size()) + (wrongOut ? 4.0 * static_cast<double>(offset.back()) : 0.0);   // the known calls and strands; stay, rest
        const double room = static_cast<double>(callRoom ? callRoom : util::roomBelowPeak(size_t{1} << 29, besides));
        double held = 0;
        for (size_t i = 0; i < asked.size(); ++i) {
            uint32_t n = 0;
            if (uint64_t eight; tally.eight(static_cast<size_t>(asked[i]) * 8, eight)) for (; eight; eight >>= 8) n += static_cast<uint32_t>(eight & 0xFF);
            else for (size_t b = 0; b < 8; ++b) n += called(static_cast<size_t>(asked[i]) * 8 + b);
            const double bytes = (n + std::ldexp(several[asked[i] >> kStretch], -kStretch)) * (static_cast<double>(sizeof(Calls::Call)) + static_cast<double>(sizeof(Observation)) / kShares);
            if (held + bytes > room && i > turn.back()) { turn.push_back(i); held = 0; }
            held += bytes;
        }
        turn.push_back(asked.size());
        std::fprintf(stderr, "[memory] judgement: %zu columns in %zu turn%s, room for calls %.0f MB, free %.0f MB\n", asked.size(), turn.size() - 1, turn.size() == 2 ? "" : "s", room / 1048576.0,
                     static_cast<double>(util::freeMemoryBytes()) / 1048576.0);
        if (before) before->several.swap(several); else std::vector<uint32_t>().swap(several);
    }

    // Pass 2: the worth of a call, from columns where all other calls agree; and every call at the asked columns.
    // (TESSERACT_THIN_LETTERS: first the width of the stretch beside a call that tells most about it, by likelihood.)
    struct Learn {
        std::array<double, kMaxQuality + 1> seen{}, wrong{};
        double both = 0, bothWrong = 0;
        std::array<Calls, kShares> calls;      // of the asked columns of this turn
        Calls known;                           // of the known ones, first turn only
        std::vector<uint32_t> noLetter;        // asked columns of this turn where a read that lies here with letters on both sides holds none (N)
    };
    std::vector<Learn> learn(static_cast<size_t>(threads));
    // The base all others agree on when `mine` calls of `base` are taken away, or -1. Four others at least.
    auto others = [&](size_t col, size_t base, uint32_t mine) {
        if (uint64_t all; tally.eight(col * 8, all) && !(all & ~(uint64_t{0xFF000000FF} << (8 * base)))) {       // nobody shows another base
            const uint32_t n = static_cast<uint32_t>(all >> (8 * base) & 0xFF) + static_cast<uint32_t>(all >> (32 + 8 * base) & 0xFF);
            return n >= 4 + mine ? static_cast<int>(base) : -1;
        }
        int agreed = -1;
        uint32_t count = 0;
        for (size_t b = 0; b < 4; ++b) {
            uint32_t x = called(col * 8 + b) + called(col * 8 + 4 + b);
            if (b == base) x -= std::min(x, mine);
            if (x == 0) continue;
            if (agreed >= 0) return -1;
            agreed = static_cast<int>(b);
            count = x;
        }
        return count >= 4 ? agreed : -1;
    };
    std::array<double, kMaxQuality + 1> misread{};          // by worth, for TESSERACT_BEST_LETTER
    if (thinLetters) {
        using Table = std::array<double, 2 * (kMaxQuality + 1)>;      // calls and wrong calls of every worth
        constexpr int kWidths = 6;                                    // 1, 2, 4 .. 32 calls on either side
        const std::array<int, kWidths> kWidth{{1, 2, 4, 8, 16, 32}};
        std::vector<std::vector<Table>> tables(static_cast<size_t>(threads), std::vector<Table>(kWidths, Table{}));
        if (!eachBatch(libraries, threads, 0, [&](const Batch& b, int t) {
                std::vector<uint8_t> worth[kWidths];
                for (size_t i = 0; i < b.reads.size(); ++i) {
                    const Kept& k = kept[2 * b.first + i];
                    if (k.record == UINT32_MAX) continue;
                    const Read& read = b.reads[i];
                    const int len = static_cast<int>(read.seq.size());
                    worthsOf<kWidths>(read, kWidth, worth);
                    for (int x = k.lo; x < k.hi; ++x) {
                        const size_t raw = static_cast<size_t>(k.reverse ? len - 1 - x : x);
                        const int c = baseCode(read.seq[raw]);
                        if (c < 0) continue;
                        const size_t base = static_cast<size_t>(k.reverse ? 3 - c : c);
                        const int truth = others(offset[k.record] + static_cast<size_t>(k.start + x), base, 1);
                        if (truth < 0) continue;
                        for (size_t w = 0; w < static_cast<size_t>(kWidths); ++w) {
                            Table& y = tables[static_cast<size_t>(t)][w];
                            const size_t q = worth[w][raw];
                            ++y[2 * q];
                            y[2 * q + 1] += truth != static_cast<int>(base);
                        }
                    }
                }
            })) return stop("reads-not-readable");
        double best = -1e300;
        for (size_t w = 0; w < static_cast<size_t>(kWidths); ++w) {
            double fit = 0;
            for (size_t q = 0; q <= static_cast<size_t>(kMaxQuality); ++q) {
                double n = 0, x = 0;
                for (const auto& y : tables) { n += y[w][2 * q]; x += y[w][2 * q + 1]; }
                if (x > 0) fit += x * std::log(x / n);
                if (n > x) fit += (n - x) * std::log1p(-x / n);
            }
            if (fit > best) { best = fit; st.calibration.window = 1 << w; }
        }
        for (size_t q = 0; q <= static_cast<size_t>(kMaxQuality); ++q) {        // the prior: half the sum of two qualities is one
            st.calibration.error[q] = std::min(kMostError, std::pow(10.0, -static_cast<double>(q) / 20.0));
            size_t w = 0;
            while ((1 << w) < st.calibration.window) ++w;
            double n = 0, x = 0;
            for (const auto& y : tables) { n += y[w][2 * q]; x += y[w][2 * q + 1]; }
            misread[q] = std::min(kMostError, shrink(x, n, st.calibration.error[q], kQualityWeight));      // what the second pass will find
        }
    }
    // TESSERACT_BEST_LETTER: what stands behind the text of a column, as a quality: that all calls that show it are misread. Then the
    // reads of a fixed spread of pairs teach how many are foreign. A difference is worth nothing where the text has no read of its own.
    std::vector<uint8_t> behind;
    const auto chanceOf = [&](size_t col, size_t worthHere) {
        const double text = behind[col] == 0 ? kMostError : std::pow(10.0, -behind[col] / 10.0);
        return static_cast<float>(std::max(1e-9, std::min(kMostError, misread[worthHere] + text)));
    };
    // Letters that differ, before it is known what stands behind the text there.
    struct Unlike { uint32_t col; uint8_t worth; };
    // The differences of a placed read, in the order of the record; worth: of its calls, along the record.
    const auto differences = [&](const Read& read, const Kept& k, const std::vector<uint8_t>& along, Differences& d, std::vector<size_t>* where) {
        const std::string& text = records[k.record];
        d.columns = 0;
        d.chance.clear();
        if (where) where->clear();
        eachCall(read, k, [&](size_t col, size_t base, int, size_t) {
            const size_t at = col - offset[k.record];
            const int w = baseCode(text[at]);
            if (w < 0 || unknown(col)) return;
            ++d.columns;
            if (w == static_cast<int>(base)) return;
            d.chance.push_back(chanceOf(col, along[static_cast<size_t>(static_cast<long long>(at) - k.start)]));
            if (where) where->push_back(col);
        });
    };
    if (weighed) {
        behind.assign(offset.back(), 0);
        std::array<int, kMaxQuality + 1> worthAsQuality{};
        for (size_t q = 0; q <= static_cast<size_t>(kMaxQuality); ++q) worthAsQuality[q] = static_cast<int>(std::lround(-10.0 * std::log10(misread[q])));
        const size_t step = st.pairs / kOriginPairs + 1;
        struct Heard { uint64_t read; uint32_t columns; size_t from, to; };      // a read of the spread that differs, and where its letters stand in `unlike`
        struct Taught { std::vector<Heard> reads; std::vector<Unlike> unlike; std::vector<double> clean; };
        std::vector<Taught> taught(static_cast<size_t>(threads));
        if (!eachBatch(libraries, threads, 0, [&](const Batch& b, int t) {
                Taught& mine = taught[static_cast<size_t>(t)];
                std::vector<uint8_t> worth;
                for (size_t i = 0; i < b.reads.size(); ++i) {
                    const Kept& k = kept[2 * b.first + i];
                    if (k.record == UINT32_MAX) continue;
                    worthOf(b.reads[i], st.calibration.window, worth);
                    if (k.reverse) std::reverse(worth.begin(), worth.end());
                    const std::string& text = records[k.record];
                    const bool teaches = (b.first + i / 2) % step == 0;
                    Heard own{2 * b.first + i, 0, mine.unlike.size(), 0};
                    eachCall(b.reads[i], k, [&](size_t col, size_t base, int, size_t) {
                        const size_t at = col - offset[k.record];
                        if (unknown(col)) return;
                        const int w = baseCode(text[at]);
                        own.columns += w >= 0;
                        const uint8_t worthHere = worth[static_cast<size_t>(static_cast<long long>(at) - k.start)];
                        if (w != static_cast<int>(base)) { if (teaches && w >= 0) mine.unlike.push_back({static_cast<uint32_t>(col), worthHere}); return; }
                        const int more = worthAsQuality[worthHere];
                        uint8_t was = __atomic_load_n(&behind[col], __ATOMIC_RELAXED);
                        while (was != 255 && !__atomic_compare_exchange_n(&behind[col], &was, static_cast<uint8_t>(std::min(255, was + more)), true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {}
                    });
                    if (!teaches) continue;
                    own.to = mine.unlike.size();
                    if (own.to > own.from) { mine.reads.push_back(own); continue; }
                    if (mine.clean.size() <= own.columns) mine.clean.resize(own.columns + 1, 0);
                    ++mine.clean[own.columns];
                }
            })) return stop("reads-not-readable");
        std::vector<Differences> all;
        std::vector<double> clean;
        for (Taught& x : taught) {
            const size_t before = all.size();
            all.resize(before + x.reads.size());
            secondlayer::parallel((x.reads.size() + 4095) / 4096, threads, [&](size_t block) {
                for (size_t i = block * 4096; i < std::min(x.reads.size(), (block + 1) * 4096); ++i) {
                    Differences& d = all[before + i];
                    d.read = x.reads[i].read;
                    d.columns = x.reads[i].columns;
                    for (size_t u = x.reads[i].from; u < x.reads[i].to; ++u) d.chance.push_back(chanceOf(x.unlike[u].col, x.unlike[u].worth));
                }
            });
            std::vector<Heard>().swap(x.reads);
            std::vector<Unlike>().swap(x.unlike);
            if (clean.size() < x.clean.size()) clean.resize(x.clean.size(), 0);
            for (size_t n = 0; n < x.clean.size(); ++n) clean[n] += x.clean[n];
        }
        ::steady::sort(all.begin(), all.end(), [](const Differences& a, const Differences& b) { return a.read < b.read; });
        st.origin = learnOrigin(all, clean);
        st.calibration.divergence = st.origin.divergence();
    }
    size_t from = 0, to = 0, share = 1;   // the asked columns of this turn, and how many of them are a share
    bool learning = false;
    const auto secondPass = [&] {
        share = (to - from) / kShares + 1;
        const uint32_t least = from < to ? asked[from] : 1, most = from < to ? asked[to - 1] : 0;     // the first and the last of them
        return eachBatch(libraries, threads, 0, [&](const Batch& b, int t) {
            Learn& me = learn[static_cast<size_t>(t)];
            std::vector<uint8_t> worth;       // by the record's coordinates of the read at hand; empty = the quality itself
            size_t worthAt = 0;
            auto weigh = [&](const Read& read, const auto& p) {
                if (!thinLetters) return;
                worthOf(read, st.calibration.window, worth);
                if (p.reverse) std::reverse(worth.begin(), worth.end());
                worthAt = offset[p.record] + static_cast<size_t>(p.start + p.lo) - p.lo;
            };
            auto worthOfCall = [&](size_t col, int q) { return thinLetters ? worth[col - worthAt] : static_cast<uint8_t>(q); };
            std::vector<int8_t> first;
            std::vector<Place> several;
            Differences own;
            std::vector<size_t> differs;
            std::vector<uint8_t> strangeAt;
            for (size_t i = 0; i + 1 < b.reads.size(); i += 2) {
                const Kept& x = kept[2 * b.first + i];
                const Kept& y = kept[2 * b.first + i + 1];
                const bool two = x.record != UINT32_MAX && y.record != UINT32_MAX;
                auto front = [&](const Kept& k, size_t len) {   // where the molecule begins, with its direction
                    return (offset[k.record] + (1u << 20) + static_cast<uint64_t>(static_cast<int64_t>(k.start) + (k.reverse ? static_cast<int64_t>(len) : 0))) << 1 | k.reverse; };
                const uint32_t molecule = two ? moleculeOf(front(x, b.reads[i].seq.size()), front(y, b.reads[i + 1].seq.size()))
                    : x.record != UINT32_MAX ? moleculeOf(front(x, b.reads[i].seq.size()), ~static_cast<uint64_t>(b.reads[i].seq.size()))
                    : y.record != UINT32_MAX ? moleculeOf(front(y, b.reads[i + 1].seq.size()), ~static_cast<uint64_t>(b.reads[i + 1].seq.size()))
                                             : moleculeOf(~static_cast<uint64_t>(b.first + i / 2), 1);
                size_t firstAt = 0;
                first.clear();
                for (size_t m = 0; m < 2; ++m) {
                    const Kept& k = m ? y : x;
                    const Read& read = b.reads[i + m];
                    if (k.record == UINT32_MAX) {
                        if (k.from() > most || k.to() <= least) continue;      // none of its places is there
                        index->places(read, several);
                        for (const Place& p : several) {
                            weigh(read, p);
                            eachCall(read, p, [&](size_t col, size_t base, int q, size_t d) {
                                if (!isAsked.has(col) || unknown(col) || static_cast<int>(base) != baseCode(records[p.record][col - offset[p.record]])) return;
                                const size_t i = isAsked.at(col);
                                if (i < from || i >= to) return;
                                Observation o; o.aside = true; o.fragment = molecule; o.base = static_cast<uint8_t>(base); o.quality = worthOfCall(col, q); o.strand = static_cast<uint8_t>(d);
                                me.calls[(i - from) / share].add(i - from, o); });
                        }
                        continue;
                    }
                    if (!learning) {
                        const size_t begin = offset[k.record] + static_cast<size_t>(k.start + k.lo);
                        if (begin > most || begin + static_cast<size_t>(k.hi - k.lo) <= least) continue;
                    }
                    if (m == 0 && two && y.record == k.record) { firstAt = offset[k.record] + static_cast<size_t>(std::max(0, k.start + k.lo)); first.assign(k.hi - k.lo + 1u, -1); }
                    // Contradictions of this read by calls that count, and whether part of it is left over.
                    const std::string& text = records[k.record];
                    const int len = static_cast<int>(read.seq.size());
                    const int before = std::max(0, -k.start), behind = std::max(0, static_cast<int>(k.start + static_cast<int64_t>(len) - static_cast<int64_t>(text.size())));
                    const bool partly = k.lo - before >= kLeftOver || len - behind - k.hi >= kLeftOver;
                    int against = 0, solid = 0;       // solid: against letters that more than one molecule shows (two calls of both strands may be the mates of one)
                    weigh(read, k);
                    // TESSERACT_BEST_LETTER: how likely the read is foreign, for a column that differs by the others, for the rest by all.
                    uint8_t strange = 0;
                    double strangeAll = 0;
                    if (weighed) {
                        differences(read, k, worth, own, &differs);
                        strangeAll = foreignChance(st.origin, own, -1);
                        strange = foreignCode(strangeAll);
                        strangeAt.clear();
                        for (size_t x = 0; x < differs.size(); ++x) strangeAt.push_back(foreignCode(foreignChance(st.origin, own, static_cast<long>(x))));
                    }
                    eachCall(read, k, [&](size_t col, size_t base, int q, size_t) {
                        const int w = baseCode(text[col - offset[k.record]]);
                        const bool here = w >= 0 && w != static_cast<int>(base) && q >= kSoftQuality && !unknown(col);
                        against += here;
                        if (here && placed) { const uint32_t f = called(col * 8 + static_cast<size_t>(w)), r = called(col * 8 + 4 + static_cast<size_t>(w)); solid += f + r > 2 || f == 2 || r == 2; } });
                    uint8_t belongs = 0;
                    if (placed) {
                        const Kept& other = m ? x : y;
                        const auto as = [](const Kept& z) { Place p; p.record = z.record; p.start = z.start; p.reverse = z.reverse; return p; };
                        const int far = two ? insertOf(as(k), len, as(other), static_cast<int>(b.reads[i + 1 - m].seq.size())) : 0;
                        const bool mate = far > 0 && far >= st.insertLow && far <= st.insertHigh, letters = solid == 0 && !partly;
                        belongs = static_cast<uint8_t>(mate && letters ? 1 : mate || letters ? 2 : 3);
                    }
                    if (!partly && baseless(read.seq)) {
                        const auto letterAt = [&](int i) { return baseCode(read.seq[static_cast<size_t>(k.reverse ? len - 1 - i : i)]) >= 0; };
                        int a = k.lo, z = k.hi;
                        while (a < z && !letterAt(a)) ++a;
                        while (z > a && !letterAt(z - 1)) --z;
                        for (int i = a; i < z; ++i) if (!letterAt(i)) {
                            const size_t col = offset[k.record] + static_cast<size_t>(k.start + i);
                            if (const size_t of = isAsked.has(col) ? isAsked.at(col) : to; of >= from && of < to) me.noLetter.push_back(static_cast<uint32_t>(col));
                        }
                    }
                    size_t next = 0;               // of `differs`, the columns come in their order
                    eachCall(read, k, [&](size_t col, size_t base, int q, size_t d) {
                        const bool nobody = unknown(col), here = q >= kSoftQuality && !nobody && static_cast<int>(base) != baseCode(text[col - offset[k.record]]);
                        const bool aside = partly || (!weighed && against - here > 0);
                        size_t differ = SIZE_MAX;             // its place in `differs`
                        while (next < differs.size() && differs[next] < col) ++next;
                        if (next < differs.size() && differs[next] == col) differ = next;
                        const bool teaches = learning && !aside && isKnown.has(col);
                        const bool agrees = !nobody && static_cast<int>(base) == baseCode(text[col - offset[k.record]]);
                        if (teaches || (isAsked.has(col) && (!aside || agrees || loneJudged || nobody))) {
                            Observation o; o.aside = aside; if (aside && !agrees) o.place = belongs; o.fragment = molecule; o.base = static_cast<uint8_t>(base); o.quality = worthOfCall(col, q); o.strand = static_cast<uint8_t>(d);
                            if (weighed) o.foreign = differ == SIZE_MAX ? strange : strangeAt[differ];
                            if (teaches) me.known.add(isKnown.at(col), o);
                            if (const size_t i = isAsked.has(col) ? isAsked.at(col) : to; i >= from && i < to) me.calls[(i - from) / share].add(i - from, o);
                        }
                        if (!learning) return;
                        // A letter of a foreign read that differs is no misread one: it counts as far as it may be one.
                        const double misreadHere = differ == SIZE_MAX ? 1.0 : misreadShare(st.origin, strangeAll, own.chance[differ]);
                        const int truth = others(col, base, 1);
                        if (truth >= 0) { const size_t v = worthOfCall(col, q); ++me.seen[v]; if (truth != static_cast<int>(base)) me.wrong[v] += misreadHere; }
                        if (m == 0) { if (col >= firstAt && col - firstAt < first.size()) first[col - firstAt] = static_cast<int8_t>(q >= 20 ? base : 4); }
                        else if (q >= 20 && col >= firstAt && col - firstAt < first.size() && first[col - firstAt] == static_cast<int8_t>(base)) {
                            const int agreed = others(col, base, 2);
                            if (agreed >= 0) { ++me.both; if (agreed != static_cast<int>(base)) me.bothWrong += misreadHere; }
                        }
                    });
                }
            }
        }); };
    learning = true;
    to = turn[1];
    if (!secondPass()) return stop("reads-not-readable");
    learning = false;

    Calibration& cal = st.calibration;
    double wrong = 0, both = 0, bothWrong = 0;
    for (size_t q = 0; q <= static_cast<size_t>(kMaxQuality); ++q) {
        double s = 0, w = 0;
        for (const Learn& l : learn) { s += l.seen[q]; w += l.wrong[q]; }
        st.learned += s;
        wrong += w;
        cal.error[q] = std::min(kMostError, shrink(w, s, cal.error[q], kQualityWeight));
    }
    for (const Learn& l : learn) { both += l.both; bothWrong += l.bothWrong; }
    if (st.learned < kLeastLearning) return stop("too-few-agreeing-columns");
    cal.usable = true;
    cal.molecule = shrink(bothWrong, both, cal.molecule, kMoleculeWeight);
    const double mean = std::max(1e-6, wrong / st.learned);
    // Columns with a second base beyond reading errors, on both strands.
    double open = 0, twoBases = 0;
    const double limit = -std::log(static_cast<double>(st.columns));
    std::vector<std::array<size_t, 2>> openIn(records.size(), {{0, 0}});     // and those with two bases
    eachRecord([&](size_t c) { for (size_t col = offset[c]; col < offset[c + 1]; ++col) {
        uint32_t q[8];
        for (size_t b = 0; b < 8; ++b) q[b] = called(col * 8 + b);
        uint32_t d[2] = {0, 0}, sum[4];
        for (size_t b = 0; b < 4; ++b) { d[0] += q[b]; d[1] += q[4 + b]; sum[b] = q[b] + q[4 + b]; }
        if (d[0] < 4 || d[1] < 4) continue;
        ++openIn[c][0];
        size_t top = 0;
        for (size_t b = 1; b < 4; ++b) if (sum[b] > sum[top]) top = b;
        size_t next = top == 0 ? 1 : 0;
        for (size_t b = 0; b < 4; ++b) if (b != top && sum[b] > sum[next]) next = b;
        if (q[next] > 0 && q[4 + next] > 0 && sum[next] * 5 >= d[0] + d[1] && logBinomialTail(d[0] + d[1], sum[next], mean) < limit) ++openIn[c][1];
    } });
    for (const auto& x : openIn) { open += static_cast<double>(x[0]); twoBases += static_cast<double>(x[1]); }
    cal.second = shrink(twoBases, open, cal.second, kRateWeight);

    const auto partsOf = [&](const auto& which) { std::vector<Calls*> p; for (Learn& l : learn) p.push_back(&which(l)); return p; };
    {
        ByColumn of(0, known.size(), partsOf([](Learn& l) -> Calls& { return l.known; }), threads);
        std::vector<KnownStrand> strands(2 * known.size());      // those that teach nothing stay empty
        secondlayer::parallel(known.size(), threads, [&](size_t at) {
            Observation* const calls = &of.calls[0];
            Observation *const border[3] = {calls + of.begin[at], std::partition(calls + of.begin[at], calls + of.begin[at + 1], [](const Observation& o) { return o.strand == 0; }), calls + of.begin[at + 1]};
            for (uint8_t d = 0; d < 2; ++d) {   // strand d is read against the good calls of the other one
                int truth = -1;
                size_t good = 0;
                bool agreed = true;
                for (const Observation* o = border[1 - d]; o != border[2 - d]; ++o) {
                    if (cal.weak(o->quality)) continue;
                    if (truth >= 0 && truth != o->base) agreed = false;
                    truth = o->base;
                    ++good;
                }
                if (good < 3 || !agreed) continue;
                ::steady::sort(border[d], border[d + 1], [](const Observation& a, const Observation& b) {
                    return a.base != b.base ? a.base < b.base : a.quality < b.quality; });
                strands[2 * at + d] = {static_cast<uint8_t>(truth), static_cast<uint32_t>(good), border[d], border[d + 1]};
            }
        });
        learnStrands(strands, cal, threads);
    }
    if (learnOnly) return st;
    // How many calls a column of record c may hold by its own depth: a wrong base is contradicted by the depth of
    // its place, more comes from a copy that the records do not hold. Median and spread of the record's columns,
    // the spread never below that of counting; the limit is passed by chance once in kWrongCost.
    const std::unique_ptr<std::once_flag[]> known1(new std::once_flag[records.size()]);
    std::vector<double> limits(records.size(), 0);
    auto depthLimit = [&](size_t c) {
        std::call_once(known1[c], [&] {
            std::vector<uint32_t> d;
            for (size_t col = offset[c]; col < offset[c + 1]; ++col) { uint32_t n = 0; for (size_t b = 0; b < 8; ++b) n += called(col * 8 + b); d.push_back(n); }
            const auto middle = d.begin() + static_cast<long>(d.size() / 2);
            std::nth_element(d.begin(), middle, d.end());
            const uint32_t median = *middle;
            for (uint32_t& x : d) x = x > median ? x - median : median - x;
            std::nth_element(d.begin(), middle, d.end());
            limits[c] = median + kNormalLimit * std::max(kSpread * *middle, std::sqrt(static_cast<double>(median)));
        });
        return limits[c];
    };
    // The judgement of the asked columns, turn by turn and in blocks; the order of the calls does not matter. What a contested column
    // comes to depends on how many of them are wrong, which is known when all have been judged; all others are settled at once.
    struct Open { uint32_t col, by[4]; Evidence e; bool thin = false, guessed = false, single = false, lone = false; uint32_t molecules[4] = {0, 0, 0, 0}; bool firm[4] = {false, false, false, false}, hindered = false; std::array<uint8_t, 4> others{{0, 0, 0, 0}}; };   // single: asked only because one molecule shows it; lone: TESSERACT_LONE_JUDGED; molecules: that show a letter; firm: one of its calls is no weak one; hindered: reads that were set aside speak against the letter of the others
    struct Rest { uint32_t col, fragments; float of[8]; };                // of an uncontested one, for wrongOut: Evidence::of(), four doubles
    struct Judged {                                                       // of a block of columns
        std::vector<Site> sites;
        std::vector<std::pair<uint32_t, double>> kept;                    // columns whose base stays, and how likely it is wrong
        std::vector<double> argued, lone;
        std::vector<Open> open;
        std::vector<Rest> rest;
        size_t unseen = 0, noLetter = 0, foreign = 0;
    };
    const auto recordOf = [&](size_t col) { return static_cast<size_t>(std::upper_bound(offset.begin(), offset.end(), col) - offset.begin()) - 1; };
    const auto restOf = [](const Open& o) {
        const double of[4] = {o.e.of(0), o.e.of(1), o.e.of(2), o.e.of(3)};
        Rest x;
        x.col = o.col;
        x.fragments = static_cast<uint32_t>(o.e.fragments);
        std::memcpy(x.of, of, sizeof(of));
        return x;
    };
    // A sequence does not begin or end with N, and an N beside a gap would lengthen the gap.
    const auto atEdge = [](const std::string& text, size_t p) { return p == 0 || p + 1 == text.size() || baseCode(text[p - 1]) < 0 || baseCode(text[p + 1]) < 0; };
    // Whatever the text of this sample is worth elsewhere: a letter that a single read shows is shown as what it is.
    const auto trustIn = [&](const Told& x) { return x.fragments < 2 ? 0.75 : st.trust.priorWrong(x); };
    const auto toldOf = [](const Open& o, int written) {
        Told x;
        double all = 0;
        for (size_t b = 0; b < 4; ++b) { all += o.e.of(b); x.calls[b] = o.by[b]; }
        x.own = all > 0 ? o.e.of(static_cast<size_t>(written)) / all : 0;
        x.fragments = static_cast<uint32_t>(o.e.fragments);
        x.written = static_cast<uint8_t>(written);
        x.two = bothReal(o.e);
        return x;
    };
    const auto settle = [&](const Open& o, Judged& mine) {
        const size_t c = recordOf(o.col);
        Site s;
        s.record = c;
        s.position = o.col - offset[c];
        s.written = records[c][s.position];
        const int w = baseCode(s.written);
        const bool calibrated = o.thin || trusting || o.lone;                 // on this library, and the loss says N
        Decision d = decide(o.e, w, o.lone ? st.loneWrong : o.guessed ? 0.75 : trusting ? trustIn(toldOf(o, w)) : o.thin ? 0.75 : st.contestedWrong);
        if (calibrated && d.action == Action::Doubt) d.action = Action::Mask;
        // Bad calls alone make no letter where none was known, and what the reads that were set aside speak against is none.
        if (d.action == Action::Keep && (o.hindered || (o.guessed && (tellAll || unknown(o.col)) && !o.firm[static_cast<size_t>(w)]))) d.action = Action::Mask;
        if (singleSmall && o.e.fragments == 1 && d.action == Action::Keep) { d.action = Action::Mask; s.single = true; }
        if (d.action == Action::Mask || d.action == Action::Doubt) {
            uint32_t against = 0;
            const int own = o.guessed && (tellAll || unknown(o.col)) ? d.best : w;               // the letter that is to stand there
            for (size_t b = 0; b < 8; ++b) if (static_cast<int>(b & 3) != own) against += called(static_cast<size_t>(o.col) * 8 + b);
            if (against > depthLimit(c)) { d.action = Action::Mixed; ++mine.foreign; }
        }
        if (o.lone) {
            s.contradicted = true;
            s.others = o.others;
            if (d.action == Action::Mixed) d.action = Action::Mask;           // two letters are real, and one molecule does not say which one is that of this place
            else s.replaced = d.best != w && kWrongCost * (1.0 - d.chance[static_cast<size_t>(d.best)]) <= 1.0;
        }
        if (d.action == Action::Keep) mine.kept.push_back({o.col, d.wrong});
        if (d.action == Action::Keep && !(o.guessed && (tellAll || secondLook))) return;
        if (weighed && calibrated) {
            s.bestWrong = d.action == Action::Mask ? d.bestWrong : 1.0;
            s.misread = misreadChance(o.e, w);
            s.bestMisread = misreadChance(o.e, d.best);
        }
        else if (weighed && d.action == Action::Mask) s.bestWrong = d.bestWrong;
        if (d.action == Action::Mask && atEdge(records[c], s.position)) d.action = Action::Doubt;
        s.action = d.action;
        s.wrong = d.wrong;
        s.best = codeBase(d.best);
        s.fragments = static_cast<uint32_t>(o.e.fragments);
        s.forWritten = o.by[static_cast<size_t>(w)];
        s.forBest = o.by[static_cast<size_t>(d.best)];
        s.agree = o.molecules[static_cast<size_t>(d.best)];
        s.firm = o.firm[static_cast<size_t>(d.best)] && !o.hindered;
        for (size_t b = 0; b < 4; ++b) s.chance[b] = static_cast<float>(d.chance[b]);
        mine.sites.push_back(s);
    };
    if (thinLetters && wrongOut) {
        wrongOut->resize(records.size());
        eachRecord([&](size_t c) { (*wrongOut)[c].assign(records[c].size(), 0.0f); });
    }
    std::vector<std::pair<uint32_t, double>> stay;                        // Judged::kept of all blocks
    std::vector<double> argued, loneOdds;
    std::vector<Open> undecided;
    std::vector<std::vector<Rest>> rest;                                  // by block
    const auto collect = [&](std::vector<Judged>& by) {
        for (Judged& j : by) {
            sites.insert(sites.end(), j.sites.begin(), j.sites.end());
            stay.insert(stay.end(), j.kept.begin(), j.kept.end());
            argued.insert(argued.end(), j.argued.begin(), j.argued.end());
            loneOdds.insert(loneOdds.end(), j.lone.begin(), j.lone.end());
            undecided.insert(undecided.end(), j.open.begin(), j.open.end());
            if (!j.rest.empty()) { j.rest.shrink_to_fit(); rest.push_back(std::move(j.rest)); }
            st.unseen += j.unseen;
            st.noLetter += j.noLetter;
            st.foreign += j.foreign;
            j = Judged();
        }
    };
    constexpr size_t kBlock = 4096;            // columns that one thread takes at a time
    const Judge judged(cal);
    std::vector<uint32_t> noLetter;            // Learn::noLetter of all threads, this turn
    for (size_t at = 0; at + 1 < turn.size(); ++at) {
        if (at > 0) {
            from = turn[at];
            to = turn[at + 1];
            if (!secondPass()) { sites.clear(); return stop("reads-not-readable"); }
        }
        if (at + 2 == turn.size()) { own.reset(); if (!before) std::vector<Kept>().swap(kept); }     // the last time they were asked
        noLetter.clear();
        for (Learn& l : learn) { noLetter.insert(noLetter.end(), l.noLetter.begin(), l.noLetter.end()); l.noLetter.clear(); }
        ::steady::sort(noLetter.begin(), noLetter.end());
        for (size_t some = from; some < to; some += share) {
        const size_t columns = std::min(share, to - some);
        ByColumn of(some - from, columns, partsOf([&](Learn& l) -> Calls& { return l.calls[(some - from) / share]; }), threads);
        std::vector<Judged> by((columns + kBlock - 1) / kBlock);
        secondlayer::parallel(by.size(), threads, [&](size_t block) {
            Judged& mine = by[block];
            for (size_t i = block * kBlock; i < std::min(columns, (block + 1) * kBlock); ++i) {
                const uint32_t col = asked[some + i];
                Observation *const here = &of.calls[0] + of.begin[i], *const last = &of.calls[0] + of.begin[i + 1];
                Observation *const end = placed ? std::partition(here, last, [](const Observation& x) { return x.place == 0; }) : last;       // behind it the calls that are not heard
                Open o;
                o.col = col;
                std::fill(o.by, o.by + 4, 0u);
                for (const Observation* x = here; x != end; ++x) ++o.by[x->base & 3];
                // Products of rounded numbers depend on their order: one order whatever the threads did.
                const auto inOrder = [](const Observation& a, const Observation& b) {
                    if (a.fragment != b.fragment) return a.fragment < b.fragment;
                    if (a.base != b.base) return a.base < b.base;
                    return a.quality != b.quality ? a.quality < b.quality : a.strand < b.strand; };
                ::steady::sort(here, end, inOrder);
                o.e = judged(here, end);
                const auto count = [&](const Observation* to) {               // molecules by letter; one that shows two counts for both
                    std::fill(o.molecules, o.molecules + 4, 0u);
                    std::fill(o.firm, o.firm + 4, false);
                    const Observation* prior = nullptr;
                    for (const Observation* x = here; x != to; ++x) {
                        o.molecules[x->base & 3] += !prior || prior->fragment != x->fragment || prior->base != x->base;
                        o.firm[x->base & 3] |= !cal.weak(x->quality);
                        prior = x;
                    }
                };
                count(end);
                // Where no letter is known, the reads that contradict the text beside it are asked as well, if they belong there: one of them may be the only
                // good one, and the text the fault of the same bad calls that would fill the place. They may hinder the letter that the others show and
                // never bear one: a read of bad calls has its mate at the right distance too.
                if (unknown(col) && o.e.fragments > 0) {
                    Observation* const to = std::partition(end, last, [](const Observation& x) { return x.place < 3; });
                    if (to != end) {
                        size_t best = 0;
                        for (size_t b = 1; b < 4; ++b) if (o.e.of(b) > o.e.of(best)) best = b;
                        ::steady::sort(here, to, inOrder);
                        const Evidence all = judged(here, to);
                        if (kWrongCost * decide(all, static_cast<int>(best), 0.75).wrong > 1.0) {
                            o.hindered = true;
                            o.e = all;
                            std::fill(o.by, o.by + 4, 0u);
                            for (const Observation* x = here; x != to; ++x) ++o.by[x->base & 3];
                            count(to);
                        }
                    }
                }
                if (loneJudged && !unknown(col)) {
                    const int w = baseCode(records[recordOf(col)][col - offset[recordOf(col)]]);
                    Observation* const to = std::partition(end, last, [](const Observation& x) { return x.place < 3; });
                    bool contradicted = to != end;
                    for (const Observation* x = here; x != end; ++x) contradicted |= x->base != w;
                    if (o.molecules[w] < 2 && contradicted) {
                        // What it is worth without these reads stays part of what all contested letters of the sample teach.
                        if (const double odds = oddsAgainst(o.e, w); o.e.fragments > 0 && contested(odds) && !bothReal(o.e)) mine.argued.push_back(odds);
                        for (const Observation* x = here; x != last; ++x) if (x->base != w && o.others[x->place] < 255) ++o.others[x->place];
                        ::steady::sort(here, to, inOrder);
                        std::fill(o.by, o.by + 4, 0u);
                        for (const Observation* x = here; x != to; ++x) ++o.by[x->base & 3];
                        o.e = judged(here, to);
                        count(to);
                        o.lone = true;
                        if (!bothReal(o.e)) mine.lone.push_back(oddsAgainst(o.e, w));
                        mine.open.push_back(o);
                        continue;
                    }
                }
                if (seen && isTold && isTold->has(col)) {                                // every column once, whatever the thread
                    const int w = baseCode(records[recordOf(col)][col - offset[recordOf(col)]]);
                    Witness& y = (*seen)[isTold->at(col)];
                    const Decision d = decide(o.e, w, 0.75);
                    y.wrong = o.e.fragments ? static_cast<float>(d.wrong) : 0.75f;
                    y.best = static_cast<uint8_t>(o.e.fragments ? d.best : w);
                    y.fragments = static_cast<uint16_t>(std::min<size_t>(o.e.fragments, UINT16_MAX));
                    y.forWritten = static_cast<uint16_t>(std::min<uint32_t>(o.by[w], UINT16_MAX));
                    y.forBest = static_cast<uint16_t>(std::min<uint32_t>(o.by[y.best], UINT16_MAX));
                }
                if (o.e.fragments == 0) {
                    ++mine.unseen;
                    Site s;
                    s.record = recordOf(col); s.position = col - offset[s.record]; s.written = records[s.record][s.position]; s.action = Action::Unseen;
                    // Every read that lies here holds N: the letter under it came with none of them (packed in two bits, an N is an A). One in four is right by chance.
                    if (std::binary_search(noLetter.begin(), noLetter.end(), col)) { s.placeholder = true; s.wrong = 0.75; ++mine.noLetter; }
                    mine.sites.push_back(s);
                    if (thinLetters && wrongOut) (*wrongOut)[s.record][s.position] = -1.0f;
                    continue;
                }
                const size_t c = recordOf(col);
                const double odds = oddsAgainst(o.e, baseCode(records[c][col - offset[c]]));
                if (contested(odds) && !bothReal(o.e) && !unknown(col)) mine.argued.push_back(odds);
                // TESSERACT_THIN_LETTERS: fewer than kMaskFragments molecules. The written base was taken from these same calls, so
                // being written is no further evidence for it: all four bases are equally likely before.
                // The same holds for a letter that was guessed, at any number of molecules.
                o.guessed = std::binary_search(chosen.begin(), chosen.end(), col)
                            || (trusting && !heldTrust.chosen.empty() && std::binary_search(heldTrust.chosen.begin(), heldTrust.chosen.end(), Trust::around(records[c], col - offset[c])));
                if (trusting) {
                    const int w = baseCode(records[c][col - offset[c]]);
                    const uint32_t shown = o.by[0] + o.by[1] + o.by[2] + o.by[3];
                    const bool contradicted = o.by[static_cast<size_t>(w)] != shown;
                    o.single = !contradicted && !contested(3 * odds) && singleSmall && o.e.fragments == 1;      // 3: being written may say nothing at all
                    if (contradicted || contested(3 * odds) || o.single || (o.guessed && (tellAll || unknown(o.col)))) mine.open.push_back(o);
                    else {
                        agree(c, o.e.fragments);
                        if (wrongOut) mine.rest.push_back(restOf(o));
                    }
                    continue;
                }
                o.thin = (thinLetters && o.e.fragments < kMaskFragments) || o.guessed;
                if (thinLetters && wrongOut) {
                    if (o.thin) (*wrongOut)[c][col - offset[c]] = static_cast<float>(decide(o.e, baseCode(records[c][col - offset[c]]), 0.75).wrong);
                    else if (!contested(odds)) mine.rest.push_back(restOf(o));
                }
                if (o.thin) settle(o, mine);
                else if (contested(odds)) mine.open.push_back(o);
            }
        });
        collect(by);
        }
    }
    st.contestedColumns = argued.size();
    st.contestedWrong = learnShare(argued);
    st.loneWrong = learnShare(loneOdds);
    st.loneColumns = loneOdds.size();
    if (trusting) {
        std::vector<double> alike(kDepths, 0);
        for (size_t i = 0; i < agreeing.size(); ++i) alike[i % kDepths] += agreeing[i];
        while (alike.size() > 1 && alike.back() == 0) alike.pop_back();
        std::vector<Differing::Column> open;
        const auto differs = [](const Open& o) { return o.e.fragments > 1 && (o.by[0] > 0) + (o.by[1] > 0) + (o.by[2] > 0) + (o.by[3] > 0) > 1; };
        for (const Open& o : undecided) {
            if (!differs(o)) { agree(recordOf(o.col), o.e.fragments); continue; }
            double one = 0, two = 0;
            for (size_t b = 0; b < 4; ++b) { one += o.e.one[b]; two += o.e.two[b]; }
            open.push_back({static_cast<uint32_t>(recordOf(o.col)), static_cast<uint32_t>(std::min<size_t>(o.e.fragments, UINT16_MAX)), two * (1.0 - cal.second) / std::max(two * (1.0 - cal.second) + one * cal.second, 1e-300)});
        }
        const Differing d = learnDiffering(open, agreeing, kDepths, cal.second);
        st.differing = d.rate;
        std::vector<Told> told;
        told.reserve(undecided.size());
        for (Open& o : undecided) {
            if (differs(o)) o.e = withShare(o.e, cal.second, d.share(recordOf(o.col), o.e.fragments));
            if (!o.guessed && !o.single) told.push_back(toldOf(o, baseCode(records[recordOf(o.col)][o.col - offset[recordOf(o.col)]])));
        }
        st.trust = heldTrust.learned() ? heldTrust : learnTrust(told, alike);
    }
    {
        const auto tell = [&](uint32_t col, const std::array<double, 4>& of, const Open* o, uint32_t fragments) {
            const size_t c = recordOf(col);
            const int w = baseCode(records[c][col - offset[c]]);
            double prior = st.contestedWrong;
            if (trusting && o) prior = o->guessed ? 0.75 : trustIn(toldOf(*o, w));
            else if (trusting) {                                             // all its calls say what is written
                Told x;
                x.calls[static_cast<size_t>(w)] = 1;
                x.fragments = fragments;
                x.written = static_cast<uint8_t>(w);
                prior = trustIn(x);
            }
            Decision d;
            weighBases(of, w, prior, d);
            (*wrongOut)[c][col - offset[c]] = static_cast<float>(d.wrong);
        };
        secondlayer::parallel(rest.size(), threads, [&](size_t block) {
            for (const Rest& x : rest[block]) {
                std::array<double, 4> of;
                std::memcpy(of.data(), x.of, sizeof(x.of));
                tell(x.col, of, nullptr, x.fragments);
            }
            std::vector<Rest>().swap(rest[block]);
        });
        std::vector<Judged> by((undecided.size() + kBlock - 1) / kBlock);
        secondlayer::parallel(by.size(), threads, [&](size_t block) {
            for (size_t i = block * kBlock; i < std::min(undecided.size(), (block + 1) * kBlock); ++i) {
                const Open& o = undecided[i];
                if (thinLetters && wrongOut) tell(o.col, {{o.e.of(0), o.e.of(1), o.e.of(2), o.e.of(3)}}, &o, 0);
                settle(o, by[block]);
            }
        });
        const size_t before = stay.size();
        collect(by);
        std::inplace_merge(stay.begin(), stay.begin() + static_cast<long>(before), stay.end());
    }
    ::steady::sort(sites.begin(), sites.end(), [](const Site& a, const Site& b) { return a.record != b.record ? a.record < b.record : a.position < b.position; });
    for (const auto& w : stay) st.expectedWrong += w.second;                 // in the order of the columns: sums of rounded numbers depend on it
    st.judged = asked.size();
    if (weighed) {
        std::vector<double> single;
        for (const Site& s : sites) if (lone(s) && kWrongCost * s.wrong > 1) single.push_back(s.wrong);
        st.lone = singleReadError(std::move(single));
        for (Site& s : sites) {
            if (lone(s) || s.action == Action::Unseen) continue;
            if (s.bestWrong <= st.lone) {
                if (s.best == s.written) s.settled = s.action != Action::Doubt;
                else if (better) better->push_back(s);
            } else if (s.action != Action::Doubt) {
                if (s.misread <= st.lone) s.settled = s.bothReal = true;
                else if (better && s.best != s.written && s.bestMisread <= st.lone) better->push_back(s);
                // Two real bases, and the written letter may be neither of them.
                if (trusting && s.action == Action::Mixed && !s.settled && !atEdge(records[s.record], s.position)) s.action = Action::Mask;
            }
            st.settled += s.settled;
            st.bothReal += s.bothReal;
        }
    }
    for (const Site& s : sites) {
        if (s.replaced) ++st.replaced;
        else if (s.action == Action::Mask) ++st.masked;
        else if (s.action == Action::Mixed) ++st.mixed;
        else if (s.action == Action::Doubt) { ++st.doubtful; st.expectedWrong += s.wrong; }
    }
    if (before) {
        before->tally = std::move(tallied);
        before->kept.swap(kept);
        before->insertLow = st.insertLow;
        before->insertHigh = st.insertHigh;
    }
    st.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count();
    return st;
}

}  // namespace plain
