// See error_pieces.h.
#include "error_pieces.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <tuple>
#include <unordered_map>

#include "graph.h"
#include "memory_plan.h"
#include "rule_count.h"
#include "second_layer_parallel.h"
#include "word_tables.h"
#include "short_pieces.h"
#include "steady_sort.h"
#include "util.h"

namespace ts {
namespace errorpieces {

using std::string;
using std::vector;

namespace {

constexpr int kWord = shortpieces::kWord;      // a new letter is one that makes so many new words in a row
constexpr int kEdge = certainty::Placer::kSure; // nearer to the end of a read a letter says nothing: the placer cuts the read before one that does not fit
constexpr double kMostError = 0.75;            // of a call: a letter drawn from the four at random is wrong so often

int code(char c) { return c == 'A' || c == 'a' ? 0 : c == 'C' || c == 'c' ? 1 : c == 'G' || c == 'g' ? 2 : c == 'T' || c == 't' ? 3 : 4; }

// Calls f(word, first letter) for every word of `n` letters on this strand.
template <class F>
void forward(const string& s, int n, F f) {
    const uint64_t mask = (uint64_t{1} << (2 * n)) - 1;
    uint64_t w = 0;
    int have = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        const int x = code(s[i]);
        if (x > 3) { have = 0; continue; }
        w = ((w << 2) | static_cast<uint64_t>(x)) & mask;
        if (++have >= n) f(w, i + 1 - static_cast<size_t>(n));
    }
}

// The same for the words of both strands, each as the smaller one of the two, as Placer::words() gives them.
template <class F>
void smaller(const string& s, int n, F f) {
    const uint64_t mask = (uint64_t{1} << (2 * n)) - 1;
    uint64_t a = 0, b = 0;
    int have = 0;
    for (const char c : s) {
        const int x = code(c);
        if (x > 3) { have = 0; continue; }
        a = ((a << 2) | static_cast<uint64_t>(x)) & mask;
        b = (b >> 2) | (static_cast<uint64_t>(3 - x) << (2 * (n - 1)));
        if (++have >= n) f(std::min(a, b));
    }
}

void once(vector<uint64_t>& words) {
    ::steady::sort(words.begin(), words.end());
    words.erase(std::unique(words.begin(), words.end()), words.end());
}

// Shares of the second version, close together at both ends, with the width that each stands for. They are the steps of an integral, not a limit:
// neighbours differ by 4 %, and the first stands for all shares below 1e-5, a molecule in a hundred thousand.
struct Shares {
    vector<double> x, width;
    Shares() {
        constexpr int n = 300;
        vector<double> edge(1, 0);
        for (int i = 0; i <= n; ++i) edge.push_back(1e-5 * std::pow(0.5 / 1e-5, static_cast<double>(i) / n));
        for (int i = n; i >= 0; --i) edge.push_back(1 - edge[static_cast<size_t>(i)]);
        for (size_t i = 1; i < edge.size(); ++i)
            if (edge[i] > edge[i - 1]) { x.push_back((edge[i] + edge[i - 1]) / 2); width.push_back(edge[i] - edge[i - 1]); }
    }
};

// log of the mean over all shares s of prod((1 - s) one[j] + s two[j]); the inputs are logs.
double mixed(const vector<double>& one, const vector<double>& two) {
    static const Shares shares;
    vector<double> sum(shares.x.size());
    double top = -1e300;
    for (size_t i = 0; i < sum.size(); ++i) {
        const double a = std::log1p(-shares.x[i]), b = std::log(shares.x[i]);
        double all = std::log(shares.width[i]);
        for (size_t j = 0; j < one.size(); ++j) {
            const double p = a + one[j], q = b + two[j];
            all += std::max(p, q) + std::log1p(std::exp(-std::fabs(p - q)));
        }
        sum[i] = all;
        top = std::max(top, all);
    }
    double total = 0;
    for (const double x : sum) total += std::exp(x - top);
    return top + std::log(total);
}

}  // namespace

namespace {

// Is this word one of them? Most of those asked about are not: a bit for each that is, by its hash, answers that from the cache.
class Among {
public:
    explicit Among(vector<uint64_t> words) : words_(std::move(words)) {
        once(words_);
        if (memplan::lean()) words_.shrink_to_fit();
        while (size_ < 40 && size_t{1} << size_ < 16 * words_.size()) ++size_;
        bits_.assign(size_t{1} << (size_ - 6), 0);
        for (const uint64_t w : words_) { const size_t b = bitOf(w); bits_[b / 64] |= uint64_t{1} << (b % 64); }
    }
    bool empty() const { return words_.empty(); }
    bool maybe(uint64_t w) const { const size_t b = bitOf(w); return bits_[b / 64] >> (b % 64) & 1; }
    bool operator()(uint64_t w) const { return maybe(w) && std::binary_search(words_.begin(), words_.end(), w); }
private:
    size_t bitOf(uint64_t w) const { return static_cast<size_t>((w * 0x9E3779B97F4A7C15ULL) >> (64 - size_)); }
    vector<uint64_t> words_, bits_;
    int size_ = 10;
};

}  // namespace

vector<Twin> twins(const vector<string>& hosts, const vector<string>& pieces, int threads) {
    vector<Twin> out(pieces.size());
    struct Word { uint32_t piece, at; };                         // piece * 2 + strand
    using Words = ValuesOf<uint64_t, Word>;
    vector<Words::Item> given;
    vector<string> turned(pieces.size());
    for (size_t i = 0; i < pieces.size(); ++i) {
        turned[i] = reverseComplement(pieces[i]);
        for (int d = 0; d < 2; ++d) forward(d ? turned[i] : pieces[i], kWord, [&](uint64_t w, size_t at) { given.push_back({w, {static_cast<uint32_t>(2 * i + static_cast<size_t>(d)), static_cast<uint32_t>(at)}}); });
    }
    const Words words(given, threads);
    vector<uint64_t> all;
    all.reserve(given.size());
    for (const auto& x : given) all.push_back(x.key);
    vector<Words::Item>().swap(given);
    const Among ofPiece(std::move(all));
    struct Lie { size_t piece, host, at; };                      // piece * 2 + strand
    vector<vector<Lie>> found(hosts.size());
    secondlayer::parallel(hosts.size(), threads, [&](size_t h) {
        vector<Lie>& lies = found[h];
        forward(hosts[h], kWord, [&](uint64_t w, size_t at) {
            if (!ofPiece.maybe(w)) return;
            words.each(w, [&](const Word& s) {
                const size_t n = pieces[s.piece / 2].size();
                if (at < s.at || at - s.at + n > hosts[h].size()) return;
                if (!lies.empty() && lies.back().piece == s.piece && lies.back().at == at - s.at) return;
                lies.push_back({s.piece, h, at - s.at});
            });
        });
    });
    vector<Lie> lies;
    for (auto& f : found) lies.insert(lies.end(), f.begin(), f.end());
    ::steady::sort(lies.begin(), lies.end(), [](const Lie& a, const Lie& b) { return a.piece != b.piece ? a.piece < b.piece : a.host != b.host ? a.host < b.host : a.at < b.at; });
    vector<size_t> longest(pieces.size(), 0);                    // record of the first stand
    vector<size_t> first;                                        // of the lies of each piece
    for (size_t l = 0; l < lies.size(); ++l) if (!l || lies[l].piece / 2 != lies[l - 1].piece / 2) first.push_back(l);
    first.push_back(lies.size());
    secondlayer::parallel(first.size() - 1, threads, [&](size_t f) { for (size_t l = first[f]; l < first[f + 1]; ++l) {
        if (l && lies[l].piece == lies[l - 1].piece && lies[l].host == lies[l - 1].host && lies[l].at == lies[l - 1].at) continue;
        const size_t i = lies[l].piece / 2, n = pieces[i].size();
        const bool back = lies[l].piece & 1;
        const string &p = back ? turned[i] : pieces[i], &h = hosts[lies[l].host];
        Twin t, &best = out[i];
        t.stands.push_back({lies[l].host, back, lies[l].at});
        for (size_t x = 0; x < n; ++x) {
            const int a = code(p[x]), b = code(h[lies[l].at + x]);
            if (b > 3) t.open = true;
            else if (a != b) t.sites.push_back(back ? n - 1 - x : x);
        }
        if (back) std::reverse(t.sites.begin(), t.sites.end());
        if (!best.stands.empty() && t.sites == best.sites && t.open == best.open) { best.stands.push_back(t.stands[0]); longest[i] = std::max(longest[i], h.size()); }
        else if (best.stands.empty() || t.sites.size() < best.sites.size() || (t.sites.size() == best.sites.size() && h.size() > longest[i])) { best = t; longest[i] = h.size(); }
    } });
    return out;
}

Verdict weigh(vector<Call> calls, size_t sites, size_t length, const certainty::Calibration& c) {
    Verdict v;
    ::steady::sort(calls.begin(), calls.end(), [](const Call& a, const Call& b) { return a.molecule != b.molecule ? a.molecule < b.molecule : a.site < b.site; });
    // For every site and molecule the log chance of its calls when the molecule is of the record, and when it is of the piece. `hard`: the
    // calls of that strand show the piece's letter by themselves, though the molecule is of the record [0], or the other way round [1]; all of
    // them (0), or the weak ones (1).
    struct Heard { double host = 0, piece = 0, hard[2][2][2] = {}; bool any = false; };
    vector<vector<double>> one(sites), two(sites), hard[2][2][2];
    for (auto& r : hard) for (auto& a : r) for (auto& b : a) b.assign(sites, {});
    vector<double> allOne, allTwo;
    bool weakThere = false;
    vector<int> shown(sites, 0);                                 // by site: molecules with the letter of the piece
    for (size_t i = 0; i < calls.size();) {
        size_t j = i;
        vector<Heard> h(sites);
        bool ofPiece = false, ofHost = false;
        int strand[2] = {0, 0};
        for (; j < calls.size() && calls[j].molecule == calls[i].molecule; ++j) {
            const Call& o = calls[j];
            const double e = std::min(kMostError, c.error[static_cast<size_t>(std::max(0, std::min(certainty::kMaxQuality, o.quality)))]);
            const bool weak = c.weak(static_cast<size_t>(std::max(0, o.quality)));
            Heard& s = h[static_cast<size_t>(o.site)];
            const double asHost = std::log(o.host ? 1 - e : e / 3), asPiece = std::log(o.piece ? 1 - e : e / 3);
            const double itself[2] = {std::log(o.piece ? 1.0 : 1e-9), std::log(o.host ? 1.0 : 1e-9)};
            s.any = true;
            s.host += asHost;
            s.piece += asPiece;
            for (int d = 0; d < 2; ++d) for (int w = 0; w < 2; ++w) for (int r = 0; r < 2; ++r) s.hard[r][d][w] += d == o.strand && (!w || weak) ? itself[r] : r ? asPiece : asHost;
            weakThere = weakThere || weak;
            ofPiece = ofPiece || o.piece;
            ofHost = ofHost || o.host;
            shown[static_cast<size_t>(o.site)] += o.piece;
            strand[o.strand & 1] += o.piece;
        }
        i = j;
        double host = 0, piece = 0;
        for (size_t s = 0; s < sites; ++s) {
            if (!h[s].any) continue;
            const double low = std::log(c.molecule / 3), high = std::log1p(-c.molecule);   // an error of the copying, which both mates show
            const auto either = [&](double right, double wrong) { const double a = high + right, b = low + wrong; return std::max(a, b) + std::log1p(std::exp(-std::fabs(a - b))); };
            const double x = either(h[s].host, h[s].piece), y = either(h[s].piece, h[s].host);
            one[s].push_back(x);
            two[s].push_back(y);
            for (int r = 0; r < 2; ++r) for (int d = 0; d < 2; ++d) for (int w = 0; w < 2; ++w) hard[r][d][w][s].push_back(h[s].hard[r][d][w]);
            host += x;
            piece += y;
        }
        allOne.push_back(host);
        allTwo.push_back(piece);
        if (ofPiece) { ++v.with; for (int d = 0; d < 2; ++d) v.strands[d] += strand[d] > 0; }
        else if (ofHost) ++v.against;
    }
    if (std::count(shown.begin(), shown.end(), 0) > 0) return v; // nobody shows what the piece says: nothing is known
    v.asked = true;
    // One version: every letter for itself was misread, by chance or because a strand is hard to read there. That is the letter of the piece, or
    // that of the record: before the reads are heard neither is more likely.
    const double second = std::log(c.second / 3), plain = std::log(std::max(1e-9, 1 - c.second - 2 * c.strandSite - (weakThere ? 2 * c.weakSite : 0)));
    const auto added = [](const vector<double>& ways) {
        const double top = *std::max_element(ways.begin(), ways.end());
        double sum = 0;
        for (const double x : ways) sum += std::exp(x - top);
        return top + std::log(sum);
    };
    const auto alone = [&](const vector<double>& calls, int r, size_t s) {
        vector<double> ways{plain};
        for (const double x : calls) ways[0] += x;
        for (int d = 0; d < 2; ++d) for (int w = 0; w < 2; ++w) if (!w || weakThere) ways.push_back(std::log((w ? c.weakSite : c.strandSite) / 3) + mixed(calls, hard[r][d][w][s]));
        return added(ways);
    };
    double single = 0, best = -1e300;
    for (size_t s = 0; s < sites; ++s) {
        const double chance = alone(one[s], 0, s);
        single += chance;
        best = std::max(best, added({second + mixed(one[s], two[s]), alone(two[s], 1, s)}) - chance);     // this letter is real, whatever the others are
    }
    // Two versions: the first letter where they differ is as rare as such places are; near it others are no surprise.
    const double more = -static_cast<double>(sites - 1) * std::log(3.0 * static_cast<double>(length));
    best = std::max(best, second + more + mixed(allOne, allTwo) - single);
    v.real = best / std::log(10.0);
    return v;
}

vector<Verdict> judge(const vector<string>& hosts, const vector<string>& pieces, const vector<Twin>& twins,
                      const vector<certainty::Library>& libraries, const certainty::Calibration& c, size_t readLength, int threads) {
    vector<Verdict> out(pieces.size());
    // The reads are laid on the records and on the pieces, these with what the record has around them, as far as a read reaches: a read of the
    // piece finds its own place, however many letters differ. Only reads that the placer would look for in such a stretch are laid out.
    vector<string> texts = hosts;
    struct Version { size_t piece; Stand stand; size_t from; };  // from: where it begins on the record
    vector<Version> versions;
    vector<uint64_t> around;
    // Every word stands in the record and in the piece, on both strands, and nobody asks for the larger one of the two: a tenth is left of them in --meta.
    const bool lean = memplan::lean();
    size_t many = size_t{1} << 24;
    const auto gather = [&](const string& s) {
        smaller(s, certainty::Placer::kWord, [&](uint64_t w) { around.push_back(w); });
        if (around.size() < many) return;
        once(around);
        many = std::max(many, 2 * around.size());
    };
    struct Here { size_t at, piece, stand; };
    vector<vector<Here>> onHost(hosts.size());
    size_t widest = 0;
    for (size_t i = 0; i < pieces.size(); ++i) {
        if (!twins[i].ask()) continue;
        const string back = reverseComplement(pieces[i]);
        widest = std::max(widest, back.size());
        for (size_t k = 0; k < twins[i].stands.size(); ++k) {
            const Stand& t = twins[i].stands[k];
            const string &h = hosts[t.record], &p = t.turned ? back : pieces[i];
            const size_t from = t.at > readLength ? t.at - readLength : 0, to = std::min(h.size(), t.at + p.size() + readLength);
            onHost[t.record].push_back({t.at, i, k});
            versions.push_back({i, t, from});
            texts.push_back(h.substr(from, t.at - from) + p + h.substr(t.at + p.size(), to - t.at - p.size()));
            if (lean) { gather(h.substr(from, to - from)); gather(texts.back()); continue; }
            for (const string& s : {h.substr(from, to - from), texts.back()}) for (const string& d : {s, reverseComplement(s)}) forward(d, certainty::Placer::kWord, [&](uint64_t w, size_t) { around.push_back(w); });
        }
    }
    const Among near(std::move(around));
    if (near.empty()) return out;
    for (auto& v : onHost) ::steady::sort(v.begin(), v.end(), [](const Here& a, const Here& b) { return std::tie(a.at, a.piece, a.stand) < std::tie(b.at, b.piece, b.stand); });
    const certainty::Placer placer(texts, std::max(1, threads));
    struct Said { size_t piece; uint64_t first, second; Call call; };
    vector<vector<Said>> part(static_cast<size_t>(std::max(1, threads)));
    const auto isNear = [&](const certainty::Read& read, vector<uint64_t>& words) {
        certainty::Placer::words(read, words);
        return std::any_of(words.begin(), words.end(), [&](uint64_t w) { return near(w); });
    };
    certainty::eachPair(libraries, std::max(1, threads), 0, [&](size_t pair, const certainty::Read& first, const certainty::Read& second, int worker) {
        vector<uint64_t> words;
        if (!isNear(first, words) && !isNear(second, words)) return;
        const certainty::Read* read[2] = {&first, &second};
        vector<certainty::Place> places[2];
        uint64_t five[2] = {0, 0};                               // where the two reads begin on a record: copies of one molecule share both
        for (int m = 0; m < 2; ++m) {
            if (read[m]->seq.empty()) continue;
            placer.places(*read[m], places[m]);
            for (certainty::Place p : places[m]) {
                long long start = p.start;
                if (p.record >= hosts.size()) { const Version& v = versions[p.record - hosts.size()]; p.record = static_cast<uint32_t>(v.stand.record); start += static_cast<long long>(v.from); }
                const uint64_t key = (static_cast<uint64_t>(p.record) + 1) << 34 | static_cast<uint64_t>(start + (1 << 20) + (p.reverse ? static_cast<int>(read[m]->seq.size()) : 0)) << 1 | p.reverse;
                if (!five[m] || key < five[m]) five[m] = key;
            }
        }
        const bool alone = !five[0] || !five[1];                 // of a single read nobody knows whether it is a copy
        const uint64_t one = alone ? pair : std::min(five[0], five[1]), two = alone ? ~uint64_t{0} : std::max(five[0], five[1]);
        vector<std::pair<size_t, size_t>> heard;                 // piece and letter that this read has spoken about
        vector<uint8_t> worth;                                   // of the letters of the read at hand
        for (int m = 0; m < 2; ++m) {
            const int n = static_cast<int>(read[m]->seq.size());
            certainty::worths(*read[m], c, worth);               // c.error[] is learned by this, not always by the quality in the file
            heard.clear();
            const auto listen = [&](const certainty::Place& p, size_t piece, const Stand& t, long long start) {   // start: on the record
                const string& own = pieces[piece];
                for (size_t s = 0; s < twins[piece].sites.size(); ++s) {
                    const size_t x = twins[piece].sites[s], at = t.at + (t.turned ? own.size() - 1 - x : x);
                    const int i = static_cast<int>(static_cast<long long>(at) - start);
                    if (i < std::max<int>(kEdge, p.lo) || i >= std::min<int>(n - kEdge, p.hi)) continue;
                    const size_t raw = static_cast<size_t>(p.reverse ? n - 1 - i : i);
                    int b = code(read[m]->seq[raw]);
                    if (b > 3 || std::find(heard.begin(), heard.end(), std::make_pair(piece, s)) != heard.end()) continue;
                    bool elsewhere = false;                      // the letter belongs to a place that fits better
                    for (const certainty::Place& q : places[m]) {
                        const size_t there = q.reverse ? static_cast<size_t>(n) - 1 - raw : raw;
                        elsewhere = elsewhere || (q.score > p.score && there >= q.lo && there < q.hi);
                    }
                    if (elsewhere) continue;
                    if (p.reverse) b = 3 - b;                    // along the record
                    Call o;
                    o.site = static_cast<int>(s);
                    o.piece = b == (t.turned ? 3 - code(own[x]) : code(own[x]));
                    o.host = b == code(hosts[t.record][at]);
                    o.quality = worth[raw];
                    o.strand = (p.reverse != 0) != t.turned;     // along the piece
                    heard.push_back({piece, s});
                    part[static_cast<size_t>(worker)].push_back({piece, one, two, o});
                }
            };
            for (const certainty::Place& p : places[m]) {
                if (p.record >= hosts.size()) { const Version& v = versions[p.record - hosts.size()]; listen(p, v.piece, v.stand, p.start + static_cast<long long>(v.from)); continue; }
                const auto& here = onHost[p.record];
                const size_t from = static_cast<size_t>(std::max(0, p.start)), to = static_cast<size_t>(std::max(0, p.start + n));
                for (auto it = std::lower_bound(here.begin(), here.end(), from > widest ? from - widest : size_t{0}, [](const Here& a, size_t x) { return a.at < x; }); it != here.end() && it->at < to; ++it)
                    listen(p, it->piece, twins[it->piece].stands[it->stand], p.start);
            }
        }
    });
    vector<Said> all;
    for (auto& v : part) { all.insert(all.end(), v.begin(), v.end()); v.clear(); v.shrink_to_fit(); }
    ::steady::sort(all.begin(), all.end(), [](const Said& a, const Said& b) {
        return std::tie(a.piece, a.first, a.second, a.call.site, a.call.quality, a.call.strand, a.call.piece, a.call.host) <
               std::tie(b.piece, b.first, b.second, b.call.site, b.call.quality, b.call.strand, b.call.piece, b.call.host);
    });
    vector<size_t> first;                                        // of what was said about each piece
    for (size_t i = 0; i < all.size(); ++i) if (!i || all[i].piece != all[i - 1].piece) first.push_back(i);
    secondlayer::parallel(first.size(), threads, [&](size_t f) {
        const size_t i = first[f];
        size_t j = i, molecule = 0;
        vector<Call> calls;
        for (; j < all.size() && all[j].piece == all[i].piece; ++j) {
            molecule += j > i && (all[j].first != all[j - 1].first || all[j].second != all[j - 1].second);
            calls.push_back(all[j].call);
            calls.back().molecule = molecule;
        }
        const size_t k = all[i].piece;
        out[k] = weigh(std::move(calls), twins[k].sites.size(), pieces[k].size(), c);
    });
    return out;
}

vector<char> misread(const vector<string>& records, const vector<char>& ring, const vector<string>& pieces, const vector<char>& skip,
                     const vector<certainty::Library>& libraries, const certainty::Calibration& c, size_t readLength, int threads, Asked& st) {
    util::Timer time;
    vector<char> out(pieces.size(), 0);
    if (!c.usable) { st.idle = "this library taught no calibration"; return out; }
    vector<string> ask;
    for (size_t i = 0; i < pieces.size(); ++i) if ((skip.empty() || !skip[i]) && st.known.emplace(pieces[i], false).second) ask.push_back(pieces[i]);
    st.pieces += ask.size();
    if (!ask.empty()) {
        vector<string> hosts = records;
        for (size_t h = 0; h < hosts.size(); ++h) {
            if (hosts[h].size() < 2 * readLength) hosts[h].clear();
            else if (h < ring.size() && ring[h]) hosts[h] += records[h].substr(0, 2 * readLength);
        }
        const vector<Twin> t = twins(hosts, ask, threads);
        const vector<Verdict> v = judge(hosts, ask, t, libraries, c, readLength, threads);
        for (size_t i = 0; i < ask.size(); ++i) {
            st.like += t[i].ask();
            st.asked += v[i].asked;
            if (!v[i].error()) continue;
            ++st.errors;
            st.letters += ask[i].size();
            st.known[ask[i]] = true;
        }
    }
    for (size_t i = 0; i < pieces.size(); ++i) if (skip.empty() || !skip[i]) out[i] = st.known[pieces[i]];
    st.seconds += time.elapsed();
    return out;
}

Asked clearIslands(UnitigGraph& graph, vector<certainty::Library> libraries, size_t readLength, int threads, const std::function<void(vector<certainty::Library>&)>& keep) {
    util::Timer time;
    Asked st;
    vector<string> records(graph.nodes.size()), pieces;
    vector<char> ring(graph.nodes.size(), 0);
    vector<uint32_t> of;
    const size_t shared = static_cast<size_t>(graph.k() - 1);
    for (uint32_t u = 0; u < graph.nodes.size(); ++u) {
        const Unitig& n = graph.nodes[u];
        if (n.deleted) continue;
        if (n.ends[0].empty() && n.ends[1].empty() && n.seq.size() < 2 * readLength) { of.push_back(u); pieces.push_back(n.seq); continue; }
        records[u] = n.seq;
        for (const Link& l : graph.exits(u, 0)) ring[u] = ring[u] || (l.to == u && UnitigGraph::enterOrient(l) == 0);
        if (ring[u]) records[u].resize(n.seq.size() - std::min(n.seq.size(), shared));
    }
    // Is anybody like a record at all? The library is read for them alone.
    size_t like = 0;
    for (const Twin& t : twins(records, pieces, threads)) like += t.ask();
    if (like) {
        if (keep) keep(libraries);
        vector<string> texts;
        for (const string& r : records) if (r.size() >= 2 * readLength) texts.push_back(r);
        const vector<char> wrong = misread(records, ring, pieces, {}, libraries, certainty::learn(texts, libraries, threads), readLength, threads, st);
        for (size_t i = 0; i < pieces.size(); ++i) if (wrong[i]) graph.deleteNode(of[i]);
        fired::add(fired::ErrorIslands, static_cast<size_t>(std::count(wrong.begin(), wrong.end(), 1)));
    } else st.pieces = pieces.size();
    st.seconds = time.elapsed();
    return st;
}

void log(const char* where, const Asked& st) {
    if (!st.idle.empty()) { std::fprintf(stderr, "[error-pieces] where=%s idle=%s\n", where, st.idle.c_str()); return; }
    std::fprintf(stderr, "[error-pieces] where=%s pieces=%zu like_a_record=%zu judged=%zu errors=%zu letters=%zu seconds=%.1f\n", where, st.pieces, st.like, st.asked, st.errors, st.letters, st.seconds);
}

}  // namespace errorpieces
}  // namespace ts
