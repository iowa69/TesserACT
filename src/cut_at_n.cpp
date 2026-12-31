// See cut_at_n.h.
#include "cut_at_n.h"

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <sstream>

namespace ts {
namespace cutn {

namespace {
using std::string;
using std::vector;

constexpr size_t npos = string::npos;
bool isN(char c) { return c == 'N' || c == 'n'; }

vector<string> cells(const string& row) {
    vector<string> v;
    for (size_t a = 0;;) {
        const size_t e = row.find('\t', a);
        v.push_back(row.substr(a, e - a));
        if (e == npos) return v;
        a = e + 1;
    }
}
string row(const vector<string>& v) {
    string s;
    for (size_t i = 0; i < v.size(); ++i) s += (i ? "\t" : "") + v[i];
    return s;
}

// NODE_12_length_40310_cov_31.0000_plas_2_circular, 8120 letters, piece 1 -> NODE_12_length_8120_cov_31.0000_cut1_plas_2
string pieceName(const string& contig, size_t length, size_t number) {
    const size_t l = contig.find("_length_"), c = contig.find("_cov_");
    if (l == npos || c == npos || c < l) return contig + "_cut" + std::to_string(number);
    const size_t tag = std::min(contig.find('_', c + 5), contig.size());
    string marks = contig.substr(tag);
    if (const size_t ring = marks.find("_circular"); ring != npos) marks.erase(ring, 9);
    return contig.substr(0, l + 8) + std::to_string(length) + contig.substr(c, tag - c) + "_cut" + std::to_string(number) + marks;
}
}  // namespace

Cuts::Cuts(const vector<string>& texts, const vector<string>& names, size_t least, bool keepLongest) {
    counts_.on = true;
    counts_.contigs = texts.size();
    for (size_t i = 0; i < texts.size(); ++i) {
        const string& t = texts[i];
        first_.push_back(pieces_.size());
        contig_[names[i]] = i;
        if (std::none_of(t.begin(), t.end(), isN)) { pieces_.push_back({i, 0, t.size(), 0, true, names[i]}); continue; }
        ++counts_.cut;
        size_t longest = npos;
        for (size_t from = 0; from < t.size();) {
            if (isN(t[from])) { ++from; ++counts_.open; continue; }
            const size_t to = static_cast<size_t>(std::find_if(t.begin() + static_cast<std::ptrdiff_t>(from), t.end(), isN) - t.begin());
            const size_t number = pieces_.size() - first_[i] + 1;
            pieces_.push_back({i, from, to, number, to - from >= least, pieceName(names[i], to - from, number)});
            if (longest == npos || to - from > pieces_[longest].to - pieces_[longest].from) longest = pieces_.size() - 1;
            from = to;
        }
        if (keepLongest && longest != npos) pieces_[longest].written = true;
        for (size_t p = first_[i]; p < pieces_.size(); ++p) {
            if (pieces_[p].written) { ++counts_.pieces; continue; }
            ++counts_.tooShort;
            counts_.tooShortLetters += pieces_[p].to - pieces_[p].from;
        }
    }
    first_.push_back(pieces_.size());
}

size_t Cuts::find(const string& contig) const {
    const auto it = contig_.find(contig);
    return it == contig_.end() ? npos : it->second;
}

bool Cuts::cut(const string& contig) const {
    const size_t i = find(contig);
    return i != npos && (first_[i] == first_[i + 1] || pieces_[first_[i]].number > 0);
}

const Piece* Cuts::at(size_t contig, size_t letter) const {
    const auto from = pieces_.begin() + static_cast<std::ptrdiff_t>(first_[contig]), to = pieces_.begin() + static_cast<std::ptrdiff_t>(first_[contig + 1]);
    auto it = std::upper_bound(from, to, letter, [](size_t x, const Piece& p) { return x < p.from; });
    if (it == from || letter >= (it - 1)->to) return nullptr;
    return &*(it - 1);
}

vector<string> Cuts::names() const {
    vector<string> v;
    for (const Piece& p : pieces_) if (p.written) v.push_back(p.name);
    return v;
}

bool Cuts::fits(const vector<string>& contigs) const {
    if (contigs.size() != counts_.contigs) return false;
    for (size_t i = 0; i < contigs.size(); ++i) {
        if (first_[i + 1] > first_[i] && pieces_[first_[i + 1] - 1].to > contigs[i].size()) return false;
        for (size_t x = 0, p = first_[i]; x < contigs[i].size(); ++x) {
            while (p < first_[i + 1] && pieces_[p].to <= x) ++p;
            if (isN(contigs[i][x]) == (p < first_[i + 1] && x >= pieces_[p].from)) return false;
        }
    }
    return true;
}

vector<string> Cuts::parts(const vector<string>& contigs) const {
    vector<string> v;
    for (const Piece& p : pieces_) if (p.written) v.push_back(contigs[p.contig].substr(p.from, p.to - p.from));
    return v;
}

vector<string> Cuts::joined(const vector<string>& parts, vector<string> contigs) const {
    size_t next = 0;
    for (const Piece& p : pieces_)
        if (p.written) contigs[p.contig].replace(p.from, p.to - p.from, parts[next++]);
    return contigs;
}

vector<string> Cuts::edits(const vector<string>& rows) const {
    vector<string> out;
    for (const string& r : rows) {
        vector<string> v = cells(r);
        if (v.size() < 6 || !cut(v[0])) { out.push_back(r); continue; }
        const size_t i = find(v[0]), from = std::stoull(v[3]), to = std::stoull(v[4]);
        if (first_[i] == first_[i + 1]) continue;                 // a contig of N alone
        const size_t begin = pieces_[first_[i]].from, end = pieces_[first_[i + 1] - 1].to;                  // with --uncertain-letters N there may be N before and behind
        // Where the letters stood before an edit, or a place without letters: the row goes with the piece there.
        const bool past = v[2].compare(0, 5, "trim_") == 0 || v[2].compare(0, 6, "rename") == 0 || from >= to;
        for (size_t p = first_[i]; p < first_[i + 1]; ++p) {
            const Piece& x = pieces_[p];
            if (!x.written) continue;
            if (past) {
                const size_t place = std::max(std::min(from, end - 1), begin);
                if (place < x.from || place >= x.to) continue;
            } else if (to <= x.from || from >= x.to) continue;
            vector<string> w = v;
            w[0] = x.name;
            const size_t a = (from >= to ? std::min(std::max(from, x.from), x.to) : std::max(from, x.from)) - x.from, b = past ? a + (to - std::min(from, to)) : std::min(to, x.to) - x.from;
            w[3] = std::to_string(a);
            w[4] = std::to_string(b);
            if (!past && b - a < to - from) w[5] = std::to_string(std::min<size_t>(b - a, std::stoull(v[5])));
            out.push_back(row(w));
        }
    }
    return out;
}

vector<string> Cuts::bases(const vector<string>& rows, vector<string>& taken) const {
    vector<string> out;
    for (const string& r : rows) {
        vector<string> v = cells(r);
        if (v.size() < 2 || !cut(v[0])) { out.push_back(r); continue; }
        const size_t letter = std::stoull(v[1]);
        const Piece* p = at(find(v[0]), letter);
        if (!p || !p->written) { taken.push_back(r); continue; }
        v[0] = p->name;
        v[1] = std::to_string(letter - p->from);
        out.push_back(row(v));
    }
    return out;
}

string Cuts::copies(const string& table) const {
    std::istringstream in(table);
    string out;
    for (string l; std::getline(in, l);) {                    // record, side, start, end, piece_letters, segments, changed, open, and with certain ends: concluded, chance
        vector<string> v = cells(l);
        const size_t i = v.size() < 8 ? npos : find(v[0]);
        if (i == npos || !cut(v[0])) { out += l + "\n"; continue; }
        const size_t from = std::stoull(v[2]), to = std::stoull(v[3]), ends = v.size() > 9 ? std::stoull(v[8]) : 0;
        const string chance = v.size() > 9 ? v[9] : "";
        for (size_t p = first_[i]; p < first_[i + 1]; ++p) {
            const Piece& x = pieces_[p];
            if (!x.written || to <= x.from || from >= x.to) continue;
            v[0] = x.name;
            v[2] = std::to_string(std::max(from, x.from) - x.from);
            v[3] = std::to_string(std::min(to, x.to) - x.from);
            v[7] = "-";                                       // its open letters are the cuts
            if (v.size() > 9) {                               // the concluded letters are the outer ones
                const size_t begin = v[1] == "front" ? from : to - ends, end = v[1] == "front" ? from + ends : to, a = std::max(begin, x.from), b = std::min(end, x.to);
                v[8] = std::to_string(a < b ? b - a : 0);
                v[9] = a < b ? chance : "0";
            }
            out += row(v) + "\n";
        }
    }
    return out;
}

string Cuts::place(const string& contig, size_t from, size_t to) const {
    string name = contig;
    if (cut(contig)) {
        const size_t i = find(contig);
        for (size_t p = first_[i]; p < first_[i + 1]; ++p) {
            const Piece& x = pieces_[p];
            if (!x.written || x.to <= from) continue;
            name = x.name;
            from = std::min(std::max(from, x.from), x.to) - x.from;
            to = std::max(from, std::min(std::max(to, x.from), x.to) - x.from);
            break;
        }
    }
    return name + ":" + std::to_string(from) + "-" + std::to_string(to);
}

string Cuts::table(const vector<string>& contigs, const vector<string>& taken, const string& header) const {
    std::ostringstream o;
    const vector<string> head = cells(header);
    o << "contig\tstart\tend\twhat\tname\tletters";
    for (size_t c = 3; c < head.size(); ++c) o << '\t' << head[c];    // of base_certainty.tsv: behind contig, position, action
    o << '\n';
    std::unordered_map<string, vector<string>> known;         // "contig<tab>position" -> its row
    for (const string& r : taken) { vector<string> v = cells(r); known[v[0] + "\t" + v[1]] = std::move(v); }
    const auto rest = [&](const vector<string>* v) { for (size_t c = 3; c < head.size(); ++c) o << '\t' << (v && c < v->size() ? (*v)[c] : string("-")); o << '\n'; };
    vector<const string*> name(counts_.contigs, nullptr);
    for (const auto& x : contig_) name[x.second] = &x.first;
    for (size_t i = 0; i < counts_.contigs; ++i) {
        if (!cut(*name[i])) continue;
        size_t at = 0;
        const auto open = [&](size_t to) {
            for (; at < to; ++at) {
                o << *name[i] << '\t' << at << '\t' << at + 1 << "\tN\t-\tN";
                const auto it = known.find(*name[i] + "\t" + std::to_string(at));
                rest(it == known.end() ? nullptr : &it->second);
            }
        };
        for (size_t p = first_[i]; p < first_[i + 1]; ++p) {
            const Piece& x = pieces_[p];
            open(x.from);
            o << *name[i] << '\t' << x.from << '\t' << x.to << '\t' << (x.written ? "piece\t" + x.name + "\t-" : "too_short\t-\t" + contigs[i].substr(x.from, x.to - x.from));
            rest(nullptr);
            at = x.to;
        }
        open(contigs[i].size());
    }
    return o.str();
}

bool Cuts::agp(const string& path, const vector<string>& names, const vector<string>& scaffolds, string& error) const {
    std::unordered_map<string, const string*> text;
    for (size_t i = 0; i < names.size(); ++i) text[names[i]] = &scaffolds[i];
    std::ifstream in(path);
    std::ostringstream o;
    string object;
    size_t part = 0, unlisted = 0;
    for (string l; std::getline(in, l);) {
        if (l.empty() || l[0] == '#') { o << l << '\n'; continue; }
        vector<string> v = cells(l);
        if (v[0] != object) { object = v[0]; part = unlisted = 0; }
        if (v[4] != "W") { v[3] = std::to_string(++part); o << row(v) << '\n'; continue; }
        const string& s = *text.at(object);
        const size_t a = std::stoull(v[1]) - 1, e = std::stoull(v[2]), contig = find(v[5]);
        const size_t first = std::stoull(v[6]) - 1, last = std::stoull(v[7]) - 1;
        const bool back = v[8] == "-";
        const auto letter = [&](size_t x) { return back ? last - (x - a) : first + (x - a); };           // of the contig
        const auto holder = [&](size_t x) { const Piece* p = contig == npos ? nullptr : at(contig, letter(x)); return p && p->written ? p : nullptr; };
        for (size_t x = a; x < e;) {
            const bool open = isN(s[x]);
            const Piece* p = open ? nullptr : holder(x);
            size_t y = x + 1;
            while (y < e && isN(s[y]) == open && (open || holder(y) == p)) ++y;
            o << object << '\t' << x + 1 << '\t' << y << '\t' << ++part << '\t';
            if (open && (x == 0 || y == s.size())) o << "W\t" << object << "_unlisted_" << ++unlisted << "\t1\t" << y - x << "\t+\n";     // an object neither begins nor ends with a gap
            else if (open) o << "N\t" << y - x << "\tscaffold\tyes\tpaired-ends\n";
            else if (!p) o << "W\t" << object << "_unlisted_" << ++unlisted << "\t1\t" << y - x << "\t+\n";
            else {
                const size_t f = std::min(letter(x), letter(y - 1)) - p->from;
                o << "W\t" << p->name << '\t' << f + 1 << '\t' << f + (y - x) << '\t' << (back ? '-' : '+') << '\n';
            }
            x = y;
        }
    }
    in.close();
    std::ofstream f(path, std::ios::binary);
    f << o.str();
    f.close();
    if (!f) { error = "cannot write " + path; return false; }
    return true;
}

p2::RecordStageResult molecules(const Cuts& cuts, const p2::RecordStageResult& whole, const vector<EmitPiece>& pieces, const vector<size_t>& live,
                                const vector<string>& texts, vector<EmitPiece>& cutPieces) {
    p2::RecordStageResult out = whole;
    out.rows.clear();
    std::unordered_map<size_t, const p2::RecordRow*> rowOf;
    for (const p2::RecordRow& r : whole.rows) rowOf[r.piece] = &r;
    cutPieces.clear();
    out.st.spikein = 0;
    size_t text = 0;
    for (size_t i = 0; i < cuts.pieces().size(); ++i) {
        const Piece& x = cuts.pieces()[i];
        const size_t shown = text;
        text += x.written;
        if (x.contig >= live.size()) break;
        const auto r = rowOf.find(live[x.contig]);
        if (r == rowOf.end()) continue;
        p2::RecordRow row = *r->second;
        const bool first = i == 0 || cuts.pieces()[i - 1].contig != x.contig;
        if (x.number > 0 && first && row.topology == "circular" && out.st.writtenCircular > 0) { --out.st.writtenCircular; ++out.st.writtenLinear; }
        if (!x.written) continue;
        EmitPiece p = pieces[live[x.contig]];
        if (x.number > 0) {
            p2::RecordRow part;
            part.oldTag = row.oldTag;
            part.spikein = row.spikein;
            part.phixFrac = row.phixFrac;
            part.verdict = "-";
            part.topology = "linear";
            part.edit = "cut";
            part.lenBefore = row.lenAfter;
            part.lenAfter = x.to - x.from;
            if (first) part.lr = row.lr;
            row = part;
            p.name = x.name;
            p.seq = texts[shown];
            p.ownFront.clear();
            p.ownBack.clear();
            if (const size_t ring = p.tag.find("_circular"); ring != npos) p.tag.erase(ring, 9);
        }
        row.piece = cutPieces.size();
        out.st.spikein += row.spikein;
        out.rows.push_back(std::move(row));
        cutPieces.push_back(std::move(p));
    }
    return out;
}

void log(const CutAtN& c, size_t least) {
    std::fprintf(stderr, "[cut-at-n] contigs=%zu cut=%zu pieces=%zu letters_n=%zu minimum=%zu too_short=%zu too_short_letters=%zu\n",
                 c.contigs, c.cut, c.pieces, c.open, least, c.tooShort, c.tooShortLetters);
}

}  // namespace cutn
}  // namespace ts
