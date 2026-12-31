#include "report_graph_view.h"
#include "steady_sort.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "envflags.h"
#include "util.h"

namespace ts {
namespace report_graph_view {

namespace {

// Plastr's layout and painter, cut into pieces a compiler accepts as string literals.
const char* const kDrawJs[] = {
#include "plastr_draw_js.inc"
};

struct Segment {
    std::string name;
    std::string seq;
    std::size_t length = 0;
    double depth = -1.0;   // < 0: the file gives none
    double gc = -1.0;
};
struct Link { std::size_t from, to; char fromO, toO; long overlap; };
struct Walk { std::string name; std::vector<std::size_t> segs; };   // which segments a contig uses
struct Graph { std::vector<Segment> segs; std::vector<Link> links; std::vector<Walk> walks; };

std::vector<std::string> fields(const std::string& line) {
    std::vector<std::string> f;
    std::size_t at = 0;
    for (;;) {
        const std::size_t t = line.find('\t', at);
        f.push_back(line.substr(at, t == std::string::npos ? std::string::npos : t - at));
        if (t == std::string::npos) return f;
        at = t + 1;
    }
}

double gcOf(const std::string& s) {
    std::size_t gc = 0, known = 0;
    for (char c : s) {
        if (c == 'G' || c == 'C' || c == 'g' || c == 'c') { ++gc; ++known; }
        else if (c != 'N' && c != 'n') ++known;
    }
    return known ? static_cast<double>(gc) / static_cast<double>(known) : -1.0;
}

bool readGfa(const std::string& path, Graph& g) {
    std::ifstream in(path, std::ios::binary);
    if (!in) return false;
    std::unordered_map<std::string, std::size_t> at;
    std::vector<std::vector<std::string>> links, walks;
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.size() < 2 || line[1] != '\t') continue;
        if (line[0] == 'S') {
            std::vector<std::string> f = fields(line);
            if (f.size() < 3 || at.count(f[1])) continue;
            Segment s;
            s.name = f[1];
            if (f[2] != "*") s.seq = std::move(f[2]);
            s.length = s.seq.size();
            double kmers = -1.0;
            for (std::size_t i = 3; i < f.size(); ++i) {
                const std::string& t = f[i];
                if (t.compare(0, 5, "LN:i:") == 0) s.length = std::strtoull(t.c_str() + 5, nullptr, 10);
                else if (t.compare(0, 5, "dp:f:") == 0 || t.compare(0, 5, "DP:f:") == 0) s.depth = std::strtod(t.c_str() + 5, nullptr);
                else if (t.compare(0, 5, "KC:i:") == 0 || t.compare(0, 5, "RC:i:") == 0) kmers = std::strtod(t.c_str() + 5, nullptr);
            }
            if (s.depth < 0 && kmers >= 0 && s.length > 0) s.depth = kmers / static_cast<double>(s.length);
            s.gc = gcOf(s.seq);
            at[s.name] = g.segs.size();
            g.segs.push_back(std::move(s));
        } else if (line[0] == 'L') {
            links.push_back(fields(line));
        } else if (line[0] == 'P') {
            walks.push_back(fields(line));
        }
    }
    for (const auto& f : links) {
        if (f.size() < 5 || f[2].empty() || f[4].empty()) continue;
        const auto a = at.find(f[1]), b = at.find(f[3]);
        if (a == at.end() || b == at.end()) continue;
        g.links.push_back({a->second, b->second, f[2][0], f[4][0], f.size() > 5 ? std::strtol(f[5].c_str(), nullptr, 10) : 0});
    }
    for (const auto& f : walks) {
        if (f.size() < 3) continue;
        Walk w;
        w.name = f[1];
        std::size_t i = 0;
        while (i < f[2].size()) {
            std::size_t e = f[2].find_first_of(",;", i);
            if (e == std::string::npos) e = f[2].size();
            if (e > i + 1) {
                const auto s = at.find(f[2].substr(i, e - i - 1));
                if (s != at.end()) w.segs.push_back(s->second);
            }
            i = e + 1;
        }
        if (!w.segs.empty()) g.walks.push_back(std::move(w));
    }
    return true;
}

bool holds(const std::string& name, const char* tag) {
    const std::size_t n = std::strlen(tag);
    for (std::size_t p = name.find(tag); p != std::string::npos; p = name.find(tag, p + 1))
        if ((p == 0 || name[p - 1] == '_') && (p + n == name.size() || name[p + n] == '_')) return true;
    return false;
}

constexpr int kWord = 31;
constexpr std::uint64_t kNoWord = ~0ULL;

int code(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

// Calls f(word) for each position of `s` (a closed molecule: over its end as well); a word is the
// smaller of itself and its reverse complement.
template <class F>
void words(const std::string& s, bool closed, F f) {
    const std::uint64_t mask = (1ULL << (2 * kWord)) - 1;
    std::uint64_t fw = 0, rv = 0;
    int have = 0;
    const std::size_t n = s.size() + (closed && s.size() >= static_cast<std::size_t>(kWord) ? kWord - 1 : 0);
    for (std::size_t i = 0; i < n; ++i) {
        const int c = code(s[i < s.size() ? i : i - s.size()]);
        if (c < 0) { have = 0; continue; }
        fw = ((fw << 2) | static_cast<std::uint64_t>(c)) & mask;
        rv = (rv >> 2) | (static_cast<std::uint64_t>(3 - c) << (2 * (kWord - 1)));
        if (++have >= kWord) f(std::min(fw, rv));
    }
}

// The graph file has a P line only for a contig whose walk spells it letter by letter. The others
// are placed by their sequence: a segment belongs to a contig that holds more than half of the
// words taken from it at even distances.
std::vector<Walk> placeBySequence(const Graph& g, const std::vector<std::string>& names,
                                  const std::vector<std::string>& seqs, const std::vector<std::size_t>& which) {
    constexpr std::size_t kPerSegment = 48;
    std::vector<std::pair<std::uint64_t, std::uint32_t>> index;   // word -> segment
    std::vector<std::uint32_t> taken(g.segs.size(), 0);
    for (std::size_t i = 0; i < g.segs.size(); ++i) {
        const std::string& s = g.segs[i].seq;
        if (s.size() < static_cast<std::size_t>(kWord)) continue;
        const std::size_t room = s.size() - kWord + 1, n = std::min(room, kPerSegment);
        std::vector<std::uint64_t> mine;
        for (std::size_t j = 0; j < n; ++j) {
            const std::size_t p = n == 1 ? 0 : j * (room - 1) / (n - 1);
            words(s.substr(p, kWord), false, [&](std::uint64_t w) { mine.push_back(w); });
        }
        ::steady::sort(mine.begin(), mine.end());
        mine.erase(std::unique(mine.begin(), mine.end()), mine.end());
        taken[i] = static_cast<std::uint32_t>(mine.size());
        for (std::uint64_t w : mine) index.emplace_back(w, static_cast<std::uint32_t>(i));
    }
    ::steady::sort(index.begin(), index.end());
    std::vector<Walk> out;
    std::vector<std::uint32_t> found(g.segs.size(), 0);
    std::vector<char> seen(index.size(), 0);
    for (std::size_t c : which) {
        std::vector<std::size_t> hit;
        const bool closed = holds(names[c], "circular");
        words(seqs[c], closed, [&](std::uint64_t w) {
            for (auto it = std::lower_bound(index.begin(), index.end(), std::make_pair(w, std::uint32_t(0)));
                 it != index.end() && it->first == w; ++it) {
                const std::size_t k = static_cast<std::size_t>(it - index.begin());
                if (seen[k]) continue;
                seen[k] = 1;
                hit.push_back(k);
                ++found[it->second];
            }
        });
        Walk w;
        w.name = names[c];
        for (std::size_t k : hit) {
            const std::uint32_t s = index[k].second;
            seen[k] = 0;
            if (found[s] == 0) continue;
            if (2 * found[s] > taken[s] && g.segs[s].length <= 2 * seqs[c].size() + 1000) w.segs.push_back(s);
            found[s] = 0;
        }
        ::steady::sort(w.segs.begin(), w.segs.end());
        out.push_back(std::move(w));
    }
    return out;
}

// What is left: a contig that is the smaller part of a segment, for it was opened there or ends there. It gets the segment that holds most of the
// words taken from it, if that is more than half of them. A contig that was joined from parts of several segments has no such one: it gets the
// segments that hold more than half of its words together, each of them at least an eighth of the words that the others do not hold.
void placeInside(const Graph& g, const std::vector<std::string>& seqs, const std::vector<std::size_t>& which, std::vector<Walk>& walks) {
    constexpr std::size_t kPerContig = 48, kParts = 8;
    static_assert(kPerContig <= 64, "a word of a contig is one bit");
    struct Part { std::uint64_t held; std::size_t segment; };
    const auto count = [](std::uint64_t held) { return static_cast<std::uint32_t>(__builtin_popcountll(held)); };
    std::vector<std::pair<std::uint64_t, std::uint64_t>> index;   // word -> walk and which of its words
    std::vector<std::uint32_t> taken(walks.size(), 0);
    for (std::size_t i = 0; i < walks.size(); ++i) {
        const std::string& s = seqs[which[i]];
        if (!walks[i].segs.empty() || s.size() < static_cast<std::size_t>(kWord)) continue;
        const std::size_t room = s.size() - kWord + 1, n = std::min(room, kPerContig);
        std::vector<std::uint64_t> mine;
        for (std::size_t j = 0; j < n; ++j) words(s.substr(n == 1 ? 0 : j * (room - 1) / (n - 1), kWord), false, [&](std::uint64_t w) { mine.push_back(w); });
        ::steady::sort(mine.begin(), mine.end());
        mine.erase(std::unique(mine.begin(), mine.end()), mine.end());
        taken[i] = static_cast<std::uint32_t>(mine.size());
        for (std::size_t j = 0; j < mine.size(); ++j) index.emplace_back(mine[j], static_cast<std::uint64_t>(i) << 6 | j);
    }
    if (index.empty()) return;
    ::steady::sort(index.begin(), index.end());
    std::vector<std::uint32_t> best(walks.size(), 0);
    std::vector<std::uint64_t> found(walks.size(), 0);
    std::vector<std::size_t> in(walks.size(), 0);
    std::unordered_map<std::uint32_t, std::vector<Part>> parts;   // only of contigs that no segment holds so far
    for (std::size_t s = 0; s < g.segs.size(); ++s) {
        std::vector<std::uint32_t> hit;
        words(g.segs[s].seq, false, [&](std::uint64_t w) {
            for (auto it = std::lower_bound(index.begin(), index.end(), std::make_pair(w, std::uint64_t(0))); it != index.end() && it->first == w; ++it) {
                const std::uint32_t i = static_cast<std::uint32_t>(it->second >> 6);
                if (!found[i]) hit.push_back(i);
                found[i] |= std::uint64_t(1) << (it->second & 63);
            }
        });
        for (const std::uint32_t i : hit) {
            const std::uint64_t held = found[i];
            found[i] = 0;
            if (count(held) > best[i]) { best[i] = count(held); in[i] = s; }
            if (2 * best[i] > taken[i]) { parts.erase(i); continue; }
            // A copy of what another segment holds says nothing new; of the others the largest are kept.
            std::vector<Part>& p = parts[i];
            if (std::any_of(p.begin(), p.end(), [&](const Part& x) { return (held & ~x.held) == 0; })) continue;
            p.erase(std::remove_if(p.begin(), p.end(), [&](const Part& x) { return (x.held & ~held) == 0; }), p.end());
            p.push_back({held, s});
            if (p.size() > kParts) p.erase(std::min_element(p.begin(), p.end(), [&](const Part& x, const Part& y) { return count(x.held) < count(y.held); }));
        }
    }
    for (std::size_t i = 0; i < walks.size(); ++i) {
        if (2 * best[i] > taken[i]) { walks[i].segs.push_back(in[i]); continue; }
        const auto of = parts.find(static_cast<std::uint32_t>(i));
        if (of == parts.end()) continue;
        std::vector<std::size_t> segs;
        std::uint64_t held = 0;
        for (;;) {
            const auto next = std::max_element(of->second.begin(), of->second.end(), [&](const Part& x, const Part& y) { return count(x.held & ~held) < count(y.held & ~held); });
            const std::uint32_t more = count(next->held & ~held);
            if (more == 0 || 8 * more < taken[i]) break;
            held |= next->held;
            segs.push_back(next->segment);
        }
        if (2 * count(held) <= taken[i]) continue;
        ::steady::sort(segs.begin(), segs.end());
        walks[i].segs = std::move(segs);
    }
}

std::string text(const std::string& s) {   // a JSON string
    std::string o = "\"";
    for (unsigned char c : s) {
        if (c == '"' || c == '\\') { o += '\\'; o += static_cast<char>(c); }
        else if (c < 0x20 || c == '<' || c == '>' || c == '&' || c >= 0x7f) {
            char b[8];
            std::snprintf(b, sizeof b, "\\u%04x", c);
            o += b;
        } else o += static_cast<char>(c);
    }
    return o + "\"";
}

std::string number(double v, int digits) {
    if (!(v >= 0) || !std::isfinite(v)) return "null";
    char b[48];
    std::snprintf(b, sizeof b, "%.*f", digits, v);
    std::string s = b;
    if (s.find('.') != std::string::npos) {
        while (s.back() == '0') s.pop_back();
        if (s.back() == '.') s.pop_back();
    }
    return s;
}

// What the page does with the data: draws off the page's own thread, falls back to the page when
// a worker cannot be started, keeps the layout between the views.
const char* const kPageJs = R"JS((function(){
"use strict";
var box=document.getElementById('graphview');if(!box)return;
var pic=document.getElementById('graphpic'),bar=document.getElementById('graphbar');
var code=document.getElementById('graph-draw').textContent,data=JSON.parse(document.getElementById('graph-data').textContent);
var run="var KEEP={},D=null;function unpack(d){return{segments:d.seg.map(function(s){return{name:s[0],length:s[1],depth:s[2],gc:s[3]};}),"
+"links:d.link.map(function(l){return{from:d.seg[l[0]][0],from_orient:l[1]?'-':'+',to:d.seg[l[2]][0],to_orient:l[3]?'-':'+',overlap:l[4]};}),"
+"paths:d.walk.map(function(w){return{name:w[0],steps:w[1].map(function(i){return d.seg[i][0]+'+';})};})};}"
+"function draw(d,colour){if(!D)D=unpack(d);var o={colour:colour,title:'Assembly graph',keep:KEEP,maxNodes:3000,leftOut:d.left_out,highlight:new Set(d.mark),"
+"contigs:d.plas.map(function(p){return{name:p[0],length:p[1],gc:p[2],segments:p[3].map(function(i){return d.seg[i][0];})};})};"
+"return PlastrDraw.drawData(D,o).svg;}";
var done={},now='',want='depth',worker=null,here=null;
function show(){if(!done[want]){pic.innerHTML='<p class="note">Drawing the graph \u2026</p>';return;}
 if(now!==want){pic.innerHTML=done[want];now=want;var s=pic.querySelector('svg');if(s){s.removeAttribute('width');s.removeAttribute('height');s.style.cssText='width:100%;height:auto;display:block';}}
 bar.querySelectorAll('[data-save]').forEach(function(b){b.disabled=false;});}
function failed(m){pic.innerHTML='';var p=document.createElement('p');p.className='na';p.textContent='The graph could not be drawn ('+m+'). assembly_graph.gfa opens in Bandage or Plastr.';pic.appendChild(p);now='';}
function got(m){if(m.error)failed(m.error);else{done[m.colour]=m.svg.replace(/^<\?xml[^\n]*\n/,'');if(m.colour===want)show();}}
function inPage(c){setTimeout(function(){try{if(!here)here=new Function(code+'\n'+run+'\nreturn draw;')();got({colour:c,svg:here(data,c)});}catch(e){failed(String(e&&e.message||e));}},30);}
function ask(c){if(done[c]){show();return;}show();if(worker)worker.postMessage(c);else inPage(c);}
function start(){try{
 var src=code+'\n'+run+'\nvar DATA='+JSON.stringify(data)+';onmessage=function(e){try{postMessage({colour:e.data,svg:draw(DATA,e.data)});}catch(x){postMessage({error:String(x&&x.message||x)});}};';
 worker=new Worker(URL.createObjectURL(new Blob([src],{type:'text/javascript'})));
 worker.onmessage=function(e){got(e.data);};
 worker.onerror=function(e){if(e.preventDefault)e.preventDefault();worker=null;if(!done[want])inPage(want);};
}catch(e){worker=null;}ask(want);}
function save(blob,name){var a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download=name;document.body.appendChild(a);a.click();a.remove();setTimeout(function(){URL.revokeObjectURL(a.href);},5000);}
bar.addEventListener('click',function(e){var b=e.target.closest('button');if(!b)return;
 var v=b.getAttribute('data-view'),s=b.getAttribute('data-save');
 if(v){want=v;bar.querySelectorAll('[data-view]').forEach(function(x){x.setAttribute('aria-pressed',x===b?'true':'false');});ask(v);}
 else if(s&&done[want]){var name='assembly_graph_'+want,svg=new Blob([done[want]],{type:'image/svg+xml'});
  if(s==='svg'){save(svg,name+'.svg');return;}
  var im=new Image();im.onload=function(){var c=document.createElement('canvas');c.width=im.naturalWidth*2;c.height=im.naturalHeight*2;c.getContext('2d').drawImage(im,0,0,c.width,c.height);URL.revokeObjectURL(im.src);c.toBlob(function(p){if(p)save(p,name+'.png');},'image/png');};
  im.src=URL.createObjectURL(svg);}});
start();})();)JS";

}  // namespace

std::string dataJson(const Input& in, std::string& why) {
    why.clear();
    if (in.gfaPath.empty()) { why = "no assembly graph was written (--no-gfa)"; return std::string(); }
    Graph g;
    if (!readGfa(in.gfaPath, g)) { why = "the assembly graph file could not be read"; return std::string(); }
    if (g.segs.empty()) { why = "the assembly graph is empty"; return std::string(); }

    // Contigs without a P line, and every contig the picture marks.
    std::vector<std::size_t> marked;
    if (in.names && in.seqs && in.names->size() == in.seqs->size()) {
        std::unordered_set<std::string> have;
        for (const Walk& w : g.walks) have.insert(w.name);
        std::vector<std::size_t> open;
        for (std::size_t i = 0; i < in.names->size(); ++i) {
            const std::string& n = (*in.names)[i];
            if (holds(n, "plas") || holds(n, "plasmid") || holds(n, "circular")) marked.push_back(i);
            // A record marked _short is a piece of the graph that no contig holds.
            if (!have.count(n) && !holds(n, "short")) open.push_back(i);
        }
        std::vector<Walk> more = placeBySequence(g, *in.names, *in.seqs, open);
        placeInside(g, *in.seqs, open, more);
        for (Walk& w : more) if (!w.segs.empty()) g.walks.push_back(std::move(w));
    }

    // Of a very large graph the longest segments, in the order of the file.
    std::vector<std::size_t> keep(g.segs.size());
    for (std::size_t i = 0; i < keep.size(); ++i) keep[i] = i;
    if (keep.size() > kMaxSegments) {
        std::nth_element(keep.begin(), keep.begin() + kMaxSegments, keep.end(), [&](std::size_t a, std::size_t b) {
            return g.segs[a].length != g.segs[b].length ? g.segs[a].length > g.segs[b].length : a < b;
        });
        keep.resize(kMaxSegments);
        ::steady::sort(keep.begin(), keep.end());
    }
    std::vector<long> to(g.segs.size(), -1);
    for (std::size_t i = 0; i < keep.size(); ++i) to[keep[i]] = static_cast<long>(i);

    auto list = [&](const std::vector<std::size_t>& segs) {
        std::string o = "[";
        std::unordered_set<std::size_t> once;
        for (std::size_t s : segs)
            if (to[s] >= 0 && once.insert(s).second) { if (o.size() > 1) o += ','; o += std::to_string(to[s]); }
        return o + "]";
    };

    std::string o = "{\"seg\":[";
    for (std::size_t i = 0; i < keep.size(); ++i) {
        const Segment& s = g.segs[keep[i]];
        if (i) o += ',';
        o += "[" + text(s.name) + "," + std::to_string(s.length) + "," + number(s.depth, 2) + "," + number(s.gc, 4) + "]";
    }
    o += "],\"link\":[";
    bool first = true;
    for (const Link& l : g.links) {
        if (to[l.from] < 0 || to[l.to] < 0) continue;
        if (!first) o += ',';
        first = false;
        o += "[" + std::to_string(to[l.from]) + "," + (l.fromO == '-' ? "1" : "0") + "," + std::to_string(to[l.to]) + "," +
             (l.toO == '-' ? "1" : "0") + "," + std::to_string(l.overlap) + "]";
    }
    o += "],\"walk\":[";
    first = true;
    for (const Walk& w : g.walks) {
        if (!first) o += ',';
        first = false;
        o += "[" + text(w.name) + "," + list(w.segs) + "]";
    }
    o += "],\"plas\":[";
    first = true;
    for (std::size_t i : marked) {
        const std::string& n = (*in.names)[i];
        if (!first) o += ',';
        first = false;
        std::string segs = "[]";
        for (const Walk& w : g.walks) if (w.name == n) { segs = list(w.segs); break; }
        o += "[" + text(n) + "," + std::to_string((*in.seqs)[i].size()) + "," + number(gcOf((*in.seqs)[i]), 4) + "," + segs + "]";
    }
    o += "],\"mark\":[";
    first = true;
    for (const std::string& h : in.highlight) { if (!first) o += ','; first = false; o += text(h); }
    o += "],\"left_out\":" + std::to_string(g.segs.size() - keep.size()) + "}";
    return o;
}

std::string render(const Input& in) {
    if (!env::on("TESSERACT_GRAPH_VIEW", true)) return std::string();
    util::Timer timer;
    std::string why;
    const std::string data = dataJson(in, why);
    if (data.empty()) {
        std::fprintf(stderr, "[graph-view] status=none reason=\"%s\"\n", why.c_str());
        return "<p class=\"na\">No picture of the assembly graph: " + why + ".</p>";
    }
    std::string s =
        "<div id=\"graphview\" class=\"graphview\"><div id=\"graphbar\" style=\"display:flex;flex-wrap:wrap;gap:8px;margin:8px 0\">"
        "<button type=\"button\" data-view=\"depth\" aria-pressed=\"true\">Depth</button>"
        "<button type=\"button\" data-view=\"contigs\" aria-pressed=\"false\">Final contigs</button>"
        "<button type=\"button\" data-view=\"gc\" aria-pressed=\"false\">GC content</button>"
        "<span style=\"flex:1\"></span>"
        "<button type=\"button\" data-save=\"png\" disabled>Save as PNG</button>"
        "<button type=\"button\" data-save=\"svg\" disabled>Save as SVG</button></div>"
        "<div id=\"graphpic\" style=\"background:#fff;color:#1b1f23;border:1px solid var(--line);border-radius:10px;"
        "overflow:hidden;min-height:120px\"></div>"
        "<noscript><p class=\"na\">The picture is drawn by the browser and needs JavaScript. assembly_graph.gfa opens in "
        "Bandage or Plastr.</p></noscript>"
        "<p class=\"note\">The same graph is in assembly_graph.gfa. Lines are drawn in proportion to their length, except plasmids "
        "and closed molecules, which would be dots beside a chromosome: they are shaded and drawn larger. Only "
        "contigs the assembler names as plasmid are marked so; one it was not sure of is not.</p></div>"
        "<style>#graphbar button[aria-pressed=true]{border-color:var(--accent);font-weight:600}"
        "#graphbar button:disabled{opacity:.5;cursor:default}</style>";
    s += "<script type=\"application/json\" id=\"graph-data\">" + data + "</script>";
    s += "<script type=\"text/plain\" id=\"graph-draw\">";
    for (const char* part : kDrawJs) s += part;
    s += "</script><script>";
    s += kPageJs;
    s += "</script>";
    std::fprintf(stderr, "[graph-view] status=embedded data_bytes=%zu bytes=%zu seconds=%.2f\n", data.size(), s.size(), timer.elapsed());
    return s;
}

}  // namespace report_graph_view
}  // namespace ts
