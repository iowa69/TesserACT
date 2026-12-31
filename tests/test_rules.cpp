// rules.h: the set of rules acts when nothing is said, an explicit value wins, release switches all off;
// the rules for metagenomes act only when they are asked for (--meta), never by themselves.
#include "../src/envflags.h"
#include "../src/rules.h"

#include <sys/wait.h>
#include <unistd.h>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <string>

extern char** environ;   // macOS does not declare it

static int failed = 0;
static void check(bool ok, const char* what) { if (!ok) { ++failed; std::printf("FAIL %s\n", what); } }

int main() {
    std::size_t n = 0;
    const ts::rules::Rule* t = ts::rules::table(n);
    auto clear = [&] { ::unsetenv("TESSERACT_RULES"); for (std::size_t i = 0; i < n; ++i) ::unsetenv(t[i].flag); };
    auto countSet = [&] { std::size_t c = 0; for (std::size_t i = 0; i < n; ++i) c += std::getenv(t[i].flag) != nullptr; return c; };
    check(n > 0, "the table is not empty");
    std::set<std::string> names;
    for (std::size_t i = 0; i < n; ++i) {
        const ts::env::Spec* s = ts::env::find(t[i].flag);
        ts::env::Parsed p; std::string why;
        check(s != nullptr, "every rule is a registered flag");
        check(s && ts::env::parse(*s, t[i].value, p, why), "every value is valid for its flag");
        check(names.insert(t[i].flag).second, "no flag twice");
    }
    clear();
    check(ts::rules::apply() == n && countSet() == n, "nothing said: every rule acts");
    check(ts::rules::apply() == 0, "a second call changes nothing");
    clear(); ::setenv(t[0].flag, "0", 1);
    check(ts::rules::apply() == n - 1 && std::string(std::getenv(t[0].flag)) == "0", "an explicit 0 wins");
    clear(); ::setenv("TESSERACT_RULES", "release", 1);
    check(ts::rules::apply() == 0 && countSet() == 0, "release: none acts");
    clear(); ::setenv("TESSERACT_RULES", "alpha", 1);
    check(ts::rules::apply() == n, "alpha by name");
    clear(); ::setenv("TESSERACT_RULES", "nonsense", 1);
    check(ts::env::validateEnvironment(stderr) == 2, "an unknown word is refused");
    const pid_t child = ::fork();
    if (child == 0) { ts::rules::apply(); ::_exit(0); }
    int status = 0;
    check(child > 0 && ::waitpid(child, &status, 0) == child && WIFEXITED(status) && WEXITSTATUS(status) == 2,
          "an unknown word ends the program with status 2");
    clear();

    // The rules for thin places, on trial for an isolate; and the table of a metagenome (--meta), which is whole: it says of every rule of an
    // isolate whether it holds there, and has the thin ones.
    std::size_t h = 0, m = 0;
    const ts::rules::Rule* thin = ts::rules::thinTable(h);
    const ts::rules::Rule* meta = ts::rules::metaTable(m);
    std::set<std::string> extra;
    auto clearAll = [&] { clear(); for (std::size_t i = 0; i < h; ++i) ::unsetenv(thin[i].flag); for (std::size_t i = 0; i < m; ++i) ::unsetenv(meta[i].flag); };
    auto alphaValue = [&](const char* flag) -> const char* {
        for (std::size_t i = 0; i < n; ++i) if (std::string(t[i].flag) == flag) return t[i].value;
        return nullptr;
    };
    auto acts = [&](const ts::rules::Rule* u, std::size_t c) {      // all of a table with its own values
        bool all = true;
        for (std::size_t i = 0; i < c; ++i) { const char* now = std::getenv(u[i].flag); all = all && now && std::string(now) == u[i].value; }
        return all;
    };
    auto valueIn = [](const ts::rules::Rule* u, std::size_t c, const char* flag) { std::string v; for (std::size_t i = 0; i < c; ++i) if (std::string(u[i].flag) == flag) v = u[i].value; return v; };
    auto asWithout = [&](const ts::rules::Rule* u, std::size_t c) { // none of a table: the usual value, or none
        bool none = true;
        for (std::size_t i = 0; i < c; ++i) { const char* now = std::getenv(u[i].flag); const char* a = alphaValue(u[i].flag); none = none && (a ? now && std::string(now) == a : now == nullptr); }
        return none;
    };
    check(h > 0 && m > 0, "neither table is empty");
    for (std::size_t i = 0; i < n; ++i)
        if (valueIn(meta, m, t[i].flag).empty()) { std::printf("%s\n", t[i].flag); check(false, "a rule of isolates about which the table for metagenomes says nothing: add it there, on or off"); }
    for (std::size_t i = 0; i < h; ++i) check(valueIn(meta, m, thin[i].flag) == thin[i].value, "a metagenome has the rules for thin places");
    for (const auto& [u, c] : {std::pair<const ts::rules::Rule*, std::size_t>{thin, h}, {meta, m}}) {
        extra.clear();
        for (std::size_t i = 0; i < c; ++i) {
            const ts::env::Spec* s = ts::env::find(u[i].flag);
            ts::env::Parsed p; std::string why;
            check(s && ts::env::parse(*s, u[i].value, p, why), "every rule of both tables is a registered flag with a valid value");
            check(extra.insert(u[i].flag).second, "no flag twice in a table");
            check(u == meta || !alphaValue(u[i].flag), "no rule on trial that acts anyway");
        }
    }
    clearAll(); ts::rules::apply();
    check(asWithout(thin, h) && asWithout(meta, m), "not asked for: neither table acts");
    clearAll(); ::setenv("TESSERACT_RULES", "thin", 1); ts::rules::apply();
    check(acts(thin, h) && acts(t, n), "the rules for thin places act beside those of an isolate");
    for (std::size_t i = 0; i < m; ++i) if (!alphaValue(meta[i].flag) && valueIn(thin, h, meta[i].flag).empty()) check(std::getenv(meta[i].flag) == nullptr, "... and none of a metagenome with them");
    clearAll(); check(ts::rules::apply(true) == m && acts(meta, m), "a metagenome has the whole of its own table");
    for (const char* w : {"alpha", "thin"}) { clearAll(); ::setenv("TESSERACT_RULES", w, 1); check(ts::rules::apply(true) == m && acts(meta, m), "... whatever the variable says"); }
    clearAll(); ::setenv("TESSERACT_JUDGED_MASK", "0", 1); ts::rules::apply(true);
    check(std::string(std::getenv("TESSERACT_JUDGED_MASK")) == "0", "asked for: an explicit value still wins");
    clearAll(); ::setenv("TESSERACT_RULES", "meta", 1);
    check(ts::env::validateEnvironment(stderr) == 2, "a variable cannot ask for a metagenome, only the option can");
    clearAll();

    // --mode: normal sets nothing; the table of the other two goes before all others, and what the user set goes before it
    std::size_t c = 0, b = 0, z = 0;
    const ts::rules::Rule* careful = ts::rules::modeTable("conservative", c);
    const ts::rules::Rule* bold = ts::rules::modeTable("bold", b);
    std::size_t d = 0;
    const ts::rules::Rule* carefulMeta = ts::rules::modeTable("conservative", d, true);
    std::size_t e = 0;
    const ts::rules::Rule* boldMeta = ts::rules::modeTable("bold", e, true);
    for (const char* w : {"normal", "standard", "fast", "careful", "aggressive", ""}) { ts::rules::modeTable(w, z); check(z == 0, "no other mode has a table"); }
    for (const auto& [u, k] : {std::pair<const ts::rules::Rule*, std::size_t>{careful, c}, {carefulMeta, d}, {bold, b}, {boldMeta, e}}) {
        std::set<std::string> once;
        for (std::size_t i = 0; i < k; ++i) {
            const ts::env::Spec* s = ts::env::find(u[i].flag);
            ts::env::Parsed p; std::string why;
            check(s && ts::env::parse(*s, u[i].value, p, why), "every rule of a mode is a registered flag with a valid value");
            check(once.insert(u[i].flag).second, "no flag twice in a mode");
        }
    }
    auto clearMode = [&] { clearAll(); for (std::size_t i = 0; i < c; ++i) ::unsetenv(careful[i].flag); for (std::size_t i = 0; i < d; ++i) ::unsetenv(carefulMeta[i].flag); for (std::size_t i = 0; i < b; ++i) ::unsetenv(bold[i].flag); for (std::size_t i = 0; i < e; ++i) ::unsetenv(boldMeta[i].flag); };
    auto all = [] { std::set<std::string> v; for (char** e = environ; *e; ++e) if (std::string(*e).rfind("TESSERACT_", 0) == 0) v.insert(*e); return v; };
    for (const bool mixture : {false, true}) {
        clearMode(); ts::rules::apply(mixture); const std::set<std::string> plain = all();
        clearMode(); ts::rules::apply(mixture, "normal"); check(all() == plain, "--mode normal is a run without --mode");
        clearMode(); ts::rules::apply(mixture, "bold"); check(mixture ? acts(boldMeta, e) && e > 0 : acts(bold, b) && b > 0, "--mode bold: its table acts, and wins over the others");
        clearMode(); ts::rules::apply(mixture, "conservative"); check(mixture ? acts(carefulMeta, d) && d > 0 : acts(careful, c) && c > 0, "--mode conservative: its table acts, and wins over the others");
        const char* letters = std::getenv("TESSERACT_JOIN_LETTERS");
        check(letters && std::string(letters) == (mixture ? "1" : "0"), "--mode conservative: with --meta the letters are those of every such run");
        for (const char* w : {"normal", "bold", "careful", "conservative"}) {
            clearMode(); ts::rules::apply(mixture, w);
            const char *small = std::getenv("TESSERACT_SMALL_LETTERS"), *look = std::getenv("TESSERACT_SECOND_LOOK");
            const bool n = !mixture && std::string(w) == "conservative";
            check(small && std::string(small) == (n ? "0" : "2"), "an uncertain letter is small in every mode but --mode conservative of an isolate, where it is N");
            check(look && std::string(look) == (mixture ? "0" : "1"), "the second look is for isolates");
            const char* veto = std::getenv("TESSERACT_GENE_VETO");
            check(veto && std::string(veto) == (mixture ? "0" : "1"), "a guess that breaks a gene is taken back in isolates");
        }
    }
    for (const bool mixture : {false, true}) for (const char* w : {"bold", "conservative", "normal"}) {      // rules of every kind are counted
        std::size_t n = 0; const ts::rules::Rule* t = ts::rules::modeTable(w, n, mixture);
        clearMode(); ts::rules::apply(mixture, w); check(ts::rules::modeInForce(w, mixture) == n, "all rules of a mode are in force");
        if (n > 0) { clearMode(); ::setenv(t[0].flag, "0.5", 1); ts::rules::apply(mixture, w); check(ts::rules::modeInForce(w, mixture) == n - 1, "one that was set by hand is not"); }
    }
    for (std::size_t i = 0; i < e; ++i) {
        clearMode(); ::setenv(boldMeta[i].flag, "0", 1); ts::rules::apply(true, "bold");
        check(std::string(std::getenv(boldMeta[i].flag)) == "0", "--mode bold: an explicit value still wins");
    }
    clearMode();
    if (failed) { std::printf("test_rules: %d failed\n", failed); return 1; }
    std::printf("test_rules: OK\n");
    return 0;
}
