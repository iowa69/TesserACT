// rules.h: the set of rules acts when nothing is said, an explicit value wins, release switches all off.
#include "../src/envflags.h"
#include "../src/rules.h"

#include <sys/wait.h>
#include <unistd.h>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <string>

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
    if (failed) { std::printf("test_rules: %d failed\n", failed); return 1; }
    std::printf("test_rules: OK\n");
    return 0;
}
