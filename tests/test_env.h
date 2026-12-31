// Test-process environment hygiene.
//
// The library reads its experiment switches from TESSERACT_* environment variables, and
// several are cached in function-local statics on first use. A test binary started from a
// shell that exports an experiment environment (for example the K2 arm: COMMON_PREFIX=0,
// MIN_FALLBACK_DEST=1000000000, ...) therefore ran its fixtures under that configuration:
// test_resolver_prefix, test_resolver_prefix_ownership and test_resolver_read_threads
// aborted, and any test could equally pass because an ambient flag hid the behaviour it
// exists to check.
//
// clearTesseractEnv() removes every TESSERACT_* variable. Call it FIRST in main(), before
// anything reaches the library, then set the flags the test depends on explicitly.
#pragma once

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <list>
#include <string>
#include <vector>

#include <unistd.h>

// C linkage, matching glibc <unistd.h> (which declares it under _GNU_SOURCE) and platforms
// whose headers do not declare it at all.
extern "C" char** environ;

namespace testenv {

inline size_t clearTesseractEnv() {
    // Collect first: unsetenv() rewrites environ while it is being walked.
    std::vector<std::string> names;
    for (char** e = environ; e != nullptr && *e != nullptr; ++e) {
        const char* eq = std::strchr(*e, '=');
        if (eq == nullptr) continue;
        std::string name(*e, static_cast<size_t>(eq - *e));
        if (name.compare(0, 10, "TESSERACT_") == 0) names.push_back(name);
    }
    for (const std::string& name : names) unsetenv(name.c_str());
    if (!names.empty()) {
        std::fprintf(stderr, "  testenv: cleared %zu ambient TESSERACT_* variable(s)\n",
                     names.size());
    }
    return names.size();
}

// 1.4.0 changed eight defaults (src/defaults.h), six of them environment flags. A test written
// against the release 1.3.0 resolver pins their 1.3.0 values with this, after clearing the
// environment; the common-prefix walk budget and the tie ratio stay each test's own choice.
inline void pinRelease130Flags() {
    setenv("TESSERACT_FIXES", "0", 1);
    setenv("TESSERACT_PREFIX_MIN_BODY", "0", 1);
    setenv("TESSERACT_MIN_FALLBACK_DEST", "0", 1);
    setenv("TESSERACT_REQUIRE_SUPPORT_SINGLE", "0", 1);
    setenv("TESSERACT_EXCLUDE_SHARED_REPEAT_SUPPORT", "0", 1);
    setenv("TESSERACT_DROPOUT_BRIDGE", "0", 1);
}

// The name of a folder or file of the test's own, for mkdtemp() or mkstemp(): in TMPDIR, or in /tmp where that is not set.
// It is taken away when the program ends, whatever the checks said; a child process of the test takes nothing away.
class Scratch {
public:
    explicit Scratch(const std::string& name) : path_(kept().add(name)) {}
    operator char*() { return &path_[0]; }
    const std::string& path() const { return path_; }
    static std::string folder() { const char* t = std::getenv("TMPDIR"); return t && *t ? t : "/tmp"; }
private:
    struct Kept {
        std::list<std::string> paths;
        pid_t owner = getpid();
        std::string& add(const std::string& name) { paths.push_back(folder() + "/" + name + ".XXXXXX"); return paths.back(); }
        ~Kept() {
            std::error_code e;
            if (getpid() == owner) for (const std::string& p : paths) if (p.compare(p.size() - 6, 6, "XXXXXX") != 0) std::filesystem::remove_all(p, e);
        }
    };
    static Kept& kept() { static Kept k; return k; }
    std::string& path_;
};

}  // namespace testenv
